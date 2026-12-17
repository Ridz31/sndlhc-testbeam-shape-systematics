// =============================================================================
// chi_squared_2024_electron_pion_adaptive_clamp2p0_direct_simplex.cpp
// TB2024 electrons + pions, ADAPTIVE hit timing, clamp 2.0. Same inputs, chi2, s and per-energy pion cut as
// chi_squared_2024_electron_pion_adaptive_clamp2p0_scan_b_with_b_errors.cpp, but the fit is set up exactly as in
// the pion/muon reference code (chi_squared_minuit_s_relative_pions_muons.cpp): one 4-parameter Minuit2 Simplex
// (no grid scan), b_e start 0 step 150 limits +-5000, b_p start 0 step 25 limits +-500, scales step 0.01 limits
// 0..1e6, errors from Minimizer::Errors() with the covariance status printed (no Hesse).
// See direct_fit_simplex_vs_migrad/README.md.
// Run:  root -l -b -q 'chi_squared_2024_electron_pion_adaptive_clamp2p0_direct_simplex.cpp(200)'   (argument = energy in GeV, default 300)
// =============================================================================
#include <iostream>
#include <vector>
#include <cmath>
#include <string>
#include <sstream>
#include <iomanip>
#include <tuple>
#include <numeric>
#include <limits>
#include <algorithm>
#include <random>

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TMath.h"
#include "THStack.h"
#include "TROOT.h"

// New includes for the modern Minimizer
#include "Math/Minimizer.h"
#include "Math/Factory.h"
#include "Math/Functor.h"

// Forward declaration for the helper function used in the Functor
std::tuple<TH1D*, TH1D*, TH1D*> create_and_fill_histograms(
    const std::vector<int>& data_hits, 
    const std::vector<int>& mc_e_hits, 
    const std::vector<int>& mc_pions_hits,
    int n_bins, int x_min, int x_max,
    double b_e = 0, double b_p = 0);

// ---
// Function to calculate chi-squared between two histograms
// ---
double chi_squared(std::vector<double> N_data, std::vector<double> N_MC, double systematic_uncertainty=0.0){
    /*
    2. Estimate the chi-squared of the data and MC for each bin. 
        $\chi^2 = \sum_{{bin}_i} \frac{(N_{{data}_i} - N_{{MC}_i})^2}{N_{{MC}_i}}$
    */
    double chi2 = 0.0;

    for (int i = 0; i < N_data.size(); i++) {
        if(N_MC[i] < 0) { // Check for negative bin contents
        std::cerr << "Error: Negative bin content in MC histogram." << std::endl;
        continue;
        }

        if (N_MC[i] == 0) continue; // Avoid division by zero
        double s = systematic_uncertainty*N_MC[i];
        // variance: (sqrt(N_MC) + s_i)^2, s_i = s*N_MC[i]
        chi2 += pow(N_data[i] - N_MC[i], 2) / pow(sqrt(N_MC[i]) + s, 2);
    }
    // Added a print statement to verify the calculation is working
    if (std::isinf(chi2) || std::isnan(chi2)) {
        std::cout << "Warning: chi-squared is infinite or NaN." << std::endl;
    }
    //std::cout << "Chi-squared: " << chi2 << std::endl;

    return chi2;
}

double chi_squared_two_mc_components(
    const std::vector<double>& N_data,
    const std::vector<double>& N_e_raw,
    const std::vector<double>& N_p_raw,
    double e_scale,
    double p_scale,
    double systematic_uncertainty = 0.0,
    int start_bin = 0) {

    double chi2 = 0.0;

    for (size_t i = start_bin; i < N_data.size(); ++i) {
        if (N_e_raw[i] < 0 || N_p_raw[i] < 0) {
            std::cerr << "Error: Negative bin content in raw MC histogram." << std::endl;
            continue;
        }

        double e_scaled = e_scale * N_e_raw[i];
        double p_scaled = p_scale * N_p_raw[i];
        double mc_scaled = e_scaled + p_scaled;

        // Same variance as chi_squared() above (line 54):
        //   chi2_i = (N_data - N_MC)^2 / (N_MC + (s*N_MC)^2)
        // i.e. no N_data term; N_MC is the b-shifted, scaled MC (e_scale*N_e + p_scale*N_p).
        if (mc_scaled <= 0.0) continue; // Avoid division by zero (as in chi_squared())
        double s = systematic_uncertainty * mc_scaled;
        double sigma2 = pow(sqrt(mc_scaled) + s, 2); // (sqrt(N_MC) + s_i)^2

        chi2 += pow(N_data[i] - mc_scaled, 2) / sigma2;
    }

    if (std::isinf(chi2) || std::isnan(chi2)) {
        std::cout << "Warning: chi-squared is infinite or NaN." << std::endl;
    }

    return chi2;
}

// ---
// A class to wrap the function we want to minimize
// ---
class ChiSquaredFunctor {
public:
    // Constructor now takes const references to the raw data vectors
    ChiSquaredFunctor(const std::vector<int>& data, const std::vector<int>& mc_e, const std::vector<int>& mc_pions) :
        data_vec(data), mc_e_vec(mc_e), mc_pions_vec(mc_pions), systematic_term(0.0) {
    }

    // New setter method to update the systematic term
    void setSystematicUncertainty(double term) {
        systematic_term = term;
    }

    // This operator is the objective function called repeatedly by the minimizer
    double operator()(const double* par) const {
        // Unpack parameters for this iteration
        // par[0] = b_electron (MC shift/offset)
        // par[1] = b_pion     (MC shift/offset)
        // par[2] = electron_scale
        // par[3] = pion_scale
        double b_e = par[0];
        double b_p = par[1];
        double e_scale = par[2];
        double p_scale = par[3];
        
        /*std::cout << "Evaluating at b_e: " << b_e << ", b_p: " << b_p 
                  << ", e_scale: " << e_scale << ", p_scale: " << p_scale << std::endl;*/
        // Create temporary histograms on-the-fly for this iteration.
        // The shift parameters (b_e, b_p) are applied during filling.
        auto [h_data, h_mc_e, h_mc_pions] = create_and_fill_histograms(
            data_vec, mc_e_vec, mc_pions_vec, 
            40, 0, 40000, // n_bins, x_min, x_max (must match main code)
            b_e, b_p
        );

        std::vector<double> data_bins;
        std::vector<double> mc_e_bins;
        std::vector<double> mc_pion_bins;

            //double pion_cut_bin = h_data_new->Integral(1, h_data_new->FindBin(15000));
        for (int i = 1; i <= h_data->GetNbinsX(); ++i) {
                /*if(i >= pion_cut_bin){
                    data_electron_bins.push_back(h_data->GetBinContent(i));
                }
                else{
                    data_pion_bins.push_back(h_data->GetBinContent(i));
                }*/
            /*cout<<"Bin " << i << ": Data = " << h_data->GetBinContent(i) 
                << ", MC Electrons = " << h_mc_e->GetBinContent(i) 
                << ", MC Pions = " << h_mc_pions->GetBinContent(i) 
                <<"chi_squared = " << pow(h_data->GetBinContent(i) - ( h_mc_e->GetBinContent(i)+h_mc_pions->GetBinContent(i)), 2) / ( h_mc_e->GetBinContent(i)+h_mc_pions->GetBinContent(i))
                << std::endl;*/
            data_bins.push_back(h_data->GetBinContent(i));
            mc_e_bins.push_back(h_mc_e->GetBinContent(i));
            mc_pion_bins.push_back(h_mc_pions->GetBinContent(i));
        }

        // Calculate chi-squared
        double fval = chi_squared_two_mc_components(
            data_bins, mc_e_bins, mc_pion_bins, e_scale, p_scale, systematic_term);

        // --- CRITICAL ---
        // Delete all histograms created in this function call to prevent memory leaks
        delete h_data;
        delete h_mc_e;
        delete h_mc_pions;

        return fval;
    }

private:
    // Store references to the original data vectors to avoid expensive copies
    const std::vector<int>& data_vec;
    const std::vector<int>& mc_e_vec;
    const std::vector<int>& mc_pions_vec;
    double systematic_term;
};

// ---
// For fixed b_e and b_p, use Minuit only for the two smooth scale parameters.
// ---
class ScaleOnlyTwoComponentFunctor {
public:
    ScaleOnlyTwoComponentFunctor(
        const std::vector<double>& data_bins,
        const std::vector<double>& mc_e_bins,
        const std::vector<double>& mc_pion_bins,
        double systematic_term = 0.0
    ) : data_vec(data_bins),
        mc_e_vec(mc_e_bins),
        mc_pion_vec(mc_pion_bins),
        systematic(systematic_term) {}

    double operator()(const double* par) const {
        double e_scale = par[0];
        double p_scale = par[1];

        if (e_scale <= 0.0 || p_scale <= 0.0 ||
            !std::isfinite(e_scale) || !std::isfinite(p_scale)) {
            return std::numeric_limits<double>::infinity();
        }

        return chi_squared_two_mc_components(
            data_vec, mc_e_vec, mc_pion_vec, e_scale, p_scale, systematic);
    }

private:
    const std::vector<double>& data_vec;
    const std::vector<double>& mc_e_vec;
    const std::vector<double>& mc_pion_vec;
    double systematic;
};


// ---
// Global Variables & Data Structures
// ---
int energy = 300;
int testbeam = 2024;
double min_clock_cycle = 0.5;
double max_clock_cycle = 1.8;// 1.8 for 2024 data
// The hit timing window is a data-only selection: it does not change the MC
// distribution, so the MC event trees are always read from the 0.5-1.8 window
// even when max_clock_cycle is scanned for the data.
double mc_max_clock_cycle = 1.8;
int numberofwalls = 3; // for 2023
std::string dir = "/eos/user/r/ridz01/chi_squared_evaluation/inputs_2024_electron_pion_adaptive_clamp2.0/";
//std::string dir = "/eos/user/r/ridz01/Testbeam_Final_Hit_density/Testbeam"+std::to_string(testbeam)+"/Hadrons/";

// Structures for event data
int event_number;
struct max_station {
    int n_hits_v;
    int n_hits_h;
    double std_X;
    double std_Y;
    int station_v;
    int station_h;
    int station;
    int station_shower;
    int dens_hits_v;
    int dens_hits_h;
    int dens_hits;
} max_density;
struct dens_hits_all_v {
    int dens_hits_1;
    int dens_hits_2;
    int dens_hits_3;
    int dens_hits_4;
} dens_hits_all_v;
struct dens_hits_all_h {
    int dens_hits_1;
    int dens_hits_2;
    int dens_hits_3;
    int dens_hits_4;
} dens_hits_all_h;

// ---
// Function to read files and get TTrees
// ---
void read_files_and_get_trees(
    TFile*& f_MC, TFile*& f_MC_pions, TFile*& f_data,
    TTree*& tree_MC, TTree*& tree_MC_pions, TTree*& tree_data) {

    std::ostringstream oss;
    oss << std::fixed << std::setprecision(1) << min_clock_cycle << "_" << max_clock_cycle;
    std::string clock_suffix = oss.str() + "clockcycles_no2H_test.root"; //testbeam 2024

    // MC keeps the nominal window (see mc_max_clock_cycle above)
    std::ostringstream mc_oss;
    mc_oss << std::fixed << std::setprecision(1) << min_clock_cycle << "_" << mc_max_clock_cycle;
    //std::string clock_suffix = oss.str() + "clockcycles_peaktiming"; //testbeam 2023
        
    // Construct the file name in a string
    //std::string file_data = dir + "Data/Event_tree_testbeam" + std::to_string(testbeam) + "_realdata_" + std::to_string(energy) + "GeV_" + std::to_string(numberofwalls) + "walls" + clock_suffix+"_sevenlayers_showers.root";
    //std::string file_MC_pions = dir + "MC/Event_tree_testbeam_"+std::to_string(testbeam)+"MC_"+std::to_string(energy)+"GeV_"+ std::to_string(numberofwalls) + "walls_newsevenlayers" + oss.str() + "clockcycles_peaktiming_showers.root";
    
    //testbeam 2024
    std::string file_MC_pions = dir + "2mmRangeCut/Pions/Event_tree_TB_MC_" + std::to_string(energy) + "GeV_" + "Wwalls_pions" + mc_oss.str() + "cc_nominalentry_no2H_7pe.root";
    std::string file_MC = dir + "2mmRangeCut/Electrons/Event_tree_TB_MC_" + std::to_string(energy) + "GeV_" + "Wwalls_electrons" + mc_oss.str() + "cc_nominalentry_no2H_7pe.root";
    std::string file_data = dir + "Data/Event_tree_testbeam_" + std::to_string(testbeam) + "data_" + std::to_string(energy) + "GeV_Wwalls_electrons" + oss.str() + "clockcycles_no2H_adaptivehit_timing.root";

    f_MC = TFile::Open(file_MC.c_str(), "READ");
    f_MC_pions = TFile::Open(file_MC_pions.c_str(), "READ");
    f_data = TFile::Open(file_data.c_str(), "READ");

    if (!f_MC || f_MC->IsZombie() || !f_MC_pions || f_MC_pions->IsZombie() || !f_data || f_data->IsZombie()) {
        std::cerr << "Error: Cannot open one or more ROOT files. Exiting." << std::endl;
        return;
    }

    tree_MC = (TTree*)f_MC->Get("Event");
    tree_MC_pions = (TTree*)f_MC_pions->Get("Event");
    tree_data = (TTree*)f_data->Get("Event");

    if (!tree_MC || !tree_MC_pions || !tree_data) {
        std::cerr << "Error: Cannot get TTree 'Event' from one or more files. Exiting." << std::endl;
        return;
    }

    tree_MC->SetBranchAddress("max_density", &max_density);
    tree_MC_pions->SetBranchAddress("max_density", &max_density);
    tree_data->SetBranchAddress("max_density", &max_density);
}

// ---
// Function to read TTree data into vectors
// ---
void get_data_vectors(
    TTree* tree_MC, TTree* tree_MC_pions, TTree* tree_data,
    std::vector<int>& data_hits, std::vector<int>& mc_e_hits, std::vector<int>& mc_pions_hits) {
    
    auto fill_vector = [](TTree* tree, std::vector<int>& vec) {
        int n_entries = tree->GetEntries();
        vec.reserve(n_entries);
        for (int i = 0; i < n_entries; i++) {
            tree->GetEntry(i);
            vec.push_back(max_density.dens_hits_v);
        }
    };

    fill_vector(tree_MC, mc_e_hits);
    fill_vector(tree_MC_pions, mc_pions_hits);
    fill_vector(tree_data, data_hits);
}

// ---
// Function to create and fill histograms from vectors
// ---
std::tuple<TH1D*, TH1D*, TH1D*> create_and_fill_histograms(
    const std::vector<int>& data_hits, 
    const std::vector<int>& mc_e_hits, 
    const std::vector<int>& mc_pions_hits,
    int n_bins, int x_min, int x_max,
    double b_e, double b_p) {
    
    TH1D* h_data = new TH1D("data","Data;Summed hit density weights;Events", n_bins, x_min, x_max);
    TH1D* h_mc_e = new TH1D("mc_e","MC Electrons;Summed hit density weights;Events", n_bins, x_min, x_max);
    TH1D* h_mc_pions = new TH1D("mc_pions","MC Pions;Summed hit density weights", n_bins, x_min, x_max);

    for (int hit : data_hits) {
        h_data->Fill(hit);
    }
    for (int hit : mc_e_hits) {
        h_mc_e->Fill(hit + b_e);
    }
    for (int hit : mc_pions_hits) {
        h_mc_pions->Fill(hit + b_p);
    }

    return std::make_tuple(h_data, h_mc_e, h_mc_pions);
}

// ---
// Function to calculate initial scaling factors
// ---
std::pair<double, double> scale_histograms(TH1D* h_dens_data, TH1D* h_dens_MC, TH1D* h_dens_MC_pions, int pion_cut = 20000) {

    // Scale pion MC to data in the region below pion_cut
    double N_data_cut = h_dens_data->Integral(1, h_dens_data->FindBin(pion_cut));
    double N_MC_pions_cut = h_dens_MC_pions->Integral(1, h_dens_MC_pions->FindBin(pion_cut));
    double pion_scale = (N_MC_pions_cut > 0) ? N_data_cut / N_MC_pions_cut : 0;
    cout<< " Data: " <<N_data_cut<< "MC pions upto 15000: "<< N_MC_pions_cut<< "Pion scale factor: " << pion_scale << endl;
    
    // Scale electron MC to remaining data after pion MC subtraction
    TH1D* h_dens_MC_pions_temp = (TH1D*)h_dens_MC_pions->Clone("h_dens_MC_pions_temp");
    h_dens_MC_pions_temp->Scale(pion_scale);

    double N_data_total = h_dens_data->Integral(1, h_dens_data->GetNbinsX());
    double N_MC_pions_total = h_dens_MC_pions_temp->Integral(1, h_dens_MC_pions_temp->GetNbinsX());
    double N_MC_total = h_dens_MC->Integral(1, h_dens_MC->GetNbinsX());
    double electron_scale = (N_MC_total > 0) ? (N_data_total - N_MC_pions_total) / N_MC_total : 0;
    std::cout<<"Data total : " << N_data_total << ", " << N_MC_pions_total << ", " << N_MC_total << std::endl;

    delete h_dens_MC_pions_temp;
    
    return std::make_pair(pion_scale, electron_scale);
}

std::vector<double> make_binned_counts(
    const std::vector<int>& hits,
    int n_bins,
    double x_min,
    double x_max,
    double shift = 0.0) {

    std::vector<double> bins(n_bins, 0.0);
    double bin_width = (x_max - x_min) / n_bins;

    for (int hit : hits) {
        double value = hit + shift;
        if (value < x_min || value >= x_max) continue;

        int bin = static_cast<int>((value - x_min) / bin_width);
        if (bin >= 0 && bin < n_bins) {
            bins[bin] += 1.0;
        }
    }

    return bins;
}

std::pair<double, double> optimize_scales_with_minuit(
    const std::vector<double>& data_bins,
    const std::vector<double>& mc_e_bins,
    const std::vector<double>& mc_pion_bins,
    double initial_electron_scale,
    double initial_pion_scale,
    double systematic_term) {

    ScaleOnlyTwoComponentFunctor fcn(data_bins, mc_e_bins, mc_pion_bins, systematic_term);
    ROOT::Math::Functor f(fcn, 2);

    ROOT::Math::Minimizer* minimizer =
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "Simplex");

    if (!minimizer) {
        std::cerr << "Error: could not create Minuit2 Simplex minimizer." << std::endl;
        return std::make_pair(initial_electron_scale, initial_pion_scale);
    }

    double e_initial = (initial_electron_scale > 0.0 && std::isfinite(initial_electron_scale))
        ? initial_electron_scale : 1.0;
    double p_initial = (initial_pion_scale > 0.0 && std::isfinite(initial_pion_scale))
        ? initial_pion_scale : 1.0;

    double e_step = std::max(0.01, 0.01 * e_initial);
    double p_step = std::max(0.01, 0.01 * p_initial);

    double e_lower = std::max(1.0e-6, 0.05 * e_initial);
    double p_lower = std::max(1.0e-6, 0.05 * p_initial);
    double e_upper = std::max(10.0 * e_initial, e_lower * 10.0);
    double p_upper = std::max(10.0 * p_initial, p_lower * 10.0);

    minimizer->SetMaxFunctionCalls(20000);
    minimizer->SetMaxIterations(20000);
    minimizer->SetTolerance(1.0e-4);
    minimizer->SetPrintLevel(0);
    minimizer->SetFunction(f);
    minimizer->SetLimitedVariable(0, "electron_scale", e_initial, e_step, e_lower, e_upper);
    minimizer->SetLimitedVariable(1, "pion_scale", p_initial, p_step, p_lower, p_upper);

    minimizer->Minimize();

    double best_e_scale = minimizer->X()[0];
    double best_p_scale = minimizer->X()[1];

    delete minimizer;
    return std::make_pair(best_e_scale, best_p_scale);
}

// ---
// Function to run the minimizer
// ---
std::tuple<double, double, double, double, double> find_min_chi_squared_minimizer(
    const std::vector<int>& data_hits,
    const std::vector<int>& mc_e_hits,
    const std::vector<int>& mc_pions_hits,
    double initial_pion_scale,
    double initial_electron_scale,
    double systematic_term=0.0) {

    std::cout << "\nStarting ROOT::Math::Minimizer minimization..." << std::endl;

    const char* minName = "Minuit2";
    const char* algoName = "Simplex";   // fixed for this script (the other script uses the other algorithm)

    ROOT::Math::Minimizer* minimizer = ROOT::Math::Factory::CreateMinimizer(minName, algoName);
    if (!minimizer) {
        std::cerr << "Error: cannot create minimizer. Exiting." << std::endl;
        return {};
    }

    minimizer->SetMaxFunctionCalls(100000);
    minimizer->SetTolerance(0.001);
    minimizer->SetPrintLevel(1);

    // Create the functor with our data vectors
    ChiSquaredFunctor fcn(data_hits, mc_e_hits, mc_pions_hits);
    fcn.setSystematicUncertainty(systematic_term); // Set the current systematic term

    // Wrap the functor for the minimizer (4 parameters to optimize)
    ROOT::Math::Functor f(fcn, 4);
    minimizer->SetFunction(f);

    // Set the free variables: name, initial value, step size (same as the pion/muon reference code)
    minimizer->SetVariable(0, "b_electron", 0, 150);
    minimizer->SetVariable(1, "b_pion", 0, 25);
    minimizer->SetVariable(2, "electron_scale", initial_electron_scale, 0.01);
    minimizer->SetVariable(3, "pion_scale", initial_pion_scale, 0.01);

    // Set reasonable limits on the parameters (same as the reference)
    minimizer->SetVariableLimits(0, -5000, 5000); // main-sample shift limits
    minimizer->SetVariableLimits(1, -500, 500);   // second-sample shift limits
    minimizer->SetVariableLimits(2, 0, 1e6);   // Scales must be non-negative
    minimizer->SetVariableLimits(3, 0, 1e6);

    minimizer->SetErrorDef(1.0); // chi2: Delta chi2 = 1 <-> 1 sigma
    bool ok_min = minimizer->Minimize();

    // Parameter uncertainties: Minimizer::Errors() = "errors at the minimum"
    // (no separate Hesse call; these are whatever the minimizer returned after Minimize()).
    const double* errs = minimizer->Errors();
    double sigma_b_e = errs[0], sigma_b_p = errs[1];
    double sigma_e_scale = errs[2], sigma_p_scale = errs[3];

    const double* xs = minimizer->X();
    double min_chi2 = minimizer->MinValue();

    std::cout << "\n================== Minimizer Results ==================" << std::endl;
    std::cout << "Minimize() returned " << (ok_min ? "true" : "FALSE") << ", status = " << minimizer->Status()
              << ", edm = " << minimizer->Edm() << ", function calls = " << minimizer->NCalls() << std::endl;
    std::cout << "Optimal electron shift (b_e): " << xs[0] << std::endl;
    std::cout << "Optimal pion shift (b_p):     " << xs[1] << std::endl;
    std::cout << "Optimal electron scale:       " << xs[2] << std::endl;
    std::cout << "Optimal pion scale:           " << xs[3] << std::endl;
    std::cout << "Minimum chi-squared:          " << min_chi2 << std::endl;
    std::cout << "--- Uncertainties (Minimizer::Errors(), cov. status "
              << minimizer->CovMatrixStatus() << ") ---" << std::endl;
    std::cout << "sigma_b_e:        " << sigma_b_e << std::endl;
    std::cout << "sigma_b_p:        " << sigma_b_p << std::endl;
    std::cout << "sigma_e_scale:    " << sigma_e_scale << std::endl;
    std::cout << "sigma_p_scale:    " << sigma_p_scale << std::endl;
    std::cout << "=======================================================" << std::endl;

    auto result = std::make_tuple(xs[0], xs[1], xs[2], xs[3], min_chi2);
    delete minimizer;
    return result;
}

// ---
// Plotting functions
// ---
void draw_and_save_plot(
    TH1D* h_data, TH1D* h_mc_e, TH1D* h_mc_pions, 
    const char* filename, const std::string& title,
    double electron_scale, double pion_scale, double b_e =0, // Add b_e parameter
    double b_p =0){ // Add b_p parameter 

    TCanvas *c1 = new TCanvas("c1", "c1", 800, 600);
    //c1->SetLogy();

    TH1D* h_mc_e_scaled = (TH1D*)h_mc_e->Clone("h_mc_e_scaled");
    TH1D* h_mc_pions_scaled = (TH1D*)h_mc_pions->Clone("h_mc_pions_scaled");
    
    h_mc_e_scaled->Scale(electron_scale);
    h_mc_pions_scaled->Scale(pion_scale);

    THStack* hs = new THStack("hs", title.c_str());
    
    h_mc_e_scaled->SetFillColor(kRed-9);
    h_mc_pions_scaled->SetFillColor(kMagenta-7);
    h_mc_e_scaled->SetLineColor(kRed);
    h_mc_pions_scaled->SetLineColor(kMagenta);

    hs->Add(h_mc_pions_scaled, "HIST");
    hs->Add(h_mc_e_scaled, "HIST");

    hs->Draw("HIST");
    hs->GetXaxis()->SetTitle("Summed hit density weights");
    hs->GetYaxis()->SetTitle("Events");
    
    h_data->SetMarkerStyle(20);
    h_data->SetMarkerSize(0.8);
    h_data->SetMarkerColor(kBlack);
    h_data->SetLineColor(kBlack);
    h_data->Draw("PE SAME");
    
    hs->SetMaximum(h_data->GetMaximum() * 1.5);
    hs->SetMinimum(0.1);
    
    TLegend *legend = new TLegend(0.6, 0.7, 0.88, 0.88);
    legend->AddEntry(h_data, "Data", "pe");
    legend->AddEntry(h_mc_e_scaled, "MC Electrons (scaled)", "f");
    legend->AddEntry(h_mc_pions_scaled, "MC Pions (scaled)", "f");
    legend->Draw();

    // Add the shift parameters as text on the plot
    TLatex latex;
    latex.SetNDC(); // Set coordinates to be relative (0 to 1)
    latex.SetTextSize(0.035);
    latex.SetTextColor(kRed);   

    // Format and draw the shift parameters
    std::string b_e_text = "b_{e} = " + std::to_string(static_cast<int>(b_e));
    std::string b_p_text = "b_{p} = " + std::to_string(static_cast<int>(b_p));
    latex.SetTextColor(kRed);
    latex.DrawLatex(0.2, 0.85, b_e_text.c_str());
    latex.DrawLatex(0.2, 0.80, b_p_text.c_str());
    
    // Format and draw the scaling parameters
    std::string e_scale_text = "e_{scale} = " + std::to_string(electron_scale);
    std::string p_scale_text = "p_{scale} = " + std::to_string(pion_scale);
    latex.SetTextColor(kBlack); // Use a different color for clarity
    latex.DrawLatex(0.2, 0.75, e_scale_text.c_str());
    latex.DrawLatex(0.2, 0.70, p_scale_text.c_str());
    
    c1->SaveAs(filename);
    
    delete legend;
    delete c1;
    delete hs;
    delete h_mc_e_scaled;
    delete h_mc_pions_scaled;
}

void draw_and_save_plot_shifted(
    TH1D* h_data, 
    TH1D* h_mc_e_initial, 
    TH1D* h_mc_pions_initial, 
    TH1D* h_mc_e_final, 
    TH1D* h_mc_pions_final,
    double b_e, // Add b_e parameter
    double b_p, // Add b_p parameter
    const char* filename, 
    const std::string& title) {

    TCanvas *c1 = new TCanvas("c1", "c1", 800, 600);
    gStyle->SetOptStat(0);
    c1->SetFillColor(kWhite);
    
    // Combine the final (shifted) MC histograms
    TH1D* h_mc_combined_final = (TH1D*)h_mc_e_final->Clone("h_mc_combined_final");
    h_mc_combined_final->Add(h_mc_pions_final);

    // Combine the initial (unshifted) MC histograms for comparison
    TH1D* h_mc_combined_initial = (TH1D*)h_mc_e_initial->Clone("h_mc_combined_initial");
    h_mc_combined_initial->Add(h_mc_pions_initial);
    
    // --- Set Styles ---
    // Style for Data
    h_data->SetMarkerStyle(20);
    h_data->SetMarkerSize(0.8);
    h_data->SetMarkerColor(kBlack);
    h_data->SetLineColor(kBlack);

    // Style for the nominal (unshifted) MC
    h_mc_combined_initial->SetLineColor(kBlue);
    h_mc_combined_initial->SetLineWidth(2);
    h_mc_combined_initial->SetLineStyle(1); // Solid line

    // Style for the optimized (shifted) MC
    h_mc_combined_final->SetLineColor(kRed);
    h_mc_combined_final->SetLineWidth(2);
    h_mc_combined_final->SetLineStyle(2); // Dashed line for shifted

    // --- Set Axis Ranges and Draw ---
    double max_val = TMath::Max(h_data->GetMaximum(), h_mc_combined_final->GetMaximum());
    h_mc_combined_final->SetMaximum(max_val * 1.2);
    h_mc_combined_final->SetMinimum(0.1);

    h_mc_combined_final->SetTitle(title.c_str());
    h_mc_combined_final->GetXaxis()->SetTitle("Summed hit density weights");
    h_mc_combined_final->GetYaxis()->SetTitle("Events");

    // Drawing order: final MC first to set the axes, then initial MC, then data
    h_mc_combined_final->Draw("HIST"); 
    h_mc_combined_initial->Draw("HIST SAME"); 
    h_data->Draw("PE SAME");

    // --- Create and draw a legend ---
    TLegend *legend = new TLegend(0.7, 0.7, 0.9, 0.9);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->AddEntry(h_data, "Data", "pe");
    legend->AddEntry(h_mc_combined_initial, "MC (Nominal)", "l");
    legend->AddEntry(h_mc_combined_final, "MC (Optimized)", "l");
    legend->Draw();
    
    // --- Add the shift parameters as text on the plot ---
    TLatex latex;
    latex.SetNDC(); // Set coordinates to be relative (0 to 1)
    latex.SetTextSize(0.035);
    latex.SetTextColor(kRed);
    
    // Create strings with the shift values, formatted to 2 decimal places
    std::string b_e_text = "b_{e} = " + std::to_string(static_cast<int>(b_e));
    std::string b_p_text = "b_{p} = " + std::to_string(static_cast<int>(b_p));

    latex.DrawLatex(0.2, 0.85, b_e_text.c_str());
    latex.DrawLatex(0.2, 0.80, b_p_text.c_str());

    c1->SaveAs(filename);

    // --- Clean up ---
    delete legend;
    delete c1;
    delete h_mc_combined_initial;
    delete h_mc_combined_final;
}

// ---
// New plotting function to show data with combined MC errors
// ---
void draw_and_save_plot_with_errors(
    TH1D* h_data, 
    TH1D* h_mc_e_base, 
    TH1D* h_mc_pions_base,
    TH1D* h_mc_e_final, 
    TH1D* h_mc_pions_final,
    double b_e, // Add b_e parameter
    double b_p, // Add b_p parameter    
    double e_scale,
    double p_scale,
    double final_chi2,
    int ndf,
    const char* filename, 
    const std::string& title,
    double systematic_term) {

    TCanvas *c1 = new TCanvas("c1", "c1", 800, 600);
    gStyle->SetOptStat(0);
    c1->SetFillColor(kWhite);
    
    TH1D* h_mc_combined = (TH1D*)h_mc_e_final->Clone("h_mc_combined");
    TH1D* h_mc_base_combined = (TH1D*)h_mc_e_base->Clone("h_mc_base_combined");
    // Calculate and set the error bars for the combined MC
    for (int i = 1; i <= h_mc_combined->GetNbinsX(); ++i) {
        double shifted_e_content = h_mc_e_final->GetBinContent(i);
        double shifted_p_content = h_mc_pions_final->GetBinContent(i);
        double shifted_content = shifted_e_content + shifted_p_content;
        double base_content = h_mc_e_base->GetBinContent(i) + h_mc_pions_base->GetBinContent(i);
        
        // Total error: shift term + systematic term on the nominal MC
        double error_diff = shifted_content - base_content;
        double s = systematic_term * base_content;
        double error_sq = pow(error_diff, 2) + pow(s, 2);
        
        // Set the error for the bin
        h_mc_base_combined->SetBinContent(i, base_content);

        h_mc_combined->SetBinError(i, TMath::Sqrt(error_sq));
        h_mc_combined->SetBinContent(i, shifted_content);
    }
    
    // --- Create TGraphAsymmErrors for the error band ---
    const int n_bins = h_mc_base_combined->GetNbinsX();
    double x[n_bins], y[n_bins];
    double exl[n_bins], exh[n_bins]; // x-errors (low and high)
    double eyl[n_bins], eyh[n_bins]; // y-errors (low and high)

    for (int i = 0; i < n_bins; ++i) {
        int current_bin = i + 1;
        double shifted_e_content = h_mc_e_final->GetBinContent(current_bin);
        double shifted_p_content = h_mc_pions_final->GetBinContent(current_bin);
        double shifted_content = shifted_e_content + shifted_p_content;

        double base_content = h_mc_base_combined->GetBinContent(current_bin);

        // Calculate the total error for the bin
        double error_diff = shifted_content - base_content;
        double s = systematic_term;
        double error = TMath::Sqrt(pow(error_diff, 2) + pow(s, 2));

        // Set the values for the graph
        x[i] = h_mc_combined->GetXaxis()->GetBinCenter(current_bin);
        y[i] = shifted_content;
        exl[i] = h_mc_combined->GetXaxis()->GetBinWidth(current_bin) / 2.0;
        exh[i] = h_mc_combined->GetXaxis()->GetBinWidth(current_bin) / 2.0;
        eyl[i] = error;
        eyh[i] = error;
    }

    // Create the graph with asymmetric errors
    TGraphAsymmErrors *gr_error_band = new TGraphAsymmErrors(n_bins, x, y, exl, exh, eyl, eyh);

    // --- Set Styles ---
    // Style for Data
    h_data->SetMarkerStyle(20);
    h_data->SetMarkerSize(0.8);
    h_data->SetMarkerColor(kBlack);
    h_data->SetLineColor(kBlack);

    // Style for the central MC line
    h_mc_base_combined->SetLineColor(kBlue);
    h_mc_base_combined->SetLineWidth(2);

    // Style for the Error Band Graph
    gr_error_band->SetFillColor(kBlue);
    gr_error_band->SetFillStyle(3002); // A nice hatch style
    gr_error_band->SetLineColor(kBlue);

    // Style for the shifted MC line
    h_mc_combined->SetLineColor(kRed);
    h_mc_combined->SetLineWidth(2);
    h_mc_combined->SetLineStyle(2); // Dashed line for shifted

    // --- Set Axis Ranges and Draw ---
    // Use the base histogram to set the axis titles and initial range
    h_mc_base_combined->SetTitle(title.c_str());
    h_mc_base_combined->GetXaxis()->SetTitle("Summed hit density weights");
    h_mc_base_combined->GetYaxis()->SetTitle("Events");

    // Determine the max and min Y values for the plot range
    double max_val = TMath::Max(h_data->GetMaximum(), h_mc_combined->GetMaximum() + eyh[h_mc_combined->GetMaximumBin() - 1]);
    double min_val = TMath::Min(h_data->GetMinimum(), h_mc_combined->GetMinimum() - eyl[h_mc_combined->GetMinimumBin() - 1]);
    h_mc_combined->SetMaximum(max_val * 1.2);
    h_mc_combined->SetMinimum(min_val > 0 ? 0 : min_val * 1.2); // Avoid negative minimum if all bins are positive

    // --- Drawing Order ---
    // 1. Draw the base histogram to set the axes
    h_mc_combined->Draw("HIST");
    // 2. Draw the filled error band on top. "2" option draws a filled rectangle.
    gr_error_band->Draw("2 SAME");
    // 3. Redraw the central line so it's not obscured by the fill
    h_mc_combined->Draw("HIST SAME");
    // 4. Draw the shifted histogram
    h_mc_base_combined->Draw("HIST SAME");
    // 5. Draw the data points on top of everything
    h_data->Draw("PE SAME");

    // --- Create and draw a legend ---
    //TLegend *legend = new TLegend(0.2, 0.6, 0.4, 0.8);
    TLegend *legend = new TLegend(0.7, 0.7, 0.9, 0.9);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->AddEntry(h_data, "Data", "pe");
    legend->AddEntry(gr_error_band, "MC (stat. + syst. error)", "f");
    legend->AddEntry(h_mc_base_combined, "MC (nominal)", "l");
    legend->AddEntry(h_mc_combined, "MC (shifted)", "l");
    legend->Draw();

    // --- Add all the fit results as text ---
    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(0.03);
    
    // Create formatted strings for all parameters and chi-squared
    std::string be_str = Form("b_{e} = %.2f", b_e);
    std::string bp_str = Form("b_{p} = %.2f", b_p);
    std::string escale_str = Form("e_{scale} = %.2f", e_scale);
    std::string pscale_str = Form("p_{scale} = %.2f", p_scale);
    std::string chi2_str = Form("#chi^{2} = %.2f", final_chi2);
    cout<<"NDF: "<< ndf<<endl;
    std::string ndf_str = Form("NDF = %.2d", ndf);
    std::string chi2ndf_str = Form("#chi^{2}/NDF = %.2f", final_chi2 / ndf);
    std::string syst_str = Form("s = %.4f", systematic_term);

    latex.SetTextColor(kBlack);
    // Draw the results at a specific location on the canvas
    latex.DrawLatex(0.2, 0.85, be_str.c_str());
    latex.DrawLatex(0.2, 0.80, bp_str.c_str());
    latex.DrawLatex(0.2, 0.75, escale_str.c_str());
    latex.DrawLatex(0.2, 0.70, pscale_str.c_str());
    latex.DrawLatex(0.2, 0.65, chi2_str.c_str());
    latex.DrawLatex(0.2, 0.60, ndf_str.c_str());
    latex.DrawLatex(0.2, 0.55, chi2ndf_str.c_str());
    latex.DrawLatex(0.2, 0.50, syst_str.c_str());


    c1->SaveAs(filename);

    // --- Clean up ---
    delete c1;

    TFile *out = new TFile(("output_"+std::to_string(energy)+"GeV.root").c_str(), "RECREATE");
    gr_error_band->Write("error_band");
    h_data->Write("data");
    h_mc_base_combined->Write("mc_nominal");
    h_mc_combined->Write("mc_shifted");
    out->Close();
    // The histograms passed to the function are owned by the caller,
    // so we only delete the clones we made inside the function.
    delete legend;
    delete gr_error_band;
    delete h_mc_combined;
    delete h_mc_base_combined;
}

// ---
// Main analysis function
// ---
void chi_squared_2024_electron_pion_adaptive_clamp2p0_direct_simplex(int e = 300) {
    energy = e;
    gROOT->SetBatch(kTRUE); // Run in batch mode (no GUI)

    TFile *f_MC, *f_MC_pions, *f_data;
    TTree *tree_MC, *tree_MC_pions, *tree_data;
    
    read_files_and_get_trees(f_MC, f_MC_pions, f_data, tree_MC, tree_MC_pions, tree_data);
    if (!tree_data) return; // Exit if file reading failed
    
    std::vector<int> data_hits, mc_e_hits, mc_pions_hits;
    get_data_vectors(tree_MC, tree_MC_pions, tree_data, data_hits, mc_e_hits, mc_pions_hits);
    std::cout<< "Data events: " << data_hits.size() << ", MC electrons: " << mc_e_hits.size() << ", MC pions: " << mc_pions_hits.size() << std::endl;

    int n_bins = 40;
    int x_min = 0, x_max = 40000;
    const double ndf = 36.0; // 40 bins - 4 parameters
    
    // --- Initial State ---
    auto [h_data, h_mc_e_initial, h_mc_pions_initial] = 
        create_and_fill_histograms(data_hits, mc_e_hits, mc_pions_hits, n_bins, x_min, x_max, 0, 0);
    
    draw_and_save_plot(h_data, h_mc_e_initial, h_mc_pions_initial, 
        "before_scaling.root", "Comparison before Optimization", 1.0, 1.0);
        
    auto [initial_pion_scale, initial_electron_scale] = scale_histograms(h_data, h_mc_e_initial, h_mc_pions_initial,
        /* pion cut per energy (summary table / run_chi2_batch.py): */ (energy == 100 ? 13000 : (energy == 150 ? 15000 : 20000)));
    std::cout << "Initial scaling factors found: Pion=" << initial_pion_scale << ", Electron=" << initial_electron_scale << std::endl;

    draw_and_save_plot(h_data, h_mc_e_initial, h_mc_pions_initial, 
        ("before_optimization"+std::to_string(energy)+".root").c_str(), "Comparison before Optimization", initial_electron_scale, initial_pion_scale);

    // Convert histogram bin contents to vectors for chi-squared calculation
    int num_bins = h_data->GetNbinsX();
    cout<<h_mc_e_initial->GetNbinsX()<<std::endl;
    cout<<h_mc_pions_initial->GetNbinsX()<<std::endl;
    cout<<"Number of bins: " << num_bins << std::endl;
    std::vector<double> data_pion_bins;
    std::vector<double> data_electron_bins;
    std::vector<double> mc_all;
    std::vector<double> mc_e_initial_bins;
    std::vector<double> mc_pion_initial_bins;

    //double pion_cut_bin = h_data->Integral(1, h_data->FindBin(20000));
    for (int i = 1; i <= h_data->GetNbinsX(); ++i) {
        cout<<"Bin " << i << ": Data = " << h_data->GetBinContent(i) 
            << ", MC Electrons = " << h_mc_e_initial->GetBinContent(i) 
            << ", MC Pions = " << h_mc_pions_initial->GetBinContent(i) 
            <<"chi_squared = " << pow(h_data->GetBinContent(i) - (h_mc_e_initial->GetBinContent(i)+h_mc_pions_initial->GetBinContent(i)), 2) / (h_mc_e_initial->GetBinContent(i)+h_mc_pions_initial->GetBinContent(i));
        data_electron_bins.push_back(h_data->GetBinContent(i));
        mc_all.push_back(h_mc_e_initial->GetBinContent(i)+h_mc_pions_initial->GetBinContent(i));
        mc_e_initial_bins.push_back(h_mc_e_initial->GetBinContent(i));
        mc_pion_initial_bins.push_back(h_mc_pions_initial->GetBinContent(i));
    }
    // Calculate the chi-squared value
    double current_chi2 = chi_squared_two_mc_components(
        data_electron_bins, mc_e_initial_bins, mc_pion_initial_bins,
        initial_electron_scale, initial_pion_scale);
    cout<<"Current chi-squared before optimization: " << current_chi2 << std::endl;

    // Calculate the b_e and b_p shifts for systematic s = 0 and use that to calculate the systematic uncertainty
    double systematic_term = 0; // Initial guess
    const double target_chi2 = 36.0;

    auto result_init = find_min_chi_squared_minimizer(
        data_hits, mc_e_hits, mc_pions_hits,
        initial_pion_scale, initial_electron_scale, systematic_term);

    double best_b_e = std::get<0>(result_init);
    double best_b_p = std::get<1>(result_init);
    double best_e_scale = std::get<2>(result_init);
    double best_p_scale = std::get<3>(result_init);
    // STEP 1 result: chi2 minimised over (b_e, b_p, scales) with s = 0
    double chi2_step1 = std::get<4>(result_init);
    std::cout << "\n[STEP 1] b-shift fit, s = 0: b_e = " << best_b_e << ", b_p = " << best_b_p
              << ", chi2 = " << chi2_step1 << ", chi2/NDF = " << chi2_step1/ndf << std::endl;

    auto [h_data_shifted, h_mc_e_shifted, h_mc_pions_shifted] =
        create_and_fill_histograms(data_hits, mc_e_hits, mc_pions_hits, n_bins, x_min, x_max, best_b_e, best_b_p);

    draw_and_save_plot(h_data_shifted, h_mc_e_shifted, h_mc_pions_shifted,
        ("after_shape_optimization_"+std::to_string(energy)+"GeV_relative_S_check_updated.png").c_str(), "Comparison after Shape Optimization", best_e_scale, best_p_scale, best_b_e, best_b_p);

    std::vector<double> raw_data_shifted_bins;
    std::vector<double> raw_mc_e_shifted_bins;
    std::vector<double> raw_mc_pion_shifted_bins;
    for (int i = 1; i <= h_data_shifted->GetNbinsX(); ++i) {
        raw_data_shifted_bins.push_back(h_data_shifted->GetBinContent(i));
        raw_mc_e_shifted_bins.push_back(h_mc_e_shifted->GetBinContent(i));
        raw_mc_pion_shifted_bins.push_back(h_mc_pions_shifted->GetBinContent(i));
    }

    h_mc_e_shifted ->Scale(best_e_scale);
    h_mc_pions_shifted -> Scale(best_p_scale);

    // Calculate the s for the maximum differnece between the data and the shifted MC
    double max_diff = 0.0;
    int max_diff_bin = -1;
    // Low-statistics bins (e.g. the tails) are ignored when evaluating s: require the
    // b-shifted scaled MC AND the data to have at least this many entries in the bin.
    const double min_bin_entries = 100.0; // MINENT (100, as in the summary tables; the original electron script has 10)
    double best_abs_diff = 0.0; // largest |N_data - N_MC| (events) over the allowed bins
    double max_rel = 0.0;       // s = best_abs_diff / N_MC in that same bin (N_MC = b-shifted, scaled)
    int max_rel_bin = -1;
    for (int i = 1; i <= h_data_shifted->GetNbinsX(); ++i) {
        double shifted_content = h_mc_e_shifted->GetBinContent(i) + h_mc_pions_shifted->GetBinContent(i);
        double data_content = h_data_shifted->GetBinContent(i);
        double diff = std::abs(data_content - shifted_content);
        std::cout<<"Bin " << i << ": Shifted = " << shifted_content 
            << ", Data = " << data_content 
            << ", Diff = " << diff << std::endl;
        if (shifted_content >= min_bin_entries && data_content >= min_bin_entries && diff > best_abs_diff) {
            best_abs_diff = diff;
            max_rel = diff/shifted_content;
            max_rel_bin = i;
        }
        if (diff > max_diff) {
            max_diff = diff;
            max_diff_bin = i;
        }
    }

    std::cout << "Max difference: " << max_diff << " in bin " << max_diff_bin << std::endl;
    // s = largest |data - shifted MC| over the bins, divided by the total number of MC entries.
    // bin = largest ABSOLUTE difference |N_data - N_MC| (events); s = that difference / N_MC of the same bin,
    // N_MC always the b-shifted (scaled) MC
    systematic_term = max_rel;
    std::cout << "(bins with MC or data < " << min_bin_entries << " entries ignored for s)" << std::endl;
    std::cout << "Largest absolute difference (allowed bins): " << best_abs_diff << " in bin " << max_rel_bin << std::endl;
    std::cout << "Max relative difference: " << max_rel << " in bin " << max_rel_bin << " (s = abs difference / N_MC of that bin)" << std::endl;
    std::cout << "Total MC entries: " << (h_mc_e_shifted->GetEntries() + h_mc_pions_shifted->GetEntries()) << std::endl;
    std::cout << "\nInitial systematic term estimate based on max difference: " << systematic_term << std::endl;

    std::vector<double> data_bins;
    std::vector<double> mc_all_shifted;

    for (int i = 1; i <= h_data_shifted->GetNbinsX(); ++i) {
                /*if(i >= pion_cut_bin){
                    data_electron_bins.push_back(h_data->GetBinContent(i));
                }
                else{
                    data_pion_bins.push_back(h_data->GetBinContent(i));
                }*/
            /*cout<<"Bin " << i << ": Data = " << h_data->GetBinContent(i) 
                << ", MC Electrons = " << h_mc_e->GetBinContent(i) 
                << ", MC Pions = " << h_mc_pions->GetBinContent(i) 
                <<"chi_squared = " << pow(h_data->GetBinContent(i) - ( h_mc_e->GetBinContent(i)+h_mc_pions->GetBinContent(i)), 2) / ( h_mc_e->GetBinContent(i)+h_mc_pions->GetBinContent(i))
                << std::endl;*/
        data_bins.push_back(h_data_shifted->GetBinContent(i));
        mc_all_shifted.push_back(h_mc_e_shifted->GetBinContent(i) + h_mc_pions_shifted->GetBinContent(i));
    }

    double chi2_systematic = chi_squared_two_mc_components(
        raw_data_shifted_bins, raw_mc_e_shifted_bins, raw_mc_pion_shifted_bins,
        best_e_scale, best_p_scale, systematic_term);
    std::cout << "Initial chi-squared with systematic term: " << chi2_systematic << std::endl;
    std::cout << "[STEP 2] b fixed, s = " << systematic_term << ": chi2 = " << chi2_systematic
              << ", chi2/NDF = " << chi2_systematic/ndf << std::endl;


    /*if (chi2_systematic > target_chi2) {
        std::cout << "Warning: Initial chi-squared with systematic term is greater than target chi-squared." << std::endl;

        //TRandom to generate random nummers
        std::default_random_engine generator;
        std::normal_distribution<double> gaussdistribution(0.0,1.0);
        std::uniform_real_distribution<double> uniformdistribution(0.0,1.0);
        std::normal_distribution<double> proposal_dist(0.0, 0.001); // Step size sigma = 10.0

        double goodness_current = std::abs(chi2_systematic - target_chi2);

        std::cout << "\nInitial Goodness of Fit (|Chi^2 - ndf(36)|): " << goodness_current << std::endl;

        std::vector<double> systematic_term_samples;
        const int num_iterations = 2000;
        const int burn_in = 500;

        std::cout << "\nStarting Metropolis-Hastings-like search for systematic uncertainty..." << std::endl;

        for (int i = 0; i< num_iterations; i++){

            double randomsystematic = gaussdistribution(generator);

            // Generate random energy and Z values
            double candidatesystematic = systematic_term + randomsystematic*proposal_dist(generator);
            if (candidatesystematic < 0)  candidatesystematic = systematic_term; // Systematic term must be non-negative

            double min_chi2_new = chi_squared(data_bins, mc_all_shifted, candidatesystematic);
            // Calculate the new goodness value
            double goodness_new = std::abs(min_chi2_new - target_chi2);
        
            double acceptancerandomnumber = uniformdistribution(generator);
            double acceptanceratio = exp(goodness_current - goodness_new);
            //If acceptance ratio > 1, we accept that candidate into our Markov chain, else we stick to the previous candidate
            if ((acceptancerandomnumber < acceptanceratio)||(acceptancerandomnumber == acceptanceratio)){
                systematic_term = candidatesystematic;
                goodness_current = goodness_new;
            }

            // Store the sample after burn-in
            if (i >= burn_in) {
                systematic_term_samples.push_back(systematic_term);
            }

            std::cout << "  -> Burn-in Iteration " << i << ": Systematic Term = " << systematic_term 
                  << ", Goodness = " << goodness_current << std::endl;
        
        }

    // --- Final Step: Analyze the samples ---
    // The mean or median of the samples is the final value
    std::sort(systematic_term_samples.begin(), systematic_term_samples.end());
    double final_sys_term = systematic_term_samples[systematic_term_samples.size() / 2]; // Median
    chi2_systematic = chi_squared(data_bins, mc_all_shifted, final_sys_term);
    systematic_term = final_sys_term;
    
    std::cout << "\nMetropolis-Hastings-like search complete." << std::endl;
    std::cout << "Optimal Systematic Term (median of samples): " << final_sys_term << std::endl;
    
    }*/

    double best_chi2 = chi2_systematic;

    std::cout << "\nFinal Results:" << std::endl;
    std::cout << "Optimal electron shift (b_e): " << best_b_e << std::endl;
    std::cout << "Optimal pion shift (b_p):     " << best_b_p << std::endl;
    std::cout << "Optimal electron scale:       " << best_e_scale << std::endl;
    std::cout << "Optimal pion scale:           " << best_p_scale << std::endl;
    std::cout << "Minimum chi-squared:          " << best_chi2 << std::endl;
    std::cout << "Optimized Systematic Term:    " << systematic_term << std::endl;
    std::cout << "Final Chi^2/NDF:              " << best_chi2/ndf << std::endl;

    // --- Final State ---
    auto [h_data_final, h_mc_e_final, h_mc_pions_final] = 
        create_and_fill_histograms(data_hits, mc_e_hits, mc_pions_hits, n_bins, x_min, x_max, 
                                   best_b_e, best_b_p);

    draw_and_save_plot(h_data_final, h_mc_e_final, h_mc_pions_final,
        ("after_optimization_"+std::to_string(energy)+"GeV_relative_S_check_updated.root").c_str(), "Comparison after Optimization", best_e_scale, best_p_scale, best_b_e, best_b_p);


    // New plot with error bars
    h_mc_e_initial->Scale(initial_electron_scale);
    h_mc_pions_initial->Scale(initial_pion_scale);
    h_mc_e_final->Scale(best_e_scale);
    h_mc_pions_final->Scale(best_p_scale);

    // Call the function to draw the plot
    draw_and_save_plot_shifted(
        h_data_final, 
        h_mc_e_initial, 
        h_mc_pions_initial, 
        h_mc_e_final, 
        h_mc_pions_final,
        best_b_e,  // Pass the optimal electron shift
        best_b_p,  // Pass the optimal pion shift
        ("nominal_vs_shifted_comparison_" + std::to_string(energy) + "GeV.png").c_str(), 
        "Nominal vs. Shifted MC Comparison"
    );

    draw_and_save_plot_with_errors(
        h_data_final, h_mc_e_initial, h_mc_pions_initial, h_mc_e_final, h_mc_pions_final,
        best_b_e, best_b_p, best_e_scale, best_p_scale, best_chi2, ndf,
        ("final_comparison_with_errors_"+std::to_string(energy)+"GeV_relative_S_check_updated.root").c_str(), 
        "Data vs. Optimized MC with Error Bars", systematic_term);

    
    // --- Clean up ---
    delete h_data;
    delete h_mc_e_initial;
    delete h_mc_pions_initial;
    delete h_data_final; // Note: h_data_final is identical to h_data, this is a double delete. Fixed by only creating data hist once.
    delete h_mc_e_final;
    delete h_mc_pions_final;

    f_MC->Close();
    f_MC_pions->Close();
    f_data->Close();
    
    gROOT->SetBatch(kFALSE);
}
