#include "TTree.h"
#include "TPython.h"
#include <sstream>  // for ostringstream
#include <algorithm>
#include <TClonesArray.h>
#include <iostream>
#include "sndSciFiTools.h"
#include "TChain.h"
#include <map>
#include <iomanip>      // std::setprecision, std::fixed
#include <numeric>      // std::accumulate
#include <memory>       // std::make_unique
#include <fstream> 
R__LOAD_LIBRARY(/cvmfs/sndlhc.cern.ch/SNDLHC-2024/June25/sw/slc9_x86-64/ROOT/v6-28-04-local1/lib/libROOTTPython.so)

// Helper function to convert double to string with decimals preserved
std::string doubleToFolderString(double val) {
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(2) << val;
    return ss.str();
}

double rms(std::vector<double> vec){

    //cout<<"RMS computation"<<endl;

    if (vec.size()==0) return 0;

    double mean = TMath::Mean(vec.begin(),vec.end());
    double sum =0;
    for (int j = 0; j< vec.size(); j++){
        sum += TMath::Power((mean-vec[j]),2);
    }
    //cout<<TMath::Sqrt(sum/vec.size())<<endl;
    return TMath::Sqrt(sum/vec.size());
}

int addArray(int array[], int length){
    int sum=0;
    int len = length;
    for(int count=0;count< len;count++){
        sum+=array[count];
    }
    return sum;
}

double density_of_hits(std::vector<double> vec){

    if (vec.size()==0) return 0;
    std::vector<double> weights;
    double width = 1;
    //cout<< vec.size()<<endl;
    for (int i = 0; i<vec.size(); i++){
        double neighbour_no_of_hits = 0;
        //cout<< "Specific Hit "<< i<< endl;
        for ( int j = 0; j< vec.size(); j++){
            //cout<< "Hit "<< i<< endl;
            //cout<<vec[i]-vec[j]<<endl;
            if(vec[i]==vec[j]) continue;
            if (TMath::Abs(vec[i]-vec[j])<= width){
                neighbour_no_of_hits++;
            }
        }
        //cout<<neighbour_no_of_hits<<endl;
        weights.push_back(neighbour_no_of_hits);        
    }
    //std::fill(vec.begin(), vec.end(), 0.);
    double sum_weights = std::accumulate(weights.begin(),weights.end(), 0.0);
    //cout<< sum_weights << endl;
    //std::fill(weights.begin(), weights.end(), 0.);
    weights.clear();
    if (sum_weights)
        return sum_weights;
    else 
        return 0;
}

std::map<std::pair<int,int>, double> calculateMaxClockCyclesPerPlane(
    const TClonesArray* DigiScifiHits,
    const std::map<std::pair<int,int>, std::pair<double,double>>& calibration_params,
    bool flag_no2H = false) 
{
    std::map<std::pair<int,int>, double> max_clock_cycle_per_plane;
    if (!DigiScifiHits) return max_clock_cycle_per_plane;

    // Tally hit multiplicity per mat/SiPM for each plane
    std::map<std::tuple<int,int,int,int>, int> per_plane_array_nhits;
    for (int scifihit =0, max = DigiScifiHits->GetEntries(); scifihit<max; scifihit++){
                
        auto sf_hit = ((sndScifiHit*)DigiScifiHits->At(scifihit));
        if (!sf_hit->isValid()) continue;

        int sta = sf_hit->GetStation() - 1; // 0-indexed station
        int orient = sf_hit->isVertical() ? 1 : 0;
        if (flag_no2H && sta == 1 && orient == 0) continue;

        per_plane_array_nhits[std::make_tuple(sta, orient, sf_hit->GetMat(), sf_hit->GetSiPM())]++;
    }

    if (per_plane_array_nhits.empty()) {
        std::cerr << "Warning: No valid SciFi hits found for max clock cycle calculation." << std::endl;
        return max_clock_cycle_per_plane;
    }
    //cout << "Per-plane hit multiplicities:\n";
    /*for (const auto& kv : per_plane_array_nhits) {
        cout << "  Station " << std::get<0>(kv.first)+1 << (std::get<1>(kv.first) ? " V" : " H") 
             << ", Mat " << std::get<2>(kv.first) << ": " << kv.second << " hits\n";
    }*/

    // Collect distinct (station, orientation, mat) sets
    std::set<std::tuple<int,int,int>> plane_mats;
    for (const auto& kv : per_plane_array_nhits) {
        plane_mats.insert(std::make_tuple(std::get<0>(kv.first), std::get<1>(kv.first), std::get<2>(kv.first)));
    }

    // Compute maximum cross-talk ratio per plane
    std::map<std::pair<int,int>, double> event_plane_cross_talk;
    for (const auto& pm : plane_mats) {
        int sta = std::get<0>(pm), orient = std::get<1>(pm), mat = std::get<2>(pm);
        int counts[4] = {0, 0, 0, 0};
        int sum_count = 0;

        for (int sipm = 0; sipm < 4; sipm++) {
            auto it = per_plane_array_nhits.find(std::make_tuple(sta, orient, mat, sipm));
            counts[sipm] = (it != per_plane_array_nhits.end()) ? it->second : 0;
            sum_count += counts[sipm];
        }

        double mat_xtalk = 0.0;
        for (int sipm = 1; sipm < 4; sipm++) {
            double ratio = (sum_count > 0) ? static_cast<double>(counts[sipm]) / sum_count : 0.0;
            //cout << "Station " << sta+1 << (orient ? " V" : " H") << ", Mat " << mat 
            //     << ": SiPM " << sipm << " ratio = " << ratio << "\n";
            if (ratio > mat_xtalk) mat_xtalk = ratio;
        }
        std::pair<int,int> key(sta, orient);
        if (event_plane_cross_talk.find(key) == event_plane_cross_talk.end() || mat_xtalk > event_plane_cross_talk[key]) {
            event_plane_cross_talk[key] = mat_xtalk;
        }

    }

    // Reference cross-talk ratio (Station 3 X-plane)
    double xtalk_ratio_ref_X = 0.0;
    auto refIt = event_plane_cross_talk.find(std::make_pair(2, 1));
    if (refIt != event_plane_cross_talk.end()) {
        xtalk_ratio_ref_X = refIt->second;
    }
    double xtalk_ratio_ref_Y = 0.0;
    auto refItY = event_plane_cross_talk.find(std::make_pair(2, 0));
    if (refItY != event_plane_cross_talk.end()) {
        xtalk_ratio_ref_Y = refItY->second;
    }

    // Calculate max_clock_cycle for each plane
    for (int sta = 0; sta < 4; sta++) {
        for (int orient = 0; orient < 2; orient++) {
            std::pair<int,int> key(sta, orient);

            /*double xtalk_ratio = (sta == 3 && orient == 1 && event_plane_cross_talk.count(key)) 
                                 ? event_plane_cross_talk[key] 
                                 : xtalk_ratio_ref;*/
            
            //double xtalk_ratio = (event_plane_cross_talk.count(key)) ? event_plane_cross_talk[key] : 0.0;
            double xtalk_ratio = (orient == 1) ? xtalk_ratio_ref_X : xtalk_ratio_ref_Y; // Use reference for all planes to avoid negative extrapolation

            double m = -0.25, c = 1.0;
            auto calIt = calibration_params.find(key);
            if (calIt != calibration_params.end()) {
                m = calIt->second.first;
                c = calIt->second.second;
            }

            // Calculate max clock cycle limit and clamp to bounds [1.5, 2.5]
            double max_clock_cycle = (xtalk_ratio - c) / m;
            //cout << "Station " << sta+1 << (orient ? " V" : " H") 
            //     << ": xtalk_ratio = " << xtalk_ratio 
            //     << ", max_clock_cycle (before clamping) = " << max_clock_cycle << "\n";
            // The linear fit was derived from calibration data over some observed range of cross-talk values. 
            // Once you plug in an xtalk_ratio outside that fitted range — which is common once you run this on real shower events 
            // with more hits/cross-talk than the calibration sample — a linear extrapolation can easily produce 
            // a nonsensical (even negative) "window."
            max_clock_cycle = std::max(1.8, std::min(max_clock_cycle, 2.4)); // Clamp to [1.8, 2.4] clock cycles

            max_clock_cycle_per_plane[key] = max_clock_cycle;
            //  cout << "Station " << sta+1 << (orient ? " V" : " H") 
                 //<< ": xtalk_ratio = " << xtalk_ratio 
                 //<< ", max_clock_cycle = " << max_clock_cycle << " clock cycles\n";
        }
    }
    return max_clock_cycle_per_plane;
}

std::unique_ptr<TClonesArray> filterSciFiHitsWithMaxClockCycle(
    const TClonesArray* digiHits,
    const std::map<std::pair<int,int>, std::pair<double,double>>& calibration_params,
    double TDC2ns,
    bool isMC,
    std::string setup = "H8",
    bool flag_no2H = false)
{
    if (!digiHits) return std::make_unique<TClonesArray>("sndScifiHit", 0);

    auto filteredHits = std::make_unique<TClonesArray>("sndScifiHit", digiHits->GetEntries());
    int filteredHitsIndex = 0;

    int ScifiStations = (setup == "H8") ? 4 : 5;

    // 1. Calculate per-plane max_clock_cycles for this event
    std::map<std::pair<int,int>, double> max_clock_cycle_map = 
        calculateMaxClockCyclesPerPlane(digiHits, calibration_params, flag_no2H);

    // 2. Filter plane-by-plane (station x orientation)
    for (int station = 1; station <= ScifiStations; station++) {
        for (bool orientation : {false, true}) {
            int sta_idx = station - 1;
            int orient_idx = orientation ? 1 : 0;
            if (flag_no2H && sta_idx == 1 && !orientation) continue;

            // Extract raw hits for this plane (using digiHits)
            auto planeHits = snd::analysis_tools::getScifiHits(*digiHits, station, orientation);
            if (!planeHits || planeHits->GetEntries() == 0) continue;

            //cout << "Station " << station << (orientation ? " V" : " H") 
            //     << ": Total hits = " << planeHits->GetEntries() << "\n"; 
            // Get plane peak timing in ns (using isMC)
            float peakTiming = snd::analysis_tools::peakScifiTiming(*planeHits, 52, 0.0, 26.0, isMC);
            if (peakTiming < 0.0f) continue;

            // Retrieve max_clock_cycle for this plane (using max_clock_cycle_map)
            std::pair<int,int> plane_key(sta_idx, orient_idx);
            double max_clock = max_clock_cycle_map[plane_key]*TDC2ns; // Convert to ns

            double min_clock = 0.5*TDC2ns; // Lower bound for clock cycle in ns

            //cout << "Seelction for : Station " << station << (orientation ? " V" : " H") 
            //     << ": peakTiming = " << peakTiming 
            //     << ", min_clock_cycle = " << min_clock*TDC2ns
            //     << ", max_clock_cycle = " << max_clock*TDC2ns << " ns\n";

            // Define delta-t offsets (in ns) around peakTiming
            std::map<std::string, float> plane_params = {
                {"bins_x", 52.0f},
                {"min_x", 0.0f},
                {"max_x", static_cast<float>(26.0)},
                {"time_lower_range", static_cast<float>(min_clock)},              
                {"time_upper_range", static_cast<float>((max_clock))}  
            };

            auto planeFiltered = snd::analysis_tools::selectScifiHits(
                *digiHits, station, orientation, plane_params, true, isMC
            );

            //cout << "Station " << station << (orientation ? " V" : " H") 
            //     << ": Filtered hits count = " << (planeFiltered ? planeFiltered->GetEntries() : 0) << "\n";
            // Copy suriving hits into the master output array (using filteredHitsIndex)
            for (auto* hit : *planeFiltered) {
                auto* sf_hit = static_cast<sndScifiHit*>(hit);
                if (sf_hit && sf_hit->isValid()) {
                    //cout << "Adding filtered hit: Station " << station << (orientation ? " V" : " H") 
                    //     << ", Mat " << sf_hit->GetMat() 
                    //     << ", SiPM " << sf_hit->GetSiPM() 
                    //     << ", Time " << sf_hit->GetTime() << " ns\n";
                    new ((*filteredHits)[filteredHitsIndex++]) sndScifiHit(*sf_hit);
                }
            }
        }
    }

    return filteredHits;
}

double density_hits_position(std::vector<double> vec){

    if (vec.size()==0) return 0;
    std::vector<double> weights;
    std::vector<double> hit_pos_weights;
    double width = 1;
    //cout<< vec.size()<<endl;
    for (int i = 0; i<vec.size(); i++){
        double neighbour_no_of_hits = 0;
        for ( int j = 0; j< vec.size(); j++){
            //cout<<vec[i]-vec[j]<<endl;
            if(vec[i]==vec[j]) continue;
            if (TMath::Abs(vec[i]-vec[j])<= width){
                neighbour_no_of_hits++;
            }
        }
        //cout<<neighbour_no_of_hits<<endl;
        weights.push_back(neighbour_no_of_hits);
        hit_pos_weights.push_back(neighbour_no_of_hits*vec[i]);        
    }
    //std::fill(vec.begin(), vec.end(), 0.);
    double sum_weights = std::accumulate(weights.begin(),weights.end(), 0.0);
    double sum_hit_pos_weights = std::accumulate(hit_pos_weights.begin(),hit_pos_weights.end(),0.0);
    //cout<< sum_weights << endl;
    //std::fill(weights.begin(), weights.end(), 0.);
    if (sum_weights)
        return sum_hit_pos_weights/sum_weights;
    else 
        return 0;
}

void testbeam_density_hits_peaktiming_hadrons_adaptiveHitTiming(int energy = 100, double min_clock_cycle = 0.5, double max_clock_cycle = 1.8, bool flag_MC = false){

    //bool flag_MC = false;
    bool flag_asm_test = false;
    bool flag_nocuts = false;
    bool flag_TI18 = false;
    bool flag_ScifiPoint = false;
    bool flag_backwards = false;
    bool flag_showers = true;
    bool debug = false;
    bool flag_no2H = false;
    bool flag_pions = true;
    bool flag_muons = false;
    int testbeam = 2023;
    int numberofwalls = 3;
    //int energy = 100;
    int ctr_sta_mismatch = 0;

    TFile * f_in;
    TFile * f_Geo;
    //TTree * cbmsim;
    TChain * cbmsim = new TChain("cbmsim");
   
    double TDC2ns;

    //std::string simulation_dir = "/afs/cern.ch/work/r/ridz01/public/testbeam_2023_new/";
    std::string simulation_dir = "/eos/experiment/sndlhc/users/ridz01/tb2023/April2026/";
    std::string file_geo;

    //MC file
    if(flag_MC == true){
        if(flag_muons== true){
            std::string changed_dir = "/afs/cern.ch/work/r/ridz01/public/testbeam_2023/";
            simulation_dir = changed_dir;
            int subfolder = 0;
            if (energy == 100){ subfolder = 0;}
            else if (energy == 300){ subfolder = 10;}
            else if (energy == 180){ subfolder = 20;}
            std::string folder_path = std::to_string(energy) + "GeV_-13/" + std::to_string(subfolder);
            for ( int i = 0; i< 9; i++){
                folder_path = std::to_string(energy) + "GeV_-13/" + std::to_string(subfolder+i) + "/";
                std::string file_path = simulation_dir + folder_path + "sndLHC.PG_-13-TGeant4_digCPP.root";
                std::cout << "Adding file: " << file_path << std::endl;
                cbmsim->Add(file_path.c_str()); 
            }

            file_geo = simulation_dir + folder_path + "geofile_full.PG_-13-TGeant4.root";
            f_Geo = new TFile(file_geo.c_str());
            TDC2ns = 1; // time is in ns for MC
        }

        else{
            std::string file_path;
            int pdg = 211; // Default to pion
            if(flag_pions == true){
                pdg = 211;
                if (energy == 300 || energy == 240){
                    pdg = -211;
                }
            } else if (flag_muons == true) {
                pdg = 13;
            } // Add more cases as needed for other particle types
            
            file_path = simulation_dir + std::to_string(energy) + "GeV/0/sndLHC.PG_" + std::to_string(pdg) + "-TGeant4_MCEB_digCPP.root";
            file_geo = simulation_dir + std::to_string(energy) + "GeV/0/geofile_full.PG_" + std::to_string(pdg) + "-TGeant4.root";

            f_Geo = new TFile(file_geo.c_str());
            std::cout << "Adding file: " << file_path << std::endl;
            cbmsim->Add(file_path.c_str());

            if (energy == 240){
                for (int i = 1; i < 5; i++){
                    file_path = simulation_dir + std::to_string(energy) + "GeV/" + std::to_string(i) + "/sndLHC.PG_" + std::to_string(pdg) + "-TGeant4_MCEB_digCPP.root";
                    std::cout << "Adding file: " << file_path << std::endl;
                    cbmsim->Add(file_path.c_str());
                }
            }

            TDC2ns = 1; // time is in ns for MC
        }
    }

    //testbeam_data
    if(flag_MC == false){

        if(debug){cout<<"Testbeam data: Reading files"<<endl;}
        int runnumber = 0;
        if (energy == 100) {
            runnumber = 100632;
            cbmsim->Add(("/eos/experiment/sndlhc/convertedData/commissioning/testbeam_June2023_H8/run_"+std::to_string(runnumber)+"/sndsw_raw-0005.root").c_str());
        }
        else if (energy == 300) {
            if (testbeam == 2023){
                if(debug){cout<<"Testbeam 2023"<<endl;}
                runnumber = 100645;
                cbmsim->Add(("/eos/experiment/sndlhc/convertedData/commissioning/testbeam_June2023_H8/run_"+std::to_string(runnumber)+"/sndsw_raw-0010.root").c_str());
            }
        }
        else if (energy == 140) {
            runnumber = 100633;
            f_in = new TFile(("/eos/experiment/sndlhc/convertedData/commissioning/testbeam_June2023_H8/run_"+std::to_string(runnumber)+"/sndsw_raw-0010.root").c_str());
            cbmsim->Add(("/eos/experiment/sndlhc/convertedData/commissioning/testbeam_June2023_H8/run_"+std::to_string(runnumber)+"/sndsw_raw-0010.root").c_str());
        }
        else if (energy == 240){
            runnumber = 100648;
            f_in = new TFile(("/eos/experiment/sndlhc/convertedData/commissioning/testbeam_June2023_H8/run_"+std::to_string(runnumber)+"/sndsw_raw-0010.root").c_str());
            cbmsim->Add(("/eos/experiment/sndlhc/convertedData/commissioning/testbeam_June2023_H8/run_"+std::to_string(runnumber)+"/sndsw_raw-0010.root").c_str());
        }
        else if (energy == 180) {
            if (testbeam == 2023){
                if(debug){cout<<"Testbeam 2023"<<endl;}
                if (numberofwalls == 2) {runnumber = 100668;}
                else if (numberofwalls == 1) {runnumber = 100660;}
                else if (numberofwalls == 3) {runnumber = 100636;}
                cbmsim->Add(("/eos/experiment/sndlhc/convertedData/commissioning/testbeam_June2023_H8/run_"+std::to_string(runnumber)+"/sndsw_raw-0004.root").c_str());  
                if(debug){cout<<"/eos/experiment/sndlhc/convertedData/commissioning/testbeam_June2023_H8/run_"+std::to_string(runnumber)+"/sndsw_raw-0004.root"<<endl;}  
            }
            else if (testbeam == 2024){
                if (numberofwalls == 2) {runnumber = 100980;}
                else if (numberofwalls == 1) {runnumber = 100969;}
                cbmsim->Add(("/eos/experiment/sndlhc/convertedData/commissioning/testbeam_24/run_"+std::to_string(runnumber)+"/sndsw_raw-0001.root").c_str());  
                if(debug){cout<<"/eos/experiment/sndlhc/convertedData/commissioning/testbeam_24/run_"+std::to_string(runnumber)+"/sndsw_raw-0001.root"<<endl;}  
            }
        }

        // Geometry file
        if(testbeam == 2023){
            if (numberofwalls ==1){f_Geo = new TFile(("/eos/experiment/sndlhc/convertedData/commissioning/testbeam_June2023_H8/geofile_sndlhc_H8_2023_"+std::to_string(numberofwalls)+"wall.root").c_str());} // geometry file
            else{f_Geo = new TFile(("/eos/experiment/sndlhc/convertedData/commissioning/testbeam_June2023_H8/geofile_sndlhc_H8_2023_"+std::to_string(numberofwalls)+"walls.root").c_str());} // geometry file
        }
        else if( testbeam == 2024){
            // testbeam geometry for testbeam 2024 (Simona's updates)
            if (numberofwalls ==1){f_Geo = new TFile("/eos/experiment/sndlhc/convertedData/commissioning/testbeam_24/geofile_sndlhc_H4_2024_Fe_1wall.root");} // geometry file
            else{cout << " No 1 wall iron configuration, still take the 1 wall config"<<endl;f_Geo = new TFile("/eos/experiment/sndlhc/convertedData/commissioning/testbeam_24/geofile_sndlhc_H4_2024_Fe_1wall.root");} // geometry file
        }
        
        // Get the cbmsim TTree, in this case "rawConv"
        //cbmsim = (TTree*) f_in->Get("rawConv");

        TDC2ns = 1E9/160.316E6; // conversion factor from clock cycle to ns, need to convert the real data to ns
    }
    
    cbmsim->Print();
    cout<<TDC2ns<<endl;

    TClonesArray * DigiScifiHits = new TClonesArray("sndScifiHit");
    cbmsim->SetBranchAddress("Digi_ScifiHits", &DigiScifiHits);

    // ScifiPoint hits. Documentation here: https://github.com/SND-LHC/sndsw/blob/master/shipLHC/ScifiPoint.h
    TClonesArray * ScifiHits = new TClonesArray("ScifiPoint");
    cbmsim->SetBranchAddress("ScifiPoint", &ScifiHits);

    // Get the event header from the eventTree - only needed for data files
    SNDLHCEventHeader* header = new SNDLHCEventHeader();
    cbmsim->SetBranchAddress("EventHeader.", &header);

    TPython::Exec("import SndlhcGeo");
    TPython::Exec(Form("SndlhcGeo.GeoInterface('%s')", f_Geo->GetName()));
        
    Scifi * ScifiDet = new Scifi("Scifi", kTRUE);
    MuFilter* MufiDet = new MuFilter("MuFilter", kTRUE);

    ScifiDet = (Scifi*) gROOT->GetListOfGlobals()->FindObject("Scifi");
    MufiDet = (MuFilter*) gROOT->GetListOfGlobals()->FindObject("MuFilter");

    if(flag_MC == false){
        cbmsim->GetEntry(0);
        if(debug){cout<<"Testbeam data: Intialising the event header"<<endl;}
        if(debug){cout<< header->GetRunId() <<endl;}
        ScifiDet->InitEvent(header);
        MufiDet->InitEvent(header);
    }
    
    int no_of_stations = 5;
    int no_of_orientation = 2;
    //Hits vectors
    std::vector<std::vector<double>> hits_v(no_of_stations);
    std::vector<std::vector<double>> hits_h(no_of_stations);
 
    // Hit timing vector to find the peaktiming
    std::vector<std::vector<TH1D*>> hHitTime; // (outer index for X, Y orientation and for each orientation station
 
    for (int i_orientation = 0; i_orientation < no_of_orientation; i_orientation++){
        std::vector<TH1D*> temphHitTime;
        for (int i_station = 0; i_station < no_of_stations; ++i_station) {
            // Create a unique name for each histogram
            std::string hist_name = "hHitTime_" + std::to_string(i_orientation) + "_" + std::to_string(i_station);
            // Create the histogram with integer bin count and proper title
            TH1D* hist = new TH1D(hist_name.c_str(), ";SciFi hit time [ns];Entries", 100, 0., 10.);
            temphHitTime.push_back(hist);  // Add histogram to the current orientation vector
        }
        hHitTime.push_back(temphHitTime);  // Add the orientation vector to the outer vector
    }
    cout<<"Number of stations" << no_of_stations<< " " <<hHitTime.size()<<endl;
    TH1D* histTime = new TH1D("hHitTime", ";SciFi hit time [ns];Entries", 100, 0., 10.);
 
    //Vector to select the detectorIDs and select only the ones
    std::vector<int> vec_id_hit;
 
    // Selecting the peak timings
    std::vector<std::vector<double>> peakTiming(2, std::vector<double> (no_of_stations));
    cout<<"size of peak hit timing " <<sizeof(peakTiming[2][no_of_stations])/sizeof(double)<<endl;
 
    //Defining the clock cycle window:
    //double min_clock_cycle = -0.5;
    //double max_clock_cycle = 1.3;
 
    // ADDED: Adaptive timing-window calibration constants, ported from the python
    // adaptive-window framework. Linear fit inverted as: window_upper = (xtalk - c) / m
    // key = (station index 0-3, orientation: 0 = Y, 1 = X) -> (m, c)
    std::map<std::pair<int,int>, std::pair<double,double>> calibration_params = {
        { {0,0}, {-0.2514, 1.3920} },  // Sta1 Y
        { {0,1}, {-0.5624, 2.0518} },  // Sta1 X
        { {1,0}, {-0.2457, 0.8333} },  // Sta2 Y
        { {1,1}, {-0.1787, 0.7821} },  // Sta2 X
        { {2,0}, {-0.0283, 0.5941} },  // Sta3 Y
        { {2,1}, {-0.3241, 1.0738} },  // Sta3 X
        { {3,0}, {-2.4113, 5.5395} },  // Sta4 Y
        { {3,1}, {-0.2453, 0.8787} },  // Sta4 X
    };

    // Vectors for storing SiPM positions
    TVector3 a;
    TVector3 b; 

    int event_number;
    struct max_station{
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
    struct dens_hits_all_v{
        int dens_hits_1;
        int dens_hits_2;
        int dens_hits_3;
        int dens_hits_4;
    }dens_hits_all_v;
    struct dens_hits_all_h{
        int dens_hits_1;
        int dens_hits_2;
        int dens_hits_3;
        int dens_hits_4;
    }dens_hits_all_h;

   // TTree to create the event tree
    
    std::string file_name; 
    if(flag_MC == true){
        //f = new TFile("/eos/user/r/ridz01/Neutrino_Simulation_MC_Plots/Event_tree_testbeam_MC_300GeV_muons.root","RECREATE");
        if(flag_TI18 == true){
            if(flag_backwards == true){
                file_name = "/eos/user/r/ridz01/Neutrino_Simulation_MC_Plots/Event_tree_TI18_MC_"+std::to_string(energy)+"GeV_pions_backwards";
            }
            else{
                //file_name = "/eos/user/r/ridz01/Neutrino_Simulation_MC_Plots/Event_tree_TI18_MC_"+std::to_string(energy)+"GeV_pions";
                file_name = "/eos/user/r/ridz01/Testbeam_Final_Hit_density/TI18/MC/Event_tree_TI18_MC_"+std::to_string(energy)+"GeV_pions";
            }
            
        }
        else{
            if(flag_ScifiPoint){ file_name = "/eos/user/r/ridz01/Neutrino_Simulation_MC_Plots/Event_tree_testbeam_MC_"+std::to_string(energy)+"GeV_r_1cm_ScifiPoint";}
            else{ 
                if(flag_asm_test == true){
                    if(testbeam ==2023){
                        file_name = "/eos/user/r/ridz01/Neutrino_Simulation_MC_Plots/Event_tree_testbeam_MC_"+std::to_string(energy)+"GeV_vacuum_tb23";
                    }
                    else if (testbeam == 2024){
                        file_name = "/eos/user/r/ridz01/Neutrino_Simulation_MC_Plots/Event_tree_testbeam_MC_"+std::to_string(energy)+"GeV_vacuum_tb24";
                    }
                }
                else if(flag_backwards == true){
                    file_name ="/eos/user/r/ridz01/Neutrino_Simulation_MC_Plots/Event_tree_testbeam_"+std::to_string(testbeam)+"MC_"+std::to_string(energy)+"GeV_backwards";
                }
                else{
                    if(flag_nocuts == false){
                        std::ostringstream oss;
                    oss << std::fixed << std::setprecision(1) << "_" << min_clock_cycle << "_" << max_clock_cycle;
                    file_name ="/eos/user/r/ridz01/Testbeam_Final_Hit_density/Testbeam"+std::to_string(testbeam)+"/Hadrons/MC/Event_tree_testbeam_"+std::to_string(testbeam)+"MC_"+std::to_string(energy)+"GeV_"+ std::to_string(numberofwalls) + "walls_newsevenlayers" + oss.str() + "clockcycles_peaktiming";
                    }
                    else{
                        file_name ="/eos/user/r/ridz01/Testbeam"+std::to_string(testbeam)+"/Hadrons/MC/Event_tree_testbeam_"+std::to_string(testbeam)+"MC_"+std::to_string(energy)+"GeV_newsevenlayers_3p5pe_varying_entry_";
                    }  
                }
            }
        }
        if(flag_muons){
            file_name = file_name+"_muons_";
        }
        if(flag_nocuts == true){
            file_name = file_name + "_nocuts";
        }

    } 
    else{
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(1) << "_" << min_clock_cycle << "_" << max_clock_cycle;
        
        // Construct the file name in a string
        file_name = "/eos/user/r/ridz01/Testbeam_Final_Hit_density/Testbeam"+std::to_string(testbeam)+"/Hadrons/Data/Event_tree_testbeam" + 
                            std::to_string(testbeam) + "_realdata_" + 
                            std::to_string(energy) + "GeV_" + 
                            std::to_string(numberofwalls) + "walls" + 
                            oss.str() + "clockcycles_peaktiming_sevenlayers";
                            //"_Anna2.5cc_hitiming";
        
        }
    if(flag_showers == true){
        file_name = file_name + "_showers";
    }
    TFile * f = new TFile((file_name+"_updatedMC_7pe_adaptivehit_timing.root").c_str(),"RECREATE");

    TTree* event_tree = new TTree("Event", "Event interaction and Discriminating Values");
    event_tree->Branch("event_number" , &event_number, "event_number/I");
    event_tree->Branch("max_density", &max_density, "n_hits_v/I:n_hits_h/I:std_X/D:std_Y/D:station_v/I:station_h/I:station/I:station_shower/I:dens_hits_v/I:dens_hits_h/I:dens_hits/I");
    //event_tree->Branch("max_density", &max_density, "n_hits_v/I:n_hits_h/I:std_X/D:std_Y/D:station_v/I:station_h/I:station/I:dens_hits_v/I:dens_hits_h/I:dens_hits/I");
    event_tree->Branch("dens_hits_all_v", &dens_hits_all_v, "dens_hits_1/I:dens_hits_2/I:dens_hits_3/I:dens_hits_4/I");
    event_tree->Branch("dens_hits_all_h", &dens_hits_all_h, "dens_hits_1/I:dens_hits_2/I:dens_hits_3/I:dens_hits_4/I");
    
    if(debug){cout<<cbmsim->GetEntries()<<endl;}

    //TFile *f1hTime = new TFile("/eos/user/r/ridz01/Neutrino_Simulation_MC_Plots/hTime.root", "RECREATE");

    ofstream file;
    if(flag_MC == true){ if(flag_TI18 == true){file.open(("Station_unmatched_events_MC_TI18_Energy_"+std::to_string(energy)+".txt").c_str(), ios::out);}
    else{ file.open(("Station_unmatched_events_MC_testbeam_Energy_"+std::to_string(energy)+"_r_3cm.txt").c_str(), ios::out); } }
    if(flag_MC == false){ file.open(("Station_unmatched_events_testbeam_Energy_"+std::to_string(energy)+".txt").c_str(), ios::out);}
    
    int showernotfoundctr = 0;int showerInteractionWall;
    for (int i_event=0; i_event<cbmsim->GetEntries(); i_event++){

        //if(i_event >20) break;
        //int i_event = 24;
        cbmsim->GetEntry(i_event);
        if(debug){cout<<"Event number: "<<i_event<<endl;}

        int no_of_hits_h[5]={0}; // no of hits in horizontal based on each station
        int no_of_hits_v[5]={0}; // no of hits in vertical based on each station

        int N1X = 0; // no of hits in horizontal in Station 1
        int N1Y = 0; // no of hits in vertical in Station 1

        double Y_position = 0;
        double X_position = 0;
        
        if (DigiScifiHits->GetEntries() < 0) continue;
        // Filter event hits using per-plane adaptive max_clock_cycle
        auto filteredHits = filterSciFiHitsWithMaxClockCycle(DigiScifiHits, calibration_params, TDC2ns, flag_MC, "H8", flag_no2H);

        if (filteredHits->GetEntries() == 0) continue;
        if(debug){cout<< "First filtering:Number of good SciFi Hits for event " << i_event << ": " << filteredHits->GetEntries()<<endl;}
        
        //Only consider events with at least 1 hit in Scifi 1X and 1Y
        if(debug){cout<< "Counting the number of hits in the first plane for the second cut: atleast one hit"<<endl;}
        for (int scifihit =0, max = DigiScifiHits->GetEntries(); scifihit<max; scifihit++){
                
            auto sf_hit = ((sndScifiHit*)DigiScifiHits->At(scifihit));
            if (sf_hit->GetStation()==1){
                if (sf_hit->isValid()){
                    if (sf_hit->isVertical()){ N1X++;}
                    else{ N1Y++;}
                }
            }
        }
        if(debug){cout<< N1X << " " << N1Y << endl;}
        if(!((N1X==1 || N1X==2) && (N1Y== 1|| N1Y==2))){continue;}
            
        if(debug){cout<< "Survived the second cut: Atleast one hit "<<N1X<<" "<<N1Y<< endl;}

        // Pick events with only showers. First filter the hits and then pass through the shower tagging algorithm, if it doesnot pass, ignore the event
        if(flag_showers == true){

            showerInteractionWall = snd::analysis_tools::showerInteractionWall(*filteredHits,  0, "H8");

            if(debug){cout<<"Number of good SciFi Hits for event " << i_event << ": " << filteredHits->GetEntries();
                cout<<"The shower started in wall " << showerInteractionWall << endl;}

            if (showerInteractionWall == 4){
                    showernotfoundctr++;
                    continue;
            }
        }
    
        
        event_number = i_event;

        //Find the maximum density of hits 
        double max_dens_X[5]={0.0}; double max_dens_Y[5]={0.0}; double max_dens[5] ={0.0};
        for (int i = 0; i< no_of_stations; i++){
            cout<<"Vertical hits "<<endl;
            max_dens_X[i] = snd::analysis_tools::hitDensityPerStation(filteredHits.get(), i+1, ScifiDet).first;
            cout<<"Horizontal hits "<<endl;
           
            max_dens_Y[i] = snd::analysis_tools::hitDensityPerStation(filteredHits.get(), i+1, ScifiDet).second;
            max_dens[i] = (max_dens_X[i]+max_dens_Y[i]);
        }
        
        if(debug){cout<< "Computing the maximum hit densities"<< endl;}
        if(debug){cout<< max_dens_X[0] << " " << max_dens_X[1] << " " << max_dens_X[2] << " " << max_dens_X[3] << endl;
        cout<< max_dens_Y[0] << " " << max_dens_Y[1] << " " << max_dens_Y[2] << " " << max_dens_Y[3] << endl;
        cout<< max_dens[0] << " " << max_dens[1] << " " << max_dens[2] << " " << max_dens[3] << endl;}

        dens_hits_all_v.dens_hits_1 = max_dens_X[0];
        dens_hits_all_v.dens_hits_2 = max_dens_X[1];
        dens_hits_all_v.dens_hits_3 = max_dens_X[2];
        dens_hits_all_v.dens_hits_4 = max_dens_X[3];

        dens_hits_all_h.dens_hits_1 = max_dens_Y[0];
        dens_hits_all_h.dens_hits_2 = max_dens_Y[1];
        dens_hits_all_h.dens_hits_3 = max_dens_Y[2];
        dens_hits_all_h.dens_hits_4 = max_dens_Y[3];

        max_density.station_v = TMath::LocMax(5,max_dens_X);
        max_density.station_h = TMath::LocMax(5,max_dens_Y);
        max_density.station = TMath::LocMax(5,max_dens);
        max_density.station_shower = showerInteractionWall;
        
        std::vector<double> max_station_hit_positions_x = snd::analysis_tools::hitPositionVectorsPerStation(filteredHits.get(), max_density.station_v+1, ScifiDet).first;
        std::vector<double> max_station_hit_positions_y = snd::analysis_tools::hitPositionVectorsPerStation(filteredHits.get(), max_density.station_h+1, ScifiDet).second;
        if(debug){cout<< max_density.station_v << " " << max_density.station_h << " "<< max_density.station<< endl;}
       
        max_density.n_hits_v = max_station_hit_positions_x.size();
        max_density.n_hits_h = max_station_hit_positions_y.size();

        if(debug){cout<< no_of_hits_v[0] << " " << no_of_hits_v[1] << " " << no_of_hits_v[2] << " " << no_of_hits_v[3] << endl;
        cout<< no_of_hits_h[0] << " " << no_of_hits_h[1] << " " << no_of_hits_h[2] << " " << no_of_hits_h[3] << endl;
        cout<< max_density.n_hits_v<<" "<<max_density.n_hits_h<<endl;}
        
        
        max_density.std_X = rms(max_station_hit_positions_x);
        max_density.std_Y = rms(max_station_hit_positions_y);

        max_density.dens_hits_v = max_dens_X[max_density.station_v];
        max_density.dens_hits_h = max_dens_Y[max_density.station_h];
        max_density.dens_hits = std::min(max_dens_X[max_density.station], max_dens_Y[max_density.station]);


        if(debug){cout<<max_dens_X[max_density.station_v]<< " "<< max_density.dens_hits_v<<endl;
        cout<<max_dens_Y[max_density.station_h]<< " "<< max_density.dens_hits_h<<endl;
        cout<<max_density.dens_hits<<" "<<std::min(max_dens_X[max_density.station], max_dens_Y[max_density.station])<<endl;}
        
        event_tree->Fill();
    }

    if(debug){cout<<cbmsim->GetEntries()<<endl;}
    event_tree->Print();
    event_tree->Scan("event_number:max_density.station_v:max_density.station_h:max_density.station:max_density.std_X:max_density.std_Y:max_density.dens_hits_v:max_density.dens_hits_h:max_density.dens_hits");
    event_tree->Scan("event_number:dens_hits_all_v.dens_hits_1:dens_hits_all_v.dens_hits_2:dens_hits_all_v.dens_hits_3:dens_hits_all_v.dens_hits_4");
    event_tree->Scan("event_number:dens_hits_all_h.dens_hits_1:dens_hits_all_h.dens_hits_2:dens_hits_all_h.dens_hits_3:dens_hits_all_h.dens_hits_4");

    cout<<"No of events with station not matching "<< ctr_sta_mismatch << " "<< event_tree->GetEntries()<< " "<< ctr_sta_mismatch/event_tree->GetEntries()<<endl;

    f->Write();
    cout<<"Hello Queen"<<endl;
    //f_in->Close();
    cout<<"Hello Madam"<<endl;
    f_Geo-> Close();
    cout<<"Your Majesty"<<endl;
    f->Close();
    //file.close();
    return;

}