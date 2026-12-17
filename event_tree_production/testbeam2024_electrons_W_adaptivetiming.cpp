#include "TTree.h"
#include "TPython.h"
#include <sstream>  // for ostringstream
#include <algorithm>
#include <TClonesArray.h>
#include <iostream>
#include "sndSciFiTools.h"
#include "TChain.h"
#include <map>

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


double density_of_hits(std::vector<double> hit_position_vec){
    /* THis function returns the hit density which is described as the summation of the hti weights 
    where a hit weigth is the number of neighbouring hits within 1 cm postion (default width)
    */
    if (hit_position_vec.size()==0) return 0; // Check if the vector is empty
    
    std::vector<double> weights; // Vector to store the weights of each hit based on its neighbours
    double width = 1;

    for (int i = 0; i<hit_position_vec.size(); i++){
        double neighbour_no_of_hits = 0; // Variable to count the number of hits within the specified width around the specific hit
       
        for ( int j = 0; j< hit_position_vec.size(); j++){

            double specific_hit = hit_position_vec[i];
            double neighbour_hit = hit_position_vec[j];
            
            // Skip if the hits are the same
            if(specific_hit==neighbour_hit) continue;
            if (TMath::Abs(specific_hit-neighbour_hit)<= width){
                neighbour_no_of_hits++;
            }
        }
        // Store the number of neighbouring hits for the specific hit
        weights.push_back(neighbour_no_of_hits);        
    }
    // Calculate the sum of all weights
    double sum_weights = std::accumulate(weights.begin(),weights.end(), 0.0);
    // Clear the weights vector to free memory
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

            double xtalk_ratio = 0.0;
            if (orient == 1) {
                xtalk_ratio = (sta == 3 && event_plane_cross_talk.count(key)) 
                                 ? event_plane_cross_talk[key] 
                                 : xtalk_ratio_ref_X; // Use reference for all planes to avoid negative extrapolation
            } else {    
                xtalk_ratio = (sta == 3 && event_plane_cross_talk.count(key)) 
                                 ? event_plane_cross_talk[key] 
                                 : xtalk_ratio_ref_Y; // Use reference for all planes to avoid negative extrapolation
            }
            //double xtalk_ratio = (event_plane_cross_talk.count(key)) ? event_plane_cross_talk[key] : 0.0;
            //double xtalk_ratio = (orient == 1) ? xtalk_ratio_ref_X : xtalk_ratio_ref_Y; // Use reference for all planes to avoid negative extrapolation

            double m = -0.25, c = 1.0;
            auto calIt = calibration_params.find(key);
            if (calIt != calibration_params.end()) {
                m = calIt->second.first;
                c = calIt->second.second;
            }

            // Calculate max clock cycle limit and clamp to bounds [1.5, 2.5]
            double max_clock_cycle = (xtalk_ratio - c) / m;
            cout << "Station " << sta+1 << (orient ? " V" : " H") 
                << ": xtalk_ratio = " << xtalk_ratio 
                << ", max_clock_cycle (before clamping) = " << max_clock_cycle << "\n";
            // The linear fit was derived from calibration data over some observed range of cross-talk values. 
            // Once you plug in an xtalk_ratio outside that fitted range — which is common once you run this on real shower events 
            // with more hits/cross-talk than the calibration sample — a linear extrapolation can easily produce 
            // a nonsensical (even negative) "window."
            max_clock_cycle = std::max(1.5, std::min(max_clock_cycle, 2.6)); // Clamp to [1.5, 2.5] clock cycles

            max_clock_cycle_per_plane[key] = max_clock_cycle;
            cout << "Station " << sta+1 << (orient ? " V" : " H") 
                 << ": xtalk_ratio = " << xtalk_ratio 
                 << ", max_clock_cycle = " << max_clock_cycle << " clock cycles\n";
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
            //    << ": Total hits = " << planeHits->GetEntries() << "\n"; 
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

void testbeam2024_electrons_W_adaptivetiming(int energy = 300, double min_clock_cycle = 0.5, double max_clock_cycle = 1.8, bool flag_MC = false){

   // bool flag_MC = false;
    bool flag_noair = false;
    bool flag_nogap = false;
    bool flag_nocuts = false; 
    bool flag_inverted = false;
    bool flag_pions = false;
    bool flag_asm = false;
    bool flag_TI18 = false;
    bool flag_no2H = true;
    bool flag_showers = true;
    bool debug = false;
    
    //int energy = 150;
    int runnumber = 0;
    double TDC2ns;

    std::string testbeam_dir = "/eos/experiment/sndlhc/convertedData/commissioning/testbeam_24/";
    std::string output_dir = "/eos/user/r/ridz01/Testbeam_Final_Hit_density/Testbeam2024/";
    //std::string simulation_dir = "/eos/user/r/ridz01/testbeam_2024/testbeam_2024_MC_asymmetry/";
    //std::string simulation_dir = "/eos/experiment/sndlhc/users/sii/asymmetry/electron_at_300_W_gaps_tb24_Jun4/";
    //std::string simulation_dir = "/eos/user/r/ridz01/new_simulations_testbeam_2024/testbeam_2024/";
    std::string simulation_dir = "/afs/cern.ch/work/r/ridz01/public/testbeam_2024_new/";
    /*if(flag_asm){
        if(flag_TI18){simulation_dir = "/eos/user/r/ridz01/testbeam_2024/TI_18_new/"; }
        else{
            simulation_dir = "/eos/user/r/ridz01/Testbeam_simulations/testbeam_2024_MC_asymmetry_test/";
        }
    }
    else{
        //simulation_dir  = "/eos/user/r/ridz01/testbeam_2024/testbeam2024simulations/";
       //simulation_dir  = " /afs/cern.ch/work/r/ridz01/public/testbeam_2024_50kstat/";
       simulation_dir = "/eos/experiment/sndlhc/users/sii/asymmetry/electron_at_300_W_gaps_tb24_Jun4/";
    }*/
   
    
    std::string file_MC;
    std::string file_datarun;
    std::string file_geo;

    TFile * f_Geo;
    //TTree * cbmsim;
    TChain * cbmsim = new TChain("cbmsim");

    //MC file
    if(flag_MC == true){
        // Your (X,Y) coordinate pairs with decimals
        std::vector<std::pair<double,double>> coords = {
            {-38.95, 43.12},
            {-39.97, 43.12},
            {-37.93, 43.12},
            {-38.95, 44.50},
            {-38.95, 41.74},
            {-39.97, 41.74},
            {-39.97, 44.50},
            {-37.93, 41.74},
            {-37.93, 44.50}
        };
        std::string dir_path;
        //MC files: Particle Gun simulations
        if(energy == 150){
            /*for (int i = 0; i < 10; i++){
                if(flag_inverted){
                    dir_path = simulation_dir + std::to_string(energy) + "GeV_11_inverted/";  
                }
                else{
                    //dir_path = simulation_dir + std::to_string(energy) + "GeV_11/";testbeam_2024_new/150GeV_11_-38_41_315
                    //dir_path = simulation_dir + std::to_string(energy) + "GeV_11_-38_45_315/";
                    dir_path = simulation_dir + std::to_string(energy) + "GeV_11_-38_45_315_latest/";
                }
                file_MC = dir_path + std::to_string(i) + "/sndLHC.PG_11-TGeant4_digCPP.root";
                cbmsim->Add(file_MC.c_str());
            }*/
           

            for (const auto& coord : coords) {
                std::string x_str = doubleToFolderString(coord.first);
                std::string y_str = doubleToFolderString(coord.second);

                std::stringstream folder_ss;
                if (flag_pions == true){
                    folder_ss << energy << "GeV_211_" << x_str << "_" << y_str << "_315_latest/";
                }
                else{
                    folder_ss << energy << "GeV_11_" << x_str << "_" << y_str << "_315_latest/";
                }

                std::string folder_path = folder_ss.str();
                std::string file_path;
                // Assuming file is inside the folder with this fixed name
                if (flag_pions == true){
                    file_path = simulation_dir + folder_path + "sndLHC.PG_211-TGeant4_digCPP.root";
                }
                else{
                    file_path = simulation_dir + folder_path + "sndLHC.PG_11-TGeant4_digCPP.root";
                }
                std::cout << "Adding file: " << file_path << std::endl;

                // Add the file to your cbmsim simulation
                cbmsim->Add(file_path.c_str());
            }
            //file_geo = dir_path + std::to_string(0) + "/geofile_full.PG_11-TGeant4.root";
            file_geo = simulation_dir + std::to_string(energy) + "GeV_11_-38.95_43.12_315_latest/geofile_full.PG_11-TGeant4.root";

        }
        else if(energy == 300){
             
            if(flag_noair == true){
                dir_path = "/eos/experiment/sndlhc/users/sii/asymmetry/electron_at_300_vacuum/";
                for (int i = 1; i < 101; i++){
                    file_MC = dir_path + std::to_string(i) + "/sndLHC.PG_11-TGeant4_digCPP.root";
                    cbmsim->Add(file_MC.c_str());
                }
                file_geo = dir_path + std::to_string(1) + "/geofile_full.PG_11-TGeant4.root";
                cout<<file_geo.c_str()<<endl;
            }
            else if(flag_nogap == true){
                dir_path = "/eos/experiment/sndlhc/users/sii/asymmetry/electron_at_300_nogap_tb23/";
                for (int i = 1; i < 101; i++){
                    file_MC = dir_path + std::to_string(i) + "/sndLHC.PG_11-TGeant4_digCPP.root";
                    cbmsim->Add(file_MC.c_str());
                }
                file_geo = dir_path + std::to_string(1) + "/geofile_full.PG_11-TGeant4.root";
                cout<<file_geo.c_str()<<endl;
            }
            else{
                /*for (int i = 0; i < 100; i++){
                    if(flag_inverted){
                        dir_path = simulation_dir + std::to_string(energy) + "GeV_11_inverted/";  
                    }
                    else{
                        //dir_path = simulation_dir + std::to_string(energy) + "GeV_11/";
                        //dir_path = simulation_dir + std::to_string(energy) + "GeV_11_-38_45_315/";
                        dir_path = simulation_dir + std::to_string(energy) + "GeV_11_-38_45_315_latest/";
                    }
                    //file_MC = dir_path + std::to_string(10+i) + "/sndLHC.PG_11-TGeant4_digCPP.root";
                    file_MC = dir_path + std::to_string(i) + "/sndLHC.PG_11-TGeant4_digCPP.root";
                    cbmsim->Add(file_MC.c_str());
                    cout<<file_MC.c_str()<<endl;
                }
            
                file_geo = dir_path + std::to_string(88) + "/geofile_full.PG_11-TGeant4.root";
                //file_geo = simulation_dir + "1/geofile_full.PG_11-TGeant4.root";
                cout<<file_geo.c_str()<<endl;*/
                for (const auto& coord : coords) {
                std::string x_str = doubleToFolderString(coord.first);
                std::string y_str = doubleToFolderString(coord.second);

                std::stringstream folder_ss;
                if (flag_pions == true){
                    folder_ss << energy << "GeV_211_" << x_str << "_" << y_str << "_315_latest/";
                }
                else{
                    folder_ss << energy << "GeV_11_" << x_str << "_" << y_str << "_315_latest/";
                }

                std::string folder_path = folder_ss.str();
                std::string file_path;
                // Assuming file is inside the folder with this fixed name
                if (flag_pions == true){
                    file_path = simulation_dir + folder_path + "sndLHC.PG_211-TGeant4_digCPP.root";
                }
                else{
                    file_path = simulation_dir + folder_path + "sndLHC.PG_11-TGeant4_digCPP.root";
                }
                std::cout << "Adding file: " << file_path << std::endl;

                // Add the file to your cbmsim simulation
                cbmsim->Add(file_path.c_str());
            }
            //file_geo = dir_path + std::to_string(0) + "/geofile_full.PG_11-TGeant4.root";
            file_geo = simulation_dir + std::to_string(energy) + "GeV_11_-38.95_43.12_315_latest/geofile_full.PG_11-TGeant4.root";

            }
        TDC2ns = 1; // time is in ns for MC
        }
    }
    else{
        if(energy == 100){
            runnumber = 100916;
        }
        else if (energy == 50){
            runnumber = 100933;
        }
        else if(energy == 150){
            runnumber = 100928;
        }
        else if(energy == 200){
            runnumber = 100924;
        }
        else if(energy == 250){
            runnumber = 100931;
        }
        else if(energy == 300){
            runnumber = 100927;
        }
        
        file_datarun = testbeam_dir + "/run_"+std::to_string(runnumber) + "/sndsw_raw-0010.root";
        file_geo = testbeam_dir + "geofile_sndlhc_H4_2024_W_2walls.root";

        if(debug){cout<<file_datarun << endl << file_geo << endl;}

        cbmsim->Add(file_datarun.c_str());

        TDC2ns = 1E9/160.316E6; // conversion factor from clock cycle to ns, need to convert the real data to ns
        
    }
    
    f_Geo = new TFile(file_geo.c_str());

    cbmsim->Print();
    cout<<cbmsim->GetEntries()<<endl;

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
        cout<< header->GetRunId() <<endl;
        ScifiDet->InitEvent(header);
        MufiDet->InitEvent(header);
    }

    int no_of_stations = 5;
    int no_of_orientation = 2;
    //Hits vectors
    std::vector<std::vector<double>> hits_v(no_of_stations);
    std::vector<std::vector<double>> hits_h(no_of_stations);

    // Define hHitPosition histograms for each station and orientation
    std::vector<std::vector<TH1D*>> hHitPosition(no_of_orientation);
    for (int i_orientation = 0; i_orientation < no_of_orientation; i_orientation++) {
        std::vector<TH1D*> temp;
        for (int i_station = 0; i_station < no_of_stations; ++i_station) {
            std::string hist_name = "hHitPosition_" + std::to_string(i_orientation) + "_" + std::to_string(i_station);
            TH1D* hist = new TH1D(hist_name.c_str(), ";SciFi hit position (cm);Entries", 200, -50., 50.);
            temp.push_back(hist);
        }
        hHitPosition[i_orientation] = temp;
    }

    // Vectors for storing SiPM positions
    TVector3 a;
    TVector3 b;

    //Defining the clock cycle window for hit selection:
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

    /*TTree variables for each event
    event number
    max density = density for the station with the maximum density*/
    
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

    std::string file_eventTree; 
    if(flag_MC == true){
        
        if(flag_TI18){
            file_eventTree =  output_dir + 
                            "Event_tree_TI18_MC" + 
                            std::to_string(energy) + "GeV_" + 
                            "Wwalls_electrons";
        }
        else{
            if(flag_noair){
                file_eventTree =  output_dir + 
                            "Event_tree_testbeam_MC_" + 
                            std::to_string(energy) + "GeV_" + 
                            "Wwalls_electrons_vacuum_tb24";
            }
            else if(flag_nogap){
                file_eventTree =  output_dir + 
                            "Event_tree_testbeam_MC_" + 
                            std::to_string(energy) + "GeV_" + 
                            "Wwalls_electrons_nogap_tb23";
            }
            else if(flag_inverted){
                    file_eventTree =  output_dir + 
                            "Event_tree_testbeam_2024MC_" + 
                            std::to_string(energy) + "GeV_" + 
                            "Wwalls_electrons_backwards";
            }
            else if(flag_asm){
                    file_eventTree =  output_dir + 
                            "Event_tree_testbeam_2024MC_assymetrycheck_" + 
                            std::to_string(energy) + "GeV_" + 
                            "Wwalls_electrons";
            }
            else{
                std::ostringstream oss;
                oss << std::fixed << std::setprecision(1) << min_clock_cycle << "_" << max_clock_cycle;
                if (flag_pions == true){    
                    file_eventTree =  output_dir + 
                            "MC/Event_tree_testbeam_2024MC_" + 
                            std::to_string(energy) + "GeV_" + 
                            "Wwalls_pions" + oss.str() + "clockcycles_latest";
                }
                else {
                    file_eventTree =  output_dir + 
                            "MC/Event_tree_testbeam_2024MC_" + 
                            std::to_string(energy) + "GeV_" + 
                            "Wwalls_electrons_sevenfibers" + oss.str() + "clockcycles_latest_varyingentrypoints";//_varyingentrypoints
                }
            }
        }
        /*else{
            file_eventTree =  output_dir + 
                            "Event_tree_testbeam_2024MC_" + 
                            std::to_string(energy) + "GeV_" + 
                            "Wwalls_electrons.root";
        }*/
        if (flag_nocuts) {
            file_eventTree = file_eventTree + "_nocuts";
        }

    } 
    else{
        // Construct the file name in a string
        if (flag_nocuts) {
            file_eventTree =  output_dir + 
                            "Data/Event_tree_testbeam_2024data_" + 
                            std::to_string(energy) + "GeV_" + 
                            "Wwalls_electrons_nocuts";
        } else {
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(1) << min_clock_cycle << "_" << max_clock_cycle;
        file_eventTree =  output_dir + 
                            "/Data/Event_tree_testbeam_2024data_" + 
                            std::to_string(energy) + "GeV_" + 
                            "Wwalls_electrons" +oss.str() + "clockcycles";
        }
        
    }
    if(flag_no2H){
        file_eventTree = file_eventTree + "_no2H";
    }
    TFile * f = new TFile((file_eventTree + "_adaptivehit_timing.root").c_str(),"RECREATE");

    TTree* event_tree = new TTree("Event", "Event interaction and Discriminating Values");
    event_tree->Branch("event_number" , &event_number, "event_number/I");
    event_tree->Branch("max_density", &max_density, "n_hits_v/I:n_hits_h/I:std_X/D:std_Y/D:station_v/I:station_h/I:station/I:station_shower/I:dens_hits_v/I:dens_hits_h/I:dens_hits/I");
    event_tree->Branch("dens_hits_all_v", &dens_hits_all_v, "dens_hits_1/I:dens_hits_2/I:dens_hits_3/I:dens_hits_4/I");
    event_tree->Branch("dens_hits_all_h", &dens_hits_all_h, "dens_hits_1/I:dens_hits_2/I:dens_hits_3/I:dens_hits_4/I");

    if(debug){cout<<cbmsim->GetEntries()<<endl;}

    int showernotfoundctr = 0;int showerInteractionWall;
    for (int i_event=0; i_event<cbmsim->GetEntries(); i_event++){

        cbmsim->GetEntry(i_event);
        //if(i_event >20) break;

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

        dens_hits_all_v.dens_hits_1 = max_dens_X[0];
        dens_hits_all_v.dens_hits_2 = max_dens_X[1];
        dens_hits_all_v.dens_hits_3 = max_dens_X[2];
        dens_hits_all_v.dens_hits_4 = max_dens_X[3];

        dens_hits_all_h.dens_hits_1 = max_dens_Y[0];
        dens_hits_all_h.dens_hits_2 = max_dens_Y[1];
        dens_hits_all_h.dens_hits_3 = max_dens_Y[2];
        dens_hits_all_h.dens_hits_4 = max_dens_Y[3];

        if(flag_no2H == true){
            max_dens_Y[1] = 0.0; // Set to 0 if no horizontal hits are considered
        }

        if(debug){cout<< "Computing the maximum hit densities"<< endl;}
        if(debug){cout<< max_dens_X[0] << " " << max_dens_X[1] << " " << max_dens_X[2] << " " << max_dens_X[3] << endl;
        cout<< max_dens_Y[0] << " " << max_dens_Y[1] << " " << max_dens_Y[2] << " " << max_dens_Y[3] << endl;
        cout<< max_dens[0] << " " << max_dens[1] << " " << max_dens[2] << " " << max_dens[3] << endl;}

        max_density.station_v = TMath::LocMax(5,max_dens_X);
        max_density.station_h = TMath::LocMax(5,max_dens_Y);
        max_density.station = TMath::LocMax(5,max_dens);
        max_density.station_shower = showerInteractionWall;

        std::vector<double> max_station_hit_positions_x = snd::analysis_tools::hitPositionVectorsPerStation(filteredHits.get(), max_density.station_v+1, ScifiDet).first;
        std::vector<double> max_station_hit_positions_y = snd::analysis_tools::hitPositionVectorsPerStation(filteredHits.get(), max_density.station_h+1, ScifiDet).second;
        if(debug){cout<< max_density.station_v << " " << max_density.station_h << " "<< max_density.station<< endl;}
        //max_density.n_hits_v = no_of_hits_v[max_density.station_v];
        //max_density.n_hits_h = no_of_hits_h[max_density.station_h];
        max_density.n_hits_v = max_station_hit_positions_x.size();
        max_density.n_hits_h = max_station_hit_positions_y.size();

        if(debug){cout<< no_of_hits_v[0] << " " << no_of_hits_v[1] << " " << no_of_hits_v[2] << " " << no_of_hits_v[3] << endl;
        cout<< no_of_hits_h[0] << " " << no_of_hits_h[1] << " " << no_of_hits_h[2] << " " << no_of_hits_h[3] << endl;
        cout<< max_density.n_hits_v<<" "<<max_density.n_hits_h<<endl;}
        
        //max_density.std_X = rms(hits_h[max_density.station_v]);
        //max_density.std_Y = rms(hits_h[max_density.station_h]);
        max_density.std_X = rms(max_station_hit_positions_x);
        max_density.std_Y = rms(max_station_hit_positions_y);

        max_density.dens_hits_v = max_dens_X[max_density.station_v];
        max_density.dens_hits_h = max_dens_Y[max_density.station_h];
        max_density.dens_hits = std::min(max_dens_X[max_density.station], max_dens_Y[max_density.station]);

        /*if(max_density.station_v != max_density.station_h){
            file<< event_number << " "<< max_density.station_v<< " "<< max_density.station_h <<" " << max_density.dens_hits_v << " " << max_density.dens_hits_h <<endl;
        }*/

        if(debug){cout<<max_dens_X[max_density.station_v]<< " "<< max_density.dens_hits_v<<endl;
        cout<<max_dens_Y[max_density.station_h]<< " "<< max_density.dens_hits_h<<endl;
        cout<<max_density.dens_hits<<" "<<std::min(max_dens_X[max_density.station], max_dens_Y[max_density.station])<<endl;}
        
        event_tree->Fill();
        
                
    }

    if(debug){cout<<cbmsim->GetEntries()<<endl;}
    event_tree->Print();
    event_tree->Scan("event_number:max_density.station_shower:max_density.station_v:max_density.station_h:max_density.station:max_density.std_X:max_density.std_Y:max_density.dens_hits_v:max_density.dens_hits_h:max_density.dens_hits");
    event_tree->Scan("event_number:max_density.station_v:max_density.station_h:max_density.n_hits_h:max_density.n_hits_v");
    event_tree->Scan("event_number:dens_hits_all_v.dens_hits_1:dens_hits_all_v.dens_hits_2:dens_hits_all_v.dens_hits_3:dens_hits_all_v.dens_hits_4");
    event_tree->Scan("event_number:dens_hits_all_h.dens_hits_1:dens_hits_all_h.dens_hits_2:dens_hits_all_h.dens_hits_3:dens_hits_all_h.dens_hits_4");


    cout<<"Station no shower count : "<< showernotfoundctr <<endl;
    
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