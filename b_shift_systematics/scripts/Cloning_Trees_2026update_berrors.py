import ROOT
import os
import sys
from pathlib import Path
from tqdm import tqdm
import uproot
from ROOT import TFile, TTree

NU_FILTERED_DIR = Path("/eos/experiment/sndlhc/users/ridz01/")
'''
chMC = ROOT.TChain("cbmsim")

for i in range(1, 501, 100):
    pad = f"{i:03d}"
    for pdg in ["12", "14"]:
        chMC.Add(f"/eos/experiment/sndlhc/users/ridz01/neutrino_MC/{year}/filtered_sample/down_crossing_angle/nu_{pdg}/filtered_MC_neutrino_nu{pdg}_volTarget_15000fb-1_{pad}_1.root")
  
chMC.Print()

'''

YEARS = sys.argv[1] if len(sys.argv) > 1 else "2022_2024"   # e.g. "2022", "2024" or "2022_2024"
year = f"{YEARS}_2026update"
#year = "2022"

# =======================================================================
## 0. Configuration
# =======================================================================

# This dictionary maps the energy bin key to the systematic shift value.
# Example structure:
b_parameters = {
    "e_0_75": 372.57,     
    "e_75_125": 565.65,
    "e_125_175": 261.32,
    "e_175_225": -288.47,
    "e_225_275": -1097.37,
    "e_275_inf": -1354.96,
    "p_0_140": 9.51,
    "p_140_240": -2110.33,
    "p_240_inf":-3225.78
}

# Define all 12 bin/variation names
BIN_NAMES_ORI = [
    "0_75_up", "75_125_up", "125_175_up", "175_225_up", "225_275_up", "275_inf_up",
    "0_75_down", "75_125_down", "125_175_down", "175_225_down", "225_275_down", "275_inf_down",
]
BIN_NAMES = [
    "e_0_75_up", "e_75_125_up", "e_125_175_up", "e_175_225_up", "e_225_275_up", "e_275_inf_up",
    "e_0_75_down", "e_75_125_down", "e_125_175_down", "e_175_225_down", "e_225_275_down", "e_275_inf_down",
    "p_0_100_up", "p_100_140_up", "p_140_180_up", "p_180_240_up", "p_240_300_up", "p_300_inf_up",
    "p_0_100_down", "p_100_140_down", "p_140_180_down", "p_180_240_down", "p_240_300_down", "p_300_inf_down",
]

# Define the energy bins for classification
ENERGY_BINS = [
    (0., 75., "0_75"), (75., 125., "75_125"), (125., 175., "125_175"),
    (175., 225., "175_225"), (225., 275., "225_275"), (275., 1000000., "275_inf"),
    (0., 140, "0_140"), (140., 240, "140_240"), (240., 1000000., "240_inf")
]


# --- 1. File Setup ---
#input_filename = f'snd_0mu_summaryTree_nu_{year}_MCreweight_final.root'
#input_filename = f'snd_0mu_summaryTree_nu_{year}_combined_withlumiscaling.root'
# b-error variant: input is the MC summary tree produced by nueHitDensityHistograms_update.py (dens_sel already includes the
# nominal b shifts). Run per year (YEARS = 2022 or 2024), from the shifted_MC_2026update/b_errors directory.
# Combined years (YEARS = 2022_2024): the merged tree (2022 then 2024) lives in shifted_MC_2026update/combined (see merge_summary_trees.py)
_sub = YEARS if "_" not in YEARS else "combined"
_base = os.environ.get('SUMMARY_DIR', os.getcwd() + '/..')   # where the <year>/ and combined/ folders live
input_filename = f'{_base}/{_sub}/snd_0mu_summaryTree_nu_{year}_withlumiscaling.root'
#input_filename = f'Nue_observation_analysis/snd_0mu_summaryTree_nu_{year}_MCreweight_final_withlumiscaling.root'
f_in = TFile.Open(input_filename)
t_in = f_in.Get("snd_0mu_summaryTree") 
print(f"Opened file '{input_filename}' with tree '{t_in.GetName()}' containing {t_in.GetEntries()} entries.")

f_out = TFile(f'snd_0mu_summaryTree_nu_{year}_cloned.root', "recreate")
t_out = t_in.CloneTree()

print(f"Cloning {len(BIN_NAMES)} trees...")

from array import array

for bin_name in BIN_NAMES:
    tree_name = f"dens_sel_b_{bin_name}"
    tree_title = f"Event tree for {bin_name} GeV"
    
    new_tree = t_in.CloneTree() 
    new_tree.SetName(tree_name)
    new_tree.SetTitle(tree_title)
    
    print(f"  - Cloned tree '{tree_name}' with {new_tree.GetEntries()} entries.")
    new_tree.Write()

f_out.Write()
print("Cloned trees:", [key.GetName() for key in f_out.GetListOfKeys()])
f_out.Close()
f_in.Close()