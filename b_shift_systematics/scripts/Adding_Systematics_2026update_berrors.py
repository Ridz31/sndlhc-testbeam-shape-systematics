import ROOT
import os
import sys
from pathlib import Path
from tqdm import tqdm
import uproot
from ROOT import TFile, TTree
import numpy as np
import pandas as pd
# =======================================================================
## 0. Configuration
# =======================================================================

# This dictionary maps the energy bin key to the systematic shift value.
# Example structure:
'''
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
'''

# b-error variant: the nominal b shifts are already applied in dens_sel (nueHitDensityHistograms_update.py), so the
# systematic variations here are dens_sel +/- sigma_b, where sigma_b is the fit error on the b parameter from the test-beam tables
# (Minuit2 Simplex Errors(), electrons 2024 and pions/muons 2023). Bin -> test-beam point mapping is the same as the nominal-b variant.
b_parameters = {
    # electron bins (error on b_e)
    "e_0_75": 26.01,        # no test-beam point below 75 GeV: error of the lowest point (100 GeV) used
    "e_75_125": 26.01,      # 100 GeV
    "e_125_175": 12.50,     # 150 GeV
    "e_175_225": 18.06,     # 200 GeV
    "e_225_275": 3.34,      # 250 GeV
    "e_275_inf": 11.26,     # 300 GeV
    # hadron bins (error on b_p)
    "p_0_100": 9.31,        # 100 GeV
    "p_100_140": 9.31,     # 140 GeV
    "p_140_180": 24.06,     # 180 GeV
    "p_180_240": 22.15,     # 240 GeV
    "p_240_300": 56.22,     # 300 GeV
    "p_300_inf": 50.00,     # open-ended top bin: same value as the last (240-300) bin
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

# Energy bins map (Key, Low, High)
ENERGY_BINS_E = [
    ("e_0_75", 0., 75.), ("e_75_125", 75., 125.), ("e_125_175", 125., 175.),
    ("e_175_225", 175., 225.), ("e_225_275", 225., 275.), ("e_275_inf", 275., 1000000.),
]
ENERGY_BINS_P = [
    ("p_0_100", 0., 100.), ("p_100_140", 100., 140.), ("p_140_180", 140., 180.),
    ("p_180_240", 180., 240.), ("p_240_300", 240., 300.),
    ("p_300_inf", 300., 1000000.),
]

YEARS = sys.argv[1] if len(sys.argv) > 1 else "2022_2024"   # e.g. "2022", "2024" or "2022_2024"
year = f"{YEARS}_2026update"
#year = "2022"

f_out = uproot.open(f"snd_0mu_summaryTree_nu_{year}_cloned.root")
print(f_out.keys())

t_dens_sel = {bin_name : f_out[f"dens_sel_b_{bin_name}"] for bin_name in BIN_NAMES}
print(t_dens_sel.keys())

branch_dens_sel = {}
for bin_name in BIN_NAMES:
    key = f"{bin_name}"
    if key in t_dens_sel:
        branch_dens_sel[bin_name] = t_dens_sel[bin_name].arrays(library='pd')
    else:
        print(f"Skipping missing key: {key}")

print(branch_dens_sel['e_0_75_up'])

NU_FILTERED_DIR = Path("/eos/experiment/sndlhc/users/ridz01/")
chMC = ROOT.TChain("cbmsim")
#chMC.Add((NU_FILTERED_DIR / "neutrino_MC_final"/ f"Nue_MCEB_filtered_nueFilter_2022.root").as_posix())
#chMC.Add((NU_FILTERED_DIR / "neutrino_MC_final"/ "filtered_sample_nueFilter_noMCEB" / year/"**/filtered_MC_neutrino_*.root").as_posix())
# Same order as the MC summary tree: 2022 (nu12, nu14) then 2024 (nu12, nu14)
MC_DIRS = {"2022": "/eos/user/r/ridz01/neutrinoMC/2026_updates_2022/filtered_sample", "2024": "/eos/user/r/ridz01/neutrinoMC/2026_updates/filtered_sample"}
for _dir in [MC_DIRS[_y] for _y in YEARS.split("_")]:
    for _pdg in (12, 14):
        chMC.Add(f"{_dir}/Merged_Neutrino_Sample_nu{_pdg}.root")

'''
for i in range(1, 901, 100):
    pad = f"{i:03d}"
    for pdg in ["12", "14"]:
        chMC.Add(f"/eos/experiment/sndlhc/users/ridz01/neutrino_MC/{year}/filtered_sample/down_crossing_angle/nu_{pdg}/filtered_MC_neutrino_nu{pdg}_volTarget_15000fb-1_{pad}_1.root")
        #chMC.Add(f"/eos/experiment/sndlhc/users/ridz01/neutrino_MC/2022/filtered_sample/down_crossing_angle/nu_{pdg}/filtered_MC_neutrino_nu{pdg}_volTarget_15000fb-1_{pad}_1.root")
'''
'''
for i in range(1, 91, 10):
    pad = f"{i:03d}"
    for pdg in ["12", "14"]:
        #/eos/experiment/sndlhc/users/ridz01/neutrino_MC/2024/merged_files/nu14/sndLHC.Genie-TGeant4_nu14_1500fb-1_+volTarget_SND_LHC_SNDG18_02a_01_091_1.root
        #/eos/experiment/sndlhc/users/ridz01/neutrino_MC/2024/filtered_sample/nu_12/filtered_MC_neutrino_nu12_volTarget_1500fb-1_091.root
        chMC.Add(f"/eos/experiment/sndlhc/users/ridz01/neutrino_MC/{year}/filtered_sample/nu_{pdg}/filtered_MC_neutrino_nu{pdg}_volTarget_1500fb-1_{pad}_1.root")
        #/eos/experiment/sndlhc/users/ridz01/neutrino_MC/2022/filtered_sample/down_crossing_angle/nu_12/filtered_MC_neutrino_nu12_volTarget_1500fb-1_011_1.root
        #chMC.Add(f"/eos/experiment/sndlhc/users/ridz01/neutrino_MC/{year}/filtered_sample/down_crossing_angle/nu_{pdg}/filtered_MC_neutrino_nu{pdg}_volTarget_1500fb-1_{pad}_1.root")
        #chMC.Add(f"/eos/experiment/sndlhc/users/ridz01/neutrino_MC/2022/filtered_sample/down_crossing_angle/nu_{pdg}/filtered_MC_neutrino_nu{pdg}_volTarget_15000fb-1_{pad}_1.root")
'''
chMC.Print()
print("MC Entries:", chMC.GetEntries()  )
assert chMC.GetEntries() == len(branch_dens_sel["e_0_75_up"]), f"MC chain ({chMC.GetEntries()}) and summary tree ({len(branch_dens_sel['e_0_75_up'])}) entry counts differ"
electron_energy = {bin_name: [] for bin_name in BIN_NAMES}
hadron_energy = {bin_name: [] for bin_name in BIN_NAMES}
flavour = {bin_name: [] for bin_name in BIN_NAMES}

for i_event, event in tqdm(enumerate(chMC)):

    # Initialize flavour as "None" for this event
    for bin_name in BIN_NAMES:
        flavour[bin_name].append("None")

    # Determine flavour
    pdg0 = abs(event.MCTrack[0].GetPdgCode())
    pdg1 = abs(event.MCTrack[1].GetPdgCode())

    if pdg0 == pdg1:
        event_flavour = "NC"
    elif pdg1 == 11:
        event_flavour = "nueCC"
    elif pdg1 == 13:
        event_flavour = "numuCC"
    else:
        event_flavour = "None"

    # Apply flavour to all bins
    for bin_name in BIN_NAMES:
        flavour[bin_name][-1] = event_flavour

    # Default electron energy and had
    for bin_name in BIN_NAMES:
        electron_energy[bin_name].append(0)
        hadron_energy[bin_name].append(0)

    # If nueCC, record electron energy
    if event_flavour == "nueCC":
        # Print current event flavours, not whole lists
        #print("Example", flavour['e_75_125_up'][-1], flavour['e_75_125_down'][-1])
        #print(f"Electron Neutrino CC event at index {i_event}")
        
        e_energy = event.MCTrack[1].GetEnergy()
        print("NueCC", event_flavour, e_energy)
        for bin_name in BIN_NAMES:
            electron_energy[bin_name][-1] = e_energy

    if event_flavour == "numuCC" or event_flavour == "NC":
        # Print current event flavours, not whole lists
        #print("Example", flavour['p_0_140_up'][-1], flavour['p_140_240_up'][-1])
        #print(f"Electron Neutrino CC event at index {i_event}")
        
        h_energy = event.MCTrack[1].GetEnergy()
        print("numuCC/NC", event_flavour, h_energy)
        for bin_name in BIN_NAMES:
            hadron_energy[bin_name][-1] = h_energy
            

print(electron_energy, hadron_energy, flavour)

# Loop over all bins and add electron energy and flavour columns
for bin_name in BIN_NAMES:
    # Convert the existing branch dict to a DataFrame (if not already)
    df = branch_dens_sel[bin_name]

    # Add new columns
    df['electron_energy'] = electron_energy[bin_name]
    df['flavour'] = flavour[bin_name]
    df['hadron_energy'] = hadron_energy[bin_name]

    # Save back to the dictionary
    branch_dens_sel[bin_name] = df

# Check the updated DataFrame for a bin
print(branch_dens_sel['e_0_75_up'])
print(branch_dens_sel['p_0_100_up'])

t_original = f_out[f"snd_0mu_summaryTree"]
branch_original = t_original.arrays(library='pd')

print(branch_original)

df_ori = branch_original
df_ori['electron_energy'] = electron_energy[bin_name]
df_ori['flavour'] = flavour[bin_name]
df_ori['hadron_energy'] = hadron_energy[bin_name]

branch_original = df_ori

print(branch_original)

assert chMC.GetEntries() == len(branch_original), "The number of entries don't match"
no_of_entries = len(branch_original)
for i_entry in range(no_of_entries):

    entry_electron_energy = branch_original['electron_energy'][i_entry]
    entry_hadron_energy = branch_original['hadron_energy'][i_entry]
    original_dens_sel = branch_original['dens_sel'][i_entry]
    flavour_i = branch_original['flavour'][i_entry]

    print(f"\nEntry {i_entry} | Flavour: {flavour_i} | Original dens_sel: {original_dens_sel:.4f}")

    # Temporary dictionary to track shifts for this event
    shifts_applied = {}

    # Only modify for nueCC events
    if flavour_i == "nueCC":
        # --- 1. Electron Energy Shifts (e_ bins) ---
        for key_prefix, low, high in ENERGY_BINS_E:
            if low <= entry_electron_energy < high:
                shift = b_parameters[key_prefix]
                
                key_up = f"{key_prefix}_up"
                key_down = f"{key_prefix}_down"
                
                shifts_applied[key_up] = original_dens_sel + shift
                shifts_applied[key_down] = original_dens_sel - shift
                
                print(f"  > e_shift: {key_prefix}, Shift Value: {shift:.2f}")
                break
    # --- 2. Hadron Energy Shifts (p_ bins) - ONLY FOR numuCC and NC ---
    # Use elif to ensure this only runs if the event was NOT nueCC.
    elif flavour_i == "numuCC" or flavour_i == "NC":
        for key_prefix, low, high in ENERGY_BINS_P:
            print(flavour_i, entry_hadron_energy)
            if low <= entry_hadron_energy < high:
                shift = b_parameters[key_prefix]

                key_up = f"{key_prefix}_up"
                key_down = f"{key_prefix}_down"
                
                shifts_applied[key_up] = original_dens_sel + shift
                shifts_applied[key_down] = original_dens_sel - shift
                
                print(f" > p_shift: {key_prefix}, Shift Value: {shift:.2f}")
                break

    print(shifts_applied)
    for bin_name in BIN_NAMES:
        #print(bin_name) 
        # If this bin was calculated/modified for this event, it will be in shifts_applied.
        if bin_name in shifts_applied:
            
            # Check if the tree exists before trying to write to it
            if bin_name in branch_dens_sel:
                # Update dens_sel for the matching tree
                branch_dens_sel[bin_name]['dens_sel'][i_entry] = shifts_applied[bin_name]
                print(bin_name, i_entry, branch_dens_sel[bin_name]['dens_sel'][i_entry])
            else:
                print(f"WARNING: Missing tree {bin_name} in branch_dens_sel — skipping write.")
        
        # NOTE: If bin_name is NOT in shifts_applied, the dens_sel value remains 
        # the original value (because the DataFrame was initialized with the 
        # original dens_sel values, which is the necessary prerequisite).


    # Summary print (modified to use the temporary shift structure)
    summary_key = next(iter(shifts_applied)) if shifts_applied else "None"
    summary_shifted_up = shifts_applied.get(summary_key) if shifts_applied else None
    
    print("Summary (First Modified Bin):",
          f"Key: {summary_key}",
          f"Original: {original_dens_sel:.2f}",
          f"Shifted Up: {summary_shifted_up:.2f}" if summary_shifted_up is not None else "Shifted Up: N/A"
    )
    '''
    # Summary print
    print("Change:",
          matched_key,
          original_dens_sel,
          (branch_dens_sel[key_up]['dens_sel'][i_entry] if key_up else None),
          (branch_dens_sel[key_down]['dens_sel'][i_entry] if key_down else None),
          shift,
          original_dens_sel + shift,
          original_dens_sel - shift
    )'''

f_final = uproot.recreate(f"snd_0mu_summary_{year}.root")

f_final[f"snd_0mu_summary"]= {
        "dens_sel": np.array(branch_original["dens_sel"], dtype="float32"),
        "dens_sel2": np.array(branch_original["dens_sel2"], dtype="float32"),
        "pdg": np.array(branch_original["pdg"], dtype="int32"),
        "weight": np.array(branch_original["weight"], dtype="float32"),
        "oneMu": np.array(branch_original["oneMu"], dtype="int32"),
        "cc": np.array(branch_original["cc"], dtype="int32"),
        "Etrue": np.array(branch_original["Etrue"], dtype="float32"),
    }

# Loop over ALL systematic tree names found in your dictionary
for bin_name, data in branch_dens_sel.items():

    # Build the dict of branches to write
    tree_dict = {
        "dens_sel": np.array(data["dens_sel"], dtype="float32"),
        "dens_sel2": np.array(data["dens_sel2"], dtype="float32"),
        "pdg": np.array(data["pdg"], dtype="int32"),
        "weight": np.array(data["weight"], dtype="float32"),
        "oneMu": np.array(data["oneMu"], dtype="int32"),
        "cc": np.array(data["cc"], dtype="int32"),
        "Etrue": np.array(data["Etrue"], dtype="float32"),
    }

    # Write tree: name will match the dictionary key
    f_final[f"dens_sel_{bin_name}"] = tree_dict

    print(f"✔ Wrote tree: dens_sel_{bin_name}")

f_final.close()