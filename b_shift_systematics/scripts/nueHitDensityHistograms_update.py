import ROOT
import os
import sys
from array import array
import random
from pathlib import Path

import datetime

from tqdm import tqdm

import uproot

import numpy as np

from reweighting_function import FluxReweighter

LUMI = 1

# SCALE TOTAL HADRON CONTRIBUTION TO THIS NUMBER. THIS IS the 90% upper limit OBTAINED FROM muonDISlumiCalc.py)
N_HAD = 8.21

#BASE_FILTERED_DIR = Path("/eos/user/c/cvilela/SND_nue_analysis_May24/")
BASE_FILTERED_DIR = Path("/eos/experiment/sndlhc/users/ridz01/")

ch = ROOT.TChain("rawConv")

import SndlhcGeo

#snd_geo = SndlhcGeo.GeoInterface("/eos/experiment/sndlhc/convertedData/physics/2023/geofile_sndlhc_TI18_V4_2023.root")
#snd_geo = SndlhcGeo.GeoInterface("/eos/experiment/sndlhc/convertedData/physics/2023/geofile_sndlhc_TI18_V3_2023.root") # Get 8 events with this one
#snd_geo = SndlhcGeo.GeoInterface("/eos/experiment/sndlhc/convertedData/physics/2022/geofile_sndlhc_TI18_V4_2022.root")

#scifiDet = ROOT.gROOT.GetListOfGlobals().FindObject('Scifi')
#muFilterDet = ROOT.gROOT.GetListOfGlobals().FindObject('MuFilter')

from sciFiTools import *

#for this_run in (BASE_FILTERED_DIR / "data_2022_2023").glob("*/filtered_*.root"):
#/eos/experiment/sndlhc/users/ridz01/nue_22_23_data_updategeo_diffcut/
'''
for this_run in (BASE_FILTERED_DIR / "nue_22_23_data_updategeo_diffcut").glob("*/snd_event_filter_*.root"):
    #if(this_run)
    ch.Add(this_run.as_posix())

for this_run in (BASE_FILTERED_DIR / "nue_24_update").glob("*/snd_event_filter_*.root"):
    #if(this_run)
    print(f"Adding {this_run}")
    ch.Add(this_run.as_posix())
#/eos/experiment/sndlhc/users/ridz01/nue_2024_118.6fb-1/
'''
year = sys.argv[1] if len(sys.argv) > 1 else "2022"   # "2022" (down) or "2024" (up)
assert year in ("2022", "2024"), year

if year == "2022":
    LUMI = 68.6
    data_run_folder = "nue_2022_2023_final"
elif year == "2024":
    LUMI = 102.03
    data_run_folder = "nue_2024_118.6fb-1"

data_run_folder = os.environ.get("DATA_FOLDER", data_run_folder)   # override to run over another sample folder
for this_run in (BASE_FILTERED_DIR / data_run_folder).glob("*/snd_event_filter_*.root"):
    if this_run.parent.name.endswith("ignore"):
        continue
    print(f"Adding {this_run}")
    ch.Add(this_run.as_posix())

#ch.Add("/eos/experiment/sndlhc/users/ridz01/nue_2024_118.6fb-1/filtered_sample.root")
#ch.Add("/eos/experiment/sndlhc/users/ridz01/nue_24_update/filtered_sample.root")

# Flux (model) reweighting w(E) = fastsim(E)/DPMJET(E), derived separately for each LHC crossing-angle
# configuration and for each flavour: 2022 and 2023 -> downward, 2024 -> upward.
# Config_epos_<angle>_<flavour>.yaml hold the inputs/cuts/binning; the polynomial degree is chosen per (angle, flavour).
_HERE = Path(__file__).resolve().parent   # configs live next to this script, whatever the cwd is
REWEIGHT_ANGLE = {"2022": "downward", "2023": "downward", "2024": "upward"}
REWEIGHT_FLAVOUR = {12: "nue", 14: "numu"}                       # |pdg| -> flavour name used in the config file names
REWEIGHT_DEGREE = {("downward", 12): 3, ("downward", 14): 2,     # chosen from the chi2/ndf of the diagnostic fits
                   ("upward", 12): 2,   ("upward", 14): 2}
REWEIGHT_CONFIGS = {(angle_, pdg_): str(_HERE / f"Config_epos_{angle_}_{fl_}.yaml")
                    for angle_ in ("downward", "upward") for pdg_, fl_ in REWEIGHT_FLAVOUR.items()}
MAX_EVENTS = int(os.environ.get("MAX_EVENTS", "0"))   # 0 = all (set for quick tests)
SKIP_DATA = bool(os.environ.get("SKIP_DATA"))
SKIP_MC = bool(os.environ.get("SKIP_MC"))
N_MC_FILES=1000 # Number of MC files used for the MC plots. Each file is 15 fb-1, so 1000 files is 15000 fb-1.

chMC = ROOT.TChain("cbmsim")
#chMC.Add((BASE_FILTERED_DIR / "neutrino_MC_final"/ f"Nue_MCEB_filtered_nueFilter_{year}.root").as_posix())
#chMC.Add((BASE_FILTERED_DIR / "neutrino_MC_final"/ f"Nue_filtered_nueFilter_dig_{year}.root").as_posix())
#/eos/experiment/sndlhc/users/ridz01/neutrino_MC_final/filtered_sample_nueFilter_noMCEB
# 2026 update: merged nu12 + nu14 filtered samples of the new 2mmRangeCut production
MC_UPDATE_DIR = Path("/eos/user/r/ridz01/neutrinoMC/2026_updates_2022" if year == "2022" else "/eos/user/r/ridz01/neutrinoMC/2026_updates") / "filtered_sample"
for pdg_ in (12, 14):
    chMC.Add((MC_UPDATE_DIR / f"Merged_Neutrino_Sample_nu{pdg_}.root").as_posix())
chMC.Print()
chNeutral = ROOT.TChain("cbmsim")
#chNeutral.Add("/afs/cern.ch/work/c/cvilela/public/SND_Nov_2023/sndsw/analysis/scripts/neutron_kaon_nue_stage1_noprescale.root")

out_file = ROOT.TFile(f"checkDataCuts_TEMP_{year}_2026update.root", "RECREATE")

def generatorReweight(E, nu_pdg, crossing_angle):
    # Placeholder function for generator reweighting. For now, it just returns 1.
    # You can implement your actual reweighting logic here based on E, nu_pdg, and crossing_angle.
    # w = (1.505e-7)E^2+(-8.467-04)E+(1.294e+00) for abs(nu_pdg) == 12 and upward crossing angle
    # w = (5.134e-8)E^2+(-6.14e-04)E+(1.308e+00) for abs(nu_pdg) == 14 and downward crossing angle
#    w = 1
    if abs(nu_pdg) == 12 and crossing_angle > 0:
        #w = (1.505e-7)*E**2 + (-8.467e-4)*E + 1.294
        w = (-1.014e-10)*E**3+(6.271e-7)*E**2+(-1.483e-03)*E+(1.510e+00)
    elif abs(nu_pdg) == 12 and crossing_angle < 0:
        w = (-1.019e-9)*E**3+(3.488e-6)*E**2+(-3.333e-3)*E+(1.802e0)
    elif abs(nu_pdg) == 14 and crossing_angle > 0:
        w = (2.233e-10)*E**3+(-4.470e-7)*E**2+(-1.336e-4)*E+(1.284e0)
    elif abs(nu_pdg) == 14 and crossing_angle < 0:
        w = (5.134e-8)*E**2 + (-6.14e-4)*E + 1.308
    elif abs(nu_pdg) == 16:
        w = 1
    else:
        raise RuntimeError(f"generatorReweight function error. Unknown combination of neutrino flavour and crossing angle: {nu_pdg} {crossing_angle}")
    if w < 0:
        w = 0
    print(f"Applying reweighting for nu_pdg {nu_pdg} and crossing_angle {crossing_angle}: weight = {w}")
    return w

# Additive shift on the sum of hit densities, derived from the test-beam fits (b parameters), as a function of the
# outgoing lepton energy MCTrack[1] (GeV). Linear interpolation between the tabulated energies, held constant outside.
#  - nueCC            : electron table (2024 test beam), b_e
#  - NC and numuCC    : pion/muon table (2023 test beam), b_p
#  - nutauCC          : not shifted
SHIFT_ENERGIES_E = [100., 150., 200., 250., 300.]
B_ELECTRON = [-337.29, 0.00, 0.00, -498.67, -717.51]
SHIFT_ENERGIES_P = [100., 140., 180., 240., 300.]
B_PION = [95.26, -142.97, -1349.03, -1983.09, -2682.63]
APPLY_SHIFT = not os.environ.get("NO_DENS_SHIFT")

# Systematics: +/- the fit error on b, per energy bin (same bins / names / test-beam mapping as Adding_Systematics_2026update_berrors.py).
# Errors from the test-beam tables (Minuit2 Simplex Errors(); electrons 2024 -> e_ bins, pions/muons 2023 -> p_ bins).
# Each variation is dens_sel (nominal, already shifted by b) +/- sigma_b, applied only to events in that bin
# (nueCC -> e_ bins by electron energy; NC and numuCC -> p_ bins by MCTrack[1] energy; nutauCC never varied).
SIGMA_B_E = [("e_0_75", 0., 75., 26.01),       # no test point below 75 GeV: error of the 100 GeV point
             ("e_75_125", 75., 125., 26.01), ("e_125_175", 125., 175., 12.50), ("e_175_225", 175., 225., 18.06),
             ("e_225_275", 225., 275., 3.34), ("e_275_inf", 275., 1e6, 11.26)]
SIGMA_B_P = [("p_0_100", 0., 100., 9.31), ("p_100_140", 100., 140., 9.31), ("p_140_180", 140., 180., 24.06),
             ("p_180_240", 180., 240., 22.15), ("p_240_300", 240., 300., 56.22), ("p_300_inf", 300., 1e6, 50.00)]
SYS_NAMES = [f"{key}_{d}" for table in (SIGMA_B_E, SIGMA_B_P) for d in ("up", "down") for key, _, _, _ in table]

def densitySigma(E, i_flav):
    """(bin key, sigma_b) for this event, or (None, 0) if it is not varied."""
    table = SIGMA_B_E if i_flav == 1 else SIGMA_B_P if i_flav in (0, 2) else []
    for key, lo, hi, sig in table:
        if lo <= E < hi:
            return key, sig
    return None, 0.

def densityShift(E, i_flav):
    if i_flav == 1:
        return float(np.interp(E, SHIFT_ENERGIES_E, B_ELECTRON))
    if i_flav in (0, 2):
        return float(np.interp(E, SHIFT_ENERGIES_P, B_PION))
    return 0.

def makePlots(ch, name = "", isNuMC = False, isNeutralHad = False, output_tree = None, preselection = 1.):
    out_file.cd()   # the TChain loops move gDirectory to the last input file; make sure new histograms go to the output file
    n = [0]*5

    selected_list = []
    tdiff_list = []
    max_slope_list = []
    
    h_n_hits = []
    h_n_hits_sel = []
    h_hit_density = []
    h_hit_density_sel = []
    h_hit_density_sel_after_dens2 = []
    h_hit_density_sel_after_dens = []
    h_hit_density_sel_precut = []
    h_log_hit_density_sel = []
    h_hit_density2_sel_precut = []
    h_hit_density2_sel = []
    
    h_min_chi2 = []
    h_log_min_chi2 = []
    h_SciFiAngle = []
    h_SciFiAngle_v_chi2 = []
    h_SciFiAngle_h_chi2 = []
    
    h_theta = []
    h_theta_density = []

    # Variables for summary TTree
    if output_tree is not None:
        f_dens_sel = []
        f_dens_sel_nom = []
        f_sys = {name: [] for name in SYS_NAMES} if isNuMC else {}   # systematic variations of dens_sel (MC only)
        f_dens_sel2 = []
        f_weight = []
        f_pdg = []
        f_oneMu = []
        f_cc = []
        f_Etrue = []
    
    if isNuMC:
        flav_list = ["_NC", "_nueCC", "_numuCC", "_nuTauCC0mu", "_nuTauCC1mu"]
    else:
        flav_list = [""]

    for flav in flav_list:
        h_n_hits.append(ROOT.TH1D("n_hits"+flav+name, ";Number of in-time SciFi hits", 1000, 0, 5000))
        h_n_hits_sel.append(ROOT.TH1D("n_hits_sel"+flav+name, ";Number of in-time SciFi hits", 1000, 0, 5000))
        h_hit_density.append(ROOT.TH1D("hit_density"+flav+name, ";Sum of hit densities", 200, 0, 40000))
        h_hit_density_sel.append(ROOT.TH1D("hit_density_sel"+flav+name, ";Sum of hit densities", 200, 0, 40000))
        h_hit_density_sel_precut.append(ROOT.TH1D("hit_density_sel_precut"+flav+name, ";Sum of hit densities", 200, 0, 40000))
        h_hit_density_sel_after_dens2.append(ROOT.TH1D("hit_density_sel_after_dens2"+flav+name, ";Sum of hit densities", 200, 0, 40000))
        h_hit_density_sel_after_dens.append(ROOT.TH1D("hit_density_sel_after_dens"+flav+name, ";Sum of hit densities", 200, 0, 40000))
        h_log_hit_density_sel.append(ROOT.TH1D("log_hit_density_sel"+flav+name, ";log(Sum of hit densities)", 120, 0, 12))

        h_hit_density2_sel_precut.append(ROOT.TH1D("hit_density2_sel_precut"+flav+name, ";Sum of hit densities", 500, 0, 10000))
        h_hit_density2_sel.append(ROOT.TH1D("hit_density2_sel"+flav+name, ";Sum of hit densities", 500, 0, 10000))

        h_min_chi2.append(ROOT.TH1D("min_chi2"+flav+name, ";min chi2", 100, 0., 10000.))
        h_log_min_chi2.append(ROOT.TH1D("log_min_chi2"+flav+name, ";log(min chi2)", 120, 0., 12.))
        h_SciFiAngle.append(ROOT.TH2D("SciFiAngle"+flav+name, ";SciFiAngle v;SciFiAngle h", 100, -2.5, 2.5, 100, -2.5, 2.5))
        h_SciFiAngle_v_chi2.append(ROOT.TH2D("SciFiAngle_v_chi2"+flav+name, ";SciFiAngle v;chi2", 100, -2.5, 2.5, 150, 0., 150.))
        h_SciFiAngle_h_chi2.append(ROOT.TH2D("SciFiAngle_h_chi2"+flav+name, ";SciFiAngle h;chi2", 100, -2.5, 2.5, 150, 0., 150.))
            
        h_theta.append(ROOT.TH1D("theta"+flav+name, ";#theta", 100, 0, 1))
        h_theta_density.append(ROOT.TH2D("theta_density"+flav+name, ";#theta;Sum of hit densities", 100, 0, 1, 200, 0, 40000))

    if isNeutralHad:
        totWeight = 0

    if isNuMC:
        # fit the flux reweighting polynomial once (not once per event)
        flux_polys = {}
        n_floored = 0
        if os.environ.get("NO_FLUX_REWEIGHT"):
            print("NO_FLUX_REWEIGHT set: flux reweighting switched OFF (weight = lumi scaling only)")
        else:
            angle_ = REWEIGHT_ANGLE[year]
            for pdg_ in REWEIGHT_FLAVOUR:
                deg_ = REWEIGHT_DEGREE[(angle_, pdg_)]
                flux_polys[pdg_], chi2red_ = FluxReweighter(REWEIGHT_CONFIGS[(angle_, pdg_)]).fit(degree=deg_)
                print(f"Flux reweighting polynomial for {year} ({angle_}), |pdg|={pdg_} (degree {deg_}, chi2red={chi2red_:.3f}):\n{flux_polys[pdg_]}")

    prevYear = -1
    for i_event, event in tqdm(enumerate(ch)):
        if MAX_EVENTS and i_event >= MAX_EVENTS:
            break
        # Try to get rid of annoying messages

        for temp_hist_i in range(2):
            for temp_hist_j in range(5):
                temp_hist = ROOT.gDirectory.Get(f"hHitTime_{temp_hist_i}_{temp_hist_j}")
                if temp_hist:
                    temp_hist.Delete()
        
        print(f"Processing event {i_event}", end="\r")
        print("Run {}, event {}".format(event.EventHeader.GetRunId(), event.EventHeader.GetEventNumber()))
        if preselection < 1.:
            if random.random() > preselection:
                continue
            
        if not (isNuMC or isNeutralHad):
            currentYear = datetime.datetime.fromtimestamp(event.EventHeader.GetUTCtimestamp()).year

            print(f"CURRENT YEAR {currentYear}")
            
            if not prevYear == currentYear:
                print(f"Initializing geometry for year {currentYear}")
                prevYear = currentYear

                if currentYear == 2022:
                    geofile = "/eos/experiment/sndlhc/convertedData/physics/2022/geofile_sndlhc_TI18_V4_2022.root"
                elif currentYear == 2023:
                    geofile = "/eos/experiment/sndlhc/convertedData/physics/2023/geofile_sndlhc_TI18_V3_2023.root"
                elif currentYear == 2024:
                    geofile = "/eos/experiment/sndlhc/convertedData/physics/2024/geofile_sndlhc_TI18_V12_2024.root"
                else:
                    raise RunTimeError(f"Found a {currentYear} event, but only 2022 to 2024 geo files implemented.")

                snd_geo = SndlhcGeo.GeoInterface(geofile)
                scifiDet = ROOT.gROOT.GetListOfGlobals().FindObject('Scifi')
                print(scifiDet, scifiDet.GetUniqueID())
                muFilterDet = ROOT.gROOT.GetListOfGlobals().FindObject('MuFilter')  

            print(scifiDet, scifiDet.GetUniqueID())            
            scifiDet.InitEvent(event.EventHeader)
            muFilterDet.InitEvent(event.EventHeader)

        weight = 1

        if isNeutralHad:
            weight = event.per_invfb_weight*LUMI

        elif isNuMC:
            weight = LUMI/(N_MC_FILES*15.) # 15 because each file is 15 fb-1
            nu_poly = flux_polys.get(abs(event.MCTrack[0].GetPdgCode()))
            print(f"Event {i_event}: nu_pdg = {event.MCTrack[0].GetPdgCode()}, nu_poly = {nu_poly}")
            if nu_poly is not None:
                w_flux = nu_poly(event.MCTrack[0].GetEnergy())      # w(E) for this flavour, evaluated per event
                if w_flux < 0:                                      # the polynomial is only constrained inside the fit range
                    n_floored += 1
                    print(f"Event {i_event}: w(E={event.MCTrack[0].GetEnergy():.0f} GeV) = {w_flux:.3f} < 0, set to 0 (floored events so far: {n_floored})")
                    w_flux = 0.
                weight *= w_flux
                print(f"Event {i_event}: E = {event.MCTrack[0].GetEnergy()}, weight = {weight}")
            '''
            if year == "2022":
                crossing_angle = -1 # 2022 has downward crossing angle (-1)
            elif year == "2024":
                crossing_angle = +1 # 2024 has upward crossing angle (+1)

            model_weight = generatorReweight(event.MCTrack[0].GetEnergy(), event.MCTrack[0].GetPdgCode(), crossing_angle)
            weight *= model_weight
            '''
        weight /= preselection

        if isNeutralHad:
            totWeight += weight
        
        n[0] += 1
        passCuts = True

        selHits = selectHits(event, (isNuMC or isNeutralHad))

        slopev, slopeh, reducedchi2v, reducedchi2h, reducedchi2both = getSciFiAngle(selHits)

        i_flav = 0
        if isNuMC:
            if event.MCTrack[0].GetPdgCode() == event.MCTrack[1].GetPdgCode():
                i_flav = 0 #NC
            elif abs(event.MCTrack[1].GetPdgCode()) == 11:
                i_flav = 1 #nueCC
            elif abs(event.MCTrack[1].GetPdgCode()) == 13:
                i_flav = 2 #numuCC
            elif abs(event.MCTrack[1].GetPdgCode()) == 15:
                is1Mu = False
                for j_track in range(2, len(event.MCTrack)):
                    if event.MCTrack[j_track].GetMotherId() == 1 and abs(event.MCTrack[j_track].GetPdgCode()) == 13:
                        is1Mu = True
                        break
                if is1Mu:
                    i_flav = 4 #nutauCC1mu
                else:
                    i_flav = 3 #nutauCC0mu
        
        h_min_chi2[i_flav].Fill(min(reducedchi2v, reducedchi2h), weight)
        h_log_min_chi2[i_flav].Fill(ROOT.TMath.Log(min(reducedchi2v, reducedchi2h)), weight)
        dens_sel_nom, dens_sel2 = getSumDensity(selHits, return_2ndhighest = True)
        # dens_sel = shifted density (MC only, by outgoing lepton energy); dens_sel_nom = unshifted
        dens_sel = dens_sel_nom
        if isNuMC and APPLY_SHIFT:
            dens_sel = dens_sel_nom + densityShift(event.MCTrack[1].GetEnergy(), i_flav)
        h_hit_density_sel_precut[i_flav].Fill(dens_sel, weight)
        h_hit_density2_sel_precut[i_flav].Fill(dens_sel, weight)

        if output_tree is not None:
            f_dens_sel2.append(dens_sel2)
            f_dens_sel.append(dens_sel)
            f_dens_sel_nom.append(dens_sel_nom)
            if isNuMC:
                sys_key, sys_sigma = densitySigma(event.MCTrack[1].GetEnergy(), i_flav)
                for name in SYS_NAMES:
                    f_sys[name].append(dens_sel)
                if sys_key is not None:
                    f_sys[sys_key + "_up"][-1] = dens_sel + sys_sigma
                    f_sys[sys_key + "_down"][-1] = dens_sel - sys_sigma
            f_pdg.append(event.MCTrack[0].GetPdgCode() if (isNuMC or isNeutralHad) else 0)
            f_weight.append(weight)
            f_oneMu.append(is1Mu if (i_flav > 2) else False)
            f_cc.append(i_flav > 0)
            f_Etrue.append(event.MCTrack[0].GetEnergy() if (isNuMC or isNeutralHad) else 0)
        
        if dens_sel2 < 20:
            continue

        h_hit_density_sel_after_dens2[i_flav].Fill(dens_sel, weight)


        if dens_sel < 2000:
            continue

        h_hit_density_sel_after_dens[i_flav].Fill(dens_sel, weight)
        
        if not (isNuMC or isNeutralHad):
            selected_list.append("SELECTED {} {} {} {}".format(i_event, event.EventHeader.GetRunId(), event.EventHeader.GetEventNumber(), dens_sel))

        h_SciFiAngle[i_flav].Fill(slopev, slopeh, weight)
        h_SciFiAngle_v_chi2[i_flav].Fill(slopev, reducedchi2v, weight)
        h_SciFiAngle_h_chi2[i_flav].Fill(slopeh, reducedchi2h, weight)

        theta = (ROOT.TMath.ATan(slopev)**2 + ROOT.TMath.ATan(slopeh)**2)**0.5

        h_theta[i_flav].Fill(theta, weight)
        
        h_n_hits_sel[i_flav].Fill(len(selHits), weight)
    
        n_hits = 0
        for hit in event.Digi_ScifiHits:
            if hit.isValid():
                n_hits += 1
        h_n_hits[i_flav].Fill(n_hits, weight)
    
        dens = getSumDensity(event.Digi_ScifiHits)[0]
        h_hit_density[i_flav].Fill(dens, weight)
        

        h_hit_density_sel[i_flav].Fill(dens_sel, weight)
        h_hit_density2_sel[i_flav].Fill(dens_sel2, weight)

        h_log_hit_density_sel[i_flav].Fill(ROOT.TMath.Log(dens_sel), weight)

        h_theta_density[i_flav].Fill(theta, dens_sel, weight)

        try:
            tdiff_list.append(tdiff(selHits, event.Digi_MuFilterHits, (isNuMC or isNeutralHad)))
        except ZeroDivisionError:
            tdiff_list.append(-999)
        max_slope_list.append(max(abs(slopev), abs(slopeh)))
        
    for i_sel, sel in enumerate(selected_list):
        print(sel, tdiff_list[i_sel], max_slope_list[i_sel])

    if isNeutralHad:
        for i_hist in (h_n_hits, h_n_hits_sel, h_hit_density, h_hit_density_sel, h_SciFiAngle, h_SciFiAngle_v_chi2, h_SciFiAngle_h_chi2, h_theta, h_theta_density, h_min_chi2, h_log_hit_density_sel, h_log_min_chi2, h_hit_density_sel_precut, h_hit_density2_sel, h_hit_density2_sel_precut, h_hit_density_sel_after_dens2, h_hit_density_sel_after_dens):
            for j_hist in i_hist:
                j_hist.Scale(N_HAD/totWeight)
        if output_tree is not None:
            f_weight = np.divide(f_weight, totWeight/N_HAD)

    if output_tree is not None:
        f = uproot.recreate("snd_0mu_summaryTree_{}.root".format(output_tree))
        f["snd_0mu_summaryTree"] = {"dens_sel2": f_dens_sel2,
                                    "dens_sel": f_dens_sel,
                                    "dens_sel_nom": f_dens_sel_nom,
                                    "pdg": f_pdg,
                                    "weight": f_weight,
                                    "oneMu": f_oneMu,
                                    "cc": f_cc,
                                    "Etrue": f_Etrue}
        f.close()

        if isNuMC:
            # Same layout as the old Adding_Systematics output: nominal tree + one tree per variation (dens_sel_<bin>_<up|down>)
            def _branches(dens):
                return {"dens_sel": np.array(dens, dtype="float32"),
                        "dens_sel2": np.array(f_dens_sel2, dtype="float32"),
                        "pdg": np.array(f_pdg, dtype="int32"),
                        "weight": np.array(f_weight, dtype="float32"),
                        "oneMu": np.array(f_oneMu, dtype="int32"),
                        "cc": np.array(f_cc, dtype="int32"),
                        "Etrue": np.array(f_Etrue, dtype="float32")}
            f_sysout = uproot.recreate("snd_0mu_summary_{}.root".format(output_tree))
            f_sysout["snd_0mu_summary"] = _branches(f_dens_sel)
            for name in SYS_NAMES:
                f_sysout[f"dens_sel_{name}"] = _branches(f_sys[name])
            f_sysout.close()
            
    return (h_n_hits, h_n_hits_sel, h_hit_density, h_hit_density_sel, h_SciFiAngle, h_SciFiAngle_v_chi2, h_SciFiAngle_h_chi2, h_theta, h_theta_density, h_min_chi2, h_log_hit_density_sel, h_log_min_chi2, h_hit_density_sel_precut, h_hit_density2_sel, h_hit_density2_sel_precut, h_hit_density_sel_after_dens2, h_hit_density_sel_after_dens)

if not SKIP_DATA:
    plots_data  = makePlots(ch, output_tree = f"data_{year}_full_2026update")
if SKIP_DATA:
    # the data loop normally loads the geometry that sciFiTools needs; load it here for MC-only runs
    snd_geo = SndlhcGeo.GeoInterface({"2022": "/eos/experiment/sndlhc/convertedData/physics/2022/geofile_sndlhc_TI18_V4_2022.root",
                                      "2024": "/eos/experiment/sndlhc/convertedData/physics/2024/geofile_sndlhc_TI18_V12_2024.root"}[year])
if not SKIP_MC:
    plots_MC = makePlots(chMC, isNuMC = True, name = "_MC", output_tree = f"nu_{year}_2026update_withlumiscaling")
#plots_hadMC = makePlots(chNeutral, isNeutralHad = True, name = "_hadMC", preselection = 1.0, output_tree = "hadron")

def drawDataMC(data, MC):
    c.append(ROOT.TCanvas())
    c[-1].Divide(2, 1)
    c[-1].cd(1)
    data.Draw("COLZ")
    ROOT.gPad.Update()
    c[-1].cd(2)
    MC.Draw("COLZ")
    ROOT.gPad.Update()

#drawDataMC(h_SciFiAngle, h_SciFiAngle_MC)
#drawDataMC(h_SciFiAngle_v_chi2, h_SciFiAngle_v_chi2_MC)
#drawDataMC(h_SciFiAngle_h_chi2, h_SciFiAngle_v_chi2_MC)
#
#c.append(ROOT.TCanvas())
#h_n_hits.Draw("PE")
#if N_MC_FILES:
#    h_n_hits_MC.SetLineColor(ROOT.kRed)
#    h_n_hits_MC.Draw("SAME")
#    h_n_hits_sel_MC.SetLineColor(ROOT.kRed+2)
#    h_n_hits_sel_MC.Draw("SAME")
#ROOT.gPad.Update()
#
#c.append(ROOT.TCanvas())
#h_hit_density.Draw("PE")
#if N_MC_FILES:
#    h_hit_density_MC.SetLineColor(ROOT.kRed)
#    h_hit_density_MC.Draw("SAME")
#    h_hit_density_sel_MC.SetLineColor(ROOT.kRed+2)
#    h_hit_density_sel_MC.Draw("SAME")
#ROOT.gPad.Update()
#
#c.append(ROOT.TCanvas())
#h_theta.Draw("PE")
#if N_MC_FILES:
#    h_theta_MC.SetLineColor(ROOT.kRed)
#    h_theta_MC.Draw("SAME")
#ROOT.gPad.Update()
#
#c.append(ROOT.TCanvas())
#h_min_chi2.Draw("PE")
#if N_MC_FILES:
#    h_min_chi2_MC.SetLineColor(ROOT.kRed)
#    h_min_chi2_MC.Draw("SAME")
#ROOT.gPad.Update()
#
#for h in h_summary:
#    h.Write()
out_file.Write()
out_file.Close()

#input()
