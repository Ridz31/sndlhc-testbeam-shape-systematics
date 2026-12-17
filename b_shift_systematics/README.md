# Step 2: b-shift systematics for the νe observation analysis (hit density)

Input from step 1 (`../chi_squared_simplex`): the fitted shifts `b_e` (2024 electrons) and `b_p` (2023 pions/muons) and their errors,
see the results table in the top-level README. The errors on `b` are flagged there as unreliable (Simplex, not converged), so the
±σ_b variations below inherit that limitation.

Applies the test-beam-derived shift on the SciFi summed hit density (`dens_sel`) to the neutrino MC, and builds the
systematic variations from the error on the shift parameter `b`. Done per year (2022, 2024) and combined (2022+2024).

## Method

* **Nominal:** `dens_sel = dens_sel_nom + b(E)`, where `E = MCTrack[1].GetEnergy()` (outgoing lepton) and `b(E)` is linearly
  interpolated between the test-beam points, constant outside them.
  * νe CC: `b_e` (electron test beam, 2024) at 100, 150, 200, 250, 300 GeV: -337.29, 0, 0, -498.67, -717.51
  * NC and νμ CC: `b_p` (pion/muon test beam, 2023) at 100, 140, 180, 240, 300 GeV: 95.26, -142.97, -1349.03, -1983.09, -2682.63
  * ντ CC: not shifted. Data: not shifted.
* **Systematics:** `dens_sel ± σ_b` for events in each energy bin (σ_b = fit error on b), 24 trees
  (`e_*`/`p_*` bins × up/down). The σ table is `b_parameters` in `scripts/Adding_Systematics_2026update_berrors.py`
  (and mirrored in `SIGMA_B_E`/`SIGMA_B_P` in `nueHitDensityHistograms_update.py`, which also writes the variation trees itself).
  The test-beam fit errors come from a Minuit2 Simplex fit and are flagged there as not reliable.
* **Luminosity:** the histogram script scales weights to each year's luminosity (2022: 68.6 fb⁻¹, 2024: 102.03 fb⁻¹) with
  `weight = LUMI / (N_MC_FILES × 15)`, i.e. it assumes 1000 MC files of 15 fb⁻¹ each (15000 fb⁻¹). The combined files are plain
  concatenations of the already scaled per-year files.

## Pipeline

| Step | Script | Output |
|---|---|---|
| 1 | `scripts/nueHitDensityHistograms_update.py <year>` (`SKIP_DATA=1` for MC only) | `snd_0mu_summaryTree_nu_<year>_2026update_withlumiscaling.root` (nominal), `snd_0mu_summary_nu_<year>_...root` (in-script variations), `checkDataCuts_TEMP_<year>_2026update.root` |
| 2 | `scripts/Cloning_Trees_2026update_berrors.py <year>` | `snd_0mu_summaryTree_nu_<year>_2026update_cloned.root` (nominal + 24 clones) |
| 3 | `scripts/Adding_Systematics_2026update_berrors.py <year>` | `snd_0mu_summary_<year>_2026update.root` (nominal + 24 variation trees) |
| 4 | `scripts/merge_nominal_lumiscaled.py`, `scripts/merge_histograms.py` | combined nominal tree / histograms |
| 5 | steps 2-3 with `2022_2024` | `snd_0mu_summary_2022_2024_2026update.root` |
| – | `scripts/merge_data_summary_trees.py <dir>` | combined data summary tree (data: no systematics) |

Run everything (from this folder): `source env_setup.sh && ./run_pipeline.sh <output_dir>`.

## Requirements / not included

* SND@LHC software (`SndlhcGeo`, ROOT) – see `env_setup.sh`; Python packages `uproot`, `numpy`, `pandas`, `tqdm`.
* Not in this repo, expected next to the scripts: `sciFiTools.py`, `reweighting_function.py`, `Config_epos_{downward,upward}_{nue,numu}.yaml`.
* Input data/MC paths are hard-coded at the top of `nueHitDensityHistograms_update.py` (EOS locations); adjust them for your setup.

## Environment variables (histogram script)

`SKIP_DATA`, `SKIP_MC`, `MAX_EVENTS` (quick tests), `NO_DENS_SHIFT` (switch the b shift off), `NO_FLUX_REWEIGHT`, `DATA_FOLDER`.

## Known caveats

* In-script variations and `Adding_Systematics` agree except for `p_0_100`: events that `Adding_Systematics` labels `None`
  (NC-like, `MCTrack[1]` not an e/μ) are varied by the histogram script (treated as NC) but skipped by `Adding_Systematics`.
  The final systematics files come from `Adding_Systematics`.
* The p-bin ↔ test-point mapping of σ_b is shifted by one bin relative to the nominal-b table (e.g. `p_100_140` uses the 100 GeV error).
