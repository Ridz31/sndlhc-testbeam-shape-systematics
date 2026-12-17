# Step 2: b-shift systematics for the neutrino MC (νe observation analysis, hit density)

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

| Stage | Script | Output |
|---|---|---|
| 2a | `scripts/nueHitDensityHistograms_update.py <year>` (`SKIP_DATA=1` for MC only) | `snd_0mu_summaryTree_nu_<year>_2026update_withlumiscaling.root` (nominal), `snd_0mu_summary_nu_<year>_...root` (in-script variations), `checkDataCuts_TEMP_<year>_2026update.root` |
| 2b | `scripts/Cloning_Trees_2026update_berrors.py <year>` | `snd_0mu_summaryTree_nu_<year>_2026update_cloned.root` (nominal + 24 clones) |
| 2c | `scripts/Adding_Systematics_2026update_berrors.py <year>` | `snd_0mu_summary_<year>_2026update.root` (nominal + 24 variation trees) |
| 2d | `scripts/merge_nominal_lumiscaled.py <dir>`, `scripts/merge_histograms.py <dir>` | combined 2022+2024 nominal tree / histograms |
| 2e | 2b and 2c again, with `2022_2024` as the argument | `snd_0mu_summary_2022_2024_2026update.root` |
| – | `scripts/merge_data_summary_trees.py <dir>` | combined data summary tree (data: no systematics) |

## How to run

Edit `ALIBUILD_WORK_DIR` in `env_setup.sh` first (it must point at an sndsw build that provides `SndlhcGeo`).

**Everything (MC, both years, per-year and combined):**

```bash
cd b_shift_systematics
source env_setup.sh
./run_pipeline.sh /path/to/output          # about 10 minutes for the full MC; creates 2022/ 2024/ sys_2022/ sys_2024/ combined/ sys_2022_2024/
```

The final systematics files are `sys_2022/snd_0mu_summary_2022_2026update.root`, `sys_2024/snd_0mu_summary_2024_2026update.root`
and `sys_2022_2024/snd_0mu_summary_2022_2024_2026update.root` (nominal tree + 24 up/down trees each).
`run_pipeline.sh` runs the MC only; the data are produced separately (below).

**Quick test (1000 MC events, one year):**

```bash
mkdir -p /tmp/test2022 && cd /tmp/test2022
SKIP_DATA=1 MAX_EVENTS=1000 python3 /path/to/repo/b_shift_systematics/scripts/nueHitDensityHistograms_update.py 2022
```

**One year by hand (stages 2a to 2c):**

```bash
OUT=/path/to/output; S=/path/to/repo/b_shift_systematics/scripts; export SUMMARY_DIR=$OUT
mkdir -p $OUT/2022 $OUT/sys_2022
(cd $OUT/2022     && SKIP_DATA=1 python3 $S/nueHitDensityHistograms_update.py 2022)
(cd $OUT/sys_2022 && python3 $S/Cloning_Trees_2026update_berrors.py 2022 && python3 $S/Adding_Systematics_2026update_berrors.py 2022)
```

**Data (no systematics, per year, then combined):**

```bash
for y in 2022 2024; do mkdir -p $OUT/data/$y && (cd $OUT/data/$y && SKIP_MC=1 python3 $S/nueHitDensityHistograms_update.py $y); done
python3 $S/merge_data_summary_trees.py $OUT/data       # -> $OUT/data/snd_0mu_summary_data_2022_2024_2026update.root
```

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
