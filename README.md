# SND@LHC hit-density analysis: test-beam chi-squared fit (step 1) and b-shift systematics (step 2)

This repository collects the steps of the analysis. **Step 1** (`event_tree_production/`, `chi_squared_simplex/`) fits the data–MC
difference of the SciFi hit density in the test beams. **Step 2** (`b_shift_systematics/`) uses the fitted shifts to correct the
neutrino MC and builds the systematic variations from their errors. The rest of this README describes step 1; step 2 has its own
README in `b_shift_systematics/`.

## Step 1: test-beam chi-squared fit (Simplex)

Data–MC comparison of the summed hit density in the SND@LHC SciFi, for the 2023 pion/muon and 2024 electron/pion
test beams, using the **adaptive hit-timing window** (clamp 2.0). For each beam energy the MC is shifted and scaled to
the data with a 4-parameter Minuit2 Simplex fit. The fitted (shifted) MC is then used as the nominal, and the
remaining data–MC difference is quantified with a constant `s`.

```
STEP 1  (test beam)
event-tree production          chi-squared fit (one run per energy)                      result
data + MC (sndsw files) ──►  Event trees (data, MC) ──► fit 2 shifts b + 2 scales (Simplex) ──► b, errors on b, scales, s, χ²/NDF
event_tree_production/       (ROOT files, tree "Event")      chi_squared_simplex/                          │
                                                                                                          ▼
STEP 2  (neutrino MC)                                                                          b and σ_b tables
neutrino MC, 2022 / 2024 ──► dens_sel + b(E)  ──► ± σ_b variations (24 trees) ──► per-year and combined 2022+2024 files
b_shift_systematics/          (nominal)           (systematics)
```

## Analysis steps in this repository

| Step | Folder | What it does |
|---|---|---|
| 1 | `event_tree_production/`, `chi_squared_simplex/` | Test-beam data–MC comparison: fits the shifts `b` and scales of the MC hit density (this README) |
| 2 | `b_shift_systematics/` | Applies the fitted `b` shift to the neutrino MC (nominal) and builds the ±σ_b systematic variations, per year and combined 2022+2024 (see `b_shift_systematics/README.md`) |

The `b` values in the results table below are the inputs of step 2.

## Repository layout

| Path | What it is |
|---|---|
| `event_tree_production/testbeam_density_hits_peaktiming_hadrons_adaptiveHitTiming.cpp` | Builds the hadron (pion/muon) event trees, data and MC, with adaptive hit timing |
| `event_tree_production/testbeam2024_electrons_W_adaptivetiming.cpp` | Builds the 2024 electron event trees (W walls), data and MC, with adaptive hit timing |
| `chi_squared_simplex/chi_squared_2023_pion_muon_adaptive_clamp2p0_direct_simplex.cpp` | 2023 pions + muons fit: `b_p`, `b_mu`, `pion_scale`, `muon_scale` |
| `chi_squared_simplex/chi_squared_2024_electron_pion_adaptive_clamp2p0_direct_simplex.cpp` | 2024 electrons + pions fit: `b_e`, `b_p`, `e_scale`, `p_scale` |
| `b_shift_systematics/` | Step 2: b-shift nominal and ±σ_b systematics on the neutrino MC (own README) |

## Requirements

- ROOT with Minuit2 (the fit macros create the minimizer with `ROOT::Math::Factory::CreateMinimizer("Minuit2", "Simplex")`).
- The event-tree production macros also need the SND@LHC software environment (`sndSciFiTools.h`, `TPython`) and
  access to the converted test-beam data and the simulation files on EOS.
- Run on lxplus, or anywhere with EOS mounted.

### Step 1a: Event-tree production

Both macros read the SciFi digi hits, filter them with a per-plane maximum clock cycle, and write a `TTree` named
`Event`.

- **Adaptive hit timing.** The upper edge of the hit-timing window is computed for each SciFi plane from the
  cross-talk ratio and a linear calibration, and is clamped to a fixed range (see `filterSciFiHitsWithMaxClockCycle`
  in the code for the exact bounds). `min_clock_cycle` and `max_clock_cycle` are the arguments below.
- **Arguments.**
  - hadrons: `testbeam_density_hits_peaktiming_hadrons_adaptiveHitTiming(energy = 100, min_clock_cycle = 0.5, max_clock_cycle = 1.8, flag_MC = false)`
  - electrons: `testbeam2024_electrons_W_adaptivetiming(energy = 300, min_clock_cycle = 0.5, max_clock_cycle = 1.8, flag_MC = false)`
  - `flag_MC = false` processes real data, `flag_MC = true` the simulation.
- **Tree content.** `event_number`, `max_density` (hit counts, station, `dens_hits_v`, `dens_hits_h`, `dens_hits`, ...)
  and `dens_hits_all_v` / `dens_hits_all_h` (density per station).
- **Paths.** Input data/MC locations and output file names are hard-coded in the macros (absolute paths under
  `/eos/...`). Edit them for your setup.

Example:

```bash
# data, 2023 hadrons at 300 GeV
root -l -b -q 'testbeam_density_hits_peaktiming_hadrons_adaptiveHitTiming.cpp(300, 0.5, 1.8, false)'
# the simulation
root -l -b -q 'testbeam_density_hits_peaktiming_hadrons_adaptiveHitTiming.cpp(300, 0.5, 1.8, true)'
```

### Step 1b: Chi-squared fits

The energy in GeV is the macro argument (default 300):

```bash
root -l -b -q 'chi_squared_2023_pion_muon_adaptive_clamp2p0_direct_simplex.cpp(180)'
root -l -b -q 'chi_squared_2024_electron_pion_adaptive_clamp2p0_direct_simplex.cpp(200)'
```

| Sample | Energies (GeV) |
|---|---|
| 2023 pions + muons | 100, 140, 180, 240, 300 |
| 2024 electrons + pions | 100, 150, 200, 250, 300 |

Run each energy from its own (scratch) folder. Plots and ROOT files are written to the current directory, and some
output names do not contain the energy, so runs would overwrite each other.

### Inputs

The input folder is set by `dir` near the top of each macro (absolute path, edit it for your setup):

- 2023: `dir/MC/` (pion MC and muon MC trees) and `dir/Data/`
- 2024: `dir/2mmRangeCut/Electrons/`, `dir/2mmRangeCut/Pions/` and `dir/Data/`

Every file holds a `TTree` named `Event`. The exact file names are built in `read_files_and_get_trees()`.

### What the macros do

1. Fill 40 bins from 0 to 40000 of the hit density `max_density.dens_hits_v` for data and the two MC components.
2. **Initial scale factors** (`scale_histograms`).
   - 2024: the pion MC is scaled to the data below a pion cut (13000 at 100 GeV, 15000 at 150 GeV, 20000 at 200, 250
     and 300 GeV). The electron MC is scaled to the remaining data.
   - 2023: the pion MC is scaled to the data outside bins 1–2. The muon MC is allowed only in the low-density bins 1–2.
3. **Step 1, fit at s = 0.** One 4-parameter Minuit2 Simplex over the two shifts `b` (the MC hit density is
   filled at `hit + b` for each component) and the two scale factors. Start values and limits:
   - first b: start 0, step 150, limits ±5000 (`b_p` in 2023, `b_e` in 2024)
   - second b: start 0, step 25, limits ±500 (`b_mu` in 2023, `b_p` in 2024)
   - scales: step 0.01, limits 0 to 1e6; tolerance 0.001, at most 100000 calls, error definition 1
4. **Step 2, s.** With `b` and the scales fixed, `s = |N_data − N_MC| / N_MC` in the bin of largest
   `|N_data − N_MC|`, considering only bins where both MC and data have at least 100 entries.
5. χ² is re-evaluated with `s` in the variance:

   χ² = Σᵢ (N_data,i − N_MC,i)² / (√N_MC,i + s·N_MC,i)²,   NDF = 36

   where `N_MC,i` is the shifted, scaled MC.
6. Parameter errors are taken from `Minimizer::Errors()`, with the covariance status printed. No Hesse call.

### Outputs (written to the current directory)

- `after_shape_optimization_<E>GeV_*.png`, `after_optimization_<E>GeV_*`: data and MC after the fit
- `nominal_vs_shifted_comparison_<E>GeV*.png`: nominal and shifted MC against data
- `final_comparison_with_errors_<E>GeV_*.root`: final comparison with the error band and the fit summary
- the log shows `[STEP 1]` and `[STEP 2]`: χ² and χ²/NDF at s = 0 and with s, plus the fitted parameters

## Results (direct Simplex, adaptive timing, clamp 2.0)

χ²/NDF with NDF = 36. First and second `b` are `b_p`, `b_mu` (2023) and `b_e`, `b_p` (2024).

| Sample | E (GeV) | 1st b | 2nd b | s | χ²/NDF (s = 0) | χ²/NDF (with s) |
|---|---|---|---|---|---|---|
| 2023 | 100 | 95.26 | −1.96 | 0.1633 | 10.78 | 1.64 |
| 2023 | 140 | −142.97 | 12.31 | 0.1260 | 4.35 | 0.57 |
| 2023 | 180 | −1349.03 | 35.92 | 0.0565 | 12.97 | 2.36 |
| 2023 | 240 | −1983.09 | −39.17 | 0.2783 | 13.28 | 0.33 |
| 2023 | 300 | −2682.63 | 204.01 | 0.1799 | 12.96 | 1.00 |
| 2024 | 100 | −337.29 | 11.72 | 0.2221 | 17.19 | 0.88 |
| 2024 | 150 | 0.00 | 0.00 | 0.1792 | 13.60 | 0.71 |
| 2024 | 200 | 0.00 | 0.00 | 0.1829 | 32.39 | 5.74 |
| 2024 | 250 | −498.67 | −263.91 | 0.3752 | 53.16 | 1.96 |
| 2024 | 300 | −717.51 | 57.91 | 0.3379 | 45.27 | 3.04 |

## Known limitations

- **The Simplex fits are not converged.** The reported edm is 1.1 to 141 (a converged fit would be of order 0.001),
  and χ² as a function of `b` is a staircase with many local minima. Scans of the fit function along each `b`
  (other parameters fixed) find a lower χ² than the Simplex result in 18 of the 20 cases.
- **The errors on `b` are unreliable.** `Minimizer::Errors()` after a Simplex run does not follow the χ² curvature,
  and the χ² has no clean Δχ² = 1 interval in `b`.
- **Electrons at 150 and 200 GeV** end at `b_e = b_p = 0`, which is the starting point.
- **The error band in the electron "final comparison" plot** uses `s` in the band formula
  (`√((N_shifted − N_base)² + s²)`), not `s·N_base`.
- Input and output paths are absolute and specific to one user area on EOS.
