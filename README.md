# SND@LHC testbeam: chi-squared evaluation (Simplex)

Adaptive hit timing, clamp 2.0. Final scripts used for the shape-systematics analysis.

## Event-tree production (`event_tree_production/`)
- `testbeam_density_hits_peaktiming_hadrons_adaptiveHitTiming.cpp`: hadron (pion/muon) trees
- `testbeam2024_electrons_W_adaptivetiming.cpp`: 2024 electron trees (W walls)

Need the SND@LHC software environment (`sndSciFiTools.h`, `TPython`).

## Chi-squared fits (`chi_squared_simplex/`)
One 4-parameter Minuit2 Simplex fit per energy (shifts b and two scale factors), then s from the bin of
largest |data - MC| (bins with >= 100 entries) and the chi2 re-evaluated with variance (sqrt(N_MC) + s*N_MC)^2.

- `chi_squared_2023_pion_muon_adaptive_clamp2p0_direct_simplex.cpp`: 2023 pions + muons (b_p, b_mu); energies 100, 140, 180, 240, 300 GeV
- `chi_squared_2024_electron_pion_adaptive_clamp2p0_direct_simplex.cpp`: 2024 electrons + pions (b_e, b_p); energies 100, 150, 200, 250, 300 GeV

The energy in GeV is the macro argument (default 300):

```bash
root -l -b -q 'chi_squared_2024_electron_pion_adaptive_clamp2p0_direct_simplex.cpp(200)'
```

Run from a scratch folder: plots and ROOT files are written to the current directory. Input trees are read from the
absolute path set in `dir` near the top of each macro; edit it for your setup.
