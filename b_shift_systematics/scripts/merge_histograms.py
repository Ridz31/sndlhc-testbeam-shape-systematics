# Combined 2022+2024 MC histograms: h = h_2022 + h_2024 (the per-year histograms are already lumi-scaled by nueHitDensityHistograms_update.py).
import sys, ROOT
B = sys.argv[1]   # output directory containing <year>/ and combined/
LUMI = {"2022": 68.6, "2024": 102.03}
out = ROOT.TFile(f"{B}/combined/checkDataCuts_TEMP_2022_2024_2026update.root", "RECREATE")
first = True
for y in ("2022", "2024"):
    f = ROOT.TFile(f"{B}/{y}/checkDataCuts_TEMP_{y}_2026update.root")
    for k in f.GetListOfKeys():
        h = k.ReadObj()
        if not h.InheritsFrom("TH1"): continue
        if not k.GetName().endswith("_MC"): continue          # only the MC histograms are lumi-scaled and combined
        if first:
            out.cd(); h2 = h.Clone(); h2.SetDirectory(out)
        else:
            out.Get(k.GetName()).Add(h)
    first = False
    f.Close()
out.Write(); print(len(out.GetListOfKeys()), "histograms written"); out.Close()
