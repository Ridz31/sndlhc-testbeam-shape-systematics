# Combine the per-year nominal MC summary trees (2022 then 2024) into one tree. The weights are already scaled to each year's
# luminosity by nueHitDensityHistograms_update.py (LUMI = 68.6 / 102.03), so this is a plain concatenation.
import sys, uproot, numpy as np
B = sys.argv[1]
trees = [uproot.open(f"{B}/{y}/snd_0mu_summaryTree_nu_{y}_2026update_withlumiscaling.root")["snd_0mu_summaryTree"].arrays(library="np") for y in ("2022", "2024")]
with uproot.recreate(f"{B}/combined/snd_0mu_summaryTree_nu_2022_2024_2026update_withlumiscaling.root") as f:
    f["snd_0mu_summaryTree"] = {k: np.concatenate([t[k] for t in trees]) for k in trees[0]}
