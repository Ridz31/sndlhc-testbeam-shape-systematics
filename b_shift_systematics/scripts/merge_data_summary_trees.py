# Merge the per-year data summary trees (2022 then 2024) into one file, in the same format as the MC snd_0mu_summary tree.
import sys, uproot, numpy as np
B = sys.argv[1]   # directory containing <year>/snd_0mu_summaryTree_data_<year>_full_2026update.root
trees = [uproot.open(f"{B}/{y}/snd_0mu_summaryTree_data_{y}_full_2026update.root")["snd_0mu_summaryTree"].arrays(library="np") for y in ("2022", "2024")]
m = {k: np.concatenate([t[k] for t in trees]) for k in trees[0]}
print({k: len(v) for k, v in m.items()})
with uproot.recreate(f"{B}/snd_0mu_summary_data_2022_2024_2026update.root") as f:
    f["snd_0mu_summary"] = {
        "dens_sel": m["dens_sel"].astype("float32"), "dens_sel2": m["dens_sel2"].astype("float32"),
        "pdg": m["pdg"].astype("int32"), "weight": m["weight"].astype("float32"),
        "oneMu": m["oneMu"].astype("int32"), "cc": m["cc"].astype("int32"), "Etrue": m["Etrue"].astype("float32"),
    }
