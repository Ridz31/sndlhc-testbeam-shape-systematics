#!/bin/bash
# Full chain for the b-shift systematics. Usage: ./run_pipeline.sh <output_dir>
#   1. nueHitDensityHistograms_update.py : MC, nominal dens_sel includes the b shift, weights lumi-scaled (per year)
#   2. Cloning_Trees_2026update_berrors.py + Adding_Systematics_2026update_berrors.py : +/- sigma_b variations (per year)
#   3. combined 2022+2024: merge the lumi-scaled nominal trees/histograms, then step 2 again on the merged tree
# Requires the sndsw environment (see README) and sciFiTools.py / reweighting_function.py / Config_epos_*.yaml on PYTHONPATH
# or next to nueHitDensityHistograms_update.py.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)/scripts"
OUT="$(mkdir -p "$1" && cd "$1" && pwd)"
export SUMMARY_DIR="$OUT"
cd "$OUT"

for y in 2022 2024; do
  mkdir -p "$y" "sys_$y"
  (cd "$y"     && SKIP_DATA=1 python3 "$HERE/nueHitDensityHistograms_update.py" $y > log.txt 2>&1)
  (cd "sys_$y" && python3 "$HERE/Cloning_Trees_2026update_berrors.py" $y > clone.log 2>&1 \
               && python3 "$HERE/Adding_Systematics_2026update_berrors.py" $y > syst.log 2>&1)
done

mkdir -p combined sys_2022_2024
python3 "$HERE/merge_nominal_lumiscaled.py" "$OUT" > combined/merge_nominal.log 2>&1
python3 "$HERE/merge_histograms.py" "$OUT"         > combined/merge_hist.log 2>&1
(cd sys_2022_2024 && python3 "$HERE/Cloning_Trees_2026update_berrors.py" 2022_2024 > clone.log 2>&1 \
                  && python3 "$HERE/Adding_Systematics_2026update_berrors.py" 2022_2024 > syst.log 2>&1)
echo "done: $OUT"
