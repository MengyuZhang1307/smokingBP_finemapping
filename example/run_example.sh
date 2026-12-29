#!/bin/bash
# Fine-map one locus (KCNK3, EAS, DBP): bash example/run_example.sh
set -euo pipefail
cd "$(dirname "$0")/.."
source config.sh
OUT=example/results
export L MAX_ITER MIN_N_RATIO OUT
mkdir -p "$OUT/logs"

Rscript scripts/03_build_manifest.R example/loci.tsv example/data "$OUT/manifest.tsv"
tail -n +2 "$OUT/manifest.tsv" | tr '\t' ' ' | xargs -P "$N_JOBS" -L 1 bash scripts/04_process_one_locus.sh
Rscript scripts/05_summarize_credible_sets.R "$OUT" "$OUT/manifest.tsv" "$P_SIG"
Rscript scripts/06_compare_credible_sets.R "$OUT/credible_sets.tsv" "$OUT/comparisons"
