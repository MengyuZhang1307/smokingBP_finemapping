#!/bin/bash
# Run the whole fine-mapping pipeline: bash run_pipeline.sh
set -euo pipefail
cd "$(dirname "$0")"
source config.sh
export L MAX_ITER MIN_N_RATIO OUT
mkdir -p "$OUT/logs"

# 1. UK Biobank summary statistics in the format of the meta-analysis files
for TRAIT in SBP DBP PP; do
    Rscript scripts/01_prep_ukb.R "$UKB_CLEAN_DIR" "$TRAIT" "$META_DIR"
done

# 2. Loci to fine-map
Rscript scripts/02_select_loci.R "$LEADS" "$META_DIR" "$OUT/loci.tsv"

# 3. One row per locus and analysis (population x LD panel)
Rscript scripts/03_build_manifest.R "$OUT/loci.tsv" "$META_DIR" "$OUT/manifest.tsv"

# 4. LD matrix, SuSiE and SuSiEgxe for every row of the manifest
tail -n +2 "$OUT/manifest.tsv" | tr '\t' ' ' | xargs -P "$N_JOBS" -L 1 bash scripts/04_process_one_locus.sh

# 5. Credible sets
Rscript scripts/05_summarize_credible_sets.R "$OUT" "$OUT/manifest.tsv" "$P_SIG"

# 6. Comparisons of credible sets
Rscript scripts/06_compare_credible_sets.R "$OUT/credible_sets.tsv" "$OUT/comparisons"
