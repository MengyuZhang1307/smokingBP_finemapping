#!/bin/bash
# One row of the manifest: build the LD matrix if needed, then run SuSiE and SuSiEgxe.
# Usage: 04_process_one_locus.sh <TrackID> <Track> <Panel> <Subpops> <RegionID> <Chr> <Start> <End> <meta_main> <meta_gxe>
TRACKID=$1; PANEL=$3; SUBPOPS=$4; REGIONID=$5; CHR=$6; START=$7; END=$8; METAMAIN=$9; METAGXE=${10}
S=$(dirname "$0")
LD_OUTDIR=$OUT/ld/${PANEL}_${REGIONID}
LD=$LD_OUTDIR/${REGIONID}

{
# loci sharing the same panel and region wait for one build
mkdir -p "$LD_OUTDIR"
(
    flock -x 200
    [ -s "${LD}_signed_R.ld.gz" ] || bash "$S/04a_build_ld.sh" "$CHR" "$START" "$END" "$REGIONID" "$LD_OUTDIR" "$SUBPOPS"
) 200>"$LD_OUTDIR/.lock"

for METHOD in susie susiegxe; do
    [ $METHOD = susie ] && META=$METAMAIN || META=$METAGXE
    mkdir -p "$OUT/$METHOD/$TRACKID"
    Rscript "$S/04b_run_finemap.R" --method $METHOD --metadir "$META" \
        --LDdir "${LD}_signed_R.ld.gz" --bimdir "${LD}_polymorphic.bim" \
        --chr "$CHR" --start "$START" --end "$END" \
        --L "$L" --max_iter "$MAX_ITER" --min_n_ratio "$MIN_N_RATIO" \
        --outdir "$OUT/$METHOD/$TRACKID" || echo "WARNING: $METHOD failed for $TRACKID"
done
} > "$OUT/logs/$TRACKID.log" 2>&1

grep -H "WARNING: .* failed" "$OUT/logs/$TRACKID.log"
echo "finished $TRACKID"
