#!/bin/bash
# Signed LD matrix of one region from the founders of the 1000 Genomes 30x phased genotypes (GRCh38).
# Usage: 04a_build_ld.sh <chr> <start> <end> <outprefix> <outdir> <subpopulations, comma separated>
set -euo pipefail
CHR=$1; START=$2; END=$3; OUTPREFIX=$4; OUTDIR=$5; SUBPOPS=$6
cd "$OUTDIR"

FTP=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp
VCF_URL="$FTP/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_chr${CHR}.filtered.shapeit2-duohmm-phased.vcf.gz"
wget -c -q "${VCF_URL}.tbi"
wget -c -q "$FTP/technical/working/20130606_sample_info/20130606_g1k.ped"

# region
bcftools view -r "chr${CHR}:${START}-${END}" "$VCF_URL" -Oz -o "${OUTPREFIX}_hg38.vcf.gz"

# founders of the selected subpopulations
awk -v pops="$SUBPOPS" 'BEGIN { n = split(pops, a, ","); for (i = 1; i <= n; i++) keep[a[i]] }
    ($7 in keep) && $3 == 0 && $4 == 0 { print $2 }' 20130606_g1k.ped | sort > founders.txt
comm -12 founders.txt <(bcftools query -l "${OUTPREFIX}_hg38.vcf.gz" | sort) > panel_samples.txt
echo ">>> LD panel: $(wc -l < panel_samples.txt) samples"
bcftools view -S panel_samples.txt "${OUTPREFIX}_hg38.vcf.gz" -Oz -o "${OUTPREFIX}_panel.vcf.gz"

# signed correlations
plink --vcf "${OUTPREFIX}_panel.vcf.gz" --make-bed --out "${OUTPREFIX}_panel" --silent
plink --bfile "${OUTPREFIX}_panel" --maf 0.001 --make-bed --out "${OUTPREFIX}_polymorphic" --silent
plink --bfile "${OUTPREFIX}_polymorphic" --r square gz --out "${OUTPREFIX}_signed_R" --silent
