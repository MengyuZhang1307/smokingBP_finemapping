# Paths and settings used by run_pipeline.sh

LEADS=data/lead_variants.csv        # lead variants of the 2df joint test
META_DIR=data/meta                  # METAL output: <POP>.<TRAIT>.CURSMK.COMBINED.<MODEL>.STAGE01.txt.gz
UKB_CLEAN_DIR=data/ukb              # UK Biobank summary statistics after QC
OUT=results
N_JOBS=8                            # loci run at the same time

L=20                                # number of single effects
MAX_ITER=3000
MIN_N_RATIO=0.5                     # keep variants with N >= 50% of the largest N at the locus
P_SIG=5e-9

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 R_DATATABLE_NUM_THREADS=1
