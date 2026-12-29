## Convert the UK Biobank summary statistics to the format of the meta-analysis files.
## Usage: Rscript 01_prep_ukb.R <clean_dir> <trait> <outdir>
suppressMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
clean_dir <- args[1]
trait     <- args[2]
outdir    <- args[3]

d <- fread(file.path(clean_dir, paste0("CLEANED.UKB.EA.", trait, ".CURSMK.COMBINED.txt.gz")))
d[, MarkerName := paste0(CHR, ":", POS, ":", EFFECT_ALLELE, "_", NON_EFFECT_ALLELE)]

## marginal genetic effect
m2 <- d[, .(MarkerName, Allele1 = EFFECT_ALLELE, Allele2 = NON_EFFECT_ALLELE,
            Effect = BETA_SNP_M2, StdErr = SE_SNP_M2, Pvalue = P_SNP_M2, N)]
fwrite(m2, file.path(outdir, paste0("UKB.", trait, ".CURSMK.COMBINED.M2_Main.STAGE01.txt.gz")), sep = "\t")

## 2df joint test
m1 <- d[, .(MarkerName, Allele1 = EFFECT_ALLELE, Allele2 = NON_EFFECT_ALLELE,
            Effect = BETA_SNP_M1, StdErr = SE_SNP_M1_MB, Pvalue = P_JOINT_MB,
            IntEffect = BETA_INT, IntStdErr = SE_INT_MB, IntCov = COV_SNP_INT_MB, N)]
fwrite(m1, file.path(outdir, paste0("UKB.", trait, ".CURSMK.COMBINED.M1_2df_MB.STAGE01.txt.gz")), sep = "\t")
