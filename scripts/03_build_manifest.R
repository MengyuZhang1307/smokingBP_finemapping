## Build the manifest: one row per locus and analysis, with the LD panel and the summary statistics files.
## Usage: Rscript 03_build_manifest.R <loci.tsv> <meta_dir> <outfile.tsv>
suppressMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
loci <- fread(args[1]); META_DIR <- args[2]

SUB <- c(EUR = "CEU,TSI,FIN,GBR,IBS", EAS = "CHB,JPT,CHS,CDX,KHV",
         AFR = "YRI,LWK,GWD,MSL,ESN,ASW,ACB", AMR = "MXL,PUR,CLM,PEL", SAS = "GIH,PJL,BEB,STU,ITU")
SUB["ALL"] <- paste(SUB[c("EUR", "EAS", "AFR", "AMR", "SAS")], collapse = ",")

TRACKS <- data.table(
  Population = c("EA", "EAS", "META", "META", "EA"),
  Track      = c("EUR_single", "EAS_single", "CMA_ALL_LD", "CMA_EUR_LD", "UKB_EUR_single"),
  Panel      = c("EUR", "EAS", "ALL", "EUR", "EUR"),
  Meta       = c("EA", "EAS", "META", "META", "UKB"))

man <- merge(loci, TRACKS, by = "Population", allow.cartesian = TRUE, sort = FALSE)
man[, RegionID := paste0(Chr, "_", Start, "_", End)]
man[, TrackID := paste0(Track, ".", Trait, ".", RegionID)]
man[, Subpops := SUB[Panel]]
man[, meta_main := file.path(META_DIR, sprintf("%s.%s.CURSMK.COMBINED.M2_Main.STAGE01.txt.gz", Meta, Trait))]
man[, meta_gxe  := file.path(META_DIR, sprintf("%s.%s.CURSMK.COMBINED.M1_2df_MB.STAGE01.txt.gz", Meta, Trait))]

setcolorder(man, c("TrackID", "Track", "Panel", "Subpops", "RegionID", "Chr", "Start", "End", "meta_main", "meta_gxe"))
print(man[, .N, by = Track])
fwrite(man, args[3], sep = "\t", quote = FALSE)
