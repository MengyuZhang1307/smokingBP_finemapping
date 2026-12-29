## One row per 95% credible set of all fits.
## Passing sets: fit converged, log10BF >= 2, and at least one genome-wide significant variant.
## Usage: Rscript 05_summarize_credible_sets.R <results_dir> <manifest.tsv> <p_threshold>
suppressMessages(library(data.table))
suppressMessages(library(susieR))

args <- commandArgs(trailingOnly = TRUE)
base_dir      <- args[1]
manifest      <- fread(args[2])
sig_threshold <- as.numeric(args[3])

summarize_one <- function(rds_path, method) {
  results <- readRDS(rds_path)
  class(results) <- unique(c("susie", class(results)))
  cs_table <- summary(results)$cs
  if (is.null(cs_table) || nrow(cs_table) == 0) return(NULL)

  track_id <- basename(dirname(rds_path))
  ss <- fread(file.path(dirname(rds_path), "matched_sumstats.tsv"), select = c("SNP", "Pvalue"))

  rbindlist(lapply(seq_len(nrow(cs_table)), function(i) {
    cs_idx <- results$sets$cs[[paste0("L", cs_table$cs[i])]]
    cs_idx <- cs_idx[order(results$pip_cs[cs_idx], decreasing = TRUE)]
    bp <- as.numeric(tstrsplit(ss$SNP[cs_idx], ":", fixed = TRUE, keep = 2)[[1]])
    data.table(
      method        = method,
      TrackID       = track_id,
      CS_id         = paste0("L", cs_table$cs[i]),
      cs_log10bf    = cs_table$cs_log10bf[i],
      cs_avg_r2     = cs_table$cs_avg_r2[i],
      CausalSNPs    = paste(ss$SNP[cs_idx], collapse = ","),
      PIP           = paste(round(results$pip_cs[cs_idx], 6), collapse = ","),
      CSsize        = max(bp) - min(bp) + 1,
      n_causal_snps = length(cs_idx),
      min_P         = min(ss$Pvalue[cs_idx], na.rm = TRUE),
      converged     = isTRUE(results$converged))
  }))
}

all_results <- rbindlist(lapply(c(SuSiE = "susie", SuSiEgxe = "susiegxe"), function(m) {
  files <- list.files(file.path(base_dir, m), pattern = "fit\\.rds$", recursive = TRUE, full.names = TRUE)
  rbindlist(lapply(files, summarize_one, method = c(susie = "SuSiE", susiegxe = "SuSiEgxe")[[m]]))
}))
all_results[, passed := converged & cs_log10bf >= 2 & min_P < sig_threshold]

out <- merge(manifest[, .(TrackID, Track, Population, Panel, Trait, Chr, Start, End, LeadSNP, PJoint)],
             all_results, by = "TrackID")
setorder(out, method, Track, Trait, Chr, Start, -cs_log10bf)
fwrite(out, file.path(base_dir, "credible_sets.tsv"), sep = "\t")

print(out[passed == TRUE, .(credible_sets = .N, loci = uniqueN(TrackID)), by = .(method, Track)])
