## Pair the passing credible sets of two analyses one-to-one at each locus (largest total Jaccard index)
## and report Jaccard index and overlap coefficient of each pair.
## Usage: Rscript 06_compare_credible_sets.R <credible_sets.tsv> <outdir>
suppressMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
cs <- fread(args[1])[passed == TRUE]
outdir <- args[2]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
cs[, locus_key := paste(Chr, Start, End, Trait, sep = "_")]

comparisons <- fread(text = "
name,track_A,method_A,track_B,method_B
eas_susie_vs_susiegxe,EAS_single,SuSiE,EAS_single,SuSiEgxe
eur_susie_vs_susiegxe,EUR_single,SuSiE,EUR_single,SuSiEgxe
cma_all_ld_susie_vs_susiegxe,CMA_ALL_LD,SuSiE,CMA_ALL_LD,SuSiEgxe
cma_eur_ld_susie_vs_susiegxe,CMA_EUR_LD,SuSiE,CMA_EUR_LD,SuSiEgxe
eur_vs_ukb_susie,EUR_single,SuSiE,UKB_EUR_single,SuSiE
eur_vs_ukb_susiegxe,EUR_single,SuSiEgxe,UKB_EUR_single,SuSiEgxe
cma_all_vs_eur_ld_susie,CMA_ALL_LD,SuSiE,CMA_EUR_LD,SuSiE
cma_all_vs_eur_ld_susiegxe,CMA_ALL_LD,SuSiEgxe,CMA_EUR_LD,SuSiEgxe
")

jaccard_snps <- function(a, b) length(intersect(a, b)) / length(union(a, b))
overlap_coef <- function(a, b) length(intersect(a, b)) / min(length(a), length(b))

## optimal one-to-one assignment, NA = no partner; Hungarian algorithm if one side has more than 4 sets
best_assignment_large <- function(jac) {
  n_a <- nrow(jac); n_b <- ncol(jac); n <- max(n_a, n_b)
  cost <- matrix(0, n, n); cost[seq_len(n_a), seq_len(n_b)] <- -jac
  u <- numeric(n + 1); v <- numeric(n + 1)
  p <- integer(n + 1); way <- integer(n + 1)
  for (i in seq_len(n)) {
    p[1] <- i; j0 <- 1L
    minv <- rep(Inf, n + 1); used <- rep(FALSE, n + 1)
    repeat {
      used[j0] <- TRUE; i0 <- p[j0]
      free <- which(!used)
      cur <- cost[i0, free - 1L] - u[i0] - v[free]
      better <- cur < minv[free]
      minv[free[better]] <- cur[better]; way[free[better]] <- j0
      j1 <- free[which.min(minv[free])]; delta <- minv[j1]
      u[p[used]] <- u[p[used]] + delta; v[used] <- v[used] - delta
      minv[!used] <- minv[!used] - delta
      j0 <- j1
      if (p[j0] == 0L) break
    }
    while (j0 != 1L) { j1 <- way[j0]; p[j0] <- p[j1]; j0 <- j1 }
  }
  best <- rep(NA_integer_, n_a)
  for (j in seq_len(n_b)) if (p[j + 1] <= n_a && jac[p[j + 1], j] > 0) best[p[j + 1]] <- j
  best
}
best_assignment <- function(jac) {
  n_a <- nrow(jac); n_b <- ncol(jac)
  jac[is.na(jac)] <- 0
  if (n_a > 4 || n_b > 4) return(best_assignment_large(jac))
  best <- rep(NA_integer_, n_a); best_score <- -1
  cur <- rep(NA_integer_, n_a)
  recurse <- function(i, used, score) {
    if (i > n_a) {
      if (score > best_score + 1e-12) { best_score <<- score; best <<- cur }
      return(invisible())
    }
    cur[i] <<- NA_integer_
    recurse(i + 1, used, score)
    for (j in which(!used & jac[i, ] > 0)) {
      cur[i] <<- j
      u <- used; u[j] <- TRUE
      recurse(i + 1, u, score + jac[i, j])
    }
    cur[i] <<- NA_integer_
  }
  recurse(1, rep(FALSE, n_b), 0)
  best
}

compare <- function(A, B) {
  rbindlist(lapply(union(A$locus_key, B$locus_key), function(key) {
    a <- A[locus_key == key]; b <- B[locus_key == key]
    snps_a <- strsplit(a$CausalSNPs, ","); snps_b <- strsplit(b$CausalSNPs, ",")
    m <- rep(NA_integer_, nrow(a))
    if (nrow(a) > 0 && nrow(b) > 0) {
      jac <- matrix(0, nrow(a), nrow(b))
      for (i in seq_len(nrow(a))) for (j in seq_len(nrow(b))) jac[i, j] <- jaccard_snps(snps_a[[i]], snps_b[[j]])
      m <- best_assignment(jac)
    }
    i <- c(seq_len(nrow(a)), rep(NA_integer_, sum(!seq_len(nrow(b)) %in% m)))
    j <- c(m, setdiff(seq_len(nrow(b)), m))
    ok <- !is.na(i) & !is.na(j)
    data.table(
      locus_key = key, CS_id_A = a$CS_id[i], CS_id_B = b$CS_id[j],
      match_type = fifelse(ok, "matched", fifelse(is.na(j), "unmatched_A", "unmatched_B")),
      n_snps_A = a$n_causal_snps[i], n_snps_B = b$n_causal_snps[j],
      jaccard = mapply(function(x, y, k) if (k) jaccard_snps(snps_a[[x]], snps_b[[y]]) else NA_real_, i, j, ok),
      overlap_coefficient = mapply(function(x, y, k) if (k) overlap_coef(snps_a[[x]], snps_b[[y]]) else NA_real_, i, j, ok))
  }))
}

summary_table <- rbindlist(lapply(seq_len(nrow(comparisons)), function(k) {
  x <- comparisons[k]
  d <- compare(cs[Track == x$track_A & method == x$method_A], cs[Track == x$track_B & method == x$method_B])
  if (nrow(d) == 0) return(NULL)
  fwrite(d, file.path(outdir, paste0(x$name, ".tsv")), sep = "\t")
  d[, .(comparison = x$name, matched = sum(match_type == "matched"),
        unmatched_A = sum(match_type == "unmatched_A"), unmatched_B = sum(match_type == "unmatched_B"),
        jaccard_ge_0.5 = sum(jaccard >= 0.5, na.rm = TRUE), median_jaccard = median(jaccard, na.rm = TRUE))]
}))
fwrite(summary_table, file.path(outdir, "summary.tsv"), sep = "\t")
print(summary_table)
