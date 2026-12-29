## Fine-map one locus with SuSiE (marginal effect) or SuSiEgxe (2df joint test).
## Writes fit.rds and matched_sumstats.tsv (variants used in the fit) to --outdir.
suppressMessages({library(optparse); library(data.table); library(susieR); library(SuSiEgxe)})

opt = parse_args(OptionParser(option_list = list(
  make_option("--method", type = "character", help = "susie or susiegxe"),
  make_option("--metadir", type = "character", help = "summary statistics file"),
  make_option("--LDdir", type = "character", help = "signed LD matrix (.ld.gz)"),
  make_option("--bimdir", type = "character", help = ".bim file of the LD matrix"),
  make_option("--chr", type = "integer"),
  make_option("--start", type = "integer"),
  make_option("--end", type = "integer"),
  make_option("--L", type = "integer", default = 20),
  make_option("--max_iter", type = "integer", default = 3000),
  make_option("--min_n_ratio", type = "double", default = 0.5),
  make_option("--outdir", type = "character"))))

## B = LD reference panel size
B = length(readLines(sub("\\.bim$", ".fam", opt$bimdir)))

## ---- summary statistics of the locus and LD matrix ----
data = fread(opt$metadir)
data[, c("CHR", "BP") := lapply(tstrsplit(MarkerName, ":", fixed = TRUE, keep = 1:2), as.numeric)]
data1 = data[CHR == opt$chr & BP >= opt$start & BP <= opt$end]

bim = fread(opt$bimdir, header = FALSE, col.names = c("bim_CHR", "SNP", "CM", "BP", "A1", "A2"))
R_full = as.matrix(read.table(gzfile(opt$LDdir)))
rownames(R_full) <- colnames(R_full) <- bim$SNP

## ---- match variants on position and both alleles ----
complement = function(a) chartr("ACGT", "TGCA", a)
is_palindromic = function(a, b) (a == "A" & b == "T") | (a == "T" & b == "A") |
                                 (a == "C" & b == "G") | (a == "G" & b == "C")

m = merge(as.data.frame(data1), as.data.frame(bim), by = "BP")
for (v in c("Allele1", "Allele2", "A1", "A2")) m[[v]] = toupper(m[[v]])
snv  = nchar(m$Allele1) == 1 & nchar(m$Allele2) == 1
same = m$Allele1 == m$A1 & m$Allele2 == m$A2
swap = m$Allele1 == m$A2 & m$Allele2 == m$A1
c1 = complement(m$Allele1); c2 = complement(m$Allele2)
try_strand = snv & !is_palindromic(m$Allele1, m$Allele2) & !same & !swap
m$flip = NA
m$flip[same | (try_strand & c1 == m$A1 & c2 == m$A2)] = FALSE
m$flip[swap | (try_strand & c1 == m$A2 & c2 == m$A1)] = TRUE
m = m[!is.na(m$flip), ]
amb = duplicated(m$MarkerName) | duplicated(m$MarkerName, fromLast = TRUE) |
      duplicated(m$SNP)        | duplicated(m$SNP, fromLast = TRUE)
summstats = m[!amb, ]
cat(">>> Variants in the locus:", nrow(data1), "| matched to the LD panel:", nrow(summstats), "\n")

## ---- variant filters ----
summstats = summstats[which(summstats$N >= opt$min_n_ratio * max(summstats$N, na.rm = TRUE)), ]
if (opt$method == "susiegxe") summstats = summstats[which(summstats$IntCov < 0), ]
cat(">>> Variants used:", nrow(summstats), "\n")

## ---- align the sign of LD to Allele1 ----
flip_vec = ifelse(summstats$flip, -1, 1)
R = R_full[summstats$SNP, summstats$SNP] * outer(flip_vec, flip_vec)
diag(R) = 1

## ---- fit ----
if (opt$method == "susie") {
  results = susie_rss(
    R = R,
    n = max(summstats$N),
    bhat = summstats$Effect,
    shat = summstats$StdErr,
    R_finite = B,
    estimate_residual_variance = FALSE,
    L = opt$L, max_iter = opt$max_iter, min_abs_corr = 0.5)
} else {
  results = susie_rss_gxe(
    R = R,
    bhat = summstats$Effect,
    bhat_gxe = summstats$IntEffect,
    shat = summstats$StdErr,
    shat_gxe = summstats$IntStdErr,
    covhat = summstats$IntCov,
    R_finite = B,
    estimate_residual_variance = FALSE,
    prior_variance = replicate(opt$L, matrix(c(10, -0.02, -0.02, 10), ncol = 2), simplify = FALSE),
    estimate_prior_variance = TRUE, estimate_prior_method = "EM",
    L = opt$L, max_iter = opt$max_iter, min_abs_corr = 0.5)
}

## PIPs from the effects that form a credible set
cs_idx = results$sets$cs_index
results$pip_cs = if (length(cs_idx) > 0) 1 - apply(1 - results$alpha[cs_idx, , drop = FALSE], 2, prod) else
  rep(0, ncol(results$alpha))

cat(">>> Converged:", results$converged, "| credible sets:", length(results$sets$cs), "\n")
saveRDS(results, file.path(opt$outdir, "fit.rds"))
fwrite(summstats, file.path(opt$outdir, "matched_sumstats.tsv"), sep = "\t")
