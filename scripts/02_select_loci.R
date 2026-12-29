## Select the loci to fine-map: per population, the top 50 loci by 2df joint P over the three traits,
## all novel loci, and all loci whose lead variant is not significant in the marginal test.
## Window: locus (or lead variant +/- 250 kb if the locus is > 500 kb) + 100 kb on each side.
## Usage: Rscript 02_select_loci.R <lead_variants.csv> <meta_dir> <outfile.tsv>
suppressMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
LEADS <- args[1]; META_DIR <- args[2]; OUT <- args[3]
TOP <- 50; MIN_VARS <- 2; MAXLOC <- 5e5; HALF <- 2.5e5; PAD <- 1e5; MARG_P <- 5e-8
MHC_CHR <- 6; MHC_START <- 25e6; MHC_END <- 36e6
POPS <- c("EA", "EAS", "META"); TRAITS <- c("SBP", "DBP", "PP")

## ---- leads ----
d <- fread(LEADS)
d <- d[Exposure == "CURSMK" & Sex == "COMBINED" & Test == "Joint2df" & Trait %in% TRAITS & Population %in% POPS]
d[, PJoint := as.numeric(PJoint)]
d[, c("Chr", "Pos") := lapply(tstrsplit(MarkerName, ":", fixed = TRUE, keep = 1:2), as.integer)]
num <- regmatches(d$locusCoordinates, gregexpr("[0-9]+", d$locusCoordinates))
d[, `:=`(locStart = as.numeric(vapply(num, function(x) if (length(x) >= 3) x[2] else NA_character_, "")),
         locEnd = as.numeric(vapply(num, function(x) if (length(x) >= 3) x[length(x)] else NA_character_, "")))]
d[, locusSize := as.numeric(locusSize)]
d[is.na(locusSize) & !is.na(locStart), locusSize := locEnd - locStart + 1]
d[, eligible := !is.na(locStart) & (as.numeric(locusNumVariants) >= MIN_VARS) %in% TRUE]
d[, Known := !(as.logical(Known.500kb) %in% FALSE)]
d[eligible == TRUE, `:=`(winStart = fifelse(locusSize <= MAXLOC, locStart, Pos - HALF),
                         winEnd = fifelse(locusSize <= MAXLOC, locEnd, Pos + HALF))]

## ---- rank by 2df joint P, extended MHC left out ----
d[, mhc := eligible & Chr == MHC_CHR & winStart - PAD <= MHC_END & winEnd + PAD >= MHC_START]
setorder(d, Population, PJoint)
d[eligible == TRUE & mhc == FALSE, rank := seq_len(.N), by = Population]

## ---- marginal P of the leads ----
for (p in POPS) for (t in TRAITS) {
  f <- file.path(META_DIR, sprintf("%s.%s.CURSMK.COMBINED.M2_Main.STAGE01.txt.gz", p, t))
  m <- fread(f, select = c("MarkerName", "Pvalue"))
  d[Population == p & Trait == t, Pmarg := as.numeric(m$Pvalue[match(MarkerName, m$MarkerName)])]
}
d[, marg_ns := eligible & !is.na(Pmarg) & Pmarg >= MARG_P]

## ---- top 50 + novel + marginal not significant ----
## novel leads without a locus of >= 2 variants: lead variant +/- 250 kb
d[eligible == FALSE & Known == FALSE, `:=`(winStart = Pos - HALF, winEnd = Pos + HALF)]
sel <- d[(eligible == TRUE & ((rank <= TOP) %in% TRUE | Known == FALSE | marg_ns == TRUE)) |
         (eligible == FALSE & Known == FALSE)]
sel[, `:=`(Start = pmax(1, winStart - PAD), End = winEnd + PAD)]
sel <- sel[!(Chr == MHC_CHR & Start <= MHC_END & End >= MHC_START)]

## ---- merge overlapping windows ----
setorder(sel, Population, Trait, Chr, Start)
sel[, grp := {
  g <- integer(.N); cur <- 0L; mx <- -Inf
  for (i in seq_len(.N)) { if (Start[i] > mx) cur <- cur + 1L; g[i] <- cur; mx <- max(mx, End[i]) }
  g
}, by = .(Population, Trait, Chr)]
fin <- sel[, .(Start = as.integer(min(Start)), End = as.integer(max(End)),
               LeadSNP = MarkerName[which.min(PJoint)], PJoint = min(PJoint),
               novel = any(Known == FALSE), marginal_ns = any(marg_ns)),
           by = .(Population, Trait, Chr, grp)][, grp := NULL][]

print(fin[, .N, by = .(Population, Trait)])
fwrite(fin, OUT, sep = "\t")
