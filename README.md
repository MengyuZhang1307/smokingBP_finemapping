# Fine-mapping of gene-smoking interaction loci for blood pressure

Fine-mapping pipeline for the CHARGE Gene-Lifestyle Interactions meta-analyses of smoking and blood pressure (SBP, DBP, PP; current smoking; sexes combined). Each locus is fine-mapped with [SuSiEgxe](https://github.com/MengyuZhang1307/SuSiEgxe) (2df joint test) and [susieR](https://github.com/stephenslab/susieR) (marginal genetic effect).

## Scripts

| Script | What it does |
|---|---|
| `config.sh` | Paths and settings |
| `run_pipeline.sh` | Runs all steps in order |
| `scripts/01_prep_ukb.R` | Converts the UK Biobank summary statistics to the format of the meta-analysis files |
| `scripts/02_select_loci.R` | Selects the loci and the fine-mapping windows |
| `scripts/03_build_manifest.R` | Lists every locus and analysis with its LD panel and summary statistics |
| `scripts/04_process_one_locus.sh` | Runs 04a and 04b for one locus |
| `scripts/04a_build_ld.sh` | Builds the signed LD matrix from 1000 Genomes |
| `scripts/04b_run_finemap.R` | Fits SuSiE or SuSiEgxe |
| `scripts/05_summarize_credible_sets.R` | Collects the credible sets and applies the quality control |
| `scripts/06_compare_credible_sets.R` | Compares credible sets between methods, LD panels, and data sets |

## Analyses

| Track | Summary statistics | LD panel (1000 Genomes founders) |
|---|---|---|
| `EUR_single` | EUR meta-analysis | EUR (n = 525) |
| `EAS_single` | EAS meta-analysis | EAS (n = 512) |
| `CMA_ALL_LD` | Cross-population meta-analysis (CPMA) | all five superpopulations (n = 2,590) |
| `CMA_EUR_LD` | Cross-population meta-analysis (CPMA) | EUR |
| `UKB_EUR_single` | UK Biobank only, at the EUR loci | EUR |

The LD panels use the 1000 Genomes 30x phased genotypes (3,202 samples, GRCh38). Individuals with a parent in the pedigree file and variants with a minor allele frequency below 0.001 are removed. The files are downloaded by `04a_build_ld.sh`.

## Requirements

Linux with `bash`, `flock`, `wget`, `bcftools`, and `plink` 1.9, and R (>= 4.2) with:

```r
install.packages(c("data.table", "R.utils", "optparse", "remotes"))
remotes::install_github("stephenslab/susieR")                       # >= 2.0.0
remotes::install_github("MengyuZhang1307/SuSiEgxe", ref = "v0.2.1")
```

## Input

All positions are GRCh38. In file names, populations are `EA` (EUR), `EAS`, and `META` (CPMA).

- `data/lead_variants.csv`: one row per lead variant, with columns `Population`, `Trait`, `Exposure`, `Sex`, `Test`, `MarkerName`, `PJoint`, `locusNumVariants`, `locusCoordinates`, `locusSize`, and `Known.500kb`.
- `data/meta/<POP>.<TRAIT>.CURSMK.COMBINED.M2_Main.STAGE01.txt.gz`: METAL results of the marginal effect, with columns `MarkerName` (chr:pos:A1_A2), `Allele1`, `Allele2`, `Effect`, `StdErr`, `Pvalue`, and `N`.
- `data/meta/<POP>.<TRAIT>.CURSMK.COMBINED.M1_2df_MB.STAGE01.txt.gz`: METAL results of the 2df joint test, with the same columns plus `IntEffect`, `IntStdErr`, and `IntCov`.
- `data/ukb/CLEANED.UKB.EA.<TRAIT>.CURSMK.COMBINED.txt.gz`: UK Biobank summary statistics after quality control.

## Run

```bash
bash run_pipeline.sh
```

## Example

`example/` holds the summary statistics of one locus (*KCNK3*, EAS, DBP; chr2:26,581,997-26,810,019). The LD matrix is built from 1000 Genomes.

```bash
bash example/run_example.sh
```

The credible sets are written to `example/results/credible_sets.tsv` and should agree with `example/expected_credible_sets.tsv`.

## Output

- `results/loci.tsv`: loci and fine-mapping windows
- `results/susie/`, `results/susiegxe/`: fitted model (`fit.rds`) and variants used, per locus
- `results/credible_sets.tsv`: one row per 95% credible set; `passed` marks the sets that converged, have log10BF >= 2, and contain a variant with P < 5e-9
- `results/comparisons/`: paired credible sets with Jaccard index and overlap coefficient, and `summary.tsv`
