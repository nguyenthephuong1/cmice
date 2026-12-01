# cmice: Constrained Multiple Imputation by Chained Equations

[![R-CMD-check](https://github.com/nguyenthephuong1/cmice/actions/workflows/R-CMD-check.yml/badge.svg)](https://github.com/nguyenthephuong1/cmice/actions/workflows/R-CMD-check.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24721201.svg)](https://doi.org/10.5281/zenodo.24721201)

R implementation of **CMICE** (Constrained MICE), a generalisable modification to the Fully Conditional Specification (FCS) multiple imputation framework that enforces observation-specific structural constraints during the multinomial sampling step. Designed for cancer-registry histology imputation where nonspecific morphology codes (e.g., ICD-O-3 8010 "carcinoma, NOS"; 8046 "non-small-cell carcinoma") restrict the admissible specific subtypes by diagnostic classification rules.

Compatible with the standard `mice()` / `with()` / `pool()` pipeline.

## Install

```r
# install.packages("remotes")
remotes::install_github("nguyenthephuong1/cmice")
```

## Quick start

The example needs the mice and dplyr packages.

```r
library(mice)
library(cmice)

# 1. Decompose the source variable by NA pattern (one column per code)
df_imp <- df %>%
  mutate(
    hist1 = case_when(hist_cat == "8010" ~ NA_character_,
                      hist_cat == "8046" ~ "NA2",
                      TRUE               ~ as.character(hist_cat)),
    hist2 = case_when(hist_cat == "8046" ~ NA_character_,
                      hist_cat == "8010" ~ "NA1",
                      TRUE               ~ as.character(hist_cat)),
    hist1 = factor(hist1),
    hist2 = factor(hist2)
  )

# 2. Constrained imputation methods (named-category interface)
mice.impute.cons_na1 <- function(y, ry, x, wy = NULL, ...) {
  cmice::mice.impute.cons_named(y, ry, x, wy, exclude = c("SMC", "NA2"), ...)
}
mice.impute.cons_na2 <- function(y, ry, x, wy = NULL, ...) {
  cmice::mice.impute.cons_named(y, ry, x, wy,
                                exclude = c("SMC", "LAC", "NA1"), ...)
}

# 3. Run mice() with these custom methods
imp <- mice(df_imp,
            method = c(hist1 = "cons_na1", hist2 = "cons_na2"),
            m = 20, maxit = 5, seed = 166)
```

## Named or positional constraints

The positional interface (`constrain = c(6, "NA2")`) gives no warning when an index is wrong. The named interface checks `exclude` against `levels(y)` and stops on a label it does not know:

```r
mice.impute.cons_named(y, ry, x, exclude = c("SMc"))
# Error: `exclude` contains labels not in levels(y): "SMc".
# Available levels: "ADC", "SQC", "LAC", "SMC".
```

## Citation

If you use `cmice` in published work, please cite:

> Nguyen, P. T. (2026). Constrained Multiple Imputation for Nonspecific Histological Type in Cancer Registry Data: Methods and Practical Guidance. *BMC Medical Research Methodology* (under review).

The R package itself is archived at Zenodo: [10.5281/zenodo.24721201](https://doi.org/10.5281/zenodo.24721201) (all versions). Version 1.0.0, used in the paper: [10.5281/zenodo.24721202](https://doi.org/10.5281/zenodo.24721202).

## License

MIT (see LICENSE file).
