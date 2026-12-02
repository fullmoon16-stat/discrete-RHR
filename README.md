# discrete-RHR

Code and data for “A New Flexible Class of Discrete Bivariate Distributions with Applications to the Analysis of Different Types of Zero-inflated Bivariate Counts Data”.

## Running the analyses in R

Download and extract the repository. In RStudio, set the working directory to the folder containing this README and `scripts/` (Session → Set Working Directory → Choose Directory). Each analysis below can be run independently in a fresh R session. 

| Manuscript | Analysis | R script |
| --- | --- | --- |
| Section 4, Table 2 | BGD correlations | [04_bgd_correlation.R](scripts/04_bgd_correlation.R) |
| Section 5, Tables 3–6 | BPD and BNBD simulations | [05_nonzi_simulation.R](scripts/05_nonzi_simulation.R) |
| Section 6.1, Table 8 | Couple age model fits and standard errors | [06_1_couple_age_table_08.R](scripts/06_1_couple_age_table_08.R) |

### Table 2 · BGD correlations

```r
source("scripts/04_bgd_correlation.R")
```

The script prints the correlations and theoretical bounds and writes [table_02_bgd_correlation.csv](results/table_02_bgd_correlation.csv).

### Tables 3–6 · Simulation study

The BNBD simulation uses the R package `MASS`. If needed, install it once with `install.packages("MASS")`.

```r
source("scripts/05_nonzi_simulation.R")
nonzi_run_all("BPD")    # Tables 3 and 4
nonzi_run_all("BNBD")   # Tables 5 and 6
```

The manuscript settings use 1,000 replications per scenario and sample size. The two calls write four table CSVs to `results/reproduced/` and compare Mean, signed rBias and rRMSE with the [manuscript values](results/reported/) in `results/reported/` at four decimal places. Completed scenario and sample-size combinations are saved in `results/reproduced/nonzi_runs/` and reused if the same call is repeated.

### Table 8 · Couple age analysis

To fit the models to the [couple age data](data/coupleage.csv) and compute Table 8 from the beginning, run these two lines.

```r
source("scripts/06_1_couple_age_table_08.R")
run_age_table_08()
```

The script loads the three files in [R/couple_age](R/couple_age/) automatically. They define the order models (`order_models.R`), the benchmark models (`benchmark_models.R`) and the standard-error calculations (`standard_errors.R`).

| Step | What to inspect | Output in `results/reproduced/age_table_08/` |
| --- | --- | --- |
| 1 | The 18 initial candidates (12 order and 6 benchmark models), their estimates, convergence codes, log-likelihoods, AICs and BICs | `initial_fits.csv` |
| 2 | BNBD 1–3 against BPD 1–3, the BBD 2 Poisson–binomial limit, and the FCNB Poisson–NB limit | `limit_comparisons.csv` |
| 3 | All 20 fits and their inclusion in Table 8, followed by the estimates and standard errors for the 15 reported models | `candidate_fits.csv`, `table_08_couple_age.csv` |

Table 8 reports BBD 2<sup>*</sup> as the Poisson–binomial limit and FCNB<sup>†</sup> as the Poisson–negative binomial limit. The output files identify both limits by name. For BBD 2, the binomial size in the second component is estimated over integers. The four continuous-parameter SEs are computed from the observed information with this size held fixed. The three BNBD fits are compared with the corresponding BPD fits in `limit_comparisons.csv`.

The script writes `se_diagnostics.csv` and compares estimates, SEs, log-likelihoods, AICs and BICs with the [submitted Table 8 values](results/reported/table_08_couple_age.csv) at their printed precision in `table_08_comparison.csv`.

#### Recreate Table 8 from the saved fits

To use the archived estimates and recompute the comparisons and standard errors, run the following in place of the full fit. The resulting tables are written to `results/from_saved/age_table_08/`.

```r
source("scripts/06_1_couple_age_table_08.R")
run_age_table_08(use_saved = TRUE)
```

#### Inspect individual saved fits in R

These commands read the two RDS files directly. They can be run before sourcing any scripts.

```r
saved <- "results/age_saved_fits"
ord <- readRDS(file.path(saved, "age_order_models_fits.rds"))
bench <- readRDS(file.path(saved, "age_benchmark_models_fits.rds"))

names(ord)     # 12 initial order models and the BBD 2 limit
names(bench)   # 6 initial benchmarks and the FCNB limit

ord[["BBD 2"]][c("par", "n_search_cap", "at_n_cap")]
bench[["FCNB (NB-NB fit)"]]$par
sapply(bench[c("FCNB (NB-NB fit)", "FCNB (Poisson-NB limit)")],
       function(fit) c(logLik = fit$logLik, BIC = fit$BIC))
```

The saved [initial fits](results/age_saved_fits/initial_fits.csv) and [limit comparisons](results/age_saved_fits/limit_comparisons.csv) can also be viewed as CSVs.
