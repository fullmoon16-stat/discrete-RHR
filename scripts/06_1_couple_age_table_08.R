# Run from the repository root. Add --saved to recompute SEs from the archived fits.
source("R/couple_age/order_models.R")
source("R/couple_age/benchmark_models.R")
source("R/couple_age/standard_errors.R")

load_couple_ages <- function() {
  # The CSV contains the rounded EntryAgeM and EntryAgeF columns of CASdatasets::canlifins.
  if (file.exists("data/coupleage.csv")) {
    return(read.csv("data/coupleage.csv", colClasses = "integer"))
  }
  if (!requireNamespace("CASdatasets", quietly = TRUE)) stop("Supply data/coupleage.csv or install CASdatasets.")
  data("canlifins", package = "CASdatasets", envir = environment())
  data.frame(X = as.integer(round(canlifins$EntryAgeM)),
             Y = as.integer(round(canlifins$EntryAgeF)))
}

fit_age_order_models <- function(df) {
  check_BBD_integer_code()
  check_BBD2_PoissonBinomial_limit()
  fitters <- list("BPD 1" = fit_BPD1, "BGD 1" = fit_BGD1, "BNBD 1" = fit_BNBD1,
                  "BPD 2" = fit_BPD2, "BGD 2" = fit_BGD2, "BNBD 2" = fit_BNBD2,
                  "BPD 3" = fit_BPD3, "BGD 3" = fit_BGD3, "BNBD 3" = fit_BNBD3)
  fits <- list()
  for (name in names(fitters)) {
    message("Fitting ", name)
    fits[[name]] <- fitters[[name]](df)
  }
  for (j in 1:3) {
    message("Fitting BBD ", j)
    fits[[paste("BBD", j)]] <- fit_BBD_integer(
      df, model = j, n_starts = 7L, n_passes = 4L, max_n = 100000L)
  }
  message("Fitting the BBD 2 Poisson-binomial limit")
  fits[["BBD 2 (Poisson-binomial limit)"]] <- fit_BBD2_PoissonBinomial_limit(df)
  fits
}

fit_age_benchmarks <- function(df) {
  list("BPHD" = fit_BPHD(df),
       "FCP" = rename_frank_psi(fit_FCP(df)),
       "FCNB (NB-NB fit)" = rename_frank_psi(fit_FCNB(df)),
       "FCNB (Poisson-NB limit)" = fit_FCNB_PoissonNB_limit(df),
       "FCB" = fit_FCB(df), "PLN" = fit_PLN(df), "MOBNB" = fit_MOBNB(df))
}

age_candidate_table <- function(fits) {
  do.call(rbind, lapply(names(fits), function(name) {
    fit <- fits[[name]]
    par <- fit$par
    npar <- if (is.null(fit$k)) length(par) else fit$k
    data.frame(model = name, in_table_08 = name %in% age_se_table8_names,
               parameter = names(par), estimate = as.numeric(par),
               k = npar, logLik = fit$logLik, AIC = fit$AIC, BIC = fit$BIC,
               convergence = fit$conv, row.names = NULL)
  }))
}

age_limit_comparisons <- function(fits) {
  candidates <- c(paste("BNBD", 1:3), "BBD 2", "BBD 2 (Poisson-binomial limit)",
                  "FCNB (NB-NB fit)")
  comparisons <- c(paste("BPD", 1:3), "BBD 2 (Poisson-binomial limit)", "BPD 2",
                   "FCNB (Poisson-NB limit)")
  do.call(rbind, lapply(seq_along(candidates), function(i) {
    fit <- fits[[candidates[i]]]
    other <- fits[[comparisons[i]]]
    p <- fit$par
    if (!is.null(fit$mu)) {
      mean1 <- fit$mu[1]
    } else if ("r1" %in% names(p)) {
      mean1 <- p["r1"] * (1 - p["p1"]) / p["p1"]
    } else if ("n1" %in% names(p)) {
      mean1 <- p["n1"] * p["p1"]
    } else {
      mean1 <- p["lambda1"]
    }
    data.frame(candidate = candidates[i], comparison = comparisons[i],
               r1 = unname(p["r1"]), r2 = unname(p["r2"]),
               mean1 = unname(mean1),
               n1 = unname(p["n1"]), n2 = unname(p["n2"]),
               n1_search_cap = if (is.null(fit$n_search_cap)) NA_integer_ else fit$n_search_cap,
               n1_hit_cap = if (is.null(fit$at_n_cap)) NA else unname(fit$at_n_cap["n1"]),
               logLik = fit$logLik, comparison_logLik = other$logLik,
               delta_logLik = fit$logLik - other$logLik,
               BIC = fit$BIC, comparison_BIC = other$BIC,
               delta_BIC = fit$BIC - other$BIC, row.names = NULL)
  }))
}

compare_age_table <- function(table, reference_file) {
  paper <- read.csv(reference_file, colClasses = "character", na.strings = "")
  values <- c("estimate", "se", "logLik", "AIC", "BIC")
  key <- c("model", "parameter")
  both <- merge(table, paper, by = key, suffixes = c("", "_paper"), all = TRUE)
  if (nrow(both) != nrow(paper) || nrow(both) != nrow(table) ||
      anyNA(both$estimate) || anyNA(both$estimate_paper)) {
    stop("Reproduced model or parameter names differ from Table 8.")
  }
  for (metric in values) {
    ref <- both[[paste0(metric, "_paper")]]
    digits <- ifelse(grepl(".", ref, fixed = TRUE), nchar(sub("^.*[.]", "", ref)), 0L)
    actual <- both[[metric]]
    target <- as.numeric(ref)
    tolerance <- ifelse(digits > 0L, 0.5 * 10^(-digits) + 1e-9, 1e-9)
    both[[paste0(metric, "_matches")]] <- (is.na(ref) & is.na(actual)) |
      (!is.na(ref) & is.finite(actual) & abs(actual - target) <= tolerance)
  }
  both
}

run_age_table_08 <- function(use_saved = FALSE) {
  df <- load_couple_ages()
  stopifnot(nrow(df) == 14889L, !anyNA(df))
  out <- file.path("results", if (use_saved) "from_saved" else "reproduced", "age_table_08")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (use_saved) {
    archive <- "results/age_saved_fits"
    order <- readRDS(file.path(archive, "age_order_models_fits.rds"))
    benchmarks <- readRDS(file.path(archive, "age_benchmark_models_fits.rds"))
  } else {
    order <- fit_age_order_models(df)
    saveRDS(order, file.path(out, "age_order_models_fits.rds"))
    benchmarks <- fit_age_benchmarks(df)
    saveRDS(benchmarks, file.path(out, "age_benchmark_models_fits.rds"))
  }
  fits <- c(order, benchmarks)
  stopifnot(length(fits) == 20L, !anyDuplicated(names(fits)),
            all(age_se_table8_names %in% names(fits)))
  candidates <- age_candidate_table(fits)
  write.csv(candidates, file.path(out, "candidate_fits.csv"), row.names = FALSE)
  limits <- age_limit_comparisons(fits)
  write.csv(limits, file.path(out, "limit_comparisons.csv"), row.names = FALSE)

  order_ctx <- bbd_prepare(df)
  benchmark_ctx <- prepare_age_counts(df)
  inference <- lapply(age_se_table8_names, function(name) {
    message("Computing SEs for ", name)
    age_se_infer_one(name, fits[[name]], df, order_ctx, benchmark_ctx)
  })
  names(inference) <- age_se_table8_names
  checks <- do.call(rbind, lapply(inference, function(z) {
    data.frame(model = z$model, status = z$status, convergence = z$fit_convergence,
               logLik_difference = z$logLik_difference, max_gradient = z$max_abs_gradient,
               information_condition = z$condition_number)
  }))
  write.csv(checks, file.path(out, "se_diagnostics.csv"), row.names = FALSE)
  table <- do.call(rbind, lapply(inference, function(z) {
    fit <- fits[[z$model]]
    data.frame(model = z$model, z$table[, c("parameter", "estimate", "se", "fixed")],
               logLik = fit$logLik, AIC = fit$AIC, BIC = fit$BIC)
  }))
  write.csv(table, file.path(out, "table_08_couple_age.csv"), row.names = FALSE)
  comparison <- compare_age_table(table, "results/reported/table_08_couple_age.csv")
  write.csv(comparison, file.path(out, "table_08_comparison.csv"), row.names = FALSE)
  matches <- comparison[endsWith(names(comparison), "_matches")]
  mismatches <- !apply(matches, 1L, all)
  if (any(mismatches)) {
    print(comparison[mismatches, ], row.names = FALSE)
    warning("Differences from the printed table are listed in table_08_comparison.csv.")
  } else {
    message("Estimates, SEs and information criteria match Table 8 at its printed precision.")
  }
  if (any(!startsWith(checks$status, "ok"))) {
    warning("Inspect the flagged fits in se_diagnostics.csv.")
  }
  invisible(table)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) && !identical(args, "--saved")) stop("Usage: Rscript scripts/06_1_couple_age_table_08.R [--saved]")
  run_age_table_08(use_saved = identical(args, "--saved"))
}
