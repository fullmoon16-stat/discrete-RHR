# Run from the repository root. Add --saved to repeat the comparisons and SEs from saved fits.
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

fit_basic_order_models <- function(df) {
  check_BBD_integer_code()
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
  fits
}

fit_basic_benchmarks <- function(df) {
  list("BPHD" = fit_BPHD(df),
       "FCP" = rename_frank_psi(fit_FCP(df)),
       "FCNB (NB-NB fit)" = rename_frank_psi(fit_FCNB(df)),
       "FCB" = fit_FCB(df), "PLN" = fit_PLN(df), "MOBNB" = fit_MOBNB(df))
}

age_initial_table <- function(fits) {
  parameters <- unique(unlist(lapply(fits, function(fit) names(fit$par)), use.names = FALSE))
  rows <- lapply(names(fits), function(name) {
    fit <- fits[[name]]
    row <- data.frame(model = name, logLik = fit$logLik, AIC = fit$AIC,
                      BIC = fit$BIC, convergence = fit$conv)
    cap <- if (!is.null(fit$n_search_cap)) fit$n_search_cap else fit$integer_search_cap
    row$n_search_cap <- if (is.null(cap)) NA_integer_ else cap
    row$n1_hit_cap <- if (is.null(fit$at_n_cap)) NA else unname(fit$at_n_cap["n1"])
    for (parameter in parameters) row[[parameter]] <- unname(fit$par[parameter])
    if (name == "FCNB (NB-NB fit)") {
      # Keep the fitted means even when converting NB size to probability rounds p1 to one.
      row$mu1 <- unname(fit$mu[1])
      row$mu2 <- unname(fit$mu[2])
    }
    row
  })
  do.call(rbind, rows)
}

age_candidate_table <- function(fits, reported_models) {
  do.call(rbind, lapply(names(fits), function(name) {
    fit <- fits[[name]]
    par <- fit$par
    npar <- if (is.null(fit$k)) length(par) else fit$k
    data.frame(model = name, in_table_08 = name %in% reported_models,
               parameter = names(par), estimate = as.numeric(par),
               k = npar, logLik = fit$logLik, AIC = fit$AIC, BIC = fit$BIC,
               convergence = fit$conv, row.names = NULL)
  }))
}

age_limit_comparisons <- function(fits, candidates, comparisons) {
  stopifnot(length(candidates) == length(comparisons),
            all(c(candidates, comparisons) %in% names(fits)))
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
  # 1. Fit all 12 order models and all six benchmark models to the same observations.
  order_names <- as.vector(outer(c("BPD", "BGD", "BNBD", "BBD"), 1:3, paste))
  benchmark_names <- c("BPHD", "FCP", "FCNB (NB-NB fit)", "FCB", "PLN", "MOBNB")
  if (use_saved) {
    archive <- "results/age_saved_fits"
    saved_order <- readRDS(file.path(archive, "age_order_models_fits.rds"))
    saved_benchmarks <- readRDS(file.path(archive, "age_benchmark_models_fits.rds"))
    stopifnot(all(order_names %in% names(saved_order)), all(benchmark_names %in% names(saved_benchmarks)))
    order <- saved_order[order_names]
    benchmarks <- saved_benchmarks[benchmark_names]
  } else {
    order <- fit_basic_order_models(df)
    benchmarks <- fit_basic_benchmarks(df)
  }
  stopifnot(setequal(names(order), order_names), setequal(names(benchmarks), benchmark_names))
  initial <- c(order[order_names], benchmarks[benchmark_names])
  first_table <- age_initial_table(initial)
  write.csv(first_table, file.path(out, "initial_fits.csv"), row.names = FALSE)
  message("Initial fits for the 18 candidate models")
  print(first_table[, c("model", "logLik", "AIC", "BIC", "convergence")], row.names = FALSE, digits = 10)

  # 2. Examine the NB sizes and the integer search bound before comparing the limits.
  size_rows <- first_table$model %in% c(paste("BNBD", 1:3), "FCNB (NB-NB fit)")
  print(first_table[size_rows, c("model", "r1", "r2")], row.names = FALSE, digits = 8)
  nb_comparisons <- age_limit_comparisons(initial, paste("BNBD", 1:3), paste("BPD", 1:3))
  compare_columns <- c("candidate", "comparison", "delta_logLik", "delta_BIC")
  print(nb_comparisons[, compare_columns], row.names = FALSE)
  bbd2 <- order[["BBD 2"]]
  message("BBD 2: n1 = ", bbd2$par[["n1"]], ", search upper bound = ", bbd2$n_search_cap)
  bbd_limit <- "BBD 2 (Poisson-binomial limit)"
  fcnb_limit <- "FCNB (Poisson-NB limit)"
  if (use_saved) {
    stopifnot(bbd_limit %in% names(saved_order), fcnb_limit %in% names(saved_benchmarks))
    order[[bbd_limit]] <- saved_order[[bbd_limit]]
    benchmarks[[fcnb_limit]] <- saved_benchmarks[[fcnb_limit]]
  } else {
    message("Fitting the BBD 2 Poisson-binomial limit")
    check_BBD2_PoissonBinomial_limit()
    order[[bbd_limit]] <- fit_BBD2_PoissonBinomial_limit(df)
    saveRDS(order, file.path(out, "age_order_models_fits.rds"))
    message("Fitting the FCNB Poisson-NB limit")
    benchmarks[[fcnb_limit]] <- fit_FCNB_PoissonNB_limit(df)
    saveRDS(benchmarks, file.path(out, "age_benchmark_models_fits.rds"))
  }
  fits <- c(order, benchmarks)
  follow_up <- age_limit_comparisons(fits, c("BBD 2", bbd_limit, "FCNB (NB-NB fit)"),
                                     c(bbd_limit, "BPD 2", fcnb_limit))
  limits <- rbind(nb_comparisons, follow_up)
  write.csv(limits, file.path(out, "limit_comparisons.csv"), row.names = FALSE)
  print(follow_up[, compare_columns], row.names = FALSE)

  # 3. Report the two limiting fits in their Table 8 positions.
  # The three BNBD fits are included in the preceding comparison with BPD.
  reported_models <- setdiff(names(initial), paste("BNBD", 1:3))
  reported_models[reported_models == "BBD 2"] <- bbd_limit
  reported_models[reported_models == "FCNB (NB-NB fit)"] <- fcnb_limit
  stopifnot(length(fits) == 20L, !anyDuplicated(names(fits)),
            length(reported_models) == 15L, all(reported_models %in% names(fits)))
  candidates <- age_candidate_table(fits, reported_models)
  write.csv(candidates, file.path(out, "candidate_fits.csv"), row.names = FALSE)
  order_ctx <- bbd_prepare(df)
  benchmark_ctx <- prepare_age_counts(df)
  inference <- lapply(reported_models, function(name) {
    message("Computing SEs for ", name)
    age_se_infer_one(name, fits[[name]], df, order_ctx, benchmark_ctx)
  })
  names(inference) <- reported_models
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
  message("Table 8: estimates and standard errors")
  print(table[, c("model", "parameter", "estimate", "se")], row.names = FALSE)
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
