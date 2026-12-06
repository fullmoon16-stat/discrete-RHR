# Run from the repository root, or source this script and call run_age_table_09().
source("scripts/06_1_couple_age_table_08.R")
source("R/couple_age/standard_errors.R")
source("R/couple_age/alpha_functions.R")

age_alpha_se_problem <- function(fit, ctx, boundary_tol = 1e-10) {
  sizes <- fit$par[c("n1", "n2")]
  problem <- bbuk_problem(ctx, sizes, fit$alpha_form, fit$tail_tol, fit$max_J)
  setup <- problem$s
  theta <- unname(fit$optim_par)
  coordinates <- c(setup$base_names, setup$dep_names)
  if (length(theta) != length(coordinates) || any(!is.finite(theta)))
    stop("Invalid optimization coordinates for ", fit$alpha_form)

  # Fix estimated integer sizes and any active zero rate coefficients.
  bounded <- which(is.finite(ageuk_lower(setup)))
  active <- bounded[abs(fit$par[coordinates[bounded]]) <= boundary_tol]
  theta[active] <- 0
  free <- setdiff(seq_along(theta), active)
  fixed <- c("n1", "n2", coordinates[active])
  restore <- function(t) {
    theta[free] <- t
    theta
  }
  decode <- function(t) {
    natural <- ageuk_natural(restore(t), setup)
    natural[!names(natural) %in% fixed]
  }
  recovered <- decode(theta[free])
  expected <- fit$par[setdiff(names(fit$par), fixed)]
  if (!setequal(names(recovered), names(expected)) ||
      !isTRUE(all.equal(unname(recovered[names(expected)]), unname(expected), tolerance = 1e-7)))
    stop("The optimization coordinates do not reproduce the estimates for ", fit$alpha_form)

  list(t = theta[free], loglik = function(t) problem$pr$fn(restore(t)),
       decode = decode, fixed = fixed,
       note = paste("Observed information conditional on", paste(fixed, collapse = ", ")))
}

run_age_table_09 <- function(use_saved = FALSE) {
  df <- load_couple_ages()
  stopifnot(nrow(df) == 14889L, !anyNA(df))
  ctx <- ageuk_prepare_data(df)
  out <- file.path("results", if (use_saved) "from_saved" else "reproduced", "age_table_09")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (use_saved) {
    fits <- readRDS("results/age_saved_fits/age_alpha_fits.rds")
  } else {
    fits <- run_age_BBD_alpha(df = df, out_dir = out)$fits
  }
  stopifnot(all(names(age_alpha_labels) %in% names(fits)))
  tables <- diagnostics <- list()
  for (form in names(age_alpha_labels)) {
    label <- age_alpha_labels[[form]]
    fit <- fits[[form]]$best
    stopifnot(identical(fit$alpha_form, form), fit$n == nrow(df),
              fit$k == length(fit$par))
    problem <- age_alpha_se_problem(fit, ctx)
    z <- age_se_infer_problem(form, fit, problem)
    tab <- z$table[, c("parameter", "estimate", "se", "fixed")]
    renamed <- tab$parameter %in% names(age_alpha_parameters)
    tab$parameter[renamed] <- unname(age_alpha_parameters[tab$parameter[renamed]])
    parameter_order <- c("p1", "p2", "n1", "n2", "alpha10", "alpha20",
                         "beta10", "beta20", "beta11", "beta21")
    tab <- tab[order(match(tab$parameter, parameter_order)), ]
    tables[[form]] <- data.frame(model = label, tab, logLik = fit$logLik,
                                 AIC = fit$AIC, BIC = fit$BIC, row.names = NULL)
    diagnostics[[form]] <- data.frame(model = label, convergence = fit$conv,
        information_status = z$status, logLik_difference = z$logLik_difference,
        max_gradient = z$max_abs_gradient, information_condition = z$condition_number,
        integer_stable = fits[[form]]$integer_stable, at_size_cap = any(fit$at_n_cap))
  }
  table <- do.call(rbind, unname(tables))
  diagnostics <- do.call(rbind, unname(diagnostics))
  write.csv(table, file.path(out, "table_09_couple_age.csv"), row.names = FALSE)
  write.csv(diagnostics, file.path(out, "se_diagnostics.csv"), row.names = FALSE)
  comparison <- compare_age_table(table, "results/reported/table_09_couple_age.csv")
  write.csv(comparison, file.path(out, "table_09_comparison.csv"), row.names = FALSE)
  print(unique(table[c("model", "logLik", "AIC", "BIC")]), row.names = FALSE, digits = 12)
  matches <- as.matrix(comparison[endsWith(names(comparison), "_matches")])
  differences <- which(!matches, arr.ind = TRUE)
  if (nrow(differences)) {
    for (i in seq_len(nrow(differences))) {
      row <- differences[i, 1]
      field <- sub("_matches$", "", colnames(matches)[differences[i, 2]])
      message(comparison$model[row], " ", comparison$parameter[row], " ", field,
              ": computed ", signif(comparison[[field]][row], 8),
              ", submitted ", comparison[[paste0(field, "_paper")]][row])
    }
    warning("Differences from the submitted values are listed in table_09_comparison.csv.")
  } else {
    message("All estimates, SEs, log-likelihoods, AICs and BICs match Table 9 at its printed precision.")
  }
  if (any(!startsWith(diagnostics$information_status, "ok") |
          diagnostics$convergence != 0L | diagnostics$at_size_cap | !diagnostics$integer_stable))
    warning("Inspect the flagged forms in se_diagnostics.csv.")
  invisible(table)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) && !identical(args, "--saved"))
    stop("Usage: Rscript scripts/06_1_couple_age_table_09.R [--saved]")
  run_age_table_09(use_saved = identical(args, "--saved"))
}
