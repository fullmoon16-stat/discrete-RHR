# Section 6.1. Figure 1 and Table 10 from the Table 8 and Table 9 fits.
source("R/grouped_pearson.R")
source("scripts/06_1_couple_age_table_08.R")
source("R/couple_age/alpha_functions.R")

# Conditional log probabilities of the gaps 1,...,n-u for the two RHR fits.
age_rhr_log_gaps <- function(log_mass, alpha, rate) {
  k <- length(log_mass)
  if (k == 1L) return(0)
  log_ratio <- log_mass[-1L] - ageuk_logcum(log_mass)[-k]
  # log(log(1 + exp(x))) for each reversed-hazard increment.
  log_increment <- log_ratio
  mid <- log_ratio >= -36 & log_ratio <= 36
  log_increment[mid] <- log(log1p(exp(log_ratio[mid])))
  hi <- log_ratio > 36
  log_increment[hi] <- log(log_ratio[hi])
  log_weight <- log(alpha) - rate * (seq_len(k - 1L) - 1L) + log_increment
  log_cdf <- -c(rev(cumsum(rev(exp(log_weight)))), 0)
  log_cdf + c(0, ageuk_log_increment(log_weight))
}

age_order_log_pmf <- function(par, model) {
  size <- unname(par[c("n1", "n2")])
  p <- unname(par[c("p1", "p2")])
  stopifnot(all(is.finite(c(size, p))), all(size == floor(size)), all(size > 0),
            all(p > 0 & p < 1))
  log_mass <- lapply(1:2, function(i) dbinom(0:size[i], size[i], p[i], log = TRUE))
  joint <- matrix(-Inf, size[1] + 1L, size[2] + 1L)
  diagonal <- seq_len(min(size) + 1L)
  joint[cbind(diagonal, diagonal)] <- log_mass[[1]][diagonal] + log_mass[[2]][diagonal]
  for (i in 1:2) {
    j <- 3L - i
    u_values <- 0:min(size[i] - 1L, size[j])
    log_tail <- pbinom(u_values, size[i], p[i], lower.tail = FALSE, log.p = TRUE)
    if (model == "BBD 3") {
      p_new <- unname(par[c("p11", "p22")][i])
      stopifnot(is.finite(p_new), p_new > 0, p_new < 1)
      log_h <- dbinom(0:size[i], size[i], p_new, log = TRUE)
      log_h_tail <- pbinom(u_values, size[i], p_new, lower.tail = FALSE, log.p = TRUE)
    } else {
      varying <- model == "BBD 1 with form (a)"
      alpha <- unname(par[paste0(if (varying) "dep_a" else "alpha", i)])
      beta <- if (varying) unname(par[paste0("dep_c", i)]) else 0
      stopifnot(is.finite(alpha), alpha > 0, is.finite(beta), beta >= 0)
    }
    for (u in u_values) {
      v <- seq.int(u + 2L, size[i] + 1L)  # R indices for ages strictly above u
      gaps <- if (model == "BBD 3") log_h[v] - log_h_tail[u + 1L] else
        age_rhr_log_gaps(log_mass[[i]][v], alpha, beta * u)
      if (abs(sum(exp(gaps)) - 1) > 1e-9) stop("Invalid conditional probabilities for ", model)
      value <- log_mass[[j]][u + 1L] + log_tail[u + 1L] + gaps
      if (i == 1L) joint[v, u + 1L] <- value else joint[u + 1L, v] <- value
    }
  }
  joint
}

age_fcb_log_pmf <- function(par) {
  n1 <- unname(par["n1"])
  n2 <- unname(par["n2"])
  p1 <- unname(par["p1"])
  p2 <- unname(par["p2"])
  x <- rep(0:n1, times = n2 + 1L)
  y <- rep(0:n2, each = n1 + 1L)
  log_mass <- fcb_logrectangle(pbinom(x - 1L, n1, p1), pbinom(x, n1, p1),
                               pbinom(y - 1L, n2, p2), pbinom(y, n2, p2),
                               dbinom(x, n1, p1, log = TRUE), dbinom(y, n2, p2, log = TRUE),
                               unname(par["psi"]))
  matrix(log_mass, n1 + 1L, n2 + 1L)
}

run_age_residuals <- function(use_saved = FALSE, save_plots = TRUE) {
  ages <- load_couple_ages()
  stopifnot(all(c("X", "Y") %in% names(ages)), nrow(ages) == 14889L)
  cuts1 <- c(61, 64, 66, 68, 71, 74)  # EntryAgeM
  cuts2 <- c(57, 62, 65, 67, 70, 73)  # EntryAgeF
  observed <- group_bivariate(ages$X, ages$Y, cuts1, cuts2)
  archive <- file.path("results", "age_saved_fits")
  table8 <- if (use_saved) archive else file.path("results", "reproduced", "age_table_08")
  table9 <- if (use_saved) archive else file.path("results", "reproduced", "age_table_09")
  order <- readRDS(file.path(table8, "age_order_models_fits.rds"))
  benchmarks <- readRDS(file.path(table8, "age_benchmark_models_fits.rds"))
  alpha <- readRDS(file.path(table9, "age_alpha_fits.rds"))
  form_a <- alpha[["uk_linear_rate"]]$best
  stopifnot(identical(form_a$alpha_form, "uk_linear_rate"))
  fits <- list("BBD 1" = order[["BBD 1"]], "BBD 1 with form (a)" = form_a,
               "BBD 3" = order[["BBD 3"]], "FCB" = benchmarks[["FCB"]])
  probabilities <- list()
  for (model in names(fits)) {
    fit <- fits[[model]]
    stopifnot(!is.null(fit$par), isTRUE(fit$n == nrow(ages)), isTRUE(fit$conv == 0L),
              isTRUE(is.finite(fit$logLik)))
    lp <- if (model == "FCB") age_fcb_log_pmf(fit$par) else age_order_log_pmf(fit$par, model)
    stopifnot(!anyNA(lp), max(lp) <= 1e-8, max(ages$X) < nrow(lp), max(ages$Y) < ncol(lp))
    ll <- sum(lp[cbind(ages$X + 1L, ages$Y + 1L)])
    if (!is.finite(ll) || abs(ll - fit$logLik) > 0.02) stop("Log-likelihood mismatch for ", model)
    mass <- exp(lp)
    probabilities[[model]] <- group_bivariate(as.vector(row(mass)) - 1L, as.vector(col(mass)) - 1L,
                                               cuts1, cuts2, as.vector(mass))
  }
  result <- grouped_pearson(observed, probabilities)
  out <- file.path("results", if (use_saved) "from_saved" else "reproduced", "age_residuals")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(result$summary, file.path(out, "table_10_couple_age.csv"), row.names = FALSE)
  write.csv(result$cells, file.path(out, "grouped_residuals.csv"), row.names = FALSE)
  paper <- read.csv("results/reported/table_10_couple_age.csv", stringsAsFactors = FALSE)
  stopifnot(identical(result$summary$model, paper$model), identical(names(result$summary), names(paper)))
  print(result$summary, row.names = FALSE, digits = 8)
  if (all(round(as.matrix(result$summary[-1]), 2) == as.matrix(paper[-1]))) {
    message("All 12 summary measures match the submitted Table 10 at two decimal places.")
  } else {
    warning("Some summary measures differ from the submitted Table 10 at two decimal places.")
  }
  if (save_plots) {
    labels <- c("BBD 1" = 'bold("BBD 1 with ") * alpha[i] * bold(" (constant)")',
                "BBD 1 with form (a)" = 'bold("BBD 1 with ") * alpha[i] * "(" * u * "," * k * ")"',
                "BBD 3" = 'bold("BBD 3")', "FCB" = 'bold("FCB")')
    result$plot <- plot_grouped_pearson(result, axis_titles = c(X1 = "EntryAgeM", X2 = "EntryAgeF"),
                                        panel_expressions = labels)
    ggplot2::ggsave(file.path(out, "figure_01_couple_age.pdf"), result$plot, width = 11, height = 9.5)
  }
  invisible(result)
}

if (sys.nframe() == 0L) run_age_residuals()
