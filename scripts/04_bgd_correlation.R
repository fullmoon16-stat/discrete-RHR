# Reproduce the BGD correlation table (p1 = p2 = 0.1, alpha1 = alpha2).
# Base R only. Numerical calculations use the moments of the first-failure
# time and the conditional residual lifetime, not a large joint-pmf matrix.
#
# Underlying geometric pmf: f(k) = p * (1-p)^k, k = 0, 1, ...
# First failure time K: Geometric(1-(1-p)^2) on 0,1,...
# The first-failure directions each have probability w = (1-p)/(2-p).
# A surviving component has additional lifetime D with
#     P(D <= d) = (1 - (1-p)^d)^alpha,   d = 1, 2, ...
# Thus P(D > d) = 1 - (1 - (1-p)^d)^alpha, d >= 0.
# Its moments follow from the tail-sum formulas:
#     E(D)   = sum_{d>=0} P(D>d)
#     E(D^2) = sum_{d>=0} (2*d+1) P(D>d).

bgd_residual_moments <- function(p, alpha, tail_log_cutoff = 45) {
  stopifnot(length(p) == 1L, is.finite(p), p > 0, p < 1,
            length(alpha) == 1L, is.finite(alpha), alpha > 0)

  h <- -log1p(-p)  # = -log(1-p), evaluated accurately
  # For d well beyond log(alpha)/h, the survival probability is tiny.
  Dmax <- max(200, ceiling(log(alpha) / h) + ceiling(tail_log_cutoff / h))
  if (!is.finite(Dmax) || Dmax > 1000000) {
    stop("The tail cutoff is too large; choose a less extreme p or use a tailored algorithm.")
  }
  d <- seq_len(as.integer(Dmax))
  q_to_d <- exp(-h * d)
  # -expm1(alpha*log1p(-q^d)) computes the tail stably, even for
  # very small or very large alpha. P(D > 0) = 1 exactly.
  tail_probs <- c(1, -expm1(alpha * log1p(-q_to_d)))
  d_all <- 0:as.integer(Dmax)

  if (tail_probs[length(tail_probs)] > 1e-10) {
    stop("Residual-lifetime sum did not reach a sufficiently small tail.")
  }
  list(mean = sum(tail_probs), second = sum((2*d_all + 1)*tail_probs))
}

bgd_correlation <- function(p = 0.1, alpha1, alpha2 = alpha1) {
  stopifnot(length(p) == 1L, is.finite(p), p > 0, p < 1)
  q <- 1 - p
  w <- q / (2 - p)
  variance_K <- q^2 / (p^2 * (2 - p)^2)
  D1 <- bgd_residual_moments(p, alpha1)
  D2 <- bgd_residual_moments(p, alpha2)

  # X1 = K + I(X2 fails first)*D1
  # X2 = K + I(X1 fails first)*D2;
  # the two first-failure indicators cannot both equal 1.
  covariance <- variance_K - w^2 * D1$mean * D2$mean
  variance_X1 <- variance_K + w * D1$second - (w * D1$mean)^2
  variance_X2 <- variance_K + w * D2$second - (w * D2$mean)^2
  ans <- covariance / sqrt(variance_X1 * variance_X2)
  if (abs(ans) < 1e-12) ans <- 0
  ans
}

bgd_correlation_bounds <- function(p = 0.1) {
  stopifnot(length(p) == 1L, is.finite(p), p > 0, p < 1)
  c(lower = -(1-p),
    upper = (1-p)^2 * (1+p) / (1-p+p^2))
}

# Values used in the paper's correlation table.
p <- 0.1
alpha_values <- c(1e-5, 0.01, 0.1, 0.3, 0.5, 0.7, 1,
                  1.5, 2, 5, 10, 100, 1000, 1e15)
alpha_labels <- c("1e-5", "0.01", "0.1", "0.3", "0.5", "0.7", "1.0",
                  "1.5", "2.0", "5.0", "10.0", "100", "1000", "1e15")
rho <- vapply(alpha_values, function(a) bgd_correlation(p, a, a), numeric(1))
table <- data.frame(alpha = alpha_labels, alpha_numeric = alpha_values,
                    correlation = rho, rounded_3dp = sprintf("%.3f", rho))
print(table, row.names = FALSE)
cat("Theoretical sharp bounds for equal geometric parameters:\n")
print(bgd_correlation_bounds(p))

# Internal consistency checks. The limits are theoretical, not evaluations
# at alpha = 0 or alpha = Inf (which are not admissible parameter values).
bounds <- bgd_correlation_bounds(p)
stopifnot(all(is.finite(rho)), all(rho >= bounds["lower"] - 1e-10),
          all(rho <= bounds["upper"] + 1e-10),
          abs(bgd_correlation(p, 1, 1)) < 1e-10)

dir.create("results/reproduced", recursive = TRUE, showWarnings = FALSE)
write.csv(table, file = "results/reproduced/table_02_bgd_correlation.csv", row.names = FALSE)
