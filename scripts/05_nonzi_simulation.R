# Section 5, Tables 3-6. Run from the repository root:
# Rscript scripts/05_nonzi_simulation.R
# Optional model selection: Rscript scripts/05_nonzi_simulation.R BPD
# The BNBD fits use MASS::fitdistr.
# results/reported contains the manuscript values. New simulations write to results/reproduced.

tiny <- .Machine$double.xmin

safelog <- function(x, tiny = .Machine$double.xmin) {
  log(pmax(x, tiny))
}

log_diff_pow <- function(r1, r2, a, tiny = .Machine$double.xmin) {
  r1 <- pmax(r1, tiny)
  r2 <- pmax(r2, tiny)
  bad <- r1 <= r2
  z <- a * (log(r2) - log(r1))
  val <- a * log(r1) + ifelse(z > -log(2), log(-expm1(z)), log1p(-exp(z)))
  val[bad | !is.finite(val)] <- log(tiny)
  val
}

fit_BPD <- function(df){
  X <- df$X
  Y <- df$Y

  start=list(lambda1=mean(X), lambda2=mean(Y), alpha1=1, alpha2=1)

  id_lt <- which(X <  Y)
  id_gt <- which(X >  Y)
  id_eq <- which(X == Y)
  Tm    <- pmin(X, Y)

  f1 <- function(x,lam1) dpois(x,lam1); S1 <- function(x,lam1) ppois(x,lam1,lower.tail=FALSE)
  f2 <- function(x,lam2) dpois(x,lam2); S2 <- function(x,lam2) ppois(x,lam2,lower.tail=FALSE)

  # Initial estimates for the underlying distributions.
  fn11 = function(par){
    lam1 <- exp(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(safelog(f1(Tm[id_lt], lam1)))
    if (length(id_gt)) val <- val + sum(safelog(S1(Tm[id_gt], lam1)))
    if (length(id_eq)) val <- val + sum(safelog(f1(Tm[id_eq], lam1)))
    val
  }
  opt11 <- optim(log(start$lambda1), fn11, method="BFGS", control=list(fnscale=-1))
  lam1 <- exp(opt11$par[1])

  fn12 = function(par){
    lam2 = exp(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(safelog(S2(Tm[id_lt], lam2)))
    if (length(id_gt)) val <- val + sum(safelog(f2(Tm[id_gt], lam2)))
    if (length(id_eq)) val <- val + sum(safelog(f2(Tm[id_eq], lam2)))
    val
  }
  opt12 <- optim(log(start$lambda2), fn12, method="BFGS", control=list(fnscale=-1))
  lam2 <- exp(opt12$par[1])

  fn21 = function(par){
    lam1 = exp(par[1])
    lam2 = exp(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(safelog(f1(Tm[id_lt], lam1))) + sum(safelog(S2(Tm[id_lt], lam2)))
    if (length(id_gt)) val <- val + sum(safelog(f2(Tm[id_gt], lam2))) + sum(safelog(S1(Tm[id_gt], lam1)))
    if (length(id_eq)) val <- val + sum(safelog(f1(Tm[id_eq], lam1))) + sum(safelog(f2(Tm[id_eq], lam2)))
    val
  }
  opt21 = optim(par=log(c(lam1,lam2)),fn21,method="BFGS",control=list(fnscale=-1))
  opt21 = optim(par=opt21$par,fn21,method="BFGS",control=list(fnscale=-1))
  lam1 = exp(opt21$par)[1]; lam2 = exp(opt21$par)[2]

  # Initialize the dependence parameters by grid search and BFGS.
  fn31 = function(par, lam1, lam2){
    a1 = exp(par[1])
    a2 = exp(par[2])
    val <- 0
    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      r1 <- 1 - S2(y, lam2)   / pmax(S2(x, lam2), tiny)
      r2 <- 1 - S2(y-1, lam2) / pmax(S2(x, lam2), tiny)
      val <- val + sum(log_diff_pow(r1, r2, a2))
    }
    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      r1 <- 1 - S1(x, lam1)   / pmax(S1(y, lam1), tiny)
      r2 <- 1 - S1(x-1, lam1) / pmax(S1(y, lam1), tiny)
      val <- val + sum(log_diff_pow(r1, r2, a1))
    }
    val
  }
  grid_a1 <- seq(0.1, 2, by = 0.1)
  grid_a2 <- seq(0.1, 2, by = 0.1)
  best_val <- -Inf; best_a1 <- start$alpha1; best_a2 <- start$alpha2
  for (ga1 in grid_a1){
    for (ga2 in grid_a2){
      v <- fn31(c(log(ga1), log(ga2)), lam1, lam2)
      if (v > best_val){ best_val <- v; best_a1 <- ga1; best_a2 <- ga2 }
    }
  }
  opt31 = optim(par=c(log(best_a1), log(best_a2)),fn31,
                lam1=lam1,lam2=lam2,method="BFGS",control=list(fnscale=-1))
  opt31 = optim(par=opt31$par,fn31,
                lam1=lam1,lam2=lam2,method="BFGS",control=list(fnscale=-1))
  alpha1 = exp(opt31$par)[1]; alpha2 = exp(opt31$par)[2]

  # Maximize the full log-likelihood.
  fn41 = function(par){
    lam1 = exp(par[1])
    lam2 = exp(par[2])
    alpha1 = exp(par[3])
    alpha2 = exp(par[4])

    val <- 0
    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      r1 <- 1 - S2(y, lam2)   / pmax(S2(x, lam2), tiny)
      r2 <- 1 - S2(y-1, lam2) / pmax(S2(x, lam2), tiny)
      val <- val + sum(safelog(f1(x, lam1))) +
                   sum(safelog(S2(x, lam2))) +
                   sum(log_diff_pow(r1, r2, alpha2))
    }
    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      r1 <- 1 - S1(x, lam1)   / pmax(S1(y, lam1), tiny)
      r2 <- 1 - S1(x-1, lam1) / pmax(S1(y, lam1), tiny)
      val <- val + sum(safelog(S1(y, lam1))) +
                   sum(safelog(f2(y, lam2))) +
                   sum(log_diff_pow(r1, r2, alpha1))
    }
    if (length(id_eq)){
      val <- val + sum(safelog(f1(X[id_eq], lam1))) +
                   sum(safelog(f2(Y[id_eq], lam2)))
    }
    val
  }
  opt41 = optim(par=log(c(lam1,lam2,alpha1,alpha2)),fn41,method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))

  par_hat <- exp(opt41$par); names(par_hat) <- c("lam1","lam2","alpha1","alpha2")
  logLik  <- opt41$value
  conv    <- opt41$convergence

  list(par=par_hat, logLik=logLik, conv=conv)
}

fit_BNBD <- function(df){
  X <- df$X
  Y <- df$Y

  fM1 <- MASS::fitdistr(X, "Negative Binomial")
  r1_ini <- unname(fM1$estimate["size"])
  mu1_ini   <- unname(fM1$estimate["mu"])
  p1_ini <- r1_ini / (r1_ini + mu1_ini)
  fM2 <- MASS::fitdistr(Y, "Negative Binomial")
  r2_ini <- unname(fM2$estimate["size"])
  mu2_ini   <- unname(fM2$estimate["mu"])
  p2_ini <- r2_ini / (r2_ini + mu2_ini)

  start=list(r1=r1_ini, p1=p1_ini, r2=r2_ini, p2=p2_ini, alpha1=1, alpha2=1)

  id_lt <- which(X <  Y)
  id_gt <- which(X >  Y)
  id_eq <- which(X == Y)
  Tm    <- pmin(X, Y)

  f1 <- function(x, r1, p1) dnbinom(x,size=r1,prob=p1)
  f2 <- function(x, r2, p2) dnbinom(x,size=r2,prob=p2)
  S1 <- function(x, r1, p1) pnbinom(x,size=r1,prob=p1,lower.tail=FALSE)
  S2 <- function(x, r2, p2) pnbinom(x,size=r2,prob=p2,lower.tail=FALSE)

  # Initial estimates for the underlying distributions.
  fn11 = function(par){
    r1 <- exp(par[1]); p1 <- plogis(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(safelog(f1(Tm[id_lt], r1, p1)))
    if (length(id_gt)) val <- val + sum(safelog(S1(Tm[id_gt], r1, p1)))
    if (length(id_eq)) val <- val + sum(safelog(f1(Tm[id_eq], r1, p1)))
    val
  }
  opt11 <- optim(c(log(start$r1), qlogis(start$p1)), fn11, method="BFGS", control=list(fnscale=-1))
  r1 <- exp(opt11$par[1]); p1 <- plogis(opt11$par[2])

  fn12 = function(par){
    r2 <- exp(par[1]); p2 <- plogis(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(safelog(S2(Tm[id_lt], r2, p2)))
    if (length(id_gt)) val <- val + sum(safelog(f2(Tm[id_gt], r2, p2)))
    if (length(id_eq)) val <- val + sum(safelog(f2(Tm[id_eq], r2, p2)))
    val
  }
  opt12 <- optim(c(log(start$r2), qlogis(start$p2)), fn12, method="BFGS", control=list(fnscale=-1))
  r2 <- exp(opt12$par[1]); p2 <- plogis(opt12$par[2])

  fn21 = function(par){
    r1 <- exp(par[1]); p1 <- plogis(par[2])
    r2 <- exp(par[3]); p2 <- plogis(par[4])
    val <- 0
    if (length(id_lt)) val <- val + sum(safelog(f1(Tm[id_lt], r1, p1))) + sum(safelog(S2(Tm[id_lt], r2, p2)))
    if (length(id_gt)) val <- val + sum(safelog(f2(Tm[id_gt], r2, p2))) + sum(safelog(S1(Tm[id_gt], r1, p1)))
    if (length(id_eq)) val <- val + sum(safelog(f1(Tm[id_eq], r1, p1))) + sum(safelog(f2(Tm[id_eq], r2, p2)))
    val
  }
  opt21 = optim(c(log(r1), qlogis(p1), log(r2), qlogis(p2)),fn21,method="BFGS",control=list(fnscale=-1))
  opt21 = optim(par=opt21$par,fn21,method="BFGS",control=list(fnscale=-1))
  r1 <- exp(opt21$par[1]); p1 <- plogis(opt21$par[2])
  r2 <- exp(opt21$par[3]); p2 <- plogis(opt21$par[4])

  # Initialize the dependence parameters by grid search and BFGS.
  fn31 = function(par, r1,p1,r2,p2){
    a1 = exp(par[1])
    a2 = exp(par[2])
    val <- 0
    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      rA <- 1 - S2(y, r2, p2)   / pmax(S2(x, r2, p2), tiny)
      rB <- 1 - S2(y-1, r2, p2) / pmax(S2(x, r2, p2), tiny)
      val <- val + sum(log_diff_pow(rA, rB, a2))
    }
    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      rA <- 1 - S1(x, r1, p1)   / pmax(S1(y, r1, p1), tiny)
      rB <- 1 - S1(x-1, r1, p1) / pmax(S1(y, r1, p1), tiny)
      val <- val + sum(log_diff_pow(rA, rB, a1))
    }
    val
  }
  grid_a1 <- seq(0.1, 2, by = 0.1)
  grid_a2 <- seq(0.1, 2, by = 0.1)
  best_val <- -Inf; best_a1 <- start$alpha1; best_a2 <- start$alpha2
  for (ga1 in grid_a1){
    for (ga2 in grid_a2){
      v <- fn31(c(log(ga1), log(ga2)), r1,p1,r2,p2)
      if (v > best_val){ best_val <- v; best_a1 <- ga1; best_a2 <- ga2 }
    }
  }
  opt31 = optim(par=c(log(best_a1), log(best_a2)),fn31,
                r1=r1, p1=p1, r2=r2, p2=p2,method="BFGS",control=list(fnscale=-1))
  opt31 = optim(par=opt31$par,fn31,
                r1=r1, p1=p1, r2=r2, p2=p2,method="BFGS",control=list(fnscale=-1))
  alpha1 = exp(opt31$par)[1]; alpha2 = exp(opt31$par)[2]

  # Maximize the full log-likelihood.
  fn41 = function(par){
    p1 = plogis(par[1])
    p2 = plogis(par[2])
    r1 = exp(par[3])
    r2 = exp(par[4])
    alpha1 = exp(par[5])
    alpha2 = exp(par[6])

    val <- 0
    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      rA <- 1 - S2(y, r2, p2)   / pmax(S2(x, r2, p2), tiny)
      rB <- 1 - S2(y-1, r2, p2) / pmax(S2(x, r2, p2), tiny)
      val <- val + sum(safelog(f1(x, r1, p1))) +
                   sum(safelog(S2(x, r2, p2))) +
                   sum(log_diff_pow(rA, rB, alpha2))
    }
    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      rA <- 1 - S1(x, r1, p1)   / pmax(S1(y, r1, p1), tiny)
      rB <- 1 - S1(x-1, r1, p1) / pmax(S1(y, r1, p1), tiny)
      val <- val + sum(safelog(S1(y, r1, p1))) +
                   sum(safelog(f2(y, r2, p2))) +
                   sum(log_diff_pow(rA, rB, alpha1))
    }
    if (length(id_eq)){
      val <- val + sum(safelog(f1(X[id_eq], r1, p1))) +
                   sum(safelog(f2(Y[id_eq], r2, p2)))
    }
    val
  }
  opt41 = optim(par=c(qlogis(p1),qlogis(p2),log(r1),log(r2),log(alpha1),log(alpha2)),fn41,method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))

  par_hat <- c(exp(opt41$par[3]),plogis(opt41$par[1]),exp(opt41$par[4]),plogis(opt41$par[2]),exp(opt41$par[5:6]))
  names(par_hat) <- c("r1","p1","r2","p2","alpha1","alpha2")
  logLik  <- opt41$value
  conv    <- opt41$convergence

  list(par=par_hat, logLik=logLik, conv=conv)
}

BPD_sampling <- function(n, par, upper=1000, seed=NULL) {
  if (!is.null(seed)) set.seed(seed)
  m  <- upper
  kk <- c(0:m)

  lam1  <- par[["lam1"]];  lam2  <- par[["lam2"]]
  alpha1  <- par[["alpha1"]];  alpha2  <- par[["alpha2"]]

  f1k <- dpois(kk,lam1); S1k <- ppois(kk,lam1,lower.tail=FALSE)
  f2k <- dpois(kk,lam2); S2k <- ppois(kk,lam2,lower.tail=FALSE)

  p_lt <- sum(f1k * S2k)
  p_gt <- sum(f2k * S1k)
  p_eq <- 1 - p_lt - p_gt
  preg <- c(p_lt, p_gt, p_eq)

  wx_lt <- f1k * S2k
  wy_gt <- f2k * S1k
  tie_w <- f1k * f2k

  X <- Y <- integer(n)
  for (i in seq_len(n)) {
    r <- sample.int(3, 1, prob = preg)

    if (r == 1L) {
      if (sum(wx_lt) > 0) {
        x <- sample(kk, 1, prob = wx_lt / sum(wx_lt))
        ys   <- (x+1L):m
        prob <- (1-S2k[ys+1L]/S2k[x+1L])^(alpha2) - (1-S2k[ys]/S2k[x+1L])^(alpha2)
        y <- sample(ys, 1, prob = prob)
        X[i] <- x; Y[i] <- y; next
      }
    }

    if (r == 2L) {
      if (sum(wy_gt) > 0) {
        y <- sample(kk, 1, prob = wy_gt / sum(wy_gt))
        xs   <- (y+1L):m
        prob <- (1-S1k[xs+1L]/S1k[y+1L])^(alpha1) - (1-S1k[xs]/S1k[y+1L])^(alpha1)
        x <- sample(xs, 1, prob = prob)
        X[i] <- x; Y[i] <- y; next
      }
    }

    k <- sample(kk, 1, prob = tie_w / sum(tie_w))
    X[i] <- k; Y[i] <- k
  }

  data.frame(X = X, Y = Y)
}

BNBD_sampling <- function(n, par, upper=5000, seed=NULL) {
  if (!is.null(seed)) set.seed(seed)
  m  <- upper
  kk <- c(0:m)

  r1  <- par[["r1"]];  r2  <- par[["r2"]]
  p1  <- par[["p1"]];  p2  <- par[["p2"]]
  alpha1  <- par[["alpha1"]];  alpha2  <- par[["alpha2"]]

  f1k <- dnbinom(kk,r1,p1); S1k <- pnbinom(kk,r1,p1,lower.tail=FALSE)
  f2k <- dnbinom(kk,r2,p2); S2k <- pnbinom(kk,r2,p2,lower.tail=FALSE)

  p_lt <- sum(f1k * S2k)
  p_gt <- sum(f2k * S1k)
  p_eq <- 1 - p_lt - p_gt
  preg <- c(p_lt, p_gt, p_eq)

  wx_lt <- f1k * S2k
  wy_gt <- f2k * S1k
  tie_w <- f1k * f2k

  X <- Y <- integer(n)
  for (i in seq_len(n)) {
    r <- sample.int(3, 1, prob = preg)

    if (r == 1L) {
      if (sum(wx_lt) > 0) {
        x <- sample(kk, 1, prob = wx_lt / sum(wx_lt))
        ys   <- (x+1L):m
        prob <- (1-S2k[ys+1L]/S2k[x+1L])^(alpha2) - (1-S2k[ys]/S2k[x+1L])^(alpha2)
        y <- sample(ys, 1, prob = prob)
        X[i] <- x; Y[i] <- y; next
      }
    }

    if (r == 2L) {
      if (sum(wy_gt) > 0) {
        y <- sample(kk, 1, prob = wy_gt / sum(wy_gt))
        xs   <- (y+1L):m
        prob <- (1-S1k[xs+1L]/S1k[y+1L])^(alpha1) - (1-S1k[xs]/S1k[y+1L])^(alpha1)
        x <- sample(xs, 1, prob = prob)
        X[i] <- x; Y[i] <- y; next
      }
    }

    k <- sample(kk, 1, prob = tie_w / sum(tie_w))
    X[i] <- k; Y[i] <- k
  }

  data.frame(X = X, Y = Y)
}

nonzi_design <- list(
  BPD = list(
    equal_positive   = c(lam1=60, lam2=60, alpha1=0.6, alpha2=0.4),
    equal_negative   = c(lam1=60, lam2=60, alpha1=1.2, alpha2=1.1),
    unequal_positive = c(lam1=75, lam2=80, alpha1=0.6, alpha2=0.6),
    unequal_negative = c(lam1=70, lam2=75, alpha1=1.5, alpha2=1.1)
  ),
  BNBD = list(
    equal_positive   = c(r1=15, p1=0.2, r2=15, p2=0.2, alpha1=0.6, alpha2=0.4),
    equal_negative   = c(r1=15, p1=0.2, r2=15, p2=0.2, alpha1=1.2, alpha2=1.1),
    unequal_positive = c(r1=18.75, p1=0.2, r2=20, p2=0.2, alpha1=0.6, alpha2=0.6),
    unequal_negative = c(r1=17.5, p1=0.2, r2=18.75, p2=0.2, alpha1=1.5, alpha2=1.1)
  )
)

nonzi_block <- function(model, par_true, n, B=1000L,
                        base_seed=if (model == "BPD") 9999L else 1234L,
                        upper=if (model == "BPD") 1000L else 5000L,
                        save_samples=TRUE, progress_every=100L) {
  stopifnot(model %in% c("BPD","BNBD"), n >= 2, B >= 1)
  generator <- if (model == "BPD") BPD_sampling else BNBD_sampling
  estimator <- if (model == "BPD") fit_BPD else fit_BNBD
  names_expected <- names(par_true)
  simulated <- if (save_samples) vector("list", B) else NULL
  fitted <- vector("list", B)
  statuses <- data.frame(rep=seq_len(B), seed=base_seed+seq_len(B),
                         convergence=NA_integer_, logLik=NA_real_,
                         error=rep("",B), stringsAsFactors=FALSE)
  for (b in seq_len(B)) {
    seed <- base_seed + b
    d <- tryCatch(generator(n=n, par=par_true, upper=upper, seed=seed),
                  error=function(e) e)
    # Redraw once if all pairs fall strictly on the same side of the diagonal.
    if (!inherits(d,"error") && (all(d$X < d$Y) || all(d$X > d$Y))) {
      seed <- base_seed + 10000L + b
      d <- tryCatch(generator(n=n, par=par_true, upper=upper, seed=seed),
                    error=function(e) e)
    }
    statuses$seed[b] <- seed
    if (inherits(d,"error")) {
      statuses$error[b] <- paste("sampling:", conditionMessage(d))
      next
    }
    if (save_samples) simulated[[b]] <- d
    f <- tryCatch(estimator(d),error=function(e) e)
    if (inherits(f,"error")) {
      statuses$error[b] <- paste("fitting:", conditionMessage(f))
      next
    }
    fitted[[b]] <- f
    statuses$convergence[b] <- f$conv
    statuses$logLik[b] <- f$logLik
    if (b %% progress_every == 0L || b == B) {
      message(sprintf("[%s] n=%d rep=%d/%d", model,n,b,B))
    }
  }
  valid <- vapply(fitted, function(f) !is.null(f) &&
    identical(as.integer(f$conv),0L) &&
    is.finite(f$logLik) && f$logLik <= 1e-8 &&
    all(is.finite(f$par)) && identical(names(f$par),names_expected), logical(1))
  n_used <- sum(valid)
  if (n_used) {
    estimates <- do.call(rbind,lapply(fitted[valid],function(f) f$par[names_expected]))
    colnames(estimates) <- names_expected
    means <- colMeans(estimates)
    deviation <- sweep(estimates,2,par_true[names_expected],"-")
    bias <- colMeans(deviation)
    rmse <- sqrt(colMeans(deviation^2))
    rel_bias <- bias / abs(par_true[names_expected])
    rel_rmse <- rmse / abs(par_true[names_expected])
  } else {
    estimates <- matrix(numeric(),0,length(par_true),dimnames=list(NULL,names_expected))
    means <- bias <- rmse <- rel_bias <- rel_rmse <- setNames(rep(NA_real_,length(par_true)),names_expected)
  }
  summary <- data.frame(parameter=names_expected,
                        true=unname(par_true[names_expected]),
                        Mean=unname(means),rBias=unname(rel_bias),
                        rRMSE=unname(rel_rmse),Bias=unname(bias),
                        RMSE=unname(rmse),n=n,B=B,n_valid=n_used,
                        failure_count=B-n_used,stringsAsFactors=FALSE)
  list(summary=summary, statuses=statuses, estimated=estimates,
       fits=fitted, samples=simulated, model=model,n=n,B=B,
       par_true=par_true,base_seed=base_seed,upper=upper)
}

nonzi_run_all <- function(model = c("BPD", "BNBD"), B = 1000L,
                          n_grid = c(50L, 100L, 300L, 500L),
                          out_dir = "results/reproduced", save_samples = TRUE,
                          base_seed = NULL, upper = NULL) {
  model <- match.arg(model)
  if (model == "BNBD" && !requireNamespace("MASS", quietly = TRUE)) {
    stop("Install the MASS package to run the BNBD simulations.")
  }
  if (is.null(base_seed)) base_seed <- if (model == "BPD") 9999L else 1234L
  if (is.null(upper)) upper <- if (model == "BPD") 1000L else 5000L
  cache_dir <- file.path(out_dir, "nonzi_runs")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  rows <- list()
  for (scenario in names(nonzi_design[[model]])) {
    truth <- nonzi_design[[model]][[scenario]]
    for (n in n_grid) {
      path <- file.path(cache_dir, sprintf("%s_%s_n%d.rds", model, scenario, n))
      if (file.exists(path)) {
        res <- readRDS(path)
        if (!identical(res$par_true, truth) || res$B != B || res$n != n ||
            res$model != model || res$base_seed != base_seed || res$upper != upper ||
            (save_samples && is.null(res$samples))) {
          stop("Settings differ from the saved run: ", path, ". Choose a new out_dir.")
        }
      } else {
        message(sprintf("%s, %s, n = %d", model, scenario, n))
        res <- nonzi_block(model, truth, n = n, B = B, base_seed = base_seed,
                           upper = upper, save_samples = save_samples)
        tmp <- tempfile(tmpdir = cache_dir)
        saveRDS(res, tmp, compress = "xz")
        if (!file.rename(tmp, path)) stop("Could not save ", path)
      }
      row <- res$summary
      row$model <- model
      row$scenario <- scenario
      rows[[length(rows) + 1L]] <- row
    }
  }

  summary <- do.call(rbind, rows)
  rownames(summary) <- NULL
  metrics <- c("Mean", "rBias", "rRMSE")
  for (balance in c("equal", "unequal")) {
    directions <- c("positive", "negative")
    scenarios <- paste(balance, directions, sep = "_")
    table <- summary[summary$scenario %in% scenarios, ]
    table$dependence <- directions[match(table$scenario, scenarios)]
    table <- table[order(table$n, match(table$dependence, directions)), ]
    table <- table[, c("n", "dependence", "parameter", "true", metrics, "n_valid")]
    number <- if (model == "BPD") 3L else 5L
    if (balance == "unequal") number <- number + 1L
    filename <- sprintf("table_%02d_%s_%s.csv", number, tolower(model), balance)
    write.csv(table, file.path(out_dir, filename), row.names = FALSE)

    reference <- file.path("results", "reported", filename)
    if (B == 1000L && file.exists(reference)) {
      paper <- read.csv(reference, stringsAsFactors = FALSE)
      paper <- paper[paper$n %in% n_grid, ]
      keys <- c("n", "dependence", "parameter", "true")
      comparison <- merge(table, paper, by = keys, suffixes = c("", "_reported"))
      if (nrow(comparison) != nrow(table) || nrow(comparison) != nrow(paper)) {
        stop("Rows differ between the simulation and ", reference)
      }
      for (metric in metrics) {
        reproduced <- round(comparison[[metric]], 4)
        reported <- comparison[[paste0(metric, "_reported")]]
        differs <- is.na(reproduced) | reproduced != reported
        if (any(differs)) {
          print(data.frame(comparison[differs, keys], metric = metric,
                           reproduced = reproduced[differs], reported = reported[differs]),
                row.names = FALSE)
        }
        message(sprintf("Table %d, %s: %d/%d match at four decimals.",
                        number, metric, sum(!differs), length(differs)))
      }
    }
  }
  invisible(summary)
}

if (sys.nframe() == 0L) {
  models <- commandArgs(trailingOnly = TRUE)
  if (!length(models)) models <- c("BPD", "BNBD")
  if (!all(models %in% c("BPD", "BNBD"))) stop("Choose BPD or BNBD.")
  for (model in unique(models)) nonzi_run_all(model)
}
