# Couple-age data: RHR, FR and LR bivariate count models
# X: EntryAgeM; Y: EntryAgeF. All 14,889 observations are used.
# Models 1, 2 and 3 correspond to RHR, FR and LR, respectively.

log1mexp <- function(x){
  out <- rep(NaN,length(x))

  id_inf <- is.infinite(x) & x < 0
  out[id_inf] <- 0

  id1 <- is.finite(x) & x < -log(2)
  id2 <- is.finite(x) & x >= -log(2) & x <= 0

  out[id1] <- log1p(-exp(x[id1]))
  out[id2] <- log(-expm1(x[id2]))

  out
}

log_diff_pow_log <- function(loga,logb,alpha){
  alpha*loga + log1mexp(alpha*(logb-loga))
}

# RHR
fit_BPD1 <- function(df){
  X <- df$X
  Y <- df$Y

  id_lt <- which(X < Y)
  id_gt <- which(X > Y)
  id_eq <- which(X == Y)
  Tm <- pmin(X,Y)

  lam1 <- mean(X); lam2 <- mean(Y)

  logf1 <- function(x,lam1) dpois(x,lam1,log=TRUE)
  logf2 <- function(x,lam2) dpois(x,lam2,log=TRUE)
  logS_pois <- function(x,lam){
    out <- ppois(x,lam,lower.tail=FALSE,log.p=TRUE)
    bad <- !is.finite(out)

    if (any(bad)){
      out[bad] <- vapply(x[bad],function(k){
        logp <- dpois(k+1,lam,log=TRUE)
        term <- 1; s <- 1; j <- k+1

        repeat{
          j <- j+1
          term <- term*lam/j
          snew <- s+term
          if (term <= snew*.Machine$double.eps) break
          s <- snew
        }

        logp+log(snew)
      },numeric(1))
    }

    out
  }

  logS1 <- function(x,lam1) logS_pois(x,lam1)
  logS2 <- function(x,lam2) logS_pois(x,lam2)

  fn11 <- function(par){
    lam1 <- exp(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],lam1))
    if (length(id_gt)) val <- val + sum(logS1(Tm[id_gt],lam1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],lam1))
    val
  }

  opt11 <- optim(log(lam1),fn11,method="BFGS",control=list(fnscale=-1))
  lam1 <- exp(opt11$par[1])

  fn12 <- function(par){
    lam2 <- exp(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(logS2(Tm[id_lt],lam2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],lam2))
    if (length(id_eq)) val <- val + sum(logf2(Tm[id_eq],lam2))
    val
  }

  opt12 <- optim(log(lam2),fn12,method="BFGS",control=list(fnscale=-1))
  lam2 <- exp(opt12$par[1])

  fn21 <- function(par){
    lam1 <- exp(par[1]); lam2 <- exp(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],lam1)) + sum(logS2(Tm[id_lt],lam2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],lam2)) + sum(logS1(Tm[id_gt],lam1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],lam1)) + sum(logf2(Tm[id_eq],lam2))
    val
  }

  opt21 <- optim(log(c(lam1,lam2)),fn21,method="BFGS",control=list(fnscale=-1))
  lam1 <- exp(opt21$par[1]); lam2 <- exp(opt21$par[2])

  fn31 <- function(par){
    a1 <- exp(par[1]); a2 <- exp(par[2])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      logSx <- logS2(x,lam2)
      logr1 <- log1mexp(logS2(y,lam2)-logSx)
      logr2 <- log1mexp(logS2(y-1,lam2)-logSx)
      val <- val + sum(log_diff_pow_log(logr1,logr2,a2))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      logSy <- logS1(y,lam1)
      logr1 <- log1mexp(logS1(x,lam1)-logSy)
      logr2 <- log1mexp(logS1(x-1,lam1)-logSy)
      val <- val + sum(log_diff_pow_log(logr1,logr2,a1))
    }

    val
  }

  grid_a1 <- seq(0.1,2,by=0.1)
  grid_a2 <- seq(0.1,2,by=0.1)
  best_val <- -Inf; best_a1 <- 1; best_a2 <- 1

  for (ga1 in grid_a1){
    for (ga2 in grid_a2){
      v <- fn31(c(log(ga1),log(ga2)))
      if (is.finite(v) && v > best_val){
        best_val <- v; best_a1 <- ga1; best_a2 <- ga2
      }
    }
  }

  opt31 <- optim(c(log(best_a1),log(best_a2)),fn31,
                 method="BFGS",control=list(fnscale=-1))
  alpha1 <- exp(opt31$par[1]); alpha2 <- exp(opt31$par[2])

  fn41 <- function(par){
    lam1 <- exp(par[1]); lam2 <- exp(par[2])
    alpha1 <- exp(par[3]); alpha2 <- exp(par[4])

    if (any(!is.finite(c(lam1,lam2,alpha1,alpha2)))) return(-1e100)

    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]

      logSx <- logS2(x,lam2)
      z1 <- logS2(y,lam2)-logSx
      z2 <- logS2(y-1,lam2)-logSx

      if (any(is.na(z1)) || any(is.na(z2)) ||
          any(z1 > 0,na.rm=TRUE) || any(z2 > 0,na.rm=TRUE)) return(-1e100)

      logr1 <- log1mexp(z1)
      logr2 <- log1mexp(z2)

      tmp <- log_diff_pow_log(logr1,logr2,alpha2)
      if (any(!is.finite(tmp))) return(-1e100)

      val <- val + sum(logf1(x,lam1)) + sum(logSx) + sum(tmp)
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]

      logSy <- logS1(y,lam1)
      z1 <- logS1(x,lam1)-logSy
      z2 <- logS1(x-1,lam1)-logSy

      if (any(is.na(z1)) || any(is.na(z2)) ||
          any(z1 > 0,na.rm=TRUE) || any(z2 > 0,na.rm=TRUE)) return(-1e100)

      logr1 <- log1mexp(z1)
      logr2 <- log1mexp(z2)

      tmp <- log_diff_pow_log(logr1,logr2,alpha1)
      if (any(!is.finite(tmp))) return(-1e100)

      val <- val + sum(logSy) + sum(logf2(y,lam2)) + sum(tmp)
    }

    if (length(id_eq)){
      val <- val + sum(logf1(X[id_eq],lam1)) +
        sum(logf2(Y[id_eq],lam2))
    }

    if (!is.finite(val)) return(-1e100)
    val
  }

  opt41 <- optim(log(c(lam1,lam2,alpha1,alpha2)),fn41,
                 method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))

  par_hat <- exp(opt41$par)
  names(par_hat) <- c("lam1","lam2","alpha1","alpha2")

  logLik <- opt41$value
  aic <- -2*logLik + 2*length(opt41$par)
  bic <- -2*logLik + log(nrow(df))*length(opt41$par)
  conv <- opt41$convergence

  list(par=par_hat,logLik=logLik,AIC=aic,BIC=bic,conv=conv)
}

fit_BGD1 <- function(df){
  X <- df$X
  Y <- df$Y

  id_lt <- which(X < Y)
  id_gt <- which(X > Y)
  id_eq <- which(X == Y)
  Tm <- pmin(X,Y)

  p1 <- 1/(1+mean(X)); p2 <- 1/(1+mean(Y))

  logf1 <- function(x,p1) dgeom(x,p1,log=TRUE)
  logf2 <- function(x,p2) dgeom(x,p2,log=TRUE)
  logS1 <- function(x,p1) pgeom(x,p1,lower.tail=FALSE,log.p=TRUE)
  logS2 <- function(x,p2) pgeom(x,p2,lower.tail=FALSE,log.p=TRUE)

  fn11 <- function(par){
    p1 <- plogis(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],p1))
    if (length(id_gt)) val <- val + sum(logS1(Tm[id_gt],p1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],p1))
    val
  }

  opt11 <- optim(qlogis(p1),fn11,method="BFGS",control=list(fnscale=-1))
  p1 <- plogis(opt11$par[1])

  fn12 <- function(par){
    p2 <- plogis(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(logS2(Tm[id_lt],p2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],p2))
    if (length(id_eq)) val <- val + sum(logf2(Tm[id_eq],p2))
    val
  }

  opt12 <- optim(qlogis(p2),fn12,method="BFGS",control=list(fnscale=-1))
  p2 <- plogis(opt12$par[1])

  fn21 <- function(par){
    p1 <- plogis(par[1]); p2 <- plogis(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],p1)) + sum(logS2(Tm[id_lt],p2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],p2)) + sum(logS1(Tm[id_gt],p1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],p1)) + sum(logf2(Tm[id_eq],p2))
    val
  }

  opt21 <- optim(qlogis(c(p1,p2)),fn21,method="BFGS",control=list(fnscale=-1))
  p1 <- plogis(opt21$par[1]); p2 <- plogis(opt21$par[2])

  fn31 <- function(par){
    a1 <- exp(par[1]); a2 <- exp(par[2])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      logSx <- logS2(x,p2)
      logr1 <- log1mexp(logS2(y,p2)-logSx)
      logr2 <- log1mexp(logS2(y-1,p2)-logSx)
      val <- val + sum(log_diff_pow_log(logr1,logr2,a2))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      logSy <- logS1(y,p1)
      logr1 <- log1mexp(logS1(x,p1)-logSy)
      logr2 <- log1mexp(logS1(x-1,p1)-logSy)
      val <- val + sum(log_diff_pow_log(logr1,logr2,a1))
    }

    val
  }

  grid_a1 <- seq(0.1,2,by=0.1)
  grid_a2 <- seq(0.1,2,by=0.1)
  best_val <- -Inf; best_a1 <- 1; best_a2 <- 1

  for (ga1 in grid_a1){
    for (ga2 in grid_a2){
      v <- fn31(c(log(ga1),log(ga2)))
      if (is.finite(v) && v > best_val){
        best_val <- v; best_a1 <- ga1; best_a2 <- ga2
      }
    }
  }

  opt31 <- optim(c(log(best_a1),log(best_a2)),fn31,
                 method="BFGS",control=list(fnscale=-1))
  alpha1 <- exp(opt31$par[1]); alpha2 <- exp(opt31$par[2])

  fn41 <- function(par){
    p1 <- plogis(par[1]); p2 <- plogis(par[2])
    alpha1 <- exp(par[3]); alpha2 <- exp(par[4])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      logSx <- logS2(x,p2)
      logr1 <- log1mexp(logS2(y,p2)-logSx)
      logr2 <- log1mexp(logS2(y-1,p2)-logSx)
      val <- val + sum(logf1(x,p1)) + sum(logSx) +
        sum(log_diff_pow_log(logr1,logr2,alpha2))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      logSy <- logS1(y,p1)
      logr1 <- log1mexp(logS1(x,p1)-logSy)
      logr2 <- log1mexp(logS1(x-1,p1)-logSy)
      val <- val + sum(logSy) + sum(logf2(y,p2)) +
        sum(log_diff_pow_log(logr1,logr2,alpha1))
    }

    if (length(id_eq)){
      val <- val + sum(logf1(X[id_eq],p1)) +
        sum(logf2(Y[id_eq],p2))
    }

    val
  }

  opt41 <- optim(c(qlogis(p1),qlogis(p2),log(alpha1),log(alpha2)),fn41,
                 method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))

  par_hat <- c(plogis(opt41$par[1:2]),exp(opt41$par[3:4]))
  names(par_hat) <- c("p1","p2","alpha1","alpha2")

  logLik <- opt41$value
  aic <- -2*logLik + 2*length(opt41$par)
  bic <- -2*logLik + log(nrow(df))*length(opt41$par)
  conv <- opt41$convergence

  list(par=par_hat,logLik=logLik,AIC=aic,BIC=bic,conv=conv)
}

fit_BNBD1 <- function(df){
  X <- df$X
  Y <- df$Y

  id_lt <- which(X < Y)
  id_gt <- which(X > Y)
  id_eq <- which(X == Y)
  Tm <- pmin(X,Y)

  nb_init <- function(z){
    mu <- mean(z); vv <- var(z)
    if (vv > mu) r <- mu^2/(vv-mu) else r <- 100
    p <- r/(r+mu)
    c(r=r,p=p)
  }

  ini1 <- nb_init(X); ini2 <- nb_init(Y)
  r1 <- ini1["r"]; p1 <- ini1["p"]
  r2 <- ini2["r"]; p2 <- ini2["p"]

  logf1 <- function(x,r1,p1) dnbinom(x,size=r1,prob=p1,log=TRUE)
  logf2 <- function(x,r2,p2) dnbinom(x,size=r2,prob=p2,log=TRUE)
  logS1 <- function(x,r1,p1) pnbinom(x,size=r1,prob=p1,lower.tail=FALSE,log.p=TRUE)
  logS2 <- function(x,r2,p2) pnbinom(x,size=r2,prob=p2,lower.tail=FALSE,log.p=TRUE)

  fn11 <- function(par){
    r1 <- exp(par[1]); p1 <- plogis(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],r1,p1))
    if (length(id_gt)) val <- val + sum(logS1(Tm[id_gt],r1,p1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],r1,p1))
    val
  }

  opt11 <- optim(c(log(r1),qlogis(p1)),fn11,method="BFGS",control=list(fnscale=-1))
  r1 <- exp(opt11$par[1]); p1 <- plogis(opt11$par[2])

  fn12 <- function(par){
    r2 <- exp(par[1]); p2 <- plogis(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(logS2(Tm[id_lt],r2,p2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],r2,p2))
    if (length(id_eq)) val <- val + sum(logf2(Tm[id_eq],r2,p2))
    val
  }

  opt12 <- optim(c(log(r2),qlogis(p2)),fn12,method="BFGS",control=list(fnscale=-1))
  r2 <- exp(opt12$par[1]); p2 <- plogis(opt12$par[2])

  fn21 <- function(par){
    r1 <- exp(par[1]); p1 <- plogis(par[2])
    r2 <- exp(par[3]); p2 <- plogis(par[4])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],r1,p1)) + sum(logS2(Tm[id_lt],r2,p2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],r2,p2)) + sum(logS1(Tm[id_gt],r1,p1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],r1,p1)) + sum(logf2(Tm[id_eq],r2,p2))
    val
  }

  opt21 <- optim(c(log(r1),qlogis(p1),log(r2),qlogis(p2)),fn21,
                 method="BFGS",control=list(fnscale=-1))
  r1 <- exp(opt21$par[1]); p1 <- plogis(opt21$par[2])
  r2 <- exp(opt21$par[3]); p2 <- plogis(opt21$par[4])

  fn31 <- function(par){
    a1 <- exp(par[1]); a2 <- exp(par[2])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      logSx <- logS2(x,r2,p2)
      logr1 <- log1mexp(logS2(y,r2,p2)-logSx)
      logr2 <- log1mexp(logS2(y-1,r2,p2)-logSx)
      val <- val + sum(log_diff_pow_log(logr1,logr2,a2))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      logSy <- logS1(y,r1,p1)
      logr1 <- log1mexp(logS1(x,r1,p1)-logSy)
      logr2 <- log1mexp(logS1(x-1,r1,p1)-logSy)
      val <- val + sum(log_diff_pow_log(logr1,logr2,a1))
    }

    val
  }

  grid_a1 <- seq(0.1,2,by=0.1)
  grid_a2 <- seq(0.1,2,by=0.1)
  best_val <- -Inf; best_a1 <- 1; best_a2 <- 1

  for (ga1 in grid_a1){
    for (ga2 in grid_a2){
      v <- fn31(c(log(ga1),log(ga2)))
      if (is.finite(v) && v > best_val){
        best_val <- v; best_a1 <- ga1; best_a2 <- ga2
      }
    }
  }

  opt31 <- optim(c(log(best_a1),log(best_a2)),fn31,
                 method="BFGS",control=list(fnscale=-1))
  alpha1 <- exp(opt31$par[1]); alpha2 <- exp(opt31$par[2])

  fn41 <- function(par){
    r1 <- exp(par[1]); p1 <- plogis(par[2])
    r2 <- exp(par[3]); p2 <- plogis(par[4])
    alpha1 <- exp(par[5]); alpha2 <- exp(par[6])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      logSx <- logS2(x,r2,p2)
      logr1 <- log1mexp(logS2(y,r2,p2)-logSx)
      logr2 <- log1mexp(logS2(y-1,r2,p2)-logSx)
      val <- val + sum(logf1(x,r1,p1)) + sum(logSx) +
        sum(log_diff_pow_log(logr1,logr2,alpha2))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      logSy <- logS1(y,r1,p1)
      logr1 <- log1mexp(logS1(x,r1,p1)-logSy)
      logr2 <- log1mexp(logS1(x-1,r1,p1)-logSy)
      val <- val + sum(logSy) + sum(logf2(y,r2,p2)) +
        sum(log_diff_pow_log(logr1,logr2,alpha1))
    }

    if (length(id_eq)){
      val <- val + sum(logf1(X[id_eq],r1,p1)) +
        sum(logf2(Y[id_eq],r2,p2))
    }

    val
  }

  opt41 <- optim(c(log(r1),qlogis(p1),log(r2),qlogis(p2),log(alpha1),log(alpha2)),
                 fn41,method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))

  par_hat <- c(exp(opt41$par[1]),plogis(opt41$par[2]),
               exp(opt41$par[3]),plogis(opt41$par[4]),
               exp(opt41$par[5]),exp(opt41$par[6]))
  names(par_hat) <- c("r1","p1","r2","p2","alpha1","alpha2")

  logLik <- opt41$value
  aic <- -2*logLik + 2*length(opt41$par)
  bic <- -2*logLik + log(nrow(df))*length(opt41$par)
  conv <- opt41$convergence

  list(par=par_hat,logLik=logLik,AIC=aic,BIC=bic,conv=conv)
}

# FR
fit_BPD2 <- function(df){
  X <- df$X
  Y <- df$Y

  id_lt <- which(X < Y)
  id_gt <- which(X > Y)
  id_eq <- which(X == Y)
  Tm <- pmin(X,Y)

  lam1 <- mean(X); lam2 <- mean(Y)

  logf1 <- function(x,lam1) dpois(x,lam1,log=TRUE)
  logf2 <- function(x,lam2) dpois(x,lam2,log=TRUE)
  logS1 <- function(x,lam1) ppois(x,lam1,lower.tail=FALSE,log.p=TRUE)
  logS2 <- function(x,lam2) ppois(x,lam2,lower.tail=FALSE,log.p=TRUE)

  fn11 <- function(par){
    lam1 <- exp(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],lam1))
    if (length(id_gt)) val <- val + sum(logS1(Tm[id_gt],lam1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],lam1))
    val
  }

  opt11 <- optim(log(lam1),fn11,method="BFGS",control=list(fnscale=-1))
  lam1 <- exp(opt11$par[1])

  fn12 <- function(par){
    lam2 <- exp(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(logS2(Tm[id_lt],lam2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],lam2))
    if (length(id_eq)) val <- val + sum(logf2(Tm[id_eq],lam2))
    val
  }

  opt12 <- optim(log(lam2),fn12,method="BFGS",control=list(fnscale=-1))
  lam2 <- exp(opt12$par[1])

  fn21 <- function(par){
    lam1 <- exp(par[1]); lam2 <- exp(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],lam1)) + sum(logS2(Tm[id_lt],lam2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],lam2)) + sum(logS1(Tm[id_gt],lam1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],lam1)) + sum(logf2(Tm[id_eq],lam2))
    val
  }

  opt21 <- optim(log(c(lam1,lam2)),fn21,method="BFGS",control=list(fnscale=-1))
  lam1 <- exp(opt21$par[1]); lam2 <- exp(opt21$par[2])

  fn31 <- function(par){
    a1 <- exp(par[1]); a2 <- exp(par[2])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      logSx <- logS2(x,lam2)
      logr1 <- logS2(y-1,lam2)-logSx
      logr2 <- logS2(y,lam2)-logSx
      val <- val + sum(log_diff_pow_log(logr1,logr2,a2))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      logSy <- logS1(y,lam1)
      logr1 <- logS1(x-1,lam1)-logSy
      logr2 <- logS1(x,lam1)-logSy
      val <- val + sum(log_diff_pow_log(logr1,logr2,a1))
    }

    val
  }

  grid_a1 <- seq(0.1,2,by=0.1)
  grid_a2 <- seq(0.1,2,by=0.1)
  best_val <- -Inf; best_a1 <- 1; best_a2 <- 1

  for (ga1 in grid_a1){
    for (ga2 in grid_a2){
      v <- fn31(c(log(ga1),log(ga2)))
      if (is.finite(v) && v > best_val){
        best_val <- v; best_a1 <- ga1; best_a2 <- ga2
      }
    }
  }

  opt31 <- optim(c(log(best_a1),log(best_a2)),fn31,
                 method="BFGS",control=list(fnscale=-1))
  alpha1 <- exp(opt31$par[1]); alpha2 <- exp(opt31$par[2])

  fn41 <- function(par){
    lam1 <- exp(par[1]); lam2 <- exp(par[2])
    alpha1 <- exp(par[3]); alpha2 <- exp(par[4])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      logSx <- logS2(x,lam2)
      logr1 <- logS2(y-1,lam2)-logSx
      logr2 <- logS2(y,lam2)-logSx
      val <- val + sum(logf1(x,lam1)) + sum(logSx) +
        sum(log_diff_pow_log(logr1,logr2,alpha2))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      logSy <- logS1(y,lam1)
      logr1 <- logS1(x-1,lam1)-logSy
      logr2 <- logS1(x,lam1)-logSy
      val <- val + sum(logSy) + sum(logf2(y,lam2)) +
        sum(log_diff_pow_log(logr1,logr2,alpha1))
    }

    if (length(id_eq)){
      val <- val + sum(logf1(X[id_eq],lam1)) +
        sum(logf2(Y[id_eq],lam2))
    }

    val
  }

  opt41 <- optim(log(c(lam1,lam2,alpha1,alpha2)),fn41,
                 method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))

  par_hat <- exp(opt41$par)
  names(par_hat) <- c("lam1","lam2","alpha1","alpha2")

  logLik <- opt41$value
  aic <- -2*logLik + 2*length(opt41$par)
  bic <- -2*logLik + log(nrow(df))*length(opt41$par)
  conv <- opt41$convergence

  list(par=par_hat,logLik=logLik,AIC=aic,BIC=bic,conv=conv)
}

fit_BGD2 <- function(df){
  X <- df$X
  Y <- df$Y

  id_lt <- which(X < Y)
  id_gt <- which(X > Y)
  id_eq <- which(X == Y)
  Tm <- pmin(X,Y)

  p1 <- 1/(1+mean(X)); p2 <- 1/(1+mean(Y))

  logf1 <- function(x,p1) dgeom(x,p1,log=TRUE)
  logf2 <- function(x,p2) dgeom(x,p2,log=TRUE)
  logS1 <- function(x,p1) pgeom(x,p1,lower.tail=FALSE,log.p=TRUE)
  logS2 <- function(x,p2) pgeom(x,p2,lower.tail=FALSE,log.p=TRUE)

  fn11 <- function(par){
    p1 <- plogis(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],p1))
    if (length(id_gt)) val <- val + sum(logS1(Tm[id_gt],p1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],p1))
    val
  }

  opt11 <- optim(qlogis(p1),fn11,method="BFGS",control=list(fnscale=-1))
  p1 <- plogis(opt11$par[1])

  fn12 <- function(par){
    p2 <- plogis(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(logS2(Tm[id_lt],p2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],p2))
    if (length(id_eq)) val <- val + sum(logf2(Tm[id_eq],p2))
    val
  }

  opt12 <- optim(qlogis(p2),fn12,method="BFGS",control=list(fnscale=-1))
  p2 <- plogis(opt12$par[1])

  fn21 <- function(par){
    p1 <- plogis(par[1]); p2 <- plogis(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],p1)) + sum(logS2(Tm[id_lt],p2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],p2)) + sum(logS1(Tm[id_gt],p1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],p1)) + sum(logf2(Tm[id_eq],p2))
    val
  }

  opt21 <- optim(qlogis(c(p1,p2)),fn21,method="BFGS",control=list(fnscale=-1))
  p1 <- plogis(opt21$par[1]); p2 <- plogis(opt21$par[2])

  fn31 <- function(par){
    a1 <- exp(par[1]); a2 <- exp(par[2])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      logSx <- logS2(x,p2)
      logr1 <- logS2(y-1,p2)-logSx
      logr2 <- logS2(y,p2)-logSx
      val <- val + sum(log_diff_pow_log(logr1,logr2,a2))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      logSy <- logS1(y,p1)
      logr1 <- logS1(x-1,p1)-logSy
      logr2 <- logS1(x,p1)-logSy
      val <- val + sum(log_diff_pow_log(logr1,logr2,a1))
    }

    val
  }

  grid_a1 <- seq(0.1,2,by=0.1)
  grid_a2 <- seq(0.1,2,by=0.1)
  best_val <- -Inf; best_a1 <- 1; best_a2 <- 1

  for (ga1 in grid_a1){
    for (ga2 in grid_a2){
      v <- fn31(c(log(ga1),log(ga2)))
      if (is.finite(v) && v > best_val){
        best_val <- v; best_a1 <- ga1; best_a2 <- ga2
      }
    }
  }

  opt31 <- optim(c(log(best_a1),log(best_a2)),fn31,
                 method="BFGS",control=list(fnscale=-1))
  alpha1 <- exp(opt31$par[1]); alpha2 <- exp(opt31$par[2])

  fn41 <- function(par){
    p1 <- plogis(par[1]); p2 <- plogis(par[2])
    alpha1 <- exp(par[3]); alpha2 <- exp(par[4])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      logSx <- logS2(x,p2)
      logr1 <- logS2(y-1,p2)-logSx
      logr2 <- logS2(y,p2)-logSx
      val <- val + sum(logf1(x,p1)) + sum(logSx) +
        sum(log_diff_pow_log(logr1,logr2,alpha2))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      logSy <- logS1(y,p1)
      logr1 <- logS1(x-1,p1)-logSy
      logr2 <- logS1(x,p1)-logSy
      val <- val + sum(logSy) + sum(logf2(y,p2)) +
        sum(log_diff_pow_log(logr1,logr2,alpha1))
    }

    if (length(id_eq)){
      val <- val + sum(logf1(X[id_eq],p1)) +
        sum(logf2(Y[id_eq],p2))
    }

    val
  }

  opt41 <- optim(c(qlogis(p1),qlogis(p2),log(alpha1),log(alpha2)),fn41,
                 method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))

  par_hat <- c(plogis(opt41$par[1:2]),exp(opt41$par[3:4]))
  names(par_hat) <- c("p1","p2","alpha1","alpha2")

  logLik <- opt41$value
  aic <- -2*logLik + 2*length(opt41$par)
  bic <- -2*logLik + log(nrow(df))*length(opt41$par)
  conv <- opt41$convergence

  list(par=par_hat,logLik=logLik,AIC=aic,BIC=bic,conv=conv)
}

fit_BNBD2 <- function(df){
  X <- df$X
  Y <- df$Y

  id_lt <- which(X < Y)
  id_gt <- which(X > Y)
  id_eq <- which(X == Y)
  Tm <- pmin(X,Y)

  nb_init <- function(z){
    mu <- mean(z); vv <- var(z)
    if (vv > mu) r <- mu^2/(vv-mu) else r <- 100
    p <- r/(r+mu)
    c(r=r,p=p)
  }

  ini1 <- nb_init(X); ini2 <- nb_init(Y)
  r1 <- ini1["r"]; p1 <- ini1["p"]
  r2 <- ini2["r"]; p2 <- ini2["p"]

  logf1 <- function(x,r1,p1) dnbinom(x,size=r1,prob=p1,log=TRUE)
  logf2 <- function(x,r2,p2) dnbinom(x,size=r2,prob=p2,log=TRUE)
  logS1 <- function(x,r1,p1) pnbinom(x,size=r1,prob=p1,lower.tail=FALSE,log.p=TRUE)
  logS2 <- function(x,r2,p2) pnbinom(x,size=r2,prob=p2,lower.tail=FALSE,log.p=TRUE)

  fn11 <- function(par){
    r1 <- exp(par[1]); p1 <- plogis(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],r1,p1))
    if (length(id_gt)) val <- val + sum(logS1(Tm[id_gt],r1,p1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],r1,p1))
    val
  }

  opt11 <- optim(c(log(r1),qlogis(p1)),fn11,method="BFGS",control=list(fnscale=-1))
  r1 <- exp(opt11$par[1]); p1 <- plogis(opt11$par[2])

  fn12 <- function(par){
    r2 <- exp(par[1]); p2 <- plogis(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(logS2(Tm[id_lt],r2,p2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],r2,p2))
    if (length(id_eq)) val <- val + sum(logf2(Tm[id_eq],r2,p2))
    val
  }

  opt12 <- optim(c(log(r2),qlogis(p2)),fn12,method="BFGS",control=list(fnscale=-1))
  r2 <- exp(opt12$par[1]); p2 <- plogis(opt12$par[2])

  fn21 <- function(par){
    r1 <- exp(par[1]); p1 <- plogis(par[2])
    r2 <- exp(par[3]); p2 <- plogis(par[4])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],r1,p1)) + sum(logS2(Tm[id_lt],r2,p2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],r2,p2)) + sum(logS1(Tm[id_gt],r1,p1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],r1,p1)) + sum(logf2(Tm[id_eq],r2,p2))
    val
  }

  opt21 <- optim(c(log(r1),qlogis(p1),log(r2),qlogis(p2)),fn21,
                 method="BFGS",control=list(fnscale=-1))
  r1 <- exp(opt21$par[1]); p1 <- plogis(opt21$par[2])
  r2 <- exp(opt21$par[3]); p2 <- plogis(opt21$par[4])

  fn31 <- function(par){
    a1 <- exp(par[1]); a2 <- exp(par[2])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      logSx <- logS2(x,r2,p2)
      logr1 <- logS2(y-1,r2,p2)-logSx
      logr2 <- logS2(y,r2,p2)-logSx
      val <- val + sum(log_diff_pow_log(logr1,logr2,a2))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      logSy <- logS1(y,r1,p1)
      logr1 <- logS1(x-1,r1,p1)-logSy
      logr2 <- logS1(x,r1,p1)-logSy
      val <- val + sum(log_diff_pow_log(logr1,logr2,a1))
    }

    val
  }

  grid_a1 <- seq(0.1,2,by=0.1)
  grid_a2 <- seq(0.1,2,by=0.1)
  best_val <- -Inf; best_a1 <- 1; best_a2 <- 1

  for (ga1 in grid_a1){
    for (ga2 in grid_a2){
      v <- fn31(c(log(ga1),log(ga2)))
      if (is.finite(v) && v > best_val){
        best_val <- v; best_a1 <- ga1; best_a2 <- ga2
      }
    }
  }

  opt31 <- optim(c(log(best_a1),log(best_a2)),fn31,
                 method="BFGS",control=list(fnscale=-1))
  alpha1 <- exp(opt31$par[1]); alpha2 <- exp(opt31$par[2])

  fn41 <- function(par){
    r1 <- exp(par[1]); p1 <- plogis(par[2])
    r2 <- exp(par[3]); p2 <- plogis(par[4])
    alpha1 <- exp(par[5]); alpha2 <- exp(par[6])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      logSx <- logS2(x,r2,p2)
      logr1 <- logS2(y-1,r2,p2)-logSx
      logr2 <- logS2(y,r2,p2)-logSx
      val <- val + sum(logf1(x,r1,p1)) + sum(logSx) +
        sum(log_diff_pow_log(logr1,logr2,alpha2))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      logSy <- logS1(y,r1,p1)
      logr1 <- logS1(x-1,r1,p1)-logSy
      logr2 <- logS1(x,r1,p1)-logSy
      val <- val + sum(logSy) + sum(logf2(y,r2,p2)) +
        sum(log_diff_pow_log(logr1,logr2,alpha1))
    }

    if (length(id_eq)){
      val <- val + sum(logf1(X[id_eq],r1,p1)) +
        sum(logf2(Y[id_eq],r2,p2))
    }

    val
  }

  opt41 <- optim(c(log(r1),qlogis(p1),log(r2),qlogis(p2),log(alpha1),log(alpha2)),
                 fn41,method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))

  par_hat <- c(exp(opt41$par[1]),plogis(opt41$par[2]),
               exp(opt41$par[3]),plogis(opt41$par[4]),
               exp(opt41$par[5]),exp(opt41$par[6]))
  names(par_hat) <- c("r1","p1","r2","p2","alpha1","alpha2")

  logLik <- opt41$value
  aic <- -2*logLik + 2*length(opt41$par)
  bic <- -2*logLik + log(nrow(df))*length(opt41$par)
  conv <- opt41$convergence

  list(par=par_hat,logLik=logLik,AIC=aic,BIC=bic,conv=conv)
}

# LR
fit_BPD3 <- function(df){
  X <- df$X
  Y <- df$Y

  id_lt <- which(X < Y)
  id_gt <- which(X > Y)
  id_eq <- which(X == Y)
  Tm <- pmin(X,Y)

  lam1 <- mean(X); lam2 <- mean(Y)

  logf1 <- function(x,lam1) dpois(x,lam1,log=TRUE)
  logf2 <- function(x,lam2) dpois(x,lam2,log=TRUE)
  logS1 <- function(x,lam1) ppois(x,lam1,lower.tail=FALSE,log.p=TRUE)
  logS2 <- function(x,lam2) ppois(x,lam2,lower.tail=FALSE,log.p=TRUE)

  logh1 <- function(x,lam11) dpois(x,lam11,log=TRUE)
  logh2 <- function(x,lam22) dpois(x,lam22,log=TRUE)
  logH1 <- function(x,lam11) ppois(x,lam11,lower.tail=FALSE,log.p=TRUE)
  logH2 <- function(x,lam22) ppois(x,lam22,lower.tail=FALSE,log.p=TRUE)

  fn11 <- function(par){
    lam1 <- exp(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],lam1))
    if (length(id_gt)) val <- val + sum(logS1(Tm[id_gt],lam1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],lam1))
    val
  }

  opt11 <- optim(log(lam1),fn11,method="BFGS",control=list(fnscale=-1))
  lam1 <- exp(opt11$par[1])

  fn12 <- function(par){
    lam2 <- exp(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(logS2(Tm[id_lt],lam2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],lam2))
    if (length(id_eq)) val <- val + sum(logf2(Tm[id_eq],lam2))
    val
  }

  opt12 <- optim(log(lam2),fn12,method="BFGS",control=list(fnscale=-1))
  lam2 <- exp(opt12$par[1])

  fn21 <- function(par){
    lam1 <- exp(par[1]); lam2 <- exp(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],lam1)) + sum(logS2(Tm[id_lt],lam2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],lam2)) + sum(logS1(Tm[id_gt],lam1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],lam1)) + sum(logf2(Tm[id_eq],lam2))
    val
  }

  opt21 <- optim(log(c(lam1,lam2)),fn21,method="BFGS",control=list(fnscale=-1))
  lam1 <- exp(opt21$par[1]); lam2 <- exp(opt21$par[2])

  fn31 <- function(par){
    lam11 <- exp(par[1]); lam22 <- exp(par[2])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      val <- val + sum(logh2(y,lam22)) - sum(logH2(x,lam22))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      val <- val + sum(logh1(x,lam11)) - sum(logH1(y,lam11))
    }

    val
  }

  opt31 <- optim(log(c(lam1,lam2)),fn31,method="BFGS",control=list(fnscale=-1))
  lam11 <- exp(opt31$par[1]); lam22 <- exp(opt31$par[2])

  fn41 <- function(par){
    lam1 <- exp(par[1]); lam2 <- exp(par[2])
    lam11 <- exp(par[3]); lam22 <- exp(par[4])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      val <- val + sum(logf1(x,lam1)) + sum(logS2(x,lam2)) +
        sum(logh2(y,lam22)) - sum(logH2(x,lam22))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      val <- val + sum(logS1(y,lam1)) + sum(logf2(y,lam2)) +
        sum(logh1(x,lam11)) - sum(logH1(y,lam11))
    }

    if (length(id_eq)){
      val <- val + sum(logf1(X[id_eq],lam1)) +
        sum(logf2(Y[id_eq],lam2))
    }

    val
  }

  opt41 <- optim(log(c(lam1,lam2,lam11,lam22)),fn41,
                 method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))

  par_hat <- exp(opt41$par)
  names(par_hat) <- c("lam1","lam2","lam11","lam22")

  logLik <- opt41$value
  aic <- -2*logLik + 2*length(opt41$par)
  bic <- -2*logLik + log(nrow(df))*length(opt41$par)
  conv <- opt41$convergence

  list(par=par_hat,logLik=logLik,AIC=aic,BIC=bic,conv=conv)
}

fit_BGD3 <- function(df){
  X <- df$X
  Y <- df$Y

  id_lt <- which(X < Y)
  id_gt <- which(X > Y)
  id_eq <- which(X == Y)
  Tm <- pmin(X,Y)

  p1 <- 1/(1+mean(X)); p2 <- 1/(1+mean(Y))

  logf1 <- function(x,p1) dgeom(x,p1,log=TRUE)
  logf2 <- function(x,p2) dgeom(x,p2,log=TRUE)
  logS1 <- function(x,p1) pgeom(x,p1,lower.tail=FALSE,log.p=TRUE)
  logS2 <- function(x,p2) pgeom(x,p2,lower.tail=FALSE,log.p=TRUE)

  logh1 <- function(x,p11) dgeom(x,p11,log=TRUE)
  logh2 <- function(x,p22) dgeom(x,p22,log=TRUE)
  logH1 <- function(x,p11) pgeom(x,p11,lower.tail=FALSE,log.p=TRUE)
  logH2 <- function(x,p22) pgeom(x,p22,lower.tail=FALSE,log.p=TRUE)

  fn11 <- function(par){
    p1 <- plogis(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],p1))
    if (length(id_gt)) val <- val + sum(logS1(Tm[id_gt],p1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],p1))
    val
  }

  opt11 <- optim(qlogis(p1),fn11,method="BFGS",control=list(fnscale=-1))
  p1 <- plogis(opt11$par[1])

  fn12 <- function(par){
    p2 <- plogis(par[1])
    val <- 0
    if (length(id_lt)) val <- val + sum(logS2(Tm[id_lt],p2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],p2))
    if (length(id_eq)) val <- val + sum(logf2(Tm[id_eq],p2))
    val
  }

  opt12 <- optim(qlogis(p2),fn12,method="BFGS",control=list(fnscale=-1))
  p2 <- plogis(opt12$par[1])

  fn21 <- function(par){
    p1 <- plogis(par[1]); p2 <- plogis(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],p1)) + sum(logS2(Tm[id_lt],p2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],p2)) + sum(logS1(Tm[id_gt],p1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],p1)) + sum(logf2(Tm[id_eq],p2))
    val
  }

  opt21 <- optim(qlogis(c(p1,p2)),fn21,method="BFGS",control=list(fnscale=-1))
  p1 <- plogis(opt21$par[1]); p2 <- plogis(opt21$par[2])

  fn31 <- function(par){
    p11 <- plogis(par[1]); p22 <- plogis(par[2])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      val <- val + sum(logh2(y,p22)) - sum(logH2(x,p22))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      val <- val + sum(logh1(x,p11)) - sum(logH1(y,p11))
    }

    val
  }

  opt31 <- optim(qlogis(c(p1,p2)),fn31,method="BFGS",control=list(fnscale=-1))
  p11 <- plogis(opt31$par[1]); p22 <- plogis(opt31$par[2])

  fn41 <- function(par){
    p1 <- plogis(par[1]); p2 <- plogis(par[2])
    p11 <- plogis(par[3]); p22 <- plogis(par[4])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      val <- val + sum(logf1(x,p1)) + sum(logS2(x,p2)) +
        sum(logh2(y,p22)) - sum(logH2(x,p22))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      val <- val + sum(logS1(y,p1)) + sum(logf2(y,p2)) +
        sum(logh1(x,p11)) - sum(logH1(y,p11))
    }

    if (length(id_eq)){
      val <- val + sum(logf1(X[id_eq],p1)) +
        sum(logf2(Y[id_eq],p2))
    }

    val
  }

  opt41 <- optim(c(qlogis(p1),qlogis(p2),qlogis(p11),qlogis(p22)),fn41,
                 method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))

  par_hat <- plogis(opt41$par)
  names(par_hat) <- c("p1","p2","p11","p22")

  logLik <- opt41$value
  aic <- -2*logLik + 2*length(opt41$par)
  bic <- -2*logLik + log(nrow(df))*length(opt41$par)
  conv <- opt41$convergence

  list(par=par_hat,logLik=logLik,AIC=aic,BIC=bic,conv=conv)
}

fit_BNBD3 <- function(df){
  X <- df$X
  Y <- df$Y

  id_lt <- which(X < Y)
  id_gt <- which(X > Y)
  id_eq <- which(X == Y)
  Tm <- pmin(X,Y)

  nb_init <- function(z){
    mu <- mean(z); vv <- var(z)
    if (vv > mu) r <- mu^2/(vv-mu) else r <- 100
    p <- r/(r+mu)
    c(r=r,p=p)
  }

  ini1 <- nb_init(X); ini2 <- nb_init(Y)
  r1 <- ini1["r"]; p1 <- ini1["p"]
  r2 <- ini2["r"]; p2 <- ini2["p"]

  logf1 <- function(x,r1,p1) dnbinom(x,size=r1,prob=p1,log=TRUE)
  logf2 <- function(x,r2,p2) dnbinom(x,size=r2,prob=p2,log=TRUE)
  logS1 <- function(x,r1,p1) pnbinom(x,size=r1,prob=p1,lower.tail=FALSE,log.p=TRUE)
  logS2 <- function(x,r2,p2) pnbinom(x,size=r2,prob=p2,lower.tail=FALSE,log.p=TRUE)

  logh1 <- function(x,r11,p11) dnbinom(x,size=r11,prob=p11,log=TRUE)
  logh2 <- function(x,r22,p22) dnbinom(x,size=r22,prob=p22,log=TRUE)
  logH1 <- function(x,r11,p11) pnbinom(x,size=r11,prob=p11,lower.tail=FALSE,log.p=TRUE)
  logH2 <- function(x,r22,p22) pnbinom(x,size=r22,prob=p22,lower.tail=FALSE,log.p=TRUE)

  fn11 <- function(par){
    r1 <- exp(par[1]); p1 <- plogis(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],r1,p1))
    if (length(id_gt)) val <- val + sum(logS1(Tm[id_gt],r1,p1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],r1,p1))
    val
  }

  opt11 <- optim(c(log(r1),qlogis(p1)),fn11,method="BFGS",control=list(fnscale=-1))
  r1 <- exp(opt11$par[1]); p1 <- plogis(opt11$par[2])

  fn12 <- function(par){
    r2 <- exp(par[1]); p2 <- plogis(par[2])
    val <- 0
    if (length(id_lt)) val <- val + sum(logS2(Tm[id_lt],r2,p2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],r2,p2))
    if (length(id_eq)) val <- val + sum(logf2(Tm[id_eq],r2,p2))
    val
  }

  opt12 <- optim(c(log(r2),qlogis(p2)),fn12,method="BFGS",control=list(fnscale=-1))
  r2 <- exp(opt12$par[1]); p2 <- plogis(opt12$par[2])

  fn21 <- function(par){
    r1 <- exp(par[1]); p1 <- plogis(par[2])
    r2 <- exp(par[3]); p2 <- plogis(par[4])
    val <- 0
    if (length(id_lt)) val <- val + sum(logf1(Tm[id_lt],r1,p1)) + sum(logS2(Tm[id_lt],r2,p2))
    if (length(id_gt)) val <- val + sum(logf2(Tm[id_gt],r2,p2)) + sum(logS1(Tm[id_gt],r1,p1))
    if (length(id_eq)) val <- val + sum(logf1(Tm[id_eq],r1,p1)) + sum(logf2(Tm[id_eq],r2,p2))
    val
  }

  opt21 <- optim(c(log(r1),qlogis(p1),log(r2),qlogis(p2)),fn21,
                 method="BFGS",control=list(fnscale=-1))
  r1 <- exp(opt21$par[1]); p1 <- plogis(opt21$par[2])
  r2 <- exp(opt21$par[3]); p2 <- plogis(opt21$par[4])

  fn31 <- function(par){
    r11 <- exp(par[1]); p11 <- plogis(par[2])
    r22 <- exp(par[3]); p22 <- plogis(par[4])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      val <- val + sum(logh2(y,r22,p22)) - sum(logH2(x,r22,p22))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      val <- val + sum(logh1(x,r11,p11)) - sum(logH1(y,r11,p11))
    }

    val
  }

  opt31 <- optim(c(log(r1),qlogis(p1),log(r2),qlogis(p2)),fn31,
                 method="BFGS",control=list(fnscale=-1))
  r11 <- exp(opt31$par[1]); p11 <- plogis(opt31$par[2])
  r22 <- exp(opt31$par[3]); p22 <- plogis(opt31$par[4])

  fn41 <- function(par){
    r1 <- exp(par[1]); p1 <- plogis(par[2])
    r2 <- exp(par[3]); p2 <- plogis(par[4])
    r11 <- exp(par[5]); p11 <- plogis(par[6])
    r22 <- exp(par[7]); p22 <- plogis(par[8])
    val <- 0

    if (length(id_lt)){
      x <- X[id_lt]; y <- Y[id_lt]
      val <- val + sum(logf1(x,r1,p1)) + sum(logS2(x,r2,p2)) +
        sum(logh2(y,r22,p22)) - sum(logH2(x,r22,p22))
    }

    if (length(id_gt)){
      y <- Y[id_gt]; x <- X[id_gt]
      val <- val + sum(logS1(y,r1,p1)) + sum(logf2(y,r2,p2)) +
        sum(logh1(x,r11,p11)) - sum(logH1(y,r11,p11))
    }

    if (length(id_eq)){
      val <- val + sum(logf1(X[id_eq],r1,p1)) +
        sum(logf2(Y[id_eq],r2,p2))
    }

    val
  }

  opt41 <- optim(c(log(r1),qlogis(p1),log(r2),qlogis(p2),
                   log(r11),qlogis(p11),log(r22),qlogis(p22)),
                 fn41,method="BFGS",control=list(fnscale=-1))
  opt41 = optim(par=opt41$par,fn41,method="BFGS",control=list(fnscale=-1))

  par_hat <- c(exp(opt41$par[1]),plogis(opt41$par[2]),
               exp(opt41$par[3]),plogis(opt41$par[4]),
               exp(opt41$par[5]),plogis(opt41$par[6]),
               exp(opt41$par[7]),plogis(opt41$par[8]))
  names(par_hat) <- c("r1","p1","r2","p2","r11","p11","r22","p22")

  logLik <- opt41$value
  aic <- -2*logLik + 2*length(opt41$par)
  bic <- -2*logLik + log(nrow(df))*length(opt41$par)
  conv <- opt41$convergence

  list(par=par_hat,logLik=logLik,AIC=aic,BIC=bic,conv=conv)
}

# Binomial models: integer size estimation

bbd_log1mexp <- function(z) {
  out <- rep(NaN, length(z))
  ok <- !is.na(z) & z <= 0
  id1 <- ok & z < -log(2)
  id2 <- ok & !id1
  out[id1] <- log1p(-exp(z[id1]))
  out[id2] <- log(-expm1(z[id2]))
  out
}

bbd_logpowered_increment <- function(logA, logd, alpha) {
  # Computes log{A^alpha - (A-d)^alpha} stably.
  if (!is.finite(alpha) || alpha <= 0) return(rep(NaN, length(logA)))
  t <- logd - logA
  if (anyNA(t) || any(t > 1e-7)) return(rep(NaN, length(t)))
  t <- pmin(t, 0)
  lc <- t
  id <- which(t >= -36)
  if (length(id)) lc[id] <- log(-bbd_log1mexp(t[id]))
  z <- log(alpha) + lc
  lm <- z
  mid <- which(z >= -36 & z < log(745))
  if (length(mid)) lm[mid] <- log(-expm1(-exp(z[mid])))
  lm[z >= log(745)] <- 0
  alpha * logA + lm
}

bbd_prepare <- function(df) {
  if (!is.data.frame(df) || !all(c('X','Y') %in% names(df)) || !nrow(df))
    stop('df must have numeric columns X and Y and at least one observation.')
  x <- df$X; y <- df$Y
  if (!is.numeric(x) || !is.numeric(y) ||
      any(!is.finite(x)) || any(!is.finite(y)) ||
      any(x < 0) || any(y < 0) ||
      any(x != floor(x)) || any(y != floor(y)))
    stop('X and Y must be uncensored nonnegative integer counts, without NA.')
  if (!any(x > y) || !any(x < y))
    warning('Only one failure ordering is observed; some dependence parameters may be poorly identified.')
  d <- aggregate(rep.int(1L, length(x)), by=list(X=x,Y=y), FUN=sum)
  names(d)[3] <- 'w'
  d <- d[order(d$X,d$Y),,drop=FALSE]
  d$X <- as.integer(d$X); d$Y <- as.integer(d$Y)
  rownames(d) <- NULL
  list(d=d, lt=which(d$X < d$Y), gt=which(d$X > d$Y),
       eq=which(d$X == d$Y), n=length(x),
       max_x=max(x), max_y=max(y),
       mom=c(X=mean(x),Y=mean(y)),
       var=c(X=var(x),Y=var(y)))
}

bbd_decode <- function(theta, model) {
  a <- plogis(theta[1:2])
  if (model == 3L) {
    z <- c(p1=a[1],p2=a[2],p11=plogis(theta[3]),p22=plogis(theta[4]))
  } else {
    z <- c(p1=a[1],p2=a[2],alpha1=exp(theta[3]),alpha2=exp(theta[4]))
  }
  z
}

bbd_logres <- function(u, v, size, prob, alpha, model) {
  ls_u <- pbinom(u, size=size, prob=prob, lower.tail=FALSE, log.p=TRUE)
  ld <- dbinom(v, size=size, prob=prob, log=TRUE) - ls_u
  if (model == 1L) {
    ls_v <- pbinom(v, size=size, prob=prob, lower.tail=FALSE, log.p=TRUE)
    delta <- ls_v - ls_u
    if (anyNA(delta) || any(delta > 1e-7)) return(rep(NaN,length(u)))
    logA <- bbd_log1mexp(pmin(delta,0))
  } else {
    ls_prev <- pbinom(v-1, size=size, prob=prob, lower.tail=FALSE, log.p=TRUE)
    logA <- ls_prev - ls_u
    if (anyNA(logA) || any(logA > 1e-7)) return(rep(NaN,length(u)))
    logA <- pmin(logA,0)
  }
  bbd_logpowered_increment(logA, ld, alpha)
}

bbd_ll <- function(theta, nsize, model, ctx, first_only=FALSE) {
  if (length(theta) != 4L || any(!is.finite(theta))) return(-1e100)
  if (length(nsize) != 2L || any(nsize < c(ctx$max_x,ctx$max_y))) return(-1e100)
  par <- bbd_decode(theta,model)
  if (any(!is.finite(par)) || any(par <= 0) || any(par >= 1 & names(par) %in% c('p1','p2','p11','p22')))
    return(-1e100)
  n1 <- nsize[1]; n2 <- nsize[2]
  p1 <- par['p1']; p2 <- par['p2']
  d <- ctx$d; ll <- numeric(nrow(d))
  lt <- ctx$lt; gt <- ctx$gt; eq <- ctx$eq
  if (length(lt)) {
    u <- d$X[lt]; v <- d$Y[lt]
    ll[lt] <- dbinom(u,n1,p1,log=TRUE) +
      pbinom(u,n2,p2,lower.tail=FALSE,log.p=TRUE)
    if (!first_only) {
      if (model == 3L)
        ll[lt] <- ll[lt] + dbinom(v,n2,par['p22'],log=TRUE) -
          pbinom(u,n2,par['p22'],lower.tail=FALSE,log.p=TRUE)
      else
        ll[lt] <- ll[lt] + bbd_logres(u,v,n2,p2,par['alpha2'],model)
    }
  }
  if (length(gt)) {
    u <- d$Y[gt]; v <- d$X[gt]
    ll[gt] <- pbinom(u,n1,p1,lower.tail=FALSE,log.p=TRUE) +
      dbinom(u,n2,p2,log=TRUE)
    if (!first_only) {
      if (model == 3L)
        ll[gt] <- ll[gt] + dbinom(v,n1,par['p11'],log=TRUE) -
          pbinom(u,n1,par['p11'],lower.tail=FALSE,log.p=TRUE)
      else
        ll[gt] <- ll[gt] + bbd_logres(u,v,n1,p1,par['alpha1'],model)
    }
  }
  if (length(eq))
    ll[eq] <- dbinom(d$X[eq],n1,p1,log=TRUE) +
              dbinom(d$Y[eq],n2,p2,log=TRUE)
  if (any(!is.finite(ll)) || any(ll > 1e-7)) return(-1e100)
  ans <- sum(d$w * ll)
  if (is.finite(ans)) ans else -1e100
}

bbd_start <- function(nsize, model, ctx) {
  p1 <- max(1e-6,min(.999999,ctx$mom['X']/nsize[1]))
  p2 <- max(1e-6,min(.999999,ctx$mom['Y']/nsize[2]))
  if (model == 3L)
    c(qlogis(p1),qlogis(p2),qlogis(max(1e-6,min(.999999,.8*p1))),
                               qlogis(max(1e-6,min(.999999,.8*p2))))
  else if (model == 1L)
    c(qlogis(p1),qlogis(p2),log(.5),log(.5))
  else
    c(qlogis(p1),qlogis(p2),log(3),log(3))
}

bbd_adjust_start <- function(theta, n_old, n_new, model) {
  # Keep binomial means approximately fixed when integer size changes.
  t <- theta
  p <- plogis(t[1:2])
  p <- pmin(.99999999,pmax(1e-8,p * n_old/n_new))
  t[1:2] <- qlogis(p)
  if (model == 3L) {
    h <- plogis(t[3:4])
    h <- pmin(.99999999,pmax(1e-8,h*n_old/n_new))
    t[3:4] <- qlogis(h)
  }
  t
}

bbd_fit_fixed <- function(ctx, model, nsize, initial=NULL,
                           maxit=550L, reltol=1e-10, staged=FALSE) {
  nsize <- as.integer(nsize)
  t <- if (is.null(initial)) bbd_start(nsize,model,ctx) else initial
  if (staged) {
    fun0 <- function(b) bbd_ll(c(b,t[3:4]),nsize,model,ctx,first_only=TRUE)
    o0 <- tryCatch(optim(t[1:2],fun0,method='BFGS',
                         control=list(fnscale=-1,maxit=maxit,reltol=reltol)),
                   error=function(e) NULL)
    if (!is.null(o0) && all(is.finite(o0$par))) t[1:2] <- o0$par
    fun1 <- function(z) bbd_ll(c(t[1:2],z),nsize,model,ctx)
    o1 <- tryCatch(optim(t[3:4],fun1,method='BFGS',
                         control=list(fnscale=-1,maxit=maxit,reltol=reltol)),
                   error=function(e) NULL)
    if (!is.null(o1) && all(is.finite(o1$par))) t[3:4] <- o1$par
  }
  start_ll <- bbd_ll(t,nsize,model,ctx)
  fun <- function(q) bbd_ll(q,nsize,model,ctx)
  op <- tryCatch(optim(t,fun,method='BFGS',
                       control=list(fnscale=-1,maxit=maxit,reltol=reltol)),
                 error=function(e) NULL)
  if (is.null(op))
    return(list(nsize=nsize,theta=t,logLik=start_ll,conv=100L))
  end_ll <- fun(op$par)
  if (is.finite(end_ll) && end_ll >= start_ll)
    list(nsize=nsize,theta=op$par,logLik=end_ll,conv=op$convergence)
  else list(nsize=nsize,theta=t,logLik=start_ll,conv=100L)
}

bbd_mom_n <- function(mu, variance, minimum, cap) {
  z <- if (variance < mu) mu^2/(mu-variance) else 10*mu
  as.integer(min(cap,max(minimum,round(z))))
}

bbd_seed_sizes <- function(ctx, max_n, n_starts) {
  lo <- c(ctx$max_x,ctx$max_y)
  mid <- c(bbd_mom_n(ctx$mom[1],ctx$var[1],lo[1],max_n),
           bbd_mom_n(ctx$mom[2],ctx$var[2],lo[2],max_n))
  base <- rbind(mid,
    round(mid*c(.8,1)), round(mid*c(1,.8)),
    round(mid*c(1.3,1)),round(mid*c(1,1.3)),
    round(mid*c(.8,.8)), round(mid*c(1.5,1.5)),
    round(mid*c(3,3)), c(lo[1]+1,lo[2]+1),
    round(mid*c(10,10)), round(mid*c(30,30)),
    c(max_n,max_n))
  # Preserve the two-column size grid.
  lower <- matrix(rep(lo, each=nrow(base)), nrow=nrow(base), ncol=2L)
  base <- pmax(base, lower)
  base <- pmin(base, max_n)
  stopifnot(is.matrix(base), ncol(base) == 2L)
  base <- unique(as.data.frame(base))
  names(base) <- c('n1','n2')
  head(base,max(n_starts,1L))
}

bbd_candidates <- function(n,lower,cap) {
  jump <- unique(c(1,2,5,10,25,50,100,
                   max(1,round(.08*n)),max(1,round(.3*n)),
                   max(1,round(n))))
  cand <- c(n, n-jump, n+jump,round(n*c(.5,.75,1.5,2,4)),cap)
  sort(unique(as.integer(pmax(lower,pmin(cap,cand)))))
}

bbd_search_side <- function(cur,side,ctx,model,max_n,maxit,reltol,top=3L) {
  current <- cur$nsize
  lo <- c(ctx$max_x,ctx$max_y)
  options <- bbd_candidates(current[side],lo[side],max_n)
  score <- rep(-Inf,length(options))
  for (j in seq_along(options)) {
    nn <- current; nn[side] <- options[j]
    tt <- bbd_adjust_start(cur$theta,current,nn,model)
    score[j] <- bbd_ll(tt,nn,model,ctx)
  }
  ord <- order(score,decreasing=TRUE)
  # Always check immediate neighbors and the most promising large moves.
  essential <- which(options %in% c(current[side],current[side]-1L,current[side]+1L))
  selected <- unique(c(essential,head(ord,top)))
  best <- cur
  for (j in selected) {
    nn <- current; nn[side] <- options[j]
    if (identical(as.integer(nn),as.integer(cur$nsize))) next
    tt <- bbd_adjust_start(cur$theta,current,nn,model)
    z <- bbd_fit_fixed(ctx,model,nn,initial=tt,maxit=maxit,reltol=reltol)
    if (z$logLik > best$logLik+1e-6) best <- z
  }
  best
}

bbd_polish <- function(cur,ctx,model,max_n,maxit,reltol,rounds=3L) {
  # Exhaustively profile nearby integer sizes in each coordinate.
  for (sweep in seq_len(rounds)) {
    old <- cur$logLik
    for (side in 1:2) {
      n0 <- cur$nsize
      lower <- c(ctx$max_x,ctx$max_y)[side]
      nearby <- seq.int(max(lower,n0[side]-4L),min(max_n,n0[side]+4L))
      for (nnv in nearby) {
        nn <- n0; nn[side] <- nnv
        if (identical(as.integer(nn),as.integer(cur$nsize))) next
        tt <- bbd_adjust_start(cur$theta,cur$nsize,nn,model)
        z <- bbd_fit_fixed(ctx,model,nn,initial=tt,maxit=maxit,reltol=reltol)
        if (z$logLik > cur$logLik+1e-6) cur <- z
      }
    }
    if (cur$logLik <= old+1e-6) break
  }
  cur
}

fit_BBD_integer <- function(df,model=1L,n_starts=9L,max_n=100000L,
                            maxit=550L,reltol=1e-10,
                            n_passes=5L,local_polish=TRUE,verbose=TRUE) {
  model <- as.integer(model)
  if (length(model)!=1L || !model %in% 1:3)
    stop('model must be 1 (RHR), 2 (FR), or 3 (LR).')
  if (length(max_n)!=1L || !is.finite(max_n) || max_n<1 || max_n!=floor(max_n))
    stop('max_n must be a positive integer.')
  if (length(n_starts)!=1L || n_starts<1 || n_starts!=floor(n_starts))
    stop('n_starts must be a positive integer.')
  ctx <- bbd_prepare(df)
  if (max(c(ctx$max_x,ctx$max_y)) > max_n)
    stop('max_n must be at least max(X,Y).')
  seeds <- bbd_seed_sizes(ctx,max_n,n_starts)
  fits <- vector('list',nrow(seeds))
  for (j in seq_len(nrow(seeds))) {
    nsize <- unname(as.integer(unlist(seeds[j,])))
    if (verbose) cat('BBD',model,'start',j,'/',nrow(seeds),
                     ': n1=',nsize[1],', n2=',nsize[2],'\n',sep='')
    fits[[j]] <- bbd_fit_fixed(ctx,model,nsize,maxit=maxit,reltol=reltol,staged=TRUE)
  }
  ord <- order(vapply(fits,`[[`,numeric(1),'logLik'),decreasing=TRUE)
  # Refine the two best distinct integer starting pairs.
  finalists <- vector('list',min(2L,length(ord)))
  for (i in seq_along(finalists)) {
    cur <- fits[[ord[i]]]
    for (pass in seq_len(n_passes)) {
      old <- cur$logLik
      cur <- bbd_search_side(cur,1L,ctx,model,max_n,maxit,reltol)
      cur <- bbd_search_side(cur,2L,ctx,model,max_n,maxit,reltol)
      if (verbose) cat('  pass',pass,'n=',paste(cur$nsize,collapse=','),
                       ' logLik=',format(cur$logLik,digits=12),'\n')
      if (cur$logLik <= old+1e-6) break
    }
    if (local_polish)
      cur <- bbd_polish(cur,ctx,model,max_n,maxit,reltol)
    finalists[[i]] <- cur
  }
  which_best <- which.max(vapply(finalists,`[[`,numeric(1),'logLik'))
  best <- finalists[[which_best]]
  p <- bbd_decode(best$theta,model)
  if (model==3L)
    par <- c(p['p1'],p['p2'],p['p11'],p['p22'],n1=best$nsize[1],n2=best$nsize[2])
  else
    par <- c(p['p1'],p['p2'],n1=best$nsize[1],n2=best$nsize[2],
             p['alpha1'],p['alpha2'])
  names(par) <- if (model==3L)
    c('p1','p2','p11','p22','n1','n2') else
    c('p1','p2','n1','n2','alpha1','alpha2')
  start_table <- data.frame(start=seq_along(fits),n1=seeds$n1,n2=seeds$n2,
                            logLik=vapply(fits,`[[`,numeric(1),'logLik'),
                            conv=vapply(fits,`[[`,integer(1),'conv'))
  upper <- best$nsize >= max_n
  if (any(upper)) warning('n_i reached max_n: finite-size MLE has NOT been established. Increase max_n.')
  if (best$conv!=0) warning('Best fixed-size fit did not report convergence.')
  k <- 6L
  out <- list(model=paste0('BBD',model),par=par,logLik=best$logLik,
              AIC=-2*best$logLik+2*k,
              BIC=-2*best$logLik+log(ctx$n)*k,
              k=k,n=ctx$n,conv=best$conv,
              at_n_cap=setNames(upper,c('n1','n2')),
              n_search_cap=max_n,
              finite_global_MLE_certified=FALSE,
              start_table=start_table,
              finalists=finalists,
              optim_par=best$theta,
              settings=list(n_starts=n_starts,maxit=maxit,reltol=reltol,
                            n_passes=n_passes,local_polish=local_polish))
  class(out) <- 'BBD_integer_fit'
  out
}

print.BBD_integer_fit <- function(x,...) {
  cat(x$model,' / unknown integer n1,n2 / full sample size ',x$n,'\n',sep='')
  print(x$par)
  print(data.frame(logLik=x$logLik,AIC=x$AIC,BIC=x$BIC,
                   k=x$k,conv=x$conv,
                   cap_n1=x$at_n_cap[1],cap_n2=x$at_n_cap[2]),row.names=FALSE)
  invisible(x)
}

fit_BBD1 <- function(df,...) fit_BBD_integer(df,model=1L,...)
fit_BBD2 <- function(df,...) fit_BBD_integer(df,model=2L,...)
fit_BBD3 <- function(df,...) fit_BBD_integer(df,model=3L,...)

# Internal identity check: alpha=1 (RHR/FR) and p'=p (LR)
# must reproduce independent binomial probabilities for the same n1,n2.
check_BBD_integer_code <- function(tol=1e-7) {
  d <- expand.grid(X=0:5,Y=0:6)
  c0 <- bbd_prepare(d)
  seed <- bbd_seed_sizes(c0, max_n=1000L, n_starts=7L)
  stopifnot(is.data.frame(seed), identical(names(seed),c('n1','n2')),
            nrow(seed)>0L, all(seed$n1>=c0$max_x),
            all(seed$n2>=c0$max_y),
            all(seed$n1<=1000L), all(seed$n2<=1000L))
  nsize <- c(12L,14L)
  p1 <- .31; p2 <- .42
  independence <- sum(dbinom(d$X,nsize[1],p1,log=TRUE) +
                      dbinom(d$Y,nsize[2],p2,log=TRUE))
  basic <- c(qlogis(p1),qlogis(p2))
  test <- c(
    RHR=bbd_ll(c(basic,0,0),nsize,1L,c0),
    FR=bbd_ll(c(basic,0,0),nsize,2L,c0),
    LR=bbd_ll(c(basic,basic),nsize,3L,c0))
  error <- test-independence
  if (any(!is.finite(error)) || max(abs(error))>tol)
    stop('BBD identity check failed: ',paste(signif(error,5),collapse=', '))
  print(data.frame(model=names(test),difference=unname(error)),row.names=FALSE)
  invisible(error)
}

# BBD 2: first-binomial Poisson limit

bbd2_limit_loglik <- function(theta, n2, ctx) {
  if(length(theta) != 4L || any(!is.finite(theta)) ||
     length(n2) != 1L || n2 != floor(n2) || n2 < ctx$max_y)
    return(-1e100)
  lambda1 <- exp(theta[1]); p2 <- plogis(theta[2])
  alpha1 <- exp(theta[3]); alpha2 <- exp(theta[4])
  if(any(!is.finite(c(lambda1,p2,alpha1,alpha2))) ||
     lambda1 <= 0 || p2 <= 0 || p2 >= 1 || alpha1 <= 0 || alpha2 <= 0)
    return(-1e100)

  d <- ctx$d
  lp <- numeric(nrow(d))
  if(length(ctx$lt)) {
    ii <- ctx$lt; u <- d$X[ii]; v <- d$Y[ii]
    # X=u < Y=v: first-failure factor fPois1(u) * SBin2(u),
    # followed by FR-power residual pmf for binomial component 2.
    lp[ii] <- dpois(u,lambda1,log=TRUE) +
      pbinom(u,n2,p2,lower.tail=FALSE,log.p=TRUE) +
      bbd_logres(u,v,n2,p2,alpha2,2L)
  }
  if(length(ctx$gt)) {
    ii <- ctx$gt; u <- d$Y[ii]; v <- d$X[ii]
    # Y=u < X=v: first-failure factor fBin2(u) * SPois1(u),
    # followed by FR-power residual pmf for Poisson component 1.
    logSu <- ppois(u,lambda1,lower.tail=FALSE,log.p=TRUE)
    logA <- ppois(v-1,lambda1,lower.tail=FALSE,log.p=TRUE) - logSu
    logd <- dpois(v,lambda1,log=TRUE) - logSu
    lp[ii] <- dbinom(u,n2,p2,log=TRUE) + logSu +
      bbd_logpowered_increment(pmin(logA,0),logd,alpha1)
  }
  if(length(ctx$eq)) {
    ii <- ctx$eq
    lp[ii] <- dpois(d$X[ii],lambda1,log=TRUE) +
      dbinom(d$Y[ii],n2,p2,log=TRUE)
  }
  if(any(!is.finite(lp)) || any(lp > 1e-7)) return(-1e100)
  ans <- sum(d$w * lp)
  if(is.finite(ans)) ans else -1e100
}

bbd2_limit_fitfixed <- function(n2,ctx,initial=NULL,maxit=750L,reltol=1e-11) {
  if(is.null(initial)) {
    p2start <- min(.999999,max(1e-7,ctx$mom['Y']/n2))
    initial <- c(log(ctx$mom['X']),qlogis(p2start),log(1),log(1))
  }
  fn <- function(t) bbd2_limit_loglik(t,n2,ctx)
  # Use several initial FR multipliers for each size pair.
  alpha_starts <- rbind(c(0.5,0.5), c(1,1), c(2,2), c(4,4),
                        c(0.5,2), c(2,0.5), c(1,4), c(4,1))
  starts <- c(list(initial), lapply(seq_len(nrow(alpha_starts)),function(i)
    replace(initial,3:4,log(alpha_starts[i,]))))
  fits <- lapply(starts,function(t) {
    o <- tryCatch(optim(t,fn,method='BFGS',
      control=list(fnscale=-1,maxit=maxit,reltol=reltol)),error=function(e)NULL)
    if(is.null(o) || any(!is.finite(o$par))) return(NULL)
    list(theta=o$par,ll=fn(o$par),conv=o$convergence)
  })
  fits <- Filter(Negate(is.null),fits)
  if(!length(fits)) return(list(n2=n2,theta=initial,ll=fn(initial),conv=100L))
  v <- vapply(fits,`[[`,numeric(1),'ll')
  best <- fits[[which.max(v)]]
  # Additional continuous-parameter polishing at this integer value.
  o <- tryCatch(optim(best$theta,fn,method='BFGS',
      control=list(fnscale=-1,maxit=maxit,reltol=reltol/10)),error=function(e)NULL)
  if(!is.null(o) && is.finite(fn(o$par)) && fn(o$par) > best$ll)
    best <- list(theta=o$par,ll=fn(o$par),conv=o$convergence)
  list(n2=as.integer(n2),theta=best$theta,ll=best$ll,conv=best$conv)
}

fit_BBD2_PoissonBinomial_limit <- function(df,
    initial_n2=NULL,max_n2=10000L,
    n_passes=12L,maxit=750L,reltol=1e-11,verbose=TRUE) {
  ctx <- bbd_prepare(df)
  if(!is.numeric(max_n2) || length(max_n2)!=1L || !is.finite(max_n2) ||
     max_n2 < ctx$max_y || max_n2 != floor(max_n2)) stop('Invalid max_n2.')
  # Center the initial size grid on the marginal moment estimate for Y.
  if(is.null(initial_n2)) {
    mu <- unname(ctx$mom['Y']); vv <- unname(ctx$var['Y'])
    n_mom <- if(vv < mu) mu^2/(mu-vv) else 10*mu
    n_mom <- min(max_n2,max(ctx$max_y,round(n_mom)))
    initial_n2 <- round(n_mom*c(.8,1,1.5,2,3,5,8,12))
    initial_n2 <- c(ctx$max_y+1L,initial_n2,max_n2)
  }
  if(!is.numeric(initial_n2) || !length(initial_n2) ||
     any(!is.finite(initial_n2))) stop('Invalid initial_n2.')
  initial_n2 <- sort(unique(as.integer(pmin(max_n2,pmax(ctx$max_y,initial_n2)))))
  fits <- lapply(initial_n2,function(n2) {
    z <- bbd2_limit_fitfixed(n2,ctx,maxit=maxit,reltol=reltol)
    if(verbose) cat(sprintf('limit initial n2=%d  logLik=%.9f  conv=%d\n',n2,z$ll,z$conv))
    z
  })
  cur <- fits[[which.max(vapply(fits,`[[`,numeric(1),'ll'))]]
  history <- data.frame(pass=0L,n2=cur$n2,logLik=cur$ll,conv=cur$conv)
  for(j in seq_len(n_passes)) {
    old <- cur
    n <- cur$n2
    step <- unique(pmax(1L,as.integer(round(c(1,2,5,10,25,50,100,250,.1*n,.3*n)))))
    cand <- sort(unique(as.integer(pmin(max_n2,pmax(ctx$max_y,
      c(n,n-step,n+step,round(n*c(.65,.85,1.15,1.5,2)),max_n2))))))
    # Re-scale starting binomial probability to approximately preserve mean.
    adjust <- function(nn) {
      z <- cur$theta
      pp <- plogis(z[2])*n/nn
      z[2] <- qlogis(pmax(1e-8,pmin(.99999999,pp)))
      z
    }
    rough <- vapply(cand,function(nn) bbd2_limit_loglik(adjust(nn),nn,ctx),numeric(1))
    essential <- which(abs(cand-n)<=2)
    selected <- unique(c(essential,head(order(rough,decreasing=TRUE),10L)))
    for(idx in selected) {
      nn <- cand[idx]
      if(nn==cur$n2) next
      z <- bbd2_limit_fitfixed(nn,ctx,initial=adjust(nn),maxit=maxit,reltol=reltol)
      if(z$ll > cur$ll+1e-7) cur <- z
    }
    history <- rbind(history,data.frame(pass=j,n2=cur$n2,logLik=cur$ll,conv=cur$conv))
    if(verbose) cat(sprintf('limit pass %d  n2=%d  logLik=%.9f\n',j,cur$n2,cur$ll))
    if(cur$n2==old$n2 && cur$ll <= old$ll+1e-7) break
  }
  # Final local integer profile near current n2.
  for(nn in seq.int(max(ctx$max_y,cur$n2-10L),min(max_n2,cur$n2+10L))) {
    if(nn==cur$n2) next
    z <- bbd2_limit_fitfixed(nn,ctx,maxit=maxit,reltol=reltol)
    if(z$ll > cur$ll+1e-7) cur <- z
  }
  p <- cur$theta
  par <- c(lambda1=unname(exp(p[1])),p2=unname(plogis(p[2])),n2=cur$n2,
           alpha1=unname(exp(p[3])),alpha2=unname(exp(p[4])))
  k <- 5L  # lambda1, p2, integer n2, alpha1, alpha2
  out <- list(model='BBD 2 (Poisson-binomial limiting model)',
    par=par,logLik=cur$ll,AIC=-2*cur$ll+2*k,
    BIC=-2*cur$ll+log(ctx$n)*k,
    k=k,n=ctx$n,conv=cur$conv,history=history,
    at_n2_cap=(cur$n2>=max_n2),
    finite_global_MLE_certified=FALSE,
    note='First underlying margin is EXACT Poisson. The remaining binomial size n2 is integer-optimized. This is not a finite-size BBD 2 fit.')
  if(isTRUE(out$at_n2_cap)) warning('n2 reached max_n2. Increase the search cap.')
  out
}

check_BBD2_PoissonBinomial_limit <- function(tol=1e-8) {
  if(!exists('bbd_prepare',mode='function'))
    stop('BBD helper functions are missing.')
  d <- expand.grid(X=0:5,Y=0:6)
  ctx <- bbd_prepare(d)
  lam <- 3.1; n2 <- 12L; p2 <- .4
  actual <- bbd2_limit_loglik(c(log(lam),qlogis(p2),0,0),n2,ctx)
  expected <- sum(dpois(d$X,lam,log=TRUE)+dbinom(d$Y,n2,p2,log=TRUE))
  diff <- actual-expected
  if(!is.finite(diff)||abs(diff)>tol)
    stop('Limiting-model independence identity check failed: ',diff)
  cat('Poisson-binomial limiting model independence check: difference = ',
      format(diff,digits=10),'\n',sep='')
  invisible(diff)
}
