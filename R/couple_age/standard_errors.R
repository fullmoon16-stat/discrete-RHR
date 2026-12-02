age_se_sym <- function(A) (A+t(A))/2

age_se_num_jacobian <- function(fun,x,rel_step=.Machine$double.eps^(1/3)) {
  y <- fun(x)
  if(!is.numeric(y)||any(!is.finite(y))) stop("Invalid Jacobian center")
  J <- matrix(NA_real_,nrow=length(y),ncol=length(x))
  for(j in seq_along(x)) {
    h <- rel_step*(1+abs(x[j]))
    xp <- xm <- x
    xp[j] <- xp[j]+h; xm[j] <- xm[j]-h
    yp <- fun(xp); ym <- fun(xm)
    if(length(yp)!=length(y)||length(ym)!=length(y)||
       any(!is.finite(c(yp,ym)))) stop("Invalid Jacobian perturbation ",j)
    J[,j] <- (yp-ym)/(2*h)
  }
  J
}

age_se_num_gradient <- function(fun,x,rel_step=2e-5) {
  g <- rep(NA_real_,length(x))
  for(j in seq_along(x)) {
    h <- rel_step*(1+abs(x[j])); xp <- xm <- x
    xp[j] <- xp[j]+h; xm[j] <- xm[j]-h
    a <- fun(xp); b <- fun(xm)
    if(!is.finite(a)||!is.finite(b)) stop("Invalid gradient perturbation ",j)
    g[j] <- (a-b)/(2*h)
  }
  g
}

age_se_info_status <- function(H,rel_tol=1e-9) {
  if(is.null(H)||!is.matrix(H)||!nrow(H)||any(!is.finite(H)))
    return(list(status="missing_or_nonfinite_information",eigenvalues=numeric()))
  ev <- eigen(age_se_sym(H),symmetric=TRUE,only.values=TRUE)$values
  if(any(!is.finite(ev))) return(list(status="nonfinite_eigenvalues",eigenvalues=ev))
  if(min(ev)<=0) return(list(status="information_not_positive_definite",eigenvalues=ev))
  if(min(ev)<=rel_tol*max(ev))
    return(list(status="ill_conditioned",eigenvalues=ev))
  list(status="ok",eigenvalues=ev)
}

age_se_log1mexp <- function(x) {
  # log(1-exp(x)), x <= 0
  z <- rep(NaN,length(x))
  ok <- !is.na(x)&x<=0
  i <- ok&x < -log(2)
  j <- ok&!i
  z[i] <- log1p(-exp(x[i]))
  z[j] <- log(-expm1(x[j]))
  z
}

age_se_log_diff_pow_log <- function(loga,logb,alpha) {
  # log{exp(alpha*loga) - exp(alpha*logb)}
  alpha*loga + age_se_log1mexp(alpha*(logb-loga))
}

age_se_stopfit <- function(p) {
  if (!is.numeric(p) || !length(p) || any(!is.finite(p)))
    stop("Nonfinite natural parameters")
  invisible(TRUE)
}

# Full joint log-likelihood for the six Poisson and geometric order models.
age_se_order_loglik <- function(t, ctx, family, m) {
  if (length(t) != 4L || any(!is.finite(t))) return(-1e100)
  if (!family %in% c("BPD","BGD") || !m %in% 1:3) stop("Invalid model")
  base <- if (family == "BPD") exp(t[1:2]) else plogis(t[1:2])
  dep <- if (m == 3L) {
    if (family == "BPD") exp(t[3:4]) else plogis(t[3:4])
  } else exp(t[3:4])
  if (any(!is.finite(c(base,dep))) || any(c(base,dep) <= 0)) return(-1e100)
  if (family == "BGD" && (any(base>=1) || (m==3L && any(dep>=1)))) return(-1e100)
  lf <- if (family == "BPD") {
    function(x,a) dpois(x,a,log=TRUE)
  } else function(x,a) dgeom(x,a,log=TRUE)
  ls <- if (family == "BPD") {
    function(x,a) ppois(x,a,lower.tail=FALSE,log.p=TRUE)
  } else function(x,a) pgeom(x,a,lower.tail=FALSE,log.p=TRUE)
  d <- ctx$d
  lp <- numeric(nrow(d))
  if (length(ctx$lt)) {
    ii <- ctx$lt; u <- d$X[ii]; v <- d$Y[ii]
    core <- lf(u,base[1])+ls(u,base[2])
    if (m == 3L) {
      tail <- lf(v,dep[2])-ls(u,dep[2])
    } else if (m == 1L) {
      su <- ls(u,base[2]); sv <- ls(v,base[2]); svm1 <- ls(v-1,base[2])
      aa <- age_se_log1mexp(sv-su); bb <- age_se_log1mexp(svm1-su)
      tail <- age_se_log_diff_pow_log(aa,bb,dep[2])
    } else {
      su <- ls(u,base[2]); aa <- ls(v-1,base[2])-su
      bb <- ls(v,base[2])-su
      tail <- age_se_log_diff_pow_log(aa,bb,dep[2])
    }
    lp[ii] <- core+tail
  }
  if (length(ctx$gt)) {
    ii <- ctx$gt; u <- d$Y[ii]; v <- d$X[ii]
    core <- ls(u,base[1])+lf(u,base[2])
    if (m == 3L) {
      tail <- lf(v,dep[1])-ls(u,dep[1])
    } else if (m == 1L) {
      su <- ls(u,base[1]); sv <- ls(v,base[1]); svm1 <- ls(v-1,base[1])
      aa <- age_se_log1mexp(sv-su); bb <- age_se_log1mexp(svm1-su)
      tail <- age_se_log_diff_pow_log(aa,bb,dep[1])
    } else {
      su <- ls(u,base[1]); aa <- ls(v-1,base[1])-su
      bb <- ls(v,base[1])-su
      tail <- age_se_log_diff_pow_log(aa,bb,dep[1])
    }
    lp[ii] <- core+tail
  }
  if (length(ctx$eq)) {
    ii <- ctx$eq
    lp[ii] <- lf(d$X[ii],base[1])+lf(d$Y[ii],base[2])
  }
  if (any(!is.finite(lp))) return(-1e100)
  z <- sum(d$w*lp)
  if (is.finite(z)) z else -1e100
}

age_se_holgate_loglik <- function(t,d) {
  if (length(t)!=3L || any(!is.finite(t))) return(-1e100)
  z <- exp(t)
  if (any(!is.finite(z)) || any(z<=0)) return(-1e100)
  a <- z[1]; b <- z[2]; delta <- z[3]
  lp <- vapply(seq_len(nrow(d)),function(i) {
    x <- d$X[i]; y <- d$Y[i]; j <- 0:min(x,y)
    w <- (x-j)*log(a)+(y-j)*log(b)+j*log(delta)-
      lfactorial(x-j)-lfactorial(y-j)-lfactorial(j)
    m <- max(w)
    -(a+b+delta)+m+log(sum(exp(w-m)))
  },numeric(1))
  if (any(!is.finite(lp))) return(-1e100)
  sum(d$w*lp)
}

age_se_frank_pnb_ll <- function(t,d) {
  if (length(t)!=4L || any(!is.finite(t))) return(-1e100)
  l1 <- exp(t[1]); mu2 <- exp(t[2]); r2 <- exp(t[3]); psi <- t[4]
  if (any(!is.finite(c(l1,mu2,r2,psi)))) return(-1e100)
  lp <- tryCatch(frank_rectangle(
    ppois(d$X,l1,lower.tail=FALSE),
    ppois(d$X-1,l1,lower.tail=FALSE),
    pnbinom(d$Y,size=r2,mu=mu2,lower.tail=FALSE),
    pnbinom(d$Y-1,size=r2,mu=mu2,lower.tail=FALSE),
    psi,
    dpois(d$X,l1,log=TRUE),
    dnbinom(d$Y,size=r2,mu=mu2,log=TRUE)),error=function(e)NULL)
  if (is.null(lp) || any(!is.finite(lp))) return(-1e100)
  sum(d$w*lp)
}

# Map the optimized coordinates to free parameters on the reported scale.
age_se_make_problem <- function(name,fit,df,order_ctx,benchmark_ctx) {
  if (is.null(fit$par) || is.null(names(fit$par)))
    stop("Fit is missing a named natural parameter vector: ",name)
  pa <- fit$par
  fixed <- character()
  note <- "Standard observed-information SEs."

  if (grepl("^B(PD|GD) [123]$",name)) {
    family <- sub(" [123]$","",name)
    model <- as.integer(sub(".* ","",name))
    base <- if (family=="BPD") c("lam1","lam2") else c("p1","p2")
    dep <- if (model==3L) {
      if (family=="BPD") c("lam11","lam22") else c("p11","p22")
    } else c("alpha1","alpha2")
    needed <- c(base,dep)
    if (!setequal(names(pa),needed)) stop("Unexpected parameters in ",name)
    encode <- function(v) {
      c(if (family=="BPD") log(v[base]) else qlogis(v[base]),
        if (model==3L && family=="BGD") qlogis(v[dep]) else log(v[dep]))
    }
    t0 <- unname(encode(pa))
    decode <- function(t) setNames(c(
      if (family=="BPD") exp(t[1:2]) else plogis(t[1:2]),
      if (model==3L && family=="BGD") plogis(t[3:4]) else exp(t[3:4])),needed)
    fn <- function(t) age_se_order_loglik(t,order_ctx,family,model)

  } else if (name %in% c("BBD 1","BBD 3")) {
    m <- as.integer(sub(".* ","",name))
    fixed <- c("n1","n2")
    t0 <- unname(fit$optim_par)
    if (length(t0)!=4L) stop("BBD optim_par is missing: ",name)
    nn <- as.integer(unname(pa[c("n1","n2")]))
    if (anyNA(nn)) stop("Missing integer sizes: ",name)
    fn <- function(t) bbd_ll(t,nn,m,order_ctx)
    decode <- function(t) bbd_decode(t,m)
    note <- "Continuous-parameter SEs conditional on the estimated integer n1,n2."

  } else if (name == "BBD 2 (Poisson-binomial limit)") {
    fixed <- "n2"
    n2 <- pa[["n2"]]
    t0 <- unname(c(log(pa["lambda1"]), qlogis(pa["p2"]), log(pa[c("alpha1", "alpha2")])))
    fn <- function(t) bbd2_limit_loglik(t, n2, order_ctx)
    decode <- function(t) {
      c(lambda1 = exp(t[1]), p2 = plogis(t[2]), alpha1 = exp(t[3]), alpha2 = exp(t[4]))
    }
    note <- "Poisson-binomial limit. Continuous-parameter SEs are conditional on the fitted integer n2."

  } else if (name=="BPHD") {
    t0 <- log(c(unname(pa["a"]-pa["d"]),
                unname(pa["b"]-pa["d"]),unname(pa["d"])))
    fn <- function(t) age_se_holgate_loglik(t,benchmark_ctx$d)
    decode <- function(t) {
      z <- exp(t)
      c(a=z[1]+z[3],b=z[2]+z[3],d=z[3])
    }

  } else if (name=="FCP") {
    t0 <- c(log(unname(pa[c("lam1","lam2")])),unname(pa["psi"]))
    fn <- safe_ll(frank_lp,benchmark_ctx$d)
    decode <- function(t) c(lam1=exp(t[1]),lam2=exp(t[2]),psi=t[3])

  } else if (name=="FCNB (Poisson-NB limit)") {
    t0 <- c(log(unname(pa[c("lambda1","mu2","r2")])),unname(pa["psi"]))
    fn <- function(t) age_se_frank_pnb_ll(t,benchmark_ctx$d)
    decode <- function(t) c(lambda1=exp(t[1]),mu2=exp(t[2]),r2=exp(t[3]),psi=t[4])
    note <- "SEs for the exact Poisson-NB limiting model; first margin has no NB-size parameter."

  } else if (name=="FCB") {
    fixed <- c("n1","n2")
    nn <- as.integer(unname(pa[c("n1","n2")]))
    t0 <- unname(fit$theta_trans)
    if (length(t0)!=3L) stop("Missing FCB theta_trans")
    cfb <- fcb_data(df)
    fn <- function(t) fcb_loglik(t,nn,cfb)
    decode <- function(t) c(p1=plogis(t[1]),p2=plogis(t[2]),psi=t[3])
    note <- "SEs conditional on integer size estimates n1,n2."

  } else if (name=="PLN") {
    theta0 <- unname(fit$theta)
    if (length(theta0)!=5L) stop("PLN fit must retain five optimisation coordinates")
    kern <- pln_kernel(benchmark_ctx$d,nq=fit$nq)
    boundary <- abs(theta0[5])>=1-1e-10
    rho <- theta0[5]
    if (boundary) {
      fixed <- "tau22"
      t0 <- theta0[1:4]
      fn <- function(t) {
        lp <- tryCatch(kern(c(t,rho)),error=function(e)NULL)
        if(is.null(lp)||any(!is.finite(lp))) -1e100 else sum(benchmark_ctx$d$w*lp)
      }
      decode <- function(t) {
        s <- exp(t[3:4]); mu <- t[1:2]-s^2/2
        c(mu1=mu[1],mu2=mu[2],tau11=s[1],tau21=rho*s[2])
      }
      note <- "Rank-one PLN boundary: Hessian inference conditional on rho fixed at its boundary. No regular SE for tau22=0."
    } else {
      t0 <- theta0
      fn <- function(t) {
        lp <- tryCatch(kern(t),error=function(e)NULL)
        if(is.null(lp)||any(!is.finite(lp))) -1e100 else sum(benchmark_ctx$d$w*lp)
      }
      decode <- function(t) {
        s <- exp(t[3:4]); rho <- t[5]; mu <- t[1:2]-s^2/2
        c(mu1=mu[1],mu2=mu[2],tau11=s[1],tau21=rho*s[2],
          tau22=s[2]*sqrt(pmax(0,1-rho^2)))
      }
    }

  } else if (name=="MOBNB") {
    t0 <- unname(fit$theta)
    if (length(t0)!=3L) stop("MOBNB transformed MLE is missing")
    fn <- safe_ll(sgf_lp,benchmark_ctx$d)
    decode <- function(t) {
      lam <- exp(t[1:2]); kappa <- exp(t[3])
      c(alpha=lam[1]/kappa,beta=lam[2]/kappa,r=kappa)
    }
  } else stop("Unsupported Table 8 model: ",name)

  d0 <- decode(t0)
  required <- setdiff(names(pa),fixed)
  if(!setequal(names(d0),required))
    stop("Natural-coordinate names do not match fit$par for ",name,
         ". Free: ",paste(names(d0),collapse=","),
         "; required: ",paste(required,collapse=","))
  if(any(abs(unname(d0[required])-unname(pa[required]))>
         1e-5*pmax(1,abs(unname(pa[required])))))
    stop("Transformed parameters do not reconstruct the supplied MLE in ",name)
  list(t=t0,loglik=fn,decode=decode,fixed=fixed,note=note)
}

age_se_infer_problem <- function(name,fit,sp,
    level=.95,info_rel_tol=1e-9,max_ll_difference=.02,
    hessian_step=5e-4) {
  ll <- sp$loglik(sp$t)
  discrepancy <- ll-fit$logLik
  if(!is.finite(ll) || abs(discrepancy)>max_ll_difference)
    stop(sprintf("%s: reconstructed log-likelihood discrepancy %.8g exceeds %.8g. Do not use SEs.",
                 name,discrepancy,max_ll_difference))
  nll <- function(t) {
    v <- sp$loglik(t)
    if(!is.finite(v) || v<=-1e99) 1e100 else -v
  }
  h <- tryCatch(suppressWarnings(optimHess(sp$t,nll,
       control=list(ndeps=rep(hessian_step,length(sp$t))))),error=function(e)NULL)
  h <- if(is.null(h)) NULL else age_se_sym(h)
  chk <- age_se_info_status(h,info_rel_tol)
  pa <- fit$par
  tab <- data.frame(parameter=names(pa),estimate=unname(pa),
    se=NA_real_,ci_lower=NA_real_,ci_upper=NA_real_,
    fixed=names(pa)%in%sp$fixed,stringsAsFactors=FALSE)
  J <- Vt <- Vn <- NULL
  if(chk$status=="ok") {
    Vt <- tryCatch(solve(h),error=function(e)NULL)
    if(is.null(Vt)||any(!is.finite(Vt))) chk$status <- "information_inverse_failed"
  }
  if(chk$status=="ok") {
    # Order of the rows must match decode(t)'s natural-parameter order.
    J <- tryCatch(age_se_num_jacobian(function(t)unname(sp$decode(t)),sp$t),error=function(e)NULL)
    if(is.null(J)||any(!is.finite(J))) chk$status <- "delta_method_jacobian_failed"
  }
  if(chk$status=="ok") {
    Vn <- age_se_sym(J%*%Vt%*%t(J))
    v <- diag(Vn)
    if(any(!is.finite(v))||any(v < -1e-10)) chk$status <- "invalid_natural_scale_variance"
  }
  if(chk$status=="ok") {
    free <- names(sp$decode(sp$t))
    m <- match(free,tab$parameter)
    tab$se[m] <- sqrt(pmax(0,diag(Vn)))
    # Natural-scale Wald intervals use the delta-method covariance.
    zw <- qnorm(1-(1-level)/2)
    tab$ci_lower[m] <- tab$estimate[m]-zw*tab$se[m]
    tab$ci_upper[m] <- tab$estimate[m]+zw*tab$se[m]
  }
  grad <- tryCatch(age_se_num_gradient(nll,sp$t),error=function(e)NULL)
  cn <- if(length(chk$eigenvalues) && all(is.finite(chk$eigenvalues)) &&
           min(chk$eigenvalues)>0)
    max(chk$eigenvalues)/min(chk$eigenvalues) else Inf
  status <- chk$status
  if(status=="ok" && length(sp$fixed)) {
    face_fixed <- setdiff(sp$fixed,c("n1","n2"))
    if(length(face_fixed)) status <- "ok_conditional_on_boundary_face"
    else status <- "ok_conditional_on_integer_size"
  }
  if(status %in% c("ok","ok_conditional_on_integer_size",
                   "ok_conditional_on_boundary_face") && fit$conv!=0L)
    status <- "check_optim_convergence"
  list(model=name,table=tab,status=status,
       fit_convergence=fit$conv,logLik_stored=fit$logLik,logLik_recomputed=ll,
       logLik_difference=discrepancy,
       max_abs_gradient=if(is.null(grad))NA_real_ else max(abs(grad)),
       condition_number=cn,eigenvalues=chk$eigenvalues,
       information=h,vcov_optim=Vt,vcov_natural=Vn,
       note=sp$note)
}

age_se_infer_one <- function(name,fit,df,order_ctx,benchmark_ctx,
    level=.95,info_rel_tol=1e-9,max_ll_difference=.02,
    hessian_step=5e-4) {
  sp <- age_se_make_problem(name,fit,df,order_ctx,benchmark_ctx)
  age_se_infer_problem(name,fit,sp,level,info_rel_tol,max_ll_difference,hessian_step)
}
