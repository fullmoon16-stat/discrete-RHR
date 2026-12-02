# BBD 1 with change-point and residual-time dependent alpha, Section 6.1.
# Functions (a)-(d) in (27), in manuscript order.
age_alpha_labels <- c(uk_linear_rate = "(a)", uk_affine_rate = "(b)",
                      uk_power_rate = "(c)", uk_scaled_power_rate = "(d)")
age_alpha_parameters <- c(dep_a1 = "alpha10", dep_a2 = "alpha20",
                          dep_b1 = "beta10", dep_b2 = "beta20",
                          dep_c1 = "beta11", dep_c2 = "beta21")

ageuk_log1mexp <- function(x) {
  out <- rep(NaN, length(x))
  ok <- !is.na(x) & x <= 0
  lo <- ok & x < -log(2)
  hi <- ok & !lo
  out[lo] <- log1p(-exp(x[lo]))
  out[hi] <- log(-expm1(x[hi]))
  out
}

ageuk_logadd <- function(a,b) {
  m <- pmax(a,b)
  out <- m + log1p(exp(pmin(a,b)-m))
  out[is.infinite(m) & m < 0] <- -Inf
  out
}

ageuk_logcum <- function(x) {
  if (!length(x)) return(numeric())
  m <- max(x)
  if (!is.finite(m)) return(rep(m,length(x)))
  out <- m+log(cumsum(exp(x-m)))
  bad <- which(!is.finite(out))
  if(length(bad)) {
    stopat <- min(length(x),max(bad)+1L)
    out[1] <- x[1]
    if(stopat>1L) for(j in 2:stopat) out[j] <- ageuk_logadd(out[j-1L],x[j])
    if(stopat<length(x)) for(j in (stopat+1L):length(x))
      out[j] <- ageuk_logadd(out[j-1L],x[j])
  }
  out
}

ageuk_forms <- function() {
  data.frame(
    family = c(
      "uk_linear_rate",
      "uk_affine_rate",
      "uk_power_rate",
      "uk_scaled_power_rate"
    ),
    parameters_per_side = c(
      "a,c",
      "a,b,c",
      "a,c",
      "a,b,c"
    ),
    formula = c(
      "a*exp(-c*u*(k-2))",
      "a*exp(-(b+c*u)*(k-2))",
      "a*exp(-(c^u)*(k-2))",
      "a*exp(-b*(c^u)*(k-2))"
    ),
    stringsAsFactors = FALSE
  )
}

ageuk_form_pars <- function(form) {
  form <- match.arg(form, ageuk_forms()$family)

  switch(
    form,
    uk_linear_rate = c("a","c"),
    uk_affine_rate = c("a","b","c"),
    uk_power_rate = c("a","c"),
    uk_scaled_power_rate = c("a","b","c")
  )
}

ageuk_prepare_data <- function(df) {
  if (!is.data.frame(df) || !all(c("X","Y") %in% names(df)) || !nrow(df))
    stop("df must be a nonempty data.frame with columns X and Y.")
  if (!is.numeric(df$X) || !is.numeric(df$Y) ||
      any(!is.finite(c(df$X,df$Y))) || any(c(df$X,df$Y) < 0) ||
      any(c(df$X,df$Y) != floor(c(df$X,df$Y))))
    stop("X and Y must be finite nonnegative integers.")
  for (nm in intersect(c("delta1","delta2"), names(df)))
    if (anyNA(df[[nm]]) || any(df[[nm]] != 1))
      stop("This engine is for uncensored non-ZI age data only.")
  if (!any(df$X > 0) || !any(df$Y > 0))
    stop("An all-zero variable is not supported.")

  dat <- aggregate(list(w=rep(1,nrow(df))), list(X=df$X,Y=df$Y), sum)
  dat <- dat[order(dat$X,dat$Y),,drop=FALSE]
  rownames(dat) <- NULL
  u <- pmin(dat$X,dat$Y)
  sides <- list(which(dat$X > dat$Y), which(dat$Y > dat$X))
  eq <- which(dat$X == dat$Y)
  layouts <- lapply(1:2, function(i) {
    ix <- sides[[i]]
    if (!length(ix)) return(list(ix=integer(),u=integer(),v=integer(),gap=integer(),groups=list()))
    v <- if (i==1L) dat$X[ix] else dat$Y[ix]
    uu <- u[ix]
    gp <- split(seq_along(ix), uu)
    list(ix=ix,u=uu,v=v,gap=v-uu,
         groups=lapply(gp,function(j) list(ix=j,u=uu[j[1]],gap=(v-uu)[j])))
  })
  list(dat=dat,u=u,sides=sides,eq=eq,layouts=layouts,n=nrow(df),
       max_obs=max(dat$X,dat$Y), original=df[,c("X","Y"),drop=FALSE])
}

ageuk_table <- function(d,p,mmax) {
  if (!d$valid(p)) stop("Invalid baseline parameter.")
  if (!is.finite(mmax) || mmax < 0 || mmax != floor(mmax)) stop("Invalid table range.")
  mmax <- as.integer(mmax)
  if (!is.null(d$table) || !is.null(d$prepare)) {
    z <- if(!is.null(d$table)) d$table(mmax,p) else d$prepare(mmax,p)
    lf <- z$lf; ls <- z$ls
  } else {
    x <- 0:mmax
    lf <- d$logpmf(x,p)
    ls <- d$logsurv(x,p)
  }
  if (length(lf) < mmax+1L || length(ls) < mmax+1L)
    stop("Baseline probability table is too short.")
  lf <- lf[seq_len(mmax+1L)]; ls <- ls[seq_len(mmax+1L)]
  if (anyNA(lf) || anyNA(ls) || any(lf > 1e-10) || any(ls > 1e-10))
    stop("Invalid baseline probability table.")
  list(lf=lf,ls=ls)
}

ageuk_log_increment <- function(z) {
  out <- z
  mid <- which(z >= -36 & z < log(745))
  if (length(mid)) out[mid] <- log(-expm1(-exp(z[mid])))
  out[z >= log(745)] <- 0
  out
}

ageuk_distribution <- function(dist) {
  required <- c("name", "parameters", "encode", "decode", "valid", "initial", "logpmf", "logsurv")
  if (!is.list(dist) || !all(required %in% names(dist)))
    stop("A complete binomial distribution object is required.")
  dist
}

ageuk_setup <- function(dist1,dist2,form) {
  d1 <- ageuk_distribution(dist1); d2 <- ageuk_distribution(dist2)
  form <- match.arg(form,ageuk_forms()$family)
  ap <- ageuk_form_pars(form)
  n1 <- length(d1$parameters); n2 <- length(d2$parameters); na <- length(ap)
  base_names <- c(paste0(d1$parameters,"1"),paste0(d2$parameters,"2"))
  dep_names <- c(paste0("dep_",ap,"1"),paste0("dep_",ap,"2"))
  list(d1=d1,d2=d2,form=form,ap=ap,n1=n1,n2=n2,na=na,
       nb=n1+n2,nd=2L*na,base_names=base_names,dep_names=dep_names,
       par_names=c(base_names,dep_names),center=65,scale=10,rate_scale=65)
}

ageuk_decode <- function(t,s) {
  if (length(t) != s$nb+s$nd || any(!is.finite(t))) stop("Invalid transformed parameter vector.")
  b1 <- s$d1$decode(t[seq_len(s$n1)])
  b2 <- s$d2$decode(t[s$n1+seq_len(s$n2)])
  d0 <- s$nb
  dep_decode <- function(z) {

    if(s$form=="uk_linear_rate") return(c(a=exp(z[1]),c=z[2]/s$rate_scale))
    if(s$form=="uk_affine_rate") return(c(a=exp(z[1]),b=z[2],c=z[3]/s$rate_scale))
    if(s$form=="uk_power_rate") return(c(a=exp(z[1]),c=exp(z[2]/s$scale)))
    c(a=exp(z[1]),b=exp(z[2]-s$center*z[3]/s$scale),c=exp(z[3]/s$scale))
  }
  p1 <- dep_decode(t[d0+seq_len(s$na)])
  p2 <- dep_decode(t[d0+s$na+seq_len(s$na)])
  if (!s$d1$valid(b1) || !s$d2$valid(b2) || any(!is.finite(c(p1,p2))) ||
      any(c(p1,p2)<0) || p1[1]<=0 || p2[1]<=0 ||
      (s$form %in% c("uk_power_rate","uk_scaled_power_rate") && any(c(p1,p2)<=0)))
    stop("Invalid decoded parameter vector.")
  list(b1=unname(b1),b2=unname(b2),dep1=p1,dep2=p2)
}

ageuk_natural <- function(t,s) {
  p <- ageuk_decode(t,s)
  c(setNames(unname(p$b1),paste0(s$d1$parameters,"1")),
    setNames(unname(p$b2),paste0(s$d2$parameters,"2")),
    setNames(unname(p$dep1),paste0("dep_",s$ap,"1")),
    setNames(unname(p$dep2),paste0("dep_",s$ap,"2")))
}

ageuk_encode_start <- function(b1,b2,dep1,dep2,s) {
  enc <- function(p) {

    if(s$form=="uk_linear_rate") return(c(log(p["a"]),s$rate_scale*p["c"]))
    if(s$form=="uk_affine_rate") return(c(log(p["a"]),p["b"],s$rate_scale*p["c"]))
    if(s$form=="uk_power_rate") return(c(log(p["a"]),s$scale*log(p["c"])))
    c(log(p["a"]),log(p["b"])+s$center*log(p["c"]),s$scale*log(p["c"]))
  }
  unname(c(s$d1$encode(b1),s$d2$encode(b2),enc(dep1),enc(dep2)))
}
ageuk_lower <- function(s) {
  lo <- rep(-Inf,s$nb+s$nd)
  if(s$form %in% c("uk_linear_rate","uk_affine_rate"))
    for(i in 0:1) lo[s$nb+i*s$na+(2:s$na)] <- 0
  lo
}

ageuk_problem <- function(ctx,s,tail_tol=1e-12,max_J=8192L) {
  cache <- list(list(),list())
  last_J <- 0L; last_bound <- Inf; last_error <- ""

  raw_for <- function(t,side,J) {
    p <- ageuk_decode(t,s)
    bp <- if (side==1L) p$b1 else p$b2
    d <- if (side==1L) s$d1 else s$d2
    keyp <- bp
    entries <- cache[[side]]
    hit <- which(vapply(entries,function(z) identical(z$p,keyp) && z$J==J,logical(1)))
    if (length(hit)) return(entries[[hit[1]]]$raw)

    lay <- ctx$layouts[[side]]
    mmax <- max(ctx$max_obs, if(length(lay$u)) max(lay$u)+J else ctx$max_obs)
    tb <- ageuk_table(d,bp,mmax)
    groups <- lapply(lay$groups,function(g) {
      u <- g$u
      lf <- tb$lf[(u+2L):(u+J+1L)]              # j=1,...,J
      lc <- ageuk_logcum(lf)
      lH <- lc - tb$ls[u+1L]
      if (anyNA(lH) || any(lH>1e-8)) stop("Inconsistent residual CDF.")
      hi <- which(lH > log(.5))
      if (length(hi)) {
        lrS <- tb$ls[u+hi+1L] - tb$ls[u+1L]     # log S(u+j)/S(u)
        lH[hi] <- ageuk_log1mexp(pmin(lrS,0))
      }
      lH <- pmin(lH,0)
      ratio <- pmin(lf-lc,0)                     # log phi_u(j)
      tr <- ratio[-1L]                           # j=2,...,J
      logr <- tr
      mid <- which(tr>=-36 & tr<log(.5))
      if(length(mid)) logr[mid] <- log(-ageuk_log1mexp(tr[mid]))
      big <- which(tr>=log(.5))
      if(length(big)) {
        rr <- diff(lc)[big]
        if (any(rr<=0 | !is.finite(rr))) stop("Invalid residual alternative RHR.")
        logr[big] <- log(rr)
      }
      list(ix=g$ix,u=u,gap=g$gap,lH=lH,logr=logr)
    })
    ng <- length(groups)
    gaps <- unlist(lapply(groups,`[[`,"gap"),use.names=FALSE)
    cols <- rep(seq_len(ng),vapply(groups,function(g)length(g$gap),integer(1)))
    raw <- list(tb=tb,groups=groups,
      uu=vapply(groups,`[[`,numeric(1),"u"),
      rem=vapply(groups,function(g)-g$lH[J],numeric(1)),
      lr=if(ng)do.call(cbind,lapply(groups,`[[`,"logr")) else matrix(numeric(),J-1L,0),
      order=unlist(lapply(groups,`[[`,"ix"),use.names=FALSE),gap=gaps,
      tind=gaps+(cols-1L)*J,lind=gaps-1L+(cols-1L)*(J-1L))
    cache[[side]] <<- head(c(list(list(p=keyp,J=J,raw=raw)),entries),8L)
    raw
  }
  rate <- function(u,p) {
    switch(
      s$form,
      uk_linear_rate = unname(p["c"])*u,
      uk_affine_rate = unname(p["b"])+unname(p["c"])*u,
      uk_power_rate = exp(log(unname(p["c"]))*u),
      uk_scaled_power_rate = exp(log(unname(p["b"]))+log(unname(p["c"]))*u)
    )
  }
  evaluate <- function(t) {
    p <- ageuk_decode(t,s)
    maxgap <- max(c(1L,ctx$layouts[[1]]$gap,ctx$layouts[[2]]$gap))
    J <- max(128L,maxgap+1L)
    repeat {
      raw <- list(raw_for(t,1L,J),raw_for(t,2L,J))
      logbounds <- unlist(lapply(1:2,function(side) {
        dep <- if(side==1L) p$dep1 else p$dep2
        rr <- raw[[side]]$rem
        log(dep["a"])-rate(raw[[side]]$uu,dep)*(J-1L)+log(rr)
      }),use.names=FALSE)
      if (!length(logbounds) || all(logbounds <= log(tail_tol))) break
      if (anyNA(logbounds) || J >= max_J) stop("alpha(u,k) residual tail did not attain tail_tol.")
      J <- min(max_J,2L*J)
    }
    last_J <<- J
    last_bound <<- if(length(logbounds)) exp(max(logbounds)) else 0

    lp <- numeric(nrow(ctx$dat))
    tb1 <- raw[[1]]$tb; tb2 <- raw[[2]]$tb
    if (length(ctx$eq)) {
      u <- ctx$u[ctx$eq]
      lp[ctx$eq] <- tb1$lf[u+1L] + tb2$lf[u+1L]
    }

    for (side in 1:2) {
      lay <- ctx$layouts[[side]]
      if (!length(lay$ix)) next
      dep <- if(side==1L) p$dep1 else p$dep2
      lq <- numeric(length(lay$ix))
      rr <- raw[[side]]
      rates <- rate(rr$uu,dep)
      lt <- log(dep["a"])-outer(0:(J-2L),rates)+rr$lr
      lt[1,] <- log(dep["a"])+rr$lr[1,]
      if(anyNA(lt)||any(lt>log(.Machine$double.xmax))) stop("Nonfinite alpha*r term.")
      terms <- exp(lt)
      T <- vapply(seq_along(rates),function(j)c(rev(cumsum(rev(terms[,j]))),0),numeric(J))
      inc <- numeric(length(rr$gap));use<-which(rr$gap>=2L)
      if(length(use)) inc[use]<-ageuk_log_increment(lt[rr$lind[use]])
      lq[rr$order] <- -T[rr$tind]+inc
      ix <- lay$ix; u <- lay$u
      if (side==1L)
        lp[ix] <- tb2$lf[u+1L] + tb1$ls[u+1L] + lq
      else
        lp[ix] <- tb1$lf[u+1L] + tb2$ls[u+1L] + lq
    }
    if (anyNA(lp) || any(!is.finite(lp)) || any(lp>1e-8)) stop("Invalid joint log probability.")
    lp
  }

  fn <- function(t) {
    tryCatch(suppressWarnings({
      z <- sum(ctx$dat$w*evaluate(t))
      if(is.finite(z)) z else -1e100
    }), error=function(e) {last_error <<- conditionMessage(e); -1e100})
  }
  list(fn=fn,evaluate=evaluate,diagnostics=function()
    list(J=last_J,max_omitted_logcdf_error_bound=last_bound,last_error=last_error))
}

ageuk_maximize <- function(start,fn,control,lower=rep(-Inf,length(start))) {
  v0 <- fn(start)
  if (!is.finite(v0) || v0<=-1e99)
    return(list(par=start,value=-Inf,convergence=100L,message="Invalid starting likelihood"))
  bestpar <- start; bestval <- v0
  tracked <- function(t) {
    v <- fn(t)
    if(is.finite(v) && v>bestval) {bestval <<- v;bestpar <<- t}
    v
  }
  cc <- modifyList(list(maxit=1000L,reltol=1e-11,ndeps=rep(1e-5,length(start))),control)
  bounded <- any(is.finite(lower))
  if(bounded) {
    cc$factr <- max(1,cc$reltol/.Machine$double.eps)
    cc$pgtol <- 1e-5;cc$reltol <- NULL
  }
  cc$fnscale <- -1
  op <- tryCatch(suppressWarnings(optim(start,tracked,
    method=if(bounded) "L-BFGS-B" else "BFGS",lower=lower,control=cc)),error=identity)
  if(inherits(op,"error") || !is.finite(op$value) || op$value<v0-1e-7 || op$convergence!=0L) {
    why <- if(inherits(op,"error"))conditionMessage(op) else op$message
    alt <- tryCatch(nlminb(bestpar,function(t)-tracked(t),lower=lower,
      control=list(iter.max=cc$maxit,eval.max=5*cc$maxit,rel.tol=1e-12)),error=identity)
    if(!inherits(alt,"error") && (!is.list(op)||is.null(op$value)||
        -alt$objective>=op$value-1e-7))
      op <- list(par=alt$par,value=-alt$objective,convergence=alt$convergence,message=alt$message)
    if(inherits(op,"error")) return(list(par=bestpar,value=bestval,convergence=100L,message=why))
  }
  op$value <- fn(op$par)
  if(!is.finite(op$value)||op$value<v0-1e-7)
    return(list(par=bestpar,value=bestval,convergence=100L,message="No successful optimizer result"))
  op
}

bbuk_require <- function() {
  required <- c("ageuk_prepare_data", "ageuk_setup",
                "ageuk_problem", "ageuk_encode_start", "ageuk_maximize",
                "ageuk_lower", "ageuk_natural")
  missing <- required[!vapply(required,exists,logical(1),mode="function",inherits=TRUE)]
  if(length(missing)) stop("Source the engine first. Missing: ",paste(missing,collapse=", "))
}

bbuk_size <- function(n) {
  if (length(n)!=1L || !is.finite(n) || n<1 || n!=floor(n) || n>.Machine$integer.max-10000)
    stop("Binomial size must be a positive integer.")
  as.integer(n)
}

bbuk_binomial <- function(n) {
  n <- bbuk_size(n)
  list(
    name=paste0("binomial_n",n), parameters="p",
    encode=function(p) qlogis(unname(p[1])),
    decode=function(t) c(p=plogis(t[1])),
    valid=function(p) length(p)==1L && is.finite(p[1]) && p[1]>0 && p[1]<1,
    initial=function(z,variant=1L) {
      factors <- c(1,.85,1.15,.7,1.3,.95,1.05)
      p <- mean(z)/n*factors[1L+(variant-1L)%%length(factors)]
      c(p=pmax(1e-8,pmin(1-1e-8,p)))
    },
    logpmf=function(x,p) dbinom(x,size=n,prob=p[1],log=TRUE),
    logsurv=function(x,p) pbinom(x,size=n,prob=p[1],lower.tail=FALSE,log.p=TRUE)
  )
}

bbuk_problem <- function(ctx,nsize,alpha_form,tail_tol,max_J) {
  if(length(nsize)!=2L || any(nsize!=floor(nsize)) ||
     any(nsize < c(max(ctx$dat$X),max(ctx$dat$Y))))
    stop("nsize must cover all observed X,Y values.")
  bbuk_require()
  s <- ageuk_setup(bbuk_binomial(nsize[1]),bbuk_binomial(nsize[2]),alpha_form)
  pr <- ageuk_problem(ctx,s,tail_tol=tail_tol,max_J=as.integer(max_J))
  list(s=s,pr=pr)
}

bbuk_clamp <- function(x) pmax(1e-8,pmin(1-1e-8,x))
bbuk_start_natural <- function(ctx,nsize,form,variant=1L,
                                base_fit=NULL) {
  p1 <- bbuk_clamp(mean(ctx$original$X)/nsize[1])
  p2 <- bbuk_clamp(mean(ctx$original$Y)/nsize[2])
  if(!is.null(base_fit)) {
    if(is.list(base_fit) && !is.null(base_fit$par)) base_fit <- base_fit$par
    if(!is.numeric(base_fit) || is.null(names(base_fit)) ||
       !all(c("p1","p2","n1","n2") %in% names(base_fit)))
      stop("base_fit must contain named p1,p2,n1,n2.")
    p1 <- bbuk_clamp(unname(base_fit["p1"]*base_fit["n1"]/nsize[1]))
    p2 <- bbuk_clamp(unname(base_fit["p2"]*base_fit["n2"]/nsize[2]))
  }
  j <- 1L + (variant - 1L) %% 6L
  amps1 <- c(.5, .8, 1.2, .4, 1.5, 1.0)
  amps2 <- c(.8, .5, 1.0, 1.3, .4, 1.5)
  rate1 <- c(.001, .004, .008, .002, .015, 0)
  rate2 <- c(.004, .001, .002, .008, .015, 0)
  if(form=="uk_linear_rate")
    return(c(p1=p1,p2=p2,dep_a1=amps1[j],dep_c1=rate1[j],
             dep_a2=amps2[j],dep_c2=rate2[j]))
  if(form=="uk_affine_rate")
    return(c(p1=p1,p2=p2,dep_a1=amps1[j],
             dep_b1=c(0,.02,.1,0,.05,.2)[j],dep_c1=rate1[j],
             dep_a2=amps2[j],dep_b2=c(0,.05,0,.1,.02,.2)[j],
             dep_c2=rate2[j]))
  if(form=="uk_power_rate")
    return(c(p1=p1,p2=p2,dep_a1=amps1[j],
             dep_c1=c(.96,.97,.98,1,1.01,1.02)[j],
             dep_a2=amps2[j],dep_c2=c(.98,.96,1,.97,1.02,1.01)[j]))
  if(form=="uk_scaled_power_rate")
    return(c(p1=p1,p2=p2,dep_a1=amps1[j],
             dep_b1=c(.01,.04,.1,.02,.2,.05)[j],
             dep_c1=c(.98,1.01,1.02,1.04,1,1.03)[j],
             dep_a2=amps2[j],dep_b2=c(.04,.01,.02,.1,.05,.2)[j],
             dep_c2=c(1.02,.98,1.04,1.01,1.03,1)[j]))
  stop("Unknown alpha form")
}

bbuk_strip_names <- function(z) setNames(unname(z),names(z))

bbuk_encode <- function(start,s) {
  if(is.list(start) && !is.null(start$par)) start <- start$par
  needed <- s$par_names
  if(is.null(names(start)) || !all(needed %in% names(start)))
    stop("Start must contain: ",paste(needed,collapse=", "))
  b1 <- c(p=unname(start["p1"])); b2 <- c(p=unname(start["p2"]))
  a1 <- setNames(unname(start[paste0("dep_",s$ap,"1")]),s$ap)
  a2 <- setNames(unname(start[paste0("dep_",s$ap,"2")]),s$ap)
  ageuk_encode_start(b1,b2,a1,a2,s)
}

bbuk_fit_fixed_ctx <- function(ctx,nsize,alpha_form="uk_linear_rate",
                                starts=NULL,n_starts=4L,
                                maxit=350L,reltol=1e-10,
                                tail_tol=1e-12,max_J=8192L,
                                verbose=FALSE) {
  nsize <- vapply(nsize,bbuk_size,integer(1))
  obj <- bbuk_problem(ctx,nsize,alpha_form,tail_tol,max_J)
  s <- obj$s; pr <- obj$pr
  if(is.null(starts)) starts <- list()
  if(is.numeric(starts)) starts <- list(starts)
  if(!is.list(starts)) stop("starts must be a list of named numeric vectors.")
  if(!is.numeric(n_starts) || length(n_starts)!=1L || n_starts<0 || n_starts!=floor(n_starts))
    stop("n_starts must be a nonnegative integer")
  if(n_starts>0L) starts <- c(starts,lapply(seq_len(n_starts),function(i)
    bbuk_start_natural(ctx,nsize,alpha_form,i)))
  if(!length(starts)) stop("No starting values supplied.")
  lower <- ageuk_lower(s)
  ctl <- list(maxit=as.integer(maxit),reltol=reltol)
  fits <- vector("list",length(starts)); traces <- vector("list",length(starts))
  for(j in seq_along(starts)) {
    st <- starts[[j]]
    t0 <- tryCatch(bbuk_encode(st,s),error=identity)
    op <- if(inherits(t0,"error")) list(value=-Inf,convergence=100L,
       message=conditionMessage(t0),par=NULL) else ageuk_maximize(t0,pr$fn,ctl,lower)
    fits[[j]] <- op
    traces[[j]] <- data.frame(start=j,logLik=op$value,conv=op$convergence,
       message=if(is.null(op$message))"" else as.character(op$message),stringsAsFactors=FALSE)
    if(verbose) message("n=",paste(nsize,collapse=",")," start ",j,
                       " logLik=",signif(op$value,12)," conv=",op$convergence)
  }
  valid <- which(vapply(fits,function(z) is.finite(z$value) && z$value> -1e99,logical(1)))
  if(!length(valid)) stop("No valid fixed-n likelihood; ",pr$diagnostics()$last_error)
  best <- fits[[valid[which.max(vapply(fits[valid],`[[`,numeric(1),"value"))]]]
  polish <- ageuk_maximize(best$par,pr$fn,
           list(maxit=as.integer(maxit),reltol=min(reltol,1e-12),
                ndeps=rep(1e-6,length(best$par))),lower)
  if(is.finite(polish$value) && polish$value>best$value+1e-8) best <- polish
  best$value <- pr$fn(best$par)
  if(best$value<= -1e99) stop("Selected likelihood failed.")
  nat <- ageuk_natural(best$par,s)
  par <- c(p1=unname(nat["p1"]),p2=unname(nat["p2"]),
           n1=nsize[1],n2=nsize[2],nat[s$dep_names])
  names(par) <- c("p1","p2","n1","n2",s$dep_names)
  k <- length(par)
  diag <- pr$diagnostics()
  ans <- list(model="RHR_BBD1_alpha_uk",alpha_form=alpha_form,
     par=par,nsize=nsize,optim_par=best$par,logLik=best$value,
     AIC=-2*best$value+2*k,BIC=-2*best$value+log(ctx$n)*k,
     k=k,n=ctx$n,conv=best$convergence,
     tail_J=diag$J,tail_bound=diag$max_omitted_logcdf_error_bound,
     tail_tol=tail_tol,max_J=max_J,
     start_table=do.call(rbind,traces),
     at_n_cap=c(n1=FALSE,n2=FALSE),integer_search_done=FALSE,
     finite_global_MLE_certified=FALSE,
     settings=list(maxit=maxit,reltol=reltol,n_starts=n_starts))
  class(ans) <- "bbduk_fit"
  ans
}

fit_BBD_RHR_alpha_uk <- function(df,nsize=NULL,alpha_form="uk_linear_rate",
                                 existing_BBD1=NULL,warm_start=NULL,n_starts=4L,
                                 maxit=350L,reltol=1e-10,
                                 tail_tol=1e-12,max_J=8192L,verbose=TRUE) {
  bbuk_require()
  ctx <- ageuk_prepare_data(df)
  if (is.null(nsize)) nsize <- bbd4_initial_sizes(df)[1L,]
  if(!alpha_form %in% c("uk_linear_rate","uk_affine_rate",
                       "uk_power_rate","uk_scaled_power_rate"))
    stop("Unknown alpha_form; choose among four uk functions.")
  seeds <- list()
  if(!is.null(warm_start)) {
    if(is.list(warm_start) && !is.null(warm_start$par)) warm_start <- warm_start$par
    if(!is.numeric(warm_start) || is.null(names(warm_start)))
      stop("warm_start must be a named natural parameter vector or fit.")
    seeds[[length(seeds)+1L]] <- warm_start
  }
  if(!is.null(existing_BBD1)) {
    old <- if(is.list(existing_BBD1)) existing_BBD1$par else existing_BBD1
    if(is.null(names(old)) || !all(c("p1","p2","n1","n2","alpha1","alpha2") %in% names(old)))
      stop("existing_BBD1 must be a fitted BBD1 object with p1,p2,n1,n2,alpha1,alpha2")
    st <- bbuk_start_natural(ctx,nsize,alpha_form,3L,old)
    st["dep_a1"] <- old["alpha1"]; st["dep_a2"] <- old["alpha2"]
    seeds[[length(seeds)+1L]] <- bbuk_strip_names(st)
  }
  if(verbose) message("Fitting generalized RHR BBD1 at fixed integer n=(",
                      paste(nsize,collapse=","),")")
  f <- bbuk_fit_fixed_ctx(ctx,nsize,alpha_form,starts=seeds,n_starts=n_starts,
           maxit=maxit,reltol=reltol,tail_tol=tail_tol,max_J=max_J,verbose=verbose)
  if(f$conv!=0) warning("Highest fixed-n optimizer did not report convergence.")
  f
}

bbuk_retarget <- function(old,new_size) {
  p <- old$par
  oldsize <- unname(p[c("n1","n2")])
  p["p1"] <- bbuk_clamp(p["p1"]*oldsize[1]/new_size[1])
  p["p2"] <- bbuk_clamp(p["p2"]*oldsize[2]/new_size[2])
  p[c("n1","n2")] <- new_size
  p
}

bbuk_candidates <- function(n,lo,max_n) {
  jumps <- unique(as.integer(c(1,2,5,10,25,50,
                max(1,round(.10*n)),max(1,round(.30*n)))))
  x <- c(n,n+jumps,n-jumps,round(n*c(.6,.8,1.3,1.8,2.5)),
         lo,max_n)
  sort(unique(as.integer(pmax(lo,pmin(max_n,x)))))
}

bbuk_score_fixed <- function(ctx,from,nsize,tail_tol,max_J) {
  p <- bbuk_retarget(from,nsize)
  z <- tryCatch({
    obj <- bbuk_problem(ctx,nsize,from$alpha_form,tail_tol,max_J)
    t <- bbuk_encode(p,obj$s)
    obj$pr$fn(t)
  },error=function(e) -1e100)
  if(is.finite(z))z else -1e100
}

refine_BBD_RHR_alpha_uk <- function(fit,df,max_n=5000L,n_passes=3L,
                                   maxit=300L,reltol=1e-10,
                                   top=2L,verbose=TRUE) {
  bbuk_require()
  if(!inherits(fit,"bbduk_fit")) stop("fit must be returned by fit_BBD_RHR_alpha_uk.")
  ctx <- ageuk_prepare_data(df)
  if(fit$n!=ctx$n) stop("Sample size differs from original fit.")
  if(any(fit$nsize>max_n)) stop("max_n is below the fitted n_i.")
  if(!all(fit$nsize==as.integer(fit$nsize))) stop("Existing n_i are not integers.")
  current <- fit
  hist <- list(data.frame(pass=0L,n1=fit$nsize[1],n2=fit$nsize[2],
                          logLik=fit$logLik,conv=fit$conv))
  for(pass in seq_len(n_passes)) {
    before <- current$logLik
    for(side in 1:2) {
      lo <- if(side==1) max(ctx$dat$X) else max(ctx$dat$Y)
      opts <- bbuk_candidates(current$nsize[side],lo,max_n)
      scores <- vapply(opts,function(value) {
        nn <- current$nsize; nn[side] <- value
        bbuk_score_fixed(ctx,current,nn,current$tail_tol,current$max_J)
      },numeric(1))
      ranked <- opts[order(scores,decreasing=TRUE)]
      close <- opts[abs(opts-current$nsize[side])<=2]
      chosen <- unique(c(current$nsize[side],close,head(ranked,top)))
      best <- current
      for(value in chosen) {
        if(value==current$nsize[side]) next
        nn <- current$nsize;nn[side]<-value
        seed <- bbuk_retarget(current,nn)
        result <- tryCatch(bbuk_fit_fixed_ctx(ctx,nn,current$alpha_form,
          starts=list(seed),n_starts=0L,maxit=maxit,reltol=reltol,
          tail_tol=current$tail_tol,max_J=current$max_J,verbose=FALSE),error=identity)
        if(!inherits(result,"error") && is.finite(result$logLik) &&
           result$logLik>best$logLik+1e-6) best <- result
      }
      current <- best
    }
    hist[[length(hist)+1L]] <- data.frame(pass=pass,n1=current$nsize[1],
          n2=current$nsize[2],logLik=current$logLik,conv=current$conv)
    if(verbose) message("integer pass ",pass,": n=",paste(current$nsize,collapse=","),
                        "  logLik=",signif(current$logLik,13),
                        "  BIC=",signif(current$BIC,12))
    if(current$logLik<=before+1e-6) break
  }
  current$integer_search_done <- TRUE
  current$integer_history <- do.call(rbind,hist)
  current$at_n_cap <- setNames(current$nsize>=max_n,c("n1","n2"))
  if(any(current$at_n_cap)) warning("n_i reached max_n: rerun with larger max_n.")
  if(current$conv!=0) warning("Best integer-profiled fit did not report convergence.")
  current
}

print.bbduk_fit <- function(x,...) {
  cat(x$model," / ",x$alpha_form," / n=",x$n,"\n",sep="")
  print(x$par)
  print(data.frame(logLik=x$logLik,AIC=x$AIC,BIC=x$BIC,
                   k=x$k,conv=x$conv,tail_J=x$tail_J,
                   tail_bound=x$tail_bound,
                   n_refined=x$integer_search_done),row.names=FALSE)
  invisible(x)
}

bbuk_warm_from_linear <- function(linear_fit, target_form, u_ref=65) {
  if(!inherits(linear_fit,"bbduk_fit") || linear_fit$alpha_form!="uk_linear_rate")
    stop("linear_fit must be a fitted BBD linear-rate model.")
  if(!target_form %in% c("uk_linear_rate","uk_affine_rate",
                        "uk_power_rate","uk_scaled_power_rate"))
    stop("Unknown target_form")
  if(!is.finite(u_ref) || u_ref<=0) stop("u_ref must be positive.")
  z <- linear_fit$par
  out <- z[c("p1","p2","n1","n2")]
  for(i in 1:2) {
    a <- unname(z[paste0("dep_a",i)])
    c0 <- unname(z[paste0("dep_c",i)])
    if(target_form=="uk_linear_rate")
      dep <- c(a=a,c=c0)
    else if(target_form=="uk_affine_rate")
      dep <- c(a=a,b=0,c=c0)
    else if(target_form=="uk_power_rate")
      dep <- c(a=a,c=exp(log(max(1e-8,c0*u_ref))/u_ref))
    else {
      cc <- exp(1/u_ref)
      bb <- max(1e-8,c0*u_ref/exp(1))
      dep <- c(a=a,b=bb,c=cc)
    }
    out <- c(out,setNames(unname(dep),paste0("dep_",names(dep),i)))
  }
  out
}

check_BBD_four_alpha_forms <- function(tol=1e-7) {
  bbuk_require()
  toy <- expand.grid(X=0:7,Y=0:8)
  ctx <- ageuk_prepare_data(toy)
  forms <- c("uk_linear_rate","uk_affine_rate",
             "uk_power_rate","uk_scaled_power_rate")
  details <- lapply(forms,function(f) {
    obj <- bbuk_problem(ctx,c(7L,8L),f,1e-12,2048L)
    dep <- switch(f,
      uk_linear_rate=c(dep_a1=.9,dep_c1=.02,dep_a2=.8,dep_c2=.03),
      uk_affine_rate=c(dep_a1=.9,dep_b1=.04,dep_c1=.02,
                       dep_a2=.8,dep_b2=.04,dep_c2=.03),
      uk_power_rate=c(dep_a1=.9,dep_c1=.95,dep_a2=.8,dep_c2=.96),
      uk_scaled_power_rate=c(dep_a1=.9,dep_b1=.03,dep_c1=1.01,
                             dep_a2=.8,dep_b2=.02,dep_c2=1.02))
    pr <- c(p1=.36,p2=.47,dep)
    t <- bbuk_encode(pr,obj$s)
    probs <- exp(obj$pr$evaluate(t))
    data.frame(alpha_form=f,normalization_error=sum(probs)-1,
               all_finite=all(is.finite(probs)),
               min_probability=min(probs))
  })
  z <- do.call(rbind,details)
  print(z,row.names=FALSE)
  if(any(!z$all_finite) || any(abs(z$normalization_error)>tol))
    stop("Four-form probability validation failed.")
  invisible(z)
}

bbd4_check_environment <- function(df, linear_fit) {
  needed <- c("ageuk_prepare_data", "bbuk_fit_fixed_ctx",
    "bbuk_retarget", "fit_BBD_RHR_alpha_uk", "refine_BBD_RHR_alpha_uk",
    "bbuk_warm_from_linear", "check_BBD_four_alpha_forms", "bbuk_problem", "bbuk_encode")
  miss <- needed[!vapply(needed, exists, logical(1), mode="function", inherits=TRUE)]
  if (length(miss)) stop("Missing internal functions: ", paste(miss, collapse=", "))
  stopifnot(is.data.frame(df), all(c("X", "Y") %in% names(df)), nrow(df) > 0L)
  if (anyNA(df$X) || anyNA(df$Y) || any(df$X < 0 | df$Y < 0)) stop("Invalid age data")
  if (!inherits(linear_fit,"bbduk_fit") || linear_fit$alpha_form != "uk_linear_rate")
    stop("A fitted linear-rate RHR BBD model is required.")
  if (linear_fit$n != nrow(df)) stop("Sample size mismatch")
  ctx <- ageuk_prepare_data(df)
  zz <- bbuk_problem(ctx, linear_fit$nsize, "uk_linear_rate", 1e-12, 8192L)
  ll <- zz$pr$fn(bbuk_encode(linear_fit$par,zz$s))
  if (!is.finite(ll) || abs(ll-linear_fit$logLik)>0.02)
    stop("The supplied data do not reproduce the previous final linear-rate logLik")
  invisible(ctx)
}

bbd4_initial_sizes <- function(df, max_n=5000L) {
  mu <- c(mean(df$X),mean(df$Y))
  vv <- c(var(df$X),var(df$Y))
  min_n <- c(max(df$X),max(df$Y))
  moment_n <- ifelse(vv < mu, mu^2/(mu-vv), 10*mu)
  base <- pmax(min_n + 1L,pmin(max_n,round(moment_n)))
  mult <- rbind(c(1,1),c(.8,.8),c(1.3,1.3),c(.7,1.6),
                c(1.8,1),c(1,2.8),c(2.6,3.5))
  out <- t(vapply(seq_len(nrow(mult)),function(j)
    as.integer(pmax(min_n+1L,pmin(max_n,round(base*mult[j,])))),integer(2)))
  unique(out)
}

bbd4_fit_at_n <- function(ctx, oldfit, nn, n_starts=2L, maxit=550L,
                           tail_tol=1e-12, max_J=8192L) {
  nn <- as.integer(nn)
  warm <- bbuk_retarget(oldfit, nn)
  bbuk_fit_fixed_ctx(ctx, nn, oldfit$alpha_form,
    starts=list(warm), n_starts=as.integer(n_starts), maxit=as.integer(maxit),
    reltol=1e-11, tail_tol=tail_tol, max_J=max_J, verbose=FALSE)
}

bbd4_exact_integer_neighbourhood <- function(df, fit, steps=c(1L,2L,5L,10L,25L),
    max_n=5000L, rounds=4L, maxit=550L, verbose=TRUE) {
  ctx <- ageuk_prepare_data(df)
  best <- fit
  lower <- c(max(df$X),max(df$Y))
  tested <- list()
  stable <- FALSE
  for (pass in seq_len(rounds)) {
    start_ll <- best$logLik
    for (side in 1:2) {
      curr <- as.integer(best$nsize[side])
      jumps <- unique(as.integer(c(steps,round(0.10*curr),round(0.30*curr))))
      options <- sort(unique(pmax(lower[side],pmin(as.integer(max_n),
        c(curr, curr+jumps, curr-jumps)))))
      options <- options[options != curr]
      candidates <- list()
      for (candidate in options) {
        nn <- as.integer(best$nsize); nn[side] <- as.integer(candidate)
        ans <- tryCatch(bbd4_fit_at_n(ctx,best,nn,n_starts=0L,maxit=maxit),error=identity)
        if (inherits(ans,"error")) {
          tested[[length(tested)+1L]] <- data.frame(pass=pass,side=side,
              n1=nn[1],n2=nn[2],logLik=NA_real_,conv=100L,status=conditionMessage(ans))
        } else {
          tested[[length(tested)+1L]] <- data.frame(pass=pass,side=side,
              n1=nn[1],n2=nn[2],logLik=ans$logLik,conv=ans$conv,
              status=if(ans$conv==0L) "ok" else "check_conv")
          candidates[[length(candidates)+1L]] <- ans
        }
      }
      if (length(candidates)) {
        vals <- vapply(candidates,function(z)z$logLik,numeric(1))
        challenger <- candidates[[which.max(vals)]]
        if (challenger$logLik > best$logLik+1e-6) best <- challenger
      }
    }
    if (verbose) cat(sprintf("  exact-profile round %d: n=(%d,%d), logLik=%.9f\n",
      pass,best$nsize[1],best$nsize[2],best$logLik))
    if (best$logLik <= start_ll+1e-6) { stable <- TRUE; break }
  }
  best$integer_search_done <- TRUE
  best$at_n_cap <- setNames(as.logical(best$nsize>=max_n),c("n1","n2"))
  list(fit=best, stable=stable,
       profile=if(length(tested))do.call(rbind,tested) else data.frame())
}

bbd4_save_checkpoint <- function(value, path) {
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(value, tmp)
  if (!file.rename(tmp, path)) stop("Could not save ", path)
}

bbd4_final_by_form <- function(df, form, linear_fit, initial_fixed=NULL,
    start_sizes=NULL, reference_n=c(171L,516L),
    max_n=5000L, n_starts=2L, maxit=550L, n_passes=8L, top=6L,
    checkpoint_file=NULL, verbose=TRUE) {
  ctx <- ageuk_prepare_data(df)
  if (is.null(start_sizes))
    start_sizes <- rbind(as.integer(reference_n),
      bbd4_initial_sizes(df,max_n=max_n),as.integer(linear_fit$nsize))
  sizes <- unique(as.data.frame(start_sizes))
  sizes <- as.matrix(sizes)
  if(ncol(sizes)!=2L || any(sizes < rep(c(max(df$X),max(df$Y)),each=nrow(sizes))))
    stop("Invalid starting sizes")
  if (!is.null(initial_fixed) && (!inherits(initial_fixed,"bbduk_fit") ||
      initial_fixed$alpha_form!=form)) stop("initial_fixed has the wrong alpha form")
  if (is.null(initial_fixed)) {
    if(form=="uk_linear_rate") {
      initial_fixed <- linear_fit
    } else {
      initial_fixed <- fit_BBD_RHR_alpha_uk(df,nsize=linear_fit$nsize,
         alpha_form=form,warm_start=bbuk_warm_from_linear(linear_fit,form,
             u_ref=median(pmin(df$X,df$Y))),
         n_starts=max(3L,n_starts),maxit=maxit,tail_tol=1e-12,verbose=FALSE)
    }
  }
  records <- list()
  best <- initial_fixed
  if(form=="uk_linear_rate" && linear_fit$logLik>best$logLik) best <- linear_fit
  for (j in seq_len(nrow(sizes))) {
    nn <- as.integer(sizes[j,])
    if (verbose) cat(sprintf("\n[%s] integer start %d/%d, n=(%d,%d)\n",
       form,j,nrow(sizes),nn[1],nn[2]))
    starting_fit <- if (all(initial_fixed$nsize==nn)) initial_fixed else
      tryCatch(bbd4_fit_at_n(ctx,initial_fixed,nn,n_starts=n_starts,maxit=maxit),
               error=identity)
    if (inherits(starting_fit,"error")) {
      records[[length(records)+1L]] <- data.frame(seed=j,start_n1=nn[1],start_n2=nn[2],
        final_n1=NA_integer_,final_n2=NA_integer_,logLik=NA_real_,conv=100L,
        status=conditionMessage(starting_fit))
      next
    }
    refined <- tryCatch(refine_BBD_RHR_alpha_uk(starting_fit,df,max_n=max_n,
       n_passes=n_passes,maxit=maxit,top=top,verbose=verbose),error=identity)
    if (inherits(refined,"error")) {
      records[[length(records)+1L]] <- data.frame(seed=j,start_n1=nn[1],start_n2=nn[2],
        final_n1=NA_integer_,final_n2=NA_integer_,logLik=NA_real_,conv=100L,
        status=conditionMessage(refined))
      next
    }
    records[[length(records)+1L]] <- data.frame(seed=j,start_n1=nn[1],start_n2=nn[2],
      final_n1=refined$nsize[1],final_n2=refined$nsize[2],logLik=refined$logLik,
      conv=refined$conv,status=if(refined$conv==0)"ok" else "check_conv")
    if (refined$logLik > best$logLik+1e-7) best <- refined
    if(!is.null(checkpoint_file)) bbd4_save_checkpoint(list(best=best,seeds=do.call(rbind,records),
       completed_seeds=j,form=form),checkpoint_file)
  }
  if (verbose) cat("\nExact-integer profiling for ",form,"...\n",sep="")
  audit <- bbd4_exact_integer_neighbourhood(df,best,
       max_n=max_n,maxit=maxit,verbose=verbose)
  best <- audit$fit
  if (best$conv != 0L || any(best$at_n_cap))
    warning("Some numerical checks need attention for ",form)
  list(best=best,seeds=do.call(rbind,records),profile=audit$profile,form=form,
       integer_stable=audit$stable,
       no_failed_candidates=all(vapply(records,function(z)z$status=="ok",logical(1))) &&
         (nrow(audit$profile)==0 || all(audit$profile$status=="ok")))
}

bbd4_run_final <- function(df, linear_fit, fixed_fits=NULL,
     reference_n=c(171L,516L),
     out_dir=file.path("results","reproduced","age_table_09"),
     forms=c("uk_linear_rate","uk_affine_rate","uk_power_rate","uk_scaled_power_rate"),
     max_n=5000L,n_starts=2L,maxit=550L,n_passes=8L,top=6L,
     resume=TRUE,verbose=TRUE) {
  bbd4_check_environment(df,linear_fit)
  available <- c("uk_linear_rate","uk_affine_rate","uk_power_rate","uk_scaled_power_rate")
  if(!all(forms %in% available) || anyDuplicated(forms)) stop("Invalid forms")
  dir.create(out_dir,showWarnings=FALSE,recursive=TRUE)
  manifest <- file.path(out_dir,"data_and_settings.rds")
  # The final search uses the moment-based pairs and the preliminary linear fit.
  # The constant BBD 1 size pair was already used to initialize that preliminary fit.
  start_sizes <- rbind(bbd4_initial_sizes(df, max_n), as.integer(linear_fit$nsize))
  info <- list(version="table_09_alpha", start_sizes=start_sizes,X=unname(df$X),Y=unname(df$Y),
               reference_n=reference_n,max_n=max_n,forms=forms,
               n_starts=n_starts,maxit=maxit,n_passes=n_passes,top=top)
  if(file.exists(manifest)) {
    if(!resume || !identical(readRDS(manifest),info))
      stop("Existing output belongs to different data/settings. Change out_dir.")
  } else bbd4_save_checkpoint(info,manifest)
  results <- setNames(vector("list",length(forms)),forms)
  for(form in forms) {
    path <- file.path(out_dir,paste0("final_",form,".rds"))
    if (resume && file.exists(path)) {
      res <- readRDS(path)
      if (verbose) cat("Loaded checkpoint: ",form,"\n",sep="")
    } else {
      ini <- if(!is.null(fixed_fits) && form %in% names(fixed_fits))
        fixed_fits[[form]] else NULL
      res <- bbd4_final_by_form(df,form,linear_fit,initial_fixed=ini,start_sizes=start_sizes,
        reference_n=reference_n,max_n=max_n,n_starts=n_starts,maxit=maxit,n_passes=n_passes,top=top,
        checkpoint_file=file.path(out_dir,paste0("progress_",form,".rds")),
        verbose=verbose)
      bbd4_save_checkpoint(res,path)
    }
    results[[form]] <- res
    if(nrow(res$profile)) write.csv(res$profile,
       file.path(out_dir,paste0("integer_profile_",form,".csv")),row.names=FALSE)
    write.csv(res$seeds,file.path(out_dir,paste0("starts_",form,".csv")),row.names=FALSE)
  }
  if (all(c("uk_linear_rate","uk_affine_rate") %in% forms)) {
    ll_lin <- results[["uk_linear_rate"]]$best$logLik
    ll_aff <- results[["uk_affine_rate"]]$best$logLik
    if (ll_aff < ll_lin-0.005) {
      warning("Affine-rate fit is worse than its nested linear-rate model. ",
              "Recheck optimization before using the table.")
    }
  }
  form_labels <- age_alpha_labels
  tab <- do.call(rbind,lapply(forms,function(form) {
    z <- results[[form]]; f <- z$best
    data.frame(model=unname(form_labels[form]),alpha_form=form,
       n1=unname(f$par["n1"]),n2=unname(f$par["n2"]),
       logLik=f$logLik,AIC=f$AIC,BIC=f$BIC,k=f$k,conv=f$conv,
       at_cap=any(f$at_n_cap),tail_bound=f$tail_bound,
       integer_stable=z$integer_stable,search_ok=z$no_failed_candidates,
       stringsAsFactors=FALSE)
  }))
  rownames(tab) <- NULL
  manuscript_names <- age_alpha_parameters
  pars <- do.call(rbind,lapply(forms,function(form) {
    f <- results[[form]]$best
    nm <- names(f$par)
    ix <- nm %in% names(manuscript_names)
    nm[ix] <- unname(manuscript_names[nm[ix]])
    data.frame(model=unname(form_labels[form]),alpha_form=form,
       parameter=nm,estimate=unname(f$par),stringsAsFactors=FALSE)
  }))
  write.csv(tab,file.path(out_dir,"model_comparison.csv"),row.names=FALSE)
  write.csv(pars,file.path(out_dir,"parameter_estimates.csv"),row.names=FALSE)
  bbd4_save_checkpoint(results,file.path(out_dir,"age_alpha_fits.rds"))
  cat("\n===== FULL INTEGER-OPTIMIZED COMPARISON =====\n")
  print(tab[order(tab$BIC),],row.names=FALSE,digits=12)
  cat("\n===== PARAMETER ESTIMATES =====\n")
  print(pars,row.names=FALSE,digits=12)
  if(any(tab$conv!=0 | tab$at_cap | !tab$search_ok | !tab$integer_stable))
    warning("Some fits or profiles need review. See CSV status and start files.")
  invisible(list(summary=tab,parameters=pars,fits=results))
}

run_age_BBD_alpha <- function(df=NULL,
    reference_n=c(171L,516L), out_dir=file.path("results","reproduced","age_table_09"),
    max_n=5000L, n_starts=6L, maxit=550L, n_passes=8L,
    top=6L, resume=TRUE, verbose=TRUE) {
  if (is.null(df)) df <- load_couple_ages()
  ageuk_prepare_data(df)
  reference_n <- as.integer(reference_n)
  if (length(reference_n)!=2L || any(reference_n < c(max(df$X),max(df$Y))) ||
      any(reference_n>max_n)) stop("Invalid initial binomial sizes.")
  if (verbose) message("Initial binomial sizes: ",paste(reference_n,collapse=","))
  check_BBD_four_alpha_forms()
  linear <- fit_BBD_RHR_alpha_uk(df,nsize=reference_n,
    alpha_form="uk_linear_rate",n_starts=n_starts,
    maxit=maxit,tail_tol=1e-12,verbose=verbose)
  linear <- refine_BBD_RHR_alpha_uk(linear,df,max_n=max_n,
    n_passes=n_passes,maxit=maxit,top=top,verbose=verbose)
  if(linear$conv!=0L || any(linear$at_n_cap))
    warning("The initial linear-rate fit requires numerical inspection.")
  result <- bbd4_run_final(df,linear_fit=linear,reference_n=reference_n,
    out_dir=out_dir,max_n=max_n,n_starts=max(3L,as.integer(n_starts/2)),
    maxit=maxit,n_passes=n_passes,top=top,resume=resume,verbose=verbose)
  invisible(result)
}
