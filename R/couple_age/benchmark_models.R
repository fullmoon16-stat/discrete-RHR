# Couple-age data: benchmark distributions
# BPHD, FCP, FCNB, FCB, PLN and MOBNB.
# X: EntryAgeM; Y: EntryAgeF. All 14,889 observations are used.

# Holgate bivariate Poisson (BPHD)

fit_BPHD <- function(df){
  X <- df$X
  Y <- df$Y

  a0 <- mean(X); b0 <- mean(Y); d0 <- cov(X,Y)

  if (d0 <= 0) d0 <- sqrt(.Machine$double.eps)*min(a0,b0)
  if (d0 >= min(a0,b0)) d0 <- 0.5*min(a0,b0)

  alpha0 <- a0-d0
  beta0 <- b0-d0
  delta0 <- d0

  logsumexp <- function(z){
    m <- max(z)
    m + log(sum(exp(z-m)))
  }

  holgate_logpmf <- function(x,y,alpha,beta,delta){
    u <- 0:min(x,y)

    log_terms <- (x-u)*log(alpha) + (y-u)*log(beta) + u*log(delta) -
      lfactorial(x-u) - lfactorial(y-u) - lfactorial(u)

    -(alpha+beta+delta) + logsumexp(log_terms)
  }

  fn41 <- function(par){
    alpha <- exp(par[1])
    beta <- exp(par[2])
    delta <- exp(par[3])

    val <- 0
    for (i in seq_len(nrow(df))){
      val <- val + holgate_logpmf(X[i],Y[i],alpha,beta,delta)
    }
    val
  }

  opt41 <- optim(log(c(alpha0,beta0,delta0)),fn41,
                 method="BFGS",control=list(fnscale=-1))

  alpha_hat <- exp(opt41$par[1])
  beta_hat <- exp(opt41$par[2])
  delta_hat <- exp(opt41$par[3])

  par_hat <- c(a=alpha_hat+delta_hat,
               b=beta_hat+delta_hat,
               d=delta_hat)

  logLik <- opt41$value
  aic <- -2*logLik + 2*length(opt41$par)
  bic <- -2*logLik + log(nrow(df))*length(opt41$par)
  conv <- opt41$convergence

  list(par=par_hat,logLik=logLik,AIC=aic,BIC=bic,conv=conv)
}

# Frank copula (FCP, FCNB) and latent-mixture models (PLN, MOBNB)

frank_log1mexp <- function(x) {
  ans <- rep(NaN, length(x))
  good <- !is.na(x) & x <= 0
  lo <- good & x < -log(2)
  hi <- good & !lo
  ans[lo] <- log1p(-exp(x[lo]))
  ans[hi] <- log(-expm1(x[hi]))
  ans
}

frank_logadd <- function(a, b) {
  m <- pmax(a, b)
  out <- m + log1p(exp(pmin(a, b) - m))
  out[is.infinite(m) & m < 0] <- -Inf
  out
}

frank_logsum <- function(x) {
  if (!length(x)) return(-Inf)
  m <- max(x)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}

# log(1-exp(-exp(z))), preserving very small positive widths.
frank_width_term <- function(z) {
  a<-z;mid<-z> -35 & z<log(745)
  a[mid]<-log(-expm1(-exp(z[mid])));a[z>=log(745)]<-0;a
}
frank_logB <- function(u,v,t) {
  frank_logadd(-t*u+frank_log1mexp(-t*v),
             -t*v+frank_log1mexp(-t*(1-v)))-frank_log1mexp(-t)
}
# Frank is radially symmetric, so the same copula applies to survival margins.
# Negative theta is reduced to positive theta by reflecting one coordinate.
frank_rectangle <- function(u0,u1,v0,v1,theta,logwu,logwv) {
  if(length(theta)!=1L || !is.finite(theta)) stop('Invalid Frank theta.')
  if(any(!is.finite(c(u0,u1,v0,v1))) || any(c(u0,u1,v0,v1)<0) ||
     any(c(u0,u1,v0,v1)>1) || any(u1<u0) || any(v1<v0)) stop('Invalid rectangle.')
  if(abs(theta)<1e-8) return(logwu+logwv+
    log1p(theta*(1-u0-u1)*(1-v0-v1)/2))
  if(theta<0) {a<-1-v1;v1<-1-v0;v0<-a}
  t<-abs(theta)
  b01<-frank_logB(u0,v1,t);b10<-frank_logB(u1,v0,t)
  ld1<- -t*u0+frank_width_term(log(t)+logwu)
  ld2<- -t*v0+frank_width_term(log(t)+logwv)
  z<-ld1+ld2-frank_log1mexp(-t)-b01-b10
  ans<-rep(NA_real_,length(z))
  small<-z< -35
  ans[small]<-z[small]-log(t)
  mid<-!small & z< -0.01
  ans[mid]<-log(-log1p(-exp(z[mid])))-log(t)
  big<-!small & !mid
  if(any(big)) {
    # -log(1-exp(z)) becomes ill-conditioned when exp(z) approaches one.
    # The equivalent log cross ratio is then large enough for subtraction.
    a<-b01[big]+b10[big]-frank_logB(u0[big],v0[big],t)-frank_logB(u1[big],v1[big],t)
    ans[big]<-ifelse(a>0,log(a)-log(t),NaN)
  }
  ans[is.infinite(logwu)|is.infinite(logwv)]<- -Inf
  if(any(is.nan(ans)) || any(ans>1e-9) || any(ans>pmin(logwu,logwv)+1e-7))
    stop('Frank rectangle calculation failed; no probability floor was applied.')
  ans
}
frank_lp<-function(d,t){
 lam<-exp(t[1:2]);if(any(!is.finite(lam))||any(lam<=0))stop('Invalid means.')
 frank_rectangle(ppois(d$X,lam[1],lower.tail=FALSE),ppois(d$X-1,lam[1],lower.tail=FALSE),
   ppois(d$Y,lam[2],lower.tail=FALSE),ppois(d$Y-1,lam[2],lower.tail=FALSE),t[3],
   dpois(d$X,lam[1],log=TRUE),dpois(d$Y,lam[2],log=TRUE))
}
# Frank copula with negative-binomial margins, mean/size parametrization.
# t = (log(mu1), log(mu2), log(size1), log(size2), theta).
frank_nb_lp <- function(d,t) {
  mu <- exp(t[1:2]); r <- exp(t[3:4])
  if (any(!is.finite(c(mu,r))) || any(c(mu,r)<=0))
    stop('Invalid negative-binomial parameters.')
  # Survival probabilities are used to avoid CDF cancellation near 1.
  u0 <- pnbinom(d$X, size=r[1], mu=mu[1], lower.tail=FALSE)
  u1 <- pnbinom(d$X-1, size=r[1], mu=mu[1], lower.tail=FALSE)
  v0 <- pnbinom(d$Y, size=r[2], mu=mu[2], lower.tail=FALSE)
  v1 <- pnbinom(d$Y-1, size=r[2], mu=mu[2], lower.tail=FALSE)
  logwu <- dnbinom(d$X, size=r[1], mu=mu[1], log=TRUE)
  logwv <- dnbinom(d$Y, size=r[2], mu=mu[2], log=TRUE)
  frank_rectangle(u0,u1,v0,v1,t[5],logwu,logwv)
}

sgf_lp<-function(d,t){
 lam<-exp(t[1:2]);kap<-exp(t[3]);s<-d$X+d$Y
 # Equivalent factorization: total is NB and split conditional on total is binomial.
 # This avoids subtraction of large gamma terms when kappa is large.
 dnbinom(s,size=kap,mu=sum(lam),log=TRUE)+dbinom(d$X,size=s,prob=lam[1]/sum(lam),log=TRUE)
}
safe_ll<-function(lp,d)function(t)tryCatch({z<-lp(d,t);if(any(!is.finite(z)))return(-1e100);sum(d$w*z)},error=function(e)-1e100)
packfit<-function(model,op,natural,p,n,starts=NULL){
 list(model=model,par=natural,theta=op$par,logLik=op$value,AIC=-2*op$value+2*p,
      BIC=-2*op$value+p*log(n),k=p,n=n,conv=op$convergence,starts=starts)
}
fit_simple<-function(dat,n,model,lp,starts,natural,verbose=TRUE){
 fn<-safe_ll(lp,dat);ops<-list()
 for(j in seq_along(starts)){
  tm<-proc.time()[3];if(verbose)cat('BEGIN',model,'start',j,'\n');flush.console()
  op<-optim(starts[[j]],fn,method='BFGS',control=list(fnscale=-1,maxit=1000,reltol=1e-12,ndeps=rep(1e-4,3)))
  po<-optim(op$par,fn,method='BFGS',control=list(fnscale=-1,maxit=400,reltol=1e-13,ndeps=rep(1e-5,3)))
  if(po$value>op$value)op<-po
  ops[[j]]<-op;if(verbose)cat('END',model,'LL',format(op$value,digits=13),'conv',op$convergence,'sec',proc.time()[3]-tm,'\n');flush.console()
 }
 op<-ops[[which.max(vapply(ops,`[[`,numeric(1),'value'))]]
 f<-packfit(model,op,natural(op$par),3L,n=n,starts=lapply(ops,function(x)x[c('par','value','convergence')]))
 f$hessian<-optimHess(op$par,function(t)-fn(t),control=list(ndeps=rep(1e-4,3)))
 f$hessian_eigenvalues<-eigen(f$hessian,symmetric=TRUE,only.values=TRUE)$values
 f$boundary<-any(!is.finite(f$par));f
}
gh_normal<-function(n){
 J<-matrix(0,n,n);J[cbind(1:(n-1),2:n)]<-sqrt(1:(n-1));J<-J+t(J)
 E<-eigen(J,symmetric=TRUE);o<-order(E$values)
 list(nodes=E$values[o],weights=E$vectors[1,o]^2)
}
pln_kernel<-function(d,nq=40L){
 gh<-gh_normal(nq);z<-gh$nodes;w<-gh$weights
 ux<-sort(unique(d$X));uy<-sort(unique(d$Y));ix<-match(d$X,ux);iy<-match(d$Y,uy)
 bx<-dpois(ux,ux,log=TRUE);by<-dpois(uy,uy,log=TRUE)
 lf_x<-lfactorial(ux)+bx;lf_y<-lfactorial(uy)+by
 function(t){
  sig<-exp(t[3:4]);rho<-t[5];mu<-t[1:2]-sig^2/2
  if(any(!is.finite(c(sig,mu,rho)))||abs(rho)>1)stop('Invalid PLN parameters.')
  lx<-mu[1]+sig[1]*z
  A<-exp(sweep(outer(ux,lx,'*'),2,exp(lx),'-')-lf_x)
  if(abs(rho)==1){
   ly<-mu[2]+sig[2]*rho*z
   B<-exp(sweep(outer(uy,ly,'*'),2,exp(ly),'-')-lf_y)
  }else{
   ly<-mu[2]+sig[2]*(rho*rep(z,each=nq)+sqrt((1-rho)*(1+rho))*rep(z,nq))
   BB<-exp(sweep(outer(uy,ly,'*'),2,exp(ly),'-')-lf_y)
   B<-vapply(seq_len(nq),function(j)as.vector(BB[,((j-1)*nq+1):(j*nq),drop=FALSE]%*%w),numeric(length(uy)))
  }
  pr<-rowSums(sweep(A[ix,,drop=FALSE]*B[iy,,drop=FALSE],2,w,'*'))
  lp<-bx[ix]+by[iy]+log(pr)
  if(any(!is.finite(lp)))stop('PLN quadrature produced nonfinite log probabilities.')
  lp
 }
}
fit_pln<-function(dat,n,starts,nq=40L,verbose=TRUE){
 kern<-pln_kernel(dat,nq);fn<-function(t)tryCatch(sum(dat$w*kern(t)),error=function(e)-1e100)
 ops<-list()
 for(j in seq_along(starts)){
  tm<-proc.time()[3];if(verbose)cat('BEGIN PLN nq',nq,'start',j,'\n');flush.console()
  op<-optim(starts[[j]],fn,method='L-BFGS-B',lower=c(rep(-Inf,4),-1),upper=c(rep(Inf,4),1),
     control=list(fnscale=-1,maxit=1000,factr=1e3,pgtol=1e-6,ndeps=rep(1e-5,5)))
  po<-optim(op$par,fn,method='L-BFGS-B',lower=c(rep(-Inf,4),-1),upper=c(rep(Inf,4),1),
     control=list(fnscale=-1,maxit=600,factr=1e2,pgtol=1e-6,ndeps=rep(1e-6,5)))
  if(po$value>op$value)op<-po
  # At a perfect latent-correlation boundary, optimize its four free coordinates directly.
  if(abs(op$par[5])==1){
   rr<-op$par[5];face<-function(v)fn(c(v,rr))
   po<-optim(op$par[1:4],face,method='BFGS',control=list(fnscale=-1,maxit=600,reltol=1e-12,ndeps=rep(1e-5,4)))
   if(po$value>op$value){op$par<-c(po$par,rr);op$value<-po$value;op$convergence<-po$convergence}
  }
  ops[[j]]<-op;if(verbose)cat('END PLN nq',nq,'start',j,'LL',format(op$value,digits=13),'rho',op$par[5],
    'conv',op$convergence,'seconds',proc.time()[3]-tm,'\n');flush.console()
 }
 op<-ops[[which.max(vapply(ops,`[[`,numeric(1),'value'))]]
 sig<-exp(op$par[3:4]);mu<-op$par[1:2]-sig^2/2
 f<-packfit('PLN',op,c(mu1=mu[1],mu2=mu[2],sigma1=sig[1],sigma2=sig[2],rho=op$par[5]),5L,n=n,
  starts=lapply(ops,function(o)o[c('par','value','convergence')]))
 f$nq<-nq;f$boundary<-abs(f$par['rho'])==1
 names(f$par)<-c('mu1','mu2','sigma1','sigma2','rho');f
}

prepare_age_counts <- function(df) {
 if(!is.data.frame(df)||!all(c('X','Y')%in%names(df)))
  stop('Provide a data.frame with numeric X and Y columns.')
 z<-df[c('X','Y')]
 if(!all(vapply(z,is.numeric,logical(1)))||!nrow(z)||
    any(!is.finite(as.matrix(z)))||any(as.matrix(z)<0)||
    any(as.matrix(z)!=round(as.matrix(z))))
  stop('X,Y must be finite nonnegative integers. No rounding/filtering is done inside fits.')
 if(any(vapply(intersect(c('delta1','delta2'),names(df)),
    function(nm)any(is.na(df[[nm]])|df[[nm]]!=1),logical(1))))
  stop('These three fits are for uncensored data only.')
 m<-unname(vapply(z,mean,numeric(1)))
 if(any(m<=0))stop('Both sample means must be positive.')
 list(d=aggregate(list(w=rep(1,nrow(z))),z,sum),n=nrow(z),m=m)
}
fit_FCP <- function(df, verbose=TRUE) {
 p<-prepare_age_counts(df)
 fit_simple(p$d,p$n,'FCP',frank_lp,
  lapply(c(5,0,-5,15),function(t)c(log(p$m),t)),
  function(t)setNames(c(exp(t[1:2]),t[3]),c('lam1','lam2','theta')),verbose)
}
fit_FCNB <- function(df, verbose=TRUE) {
  p <- prepare_age_counts(df)
  # Include large NB sizes among the starting values.
  init <- rbind(
    c(100,100,5),
    c(1000,1000,9),
    c(20000,1200,9),
    c(10000,10000,12),
    c(200,2000,9),
    c(100000,100000,9))
  starts <- lapply(seq_len(nrow(init)),function(j)
    c(log(p$m),log(init[j,1:2]),init[j,3]))
  fn <- safe_ll(frank_nb_lp,p$d)
  ops <- vector('list',length(starts))
  for(j in seq_along(starts)) {
    if(verbose)cat('BEGIN FCNB start',j,'/',length(starts),'\n')
    op <- tryCatch(optim(starts[[j]],fn,method='BFGS',
      control=list(fnscale=-1,maxit=1500,reltol=1e-12,
                   ndeps=rep(1e-4,5))),error=function(e) NULL)
    if(is.null(op)) {
      if(verbose)cat('FCNB start',j,'failed in initial optimization\n')
      next
    }
    po <- tryCatch(optim(op$par,fn,method='BFGS',
      control=list(fnscale=-1,maxit=750,reltol=1e-13,
                   ndeps=rep(1e-5,5))),error=function(e) NULL)
    if(!is.null(po) && po$value > op$value) op <- po
    ops[[j]] <- op
    if(verbose)cat('END FCNB start',j,'logLik',
      format(op$value,digits=13),'conv',op$convergence,'\n')
  }
  ops <- Filter(Negate(is.null),ops)
  if(!length(ops)) stop('All FCNB starts failed. Examine the data and likelihood.')
  op <- ops[[which.max(vapply(ops,`[[`,numeric(1),'value'))]]
  if(!is.finite(op$value) || op$value < -1e90)
    stop('All FCNB starts had invalid likelihoods.')
  mu <- exp(op$par[1:2]); r <- exp(op$par[3:4]); prob <- r/(r+mu)
  natural <- c(r1=r[1],p1=prob[1],r2=r[2],p2=prob[2],theta=op$par[5])
  names(natural) <- c('r1','p1','r2','p2','theta')
  f <- packfit('FCNB',op,natural,5L,n=p$n,
    starts=lapply(ops,function(x)x[c('par','value','convergence')]))
  f$mu <- c(mu1=mu[1],mu2=mu[2])
  f$near_poisson_limit <- setNames(r>1e5,c('margin1','margin2'))
  f$note <- 'A very large NB size suggests a Poisson limit; conv=0 does not establish a finite global MLE.'
  f
}

fit_SGF <- function(df, verbose=TRUE) {
 p<-prepare_age_counts(df)
 fit_simple(p$d,p$n,'MOBNB_SGF',sgf_lp,
  lapply(c(150,600,2000),function(k)c(log(p$m),log(k))),
  function(t)setNames(exp(t),c('lam1','lam2','kappa')),verbose)
}
fit_BPLN <- function(df,nq=40L,verbose=TRUE) {
 if(length(nq)!=1||!is.finite(nq)||nq<10||nq!=as.integer(nq))stop('nq must be an integer >= 10.')
 p<-prepare_age_counts(df)
 starts<-list(c(log(p$m),log(c(.05,.05)),.7),
              c(log(p$m),log(c(.08,.1)),.95),
              c(log(p$m),log(c(.03,.07)),-.2))
 f<-fit_pln(p$d,p$n,starts,nq,verbose)
 # Refine quadrature if increasing its order materially changes the likelihood.
 for(attempt in 1:3){
  q2<-2L*f$nq;lp1<-pln_kernel(p$d,f$nq)(f$theta);lp2<-pln_kernel(p$d,q2)(f$theta)
  f$quadrature_check<-list(nq=q2,logLik=sum(p$d$w*lp2),
      logLik_difference=sum(p$d$w*(lp2-lp1)),max_logpmf_difference=max(abs(lp2-lp1)))
  if(abs(f$quadrature_check$logLik_difference)<1e-5 &&
     f$quadrature_check$max_logpmf_difference<1e-7)break
  if(attempt==3)stop('PLN quadrature did not stabilize; increase nq and investigate.')
  f<-fit_pln(p$d,p$n,list(f$theta),q2,verbose)
 }
 f$boundary_note<-if(isTRUE(f$boundary))
  'Latent rho is on +/-1 boundary. This is the closure of the full PLN model; k=5 is retained.' else ''
 f
}

# FCNB: Poisson-NB limiting fit

fit_FCNB_PoissonNB_limit <- function(df, verbose=TRUE) {
  pp <- prepare_age_counts(df)
  d <- pp$d
  n <- pp$n
  # beta=(log(lambda1),log(mu2),log(r2),theta)
  loglik <- function(beta) {
    lam1 <- exp(beta[1]); mu2 <- exp(beta[2]); r2 <- exp(beta[3])
    if(any(!is.finite(c(lam1,mu2,r2,beta[4])))) return(-1e100)
    out <- tryCatch({
      lprob <- frank_rectangle(
        ppois(d$X,lam1,lower.tail=FALSE),
        ppois(d$X-1,lam1,lower.tail=FALSE),
        pnbinom(d$Y,size=r2,mu=mu2,lower.tail=FALSE),
        pnbinom(d$Y-1,size=r2,mu=mu2,lower.tail=FALSE),
        beta[4],
        dpois(d$X,lam1,log=TRUE),
        dnbinom(d$Y,size=r2,mu=mu2,log=TRUE))
      if(any(!is.finite(lprob))) return(-1e100)
      sum(d$w*lprob)
    }, error=function(err) -1e100)
    out
  }
  starts <- list(
    c(log(pp$m),log(500),8),
    c(log(pp$m),log(200),9),
    c(log(pp$m),log(1000),9),
    c(log(pp$m),log(10000),9),
    c(log(pp$m),log(3000),12)
  )
  fits <- lapply(seq_along(starts),function(j) {
    o <- optim(starts[[j]],loglik,method='BFGS',
      control=list(fnscale=-1,maxit=1500,reltol=1e-12,ndeps=rep(1e-4,4)))
    p <- optim(o$par,loglik,method='BFGS',
      control=list(fnscale=-1,maxit=750,reltol=1e-13,ndeps=rep(1e-5,4)))
    if(p$value>o$value) o<-p
    if(verbose) cat(sprintf('limit start %d: LL %.10f conv %d\n',j,o$value,o$convergence))
    o
  })
  best <- fits[[which.max(vapply(fits,function(x)x$value,numeric(1)))]]
  beta <- best$par
  r2 <- exp(beta[3]); mu2 <- exp(beta[2])
  list(model='FCNB (Poisson-NB limit)',
    par=c(lambda1=exp(beta[1]),mu2=mu2,r2=r2,psi=beta[4]),
    p2_derived=r2/(r2+mu2),
    logLik=best$value,
    AIC=-2*best$value+2*4,
    BIC=-2*best$value+log(n)*4,
    k=4L,n=n,conv=best$convergence,
    starts=data.frame(start=seq_along(fits),logLik=vapply(fits,function(x)x$value,numeric(1)),
                      conv=vapply(fits,function(x)x$convergence,integer(1))))
}

# Frank copula with binomial margins (FCB)

fcb_logadd <- function(x,y) {
  m <- pmax(x,y)
  z <- m + log1p(exp(pmin(x,y)-m))
  z[is.infinite(m) & m<0] <- -Inf
  z
}
fcb_log1mexp <- function(x) {  # log(1-exp(-x)), x>=0
  z <- rep(-Inf,length(x))
  ok <- which(is.finite(x) & x>0)
  small <- ok[x[ok] <= log(2)]
  big <- ok[x[ok] > log(2)]
  if(length(small)) z[small] <- log(-expm1(-x[small]))
  if(length(big)) z[big] <- log1p(-exp(-x[big]))
  z[is.infinite(x) & x>0] <- 0
  z
}
fcb_logmass_term <- function(lmass,theta) {
  z <- log(theta)+lmass
  out <- z
  ix <- which(is.finite(z) & z> -18)
  if(length(ix)) out[ix] <- fcb_log1mexp(exp(z[ix]))
  out
}
fcb_logD <- function(u,v,theta,logg) {
  # D(u,v) = 1 - [(1-exp(-theta*u))*(1-exp(-theta*v))]/(1-exp(-theta)).
  # Positive sum avoids subtracting almost equal numbers near the upper tail.
  a <- -theta*u+fcb_log1mexp(theta*v)
  b <- -theta*v+fcb_log1mexp(theta*(1-v))
  fcb_logadd(a,b)-logg
}
fcb_log_softplus <- function(z) {
  # log(log(1+exp(z)))
  out <- z
  lo <- which(z < -20)
  mid <- which(z>= -20 & z<=20)
  hi <- which(z>20)
  if(length(mid)) out[mid] <- log(log1p(exp(z[mid])))
  if(length(hi)) out[hi] <- log(z[hi]+log1p(exp(-z[hi])))
  out[!is.na(z) & is.infinite(z) & z < 0] <- -Inf
  out
}
fcb_logrectangle <- function(u0,u1,v0,v1,lpx,lpy,theta) {
  # Frank(theta<0) is obtained by reflecting the second coordinate.
  if(abs(theta)<1e-6) return(lpx+lpy)
  if(theta < 0) {
    vv0 <- 1-v1; vv1 <- 1-v0
    v0 <- vv0; v1 <- vv1
    theta <- -theta
  }
  u0 <- pmax(0,pmin(1,u0)); u1 <- pmax(0,pmin(1,u1))
  v0 <- pmax(0,pmin(1,v0)); v1 <- pmax(0,pmin(1,v1))
  logg <- fcb_log1mexp(theta)
  logD11 <- fcb_logD(u1,v1,theta,logg)
  logD00 <- fcb_logD(u0,v0,theta,logg)
  logR <- -theta*(u0+v0)+fcb_logmass_term(lpx,theta)+
          fcb_logmass_term(lpy,theta)-logg-logD11-logD00
  fcb_log_softplus(logR)-log(theta)
}

fcb_data <- function(df) {
  if(!is.data.frame(df)||!nrow(df)||!all(c("X","Y")%in%names(df)))
    stop("df must have X and Y columns")
  x <- df$X; y <- df$Y
  if(!is.numeric(x)||!is.numeric(y)||any(!is.finite(c(x,y)))||
     any(c(x,y)<0)||any(c(x,y)!=floor(c(x,y))))
    stop("X,Y must be finite nonnegative integers")
  d <- aggregate(list(w=rep.int(1L,length(x))),list(X=x,Y=y),sum)
  xx <- sort(unique(d$X)); yy <- sort(unique(d$Y))
  d$ix <- match(d$X,xx); d$iy <- match(d$Y,yy)
  list(d=d,xx=xx,yy=yy,n=nrow(df),mx=max(x),my=max(y),
       mean=c(mean(x),mean(y)),variance=c(var(x),var(y)))
}
fcb_mean_preserving_start <- function(ctx,nn,theta=10) {
  c(p1=pmax(1e-7,pmin(.999999,ctx$mean[1]/nn[1])),
    p2=pmax(1e-7,pmin(.999999,ctx$mean[2]/nn[2])),theta=theta)
}
fcb_loglik <- function(trans,nn,ctx) {
  if(length(trans)!=3L || any(!is.finite(trans)) ||
     length(nn)!=2L || any(nn<c(ctx$mx,ctx$my)) || any(nn!=floor(nn))) return(-1e100)
  p1 <- plogis(trans[1]);p2 <- plogis(trans[2]); theta <- trans[3]
  if(any(!is.finite(c(p1,p2,theta))) || min(p1,p2)<=0 || max(p1,p2)>=1) return(-1e100)
  x <- ctx$xx; y <- ctx$yy
  lpx <- dbinom(x,nn[1],p1,log=TRUE)
  lpy <- dbinom(y,nn[2],p2,log=TRUE)
  u0 <- pbinom(x-1,nn[1],p1); u1 <- pbinom(x,nn[1],p1)
  v0 <- pbinom(y-1,nn[2],p2); v1 <- pbinom(y,nn[2],p2)
  ix <- ctx$d$ix; iy <- ctx$d$iy
  lp <- fcb_logrectangle(u0[ix],u1[ix],v0[iy],v1[iy],lpx[ix],lpy[iy],theta)
  if(any(!is.finite(lp))||any(lp>1e-8)) return(-1e100)
  ans <- sum(ctx$d$w*lp)
  if(is.finite(ans)) ans else -1e100
}
fcb_opt_fixed <- function(ctx,nn,starts=NULL,n_starts=4L,maxit=280L,theta_cap=100) {
  nn <- as.integer(nn)
  if(any(nn<c(ctx$mx,ctx$my))) stop("nsize below observed maximum")
  if(is.null(starts)) starts <- list()
  if(is.numeric(starts)) starts <- list(starts)
  if(n_starts>0L) {
    tstarts <- c(8,20,40,-5,2,60)[seq_len(min(as.integer(n_starts),6L))]
    starts <- c(starts,lapply(tstarts,function(t) fcb_mean_preserving_start(ctx,nn,t)))
  }
  if(!length(starts)) stop("No starts")
  fitone <- function(s) {
    if(is.null(names(s)) || !all(c("p1","p2","theta")%in%names(s)))
      stop("starts must name p1,p2,theta")
    p <- s[c("p1","p2","theta")]
    p[1:2] <- pmax(1e-9,pmin(1-1e-9,p[1:2]))
    t0 <- c(qlogis(p[1:2]),unname(p[3]))
    fn <- function(t) fcb_loglik(t,nn,ctx)
    v0 <- fn(t0)
    o <- tryCatch(suppressWarnings(optim(t0,fn,method="L-BFGS-B",
         lower=c(-20,-20,-theta_cap),upper=c(20,20,theta_cap),
         control=list(fnscale=-1,maxit=as.integer(maxit),factr=1e7,pgtol=1e-5))),error=identity)
    if(inherits(o,"error")) return(list(trans=t0,logLik=v0,conv=100L,message=conditionMessage(o)))
    v <- fn(o$par)
    if(is.finite(v)&&v>=v0-1e-8)
      list(trans=o$par,logLik=v,conv=o$convergence,message=if(is.null(o$message))"" else o$message)
    else list(trans=t0,logLik=v0,conv=100L,message="Optimized value below start")
  }
  fits <- lapply(starts,function(s)tryCatch(fitone(s),error=function(e)
    list(trans=c(NA,NA,NA),logLik=-Inf,conv=100L,message=conditionMessage(e))))
  ids <- which(vapply(fits,function(o)is.finite(o$logLik)&&o$logLik> -1e99,logical(1)))
  if(!length(ids)) stop("All Frank-Binomial starting values failed")
  best <- fits[[ids[which.max(vapply(fits[ids],`[[`,numeric(1),"logLik"))]]]
  p <- c(p1=unname(plogis(best$trans[1])),
         p2=unname(plogis(best$trans[2])),
         n1=nn[1],n2=nn[2],theta=unname(best$trans[3]))
  kk <- 5L
  ans <- list(par=p,theta_trans=best$trans,nsize=nn,logLik=best$logLik,
    AIC=-2*best$logLik+2*kk,BIC=-2*best$logLik+log(ctx$n)*kk,
    k=kk,n=ctx$n,conv=best$conv,
    theta_at_cap=abs(best$trans[3]) >= theta_cap-1e-4,
    start_table=do.call(rbind,lapply(seq_along(fits),function(j)
      data.frame(start=j,logLik=fits[[j]]$logLik,conv=fits[[j]]$conv,
                 message=fits[[j]]$message))),
    integer_search_done=FALSE, integer_search_cap=NA_integer_)
  class(ans) <- "FCB_fit"
  ans
}

# Marginal method-of-moments size starters: Var[X]=n p(1-p), E[X]=np.
# When a marginal is not underdispersed, use a generic large-size starter.
fcb_moment_size <- function(ctx) {
  mu <- ctx$mean; va <- ctx$variance
  n0 <- ifelse(va < mu, mu^2 / pmax(mu-va, 1e-8), 3 * mu)
  as.integer(pmax(c(ctx$mx,ctx$my), round(n0)))
}

# Starting integer sizes come from marginal moments.
fcb_seed_sizes <- function(ctx, max_n=10000L) {
  base <- fcb_moment_size(ctx)
  factors <- rbind(c(1,1), c(1.25,1.25),
                   c(1.25,1.50), c(1.50,1.25), c(1.75,1.75))
  seeds <- t(vapply(seq_len(nrow(factors)), function(i) {
    as.integer(pmax(c(ctx$mx,ctx$my),
                    pmin(max_n, round(base*factors[i,]))))
  }, integer(2)))
  unname(as.matrix(unique(as.data.frame(seeds))))
}

fit_FCB_fixed <- function(df,nsize=NULL,n_starts=6L,
                                     maxit=300L,theta_cap=100) {
  ctx <- fcb_data(df)
  if (is.null(nsize)) nsize <- fcb_moment_size(ctx)
  fcb_opt_fixed(ctx,nsize,n_starts=n_starts,maxit=maxit,theta_cap=theta_cap)
}
fcb_retarget <- function(fit,nn) {
  # Update probabilities on the optimizer scale.
  oldp <- plogis(fit$theta_trans[1:2])
  c(p1=pmin(.999999,pmax(1e-9,unname(oldp[1])*fit$nsize[1]/nn[1])),
    p2=pmin(.999999,pmax(1e-9,unname(oldp[2])*fit$nsize[2]/nn[2])),
    theta=unname(fit$theta_trans[3]))
}
fcb_size_candidates <- function(n,lower,cap) {
  opts <- c(n,n+c(-80,-30,-10,-5,-1,1,5,10,30,80),
            round(n*c(.65,.8,1.2,1.6,2,3)),lower,cap)
  sort(unique(as.integer(pmax(lower,pmin(cap,opts)))))
}
fcb_refine_integer <- function(ctx,fit,max_n=10000L,n_passes=5L,
                                top=4L,maxit=280L,theta_cap=100,verbose=TRUE) {
  z <- fit; hist <- list(data.frame(pass=0,n1=z$nsize[1],n2=z$nsize[2],
                                  logLik=z$logLik,conv=z$conv))
  for(pass in seq_len(n_passes)) {
    start_ll <- z$logLik; start_n <- z$nsize
    for(side in 1:2) {
      lower <- if(side==1)ctx$mx else ctx$my
      opts <- fcb_size_candidates(z$nsize[side],lower,max_n)
      score <- vapply(opts,function(m) {
        nn <- z$nsize;nn[side] <- m
        st <- fcb_retarget(z,nn)
        fcb_loglik(c(qlogis(st[1]),qlogis(st[2]),st[3]),nn,ctx)
      },numeric(1))
      best <- z
      picks <- unique(c(z$nsize[side],
        opts[abs(opts-z$nsize[side])<=2L],head(opts[order(score,decreasing=TRUE)],top)))
      for(m in picks) {
        if(m==z$nsize[side]) next
        nn <- z$nsize;nn[side] <- m
        seed <- fcb_retarget(z,nn)
        g <- tryCatch(fcb_opt_fixed(ctx,nn,starts=list(seed),n_starts=0,
                     maxit=maxit,theta_cap=theta_cap),error=identity)
        if(!inherits(g,"error") && is.finite(g$logLik) && g$logLik>best$logLik+1e-5)
          best <- g
      }
      z <- best
    }
    hist[[length(hist)+1L]] <- data.frame(pass=pass,n1=z$nsize[1],
        n2=z$nsize[2],logLik=z$logLik,conv=z$conv)
    if(verbose) message("Frank-Binomial pass ",pass," n=",paste(z$nsize,collapse=","),
                        " logLik=",round(z$logLik,6)," BIC=",round(z$BIC,3))
    if(all(z$nsize==start_n) && z$logLik<=start_ll+1e-5) break
  }
  z$integer_search_done <- TRUE
  z$integer_search_cap <- max_n
  z$at_n_cap <- setNames(z$nsize>=max_n,c("n1","n2"))
  z$integer_history <- do.call(rbind,hist)
  z
}

fit_FCB_integer <- function(df,seed_sizes=NULL,
               max_n=10000L,n_passes=5L,top=4L,
               maxit=280L,n_starts=4L,theta_cap=100,verbose=TRUE) {
  ctx <- fcb_data(df)
  if(is.null(seed_sizes))
    seed_sizes <- fcb_seed_sizes(ctx, max_n=max_n)
  seeds <- unique(as.data.frame(pmin(pmax(as.matrix(seed_sizes),
          matrix(rep(c(ctx$mx,ctx$my),each=nrow(seed_sizes)),ncol=2L)),max_n)))
  ans <- list(); starts <- list()
  for(j in seq_len(nrow(seeds))) {
    nn <- as.integer(unlist(seeds[j,], use.names=FALSE))
    if(verbose) message("Frank-Binomial seed ",j,"/",nrow(seeds),
                       " sizes=",paste(nn,collapse=","))
    z <- tryCatch(fcb_opt_fixed(ctx,nn,n_starts=n_starts,maxit=maxit,
                       theta_cap=theta_cap),error=identity)
    if(inherits(z,"error")) {starts[[j]] <- data.frame(seed=j,n1=nn[1],n2=nn[2],
          logLik=NA_real_,conv=100L,message=conditionMessage(z)); next}
    z <- fcb_refine_integer(ctx,z,max_n=max_n,n_passes=n_passes,
                  top=top,maxit=maxit,theta_cap=theta_cap,verbose=verbose)
    starts[[j]] <- data.frame(seed=j,n1=z$nsize[1],n2=z$nsize[2],
         logLik=z$logLik,conv=z$conv,message="ok")
    ans[[length(ans)+1L]] <- z
  }
  if(!length(ans)) stop("No Frank-Binomial integer start succeeded")
  z <- ans[[which.max(vapply(ans,`[[`,numeric(1),"logLik"))]]
  z$seed_table <- do.call(rbind,starts)
  if(z$theta_at_cap) warning("Frank theta reached numerical search cap; refit with larger theta_cap")
  if(any(z$at_n_cap)) warning("Frank size reached max_n; finite-size MLE is unresolved")
  if(z$conv!=0L) warning("Best Frank-Binomial fit has nonzero convergence code")
  z
}

print.FCB_fit <- function(x,...) {
  cat("Frank copula + Binomial/Binomial (integer n1,n2) | observations=",x$n,"\n",sep="")
  print(x$par)
  print(data.frame(logLik=x$logLik,AIC=x$AIC,BIC=x$BIC,k=x$k,
                   conv=x$conv,theta_cap=x$theta_at_cap,
                   n_cap=if(is.null(x$at_n_cap)) NA else any(x$at_n_cap)),row.names=FALSE)
  invisible(x)
}

check_FCB_rectangles <- function(tol=1e-8) {
  # Compare exact rectangle formula against difference of four CDFs at
  # moderate theta, independence limit, and full finite-support normalization.
  frankC <- function(u,v,theta) {
    if(abs(theta)<1e-10) return(u*v)
    -log1p(expm1(-theta*u)*expm1(-theta*v)/expm1(-theta))/theta
  }
  err <- numeric()
  for(theta in c(-5,0.0001,2,12)) {
    x <- rep(0:7,each=9); y <- rep(0:8,times=8)
    u0 <- pbinom(x-1,7,.32);u1<-pbinom(x,7,.32)
    v0 <- pbinom(y-1,8,.45);v1<-pbinom(y,8,.45)
    lp <- fcb_logrectangle(u0,u1,v0,v1,dbinom(x,7,.32,log=TRUE),
                             dbinom(y,8,.45,log=TRUE),theta)
    exact <- frankC(u1,v1,theta)-frankC(u0,v1,theta)-
             frankC(u1,v0,theta)+frankC(u0,v0,theta)
    # Direct 4-corner subtraction can lose precision for tiny cells;
    # compare only cells large enough for reliable cancellation.
    ok <- exact>1e-9
    err <- c(err,max(abs(exp(lp[ok])-exact[ok])),abs(sum(exp(lp))-1))
  }
  delta <- max(err)
  z <- data.frame(check="rectangle identity and finite-support normalization",
                  maximum_absolute_error=delta,passed=delta<tol)
  print(z,row.names=FALSE)
  if(!z$passed) stop("Frank-Binomial rectangle validation failed")
  invisible(z)
}

# Local integer profile

check_FCB_integer_profile <- function(df, fit, maxit=450L,
                                     n_starts=2L, verbose=TRUE) {
  stopifnot(inherits(fit,"FCB_fit"))
  if (!exists("fcb_opt_fixed", mode="function"))
    stop("FCB helper functions are missing.")
  ctx <- fcb_data(df)
  if (ctx$n != fit$n) stop("Sample size differs from the supplied fit")
  nn0 <- as.integer(fit$nsize)
  original <- fcb_loglik(fit$theta_trans, nn0, ctx)
  if (!is.finite(original) || abs(original-fit$logLik)>1e-4)
    stop("Original Frank likelihood could not be reproduced")

  # Profile neighboring integer sizes.
  grid1 <- sort(unique(as.integer(c(
    nn0[1]+c(-35,-20,-10,-5,-2,-1,0,1,2,5,10,20,35),
    round(nn0[1]*c(0.75,0.90,1.10,1.25,1.50))))))
  grid2 <- sort(unique(as.integer(c(
    nn0[2]+c(-70,-40,-20,-10,-2,-1,0,1,2,10,20,40,70),
    round(nn0[2]*c(0.75,0.90,1.10,1.25,1.50))))))
  grid1 <- grid1[grid1 >= ctx$mx]
  grid2 <- grid2[grid2 >= ctx$my]

  sizes <- rbind(
    cbind(n1=grid1, n2=nn0[2]),
    cbind(n1=nn0[1], n2=grid2),
    as.matrix(expand.grid(
      n1=nn0[1]+c(-10,0,10),
      n2=nn0[2]+c(-20,0,20)))
  )
  sizes <- unique(as.data.frame(sizes))
  sizes <- sizes[sizes$n1 >= ctx$mx & sizes$n2 >= ctx$my,,drop=FALSE]
  rownames(sizes) <- NULL

  fits <- vector("list",nrow(sizes))
  rows <- vector("list",nrow(sizes))
  for (j in seq_len(nrow(sizes))) {
    nn <- as.integer(unlist(sizes[j,c("n1","n2")], use.names=FALSE))
    st <- fcb_retarget(fit,nn)
    f <- tryCatch(fcb_opt_fixed(ctx,nn,starts=list(st),
             n_starts=n_starts,maxit=maxit),error=identity)
    fits[[j]] <- if (inherits(f,"error")) NULL else f
    rows[[j]] <- data.frame(n1=nn[1],n2=nn[2],
      logLik=if(inherits(f,"error")) NA_real_ else f$logLik,
      BIC=if(inherits(f,"error")) NA_real_ else f$BIC,
      conv=if(inherits(f,"error")) 100L else f$conv,
      message=if(inherits(f,"error"))conditionMessage(f) else "ok")
    if(verbose) message("Frank profile ",j,"/",nrow(sizes)," n=",
                       paste(nn,collapse=",")," logLik=",
                       if(inherits(f,"error"))"ERROR" else sprintf("%.7f",f$logLik))
  }
  tab <- do.call(rbind,rows)
  ord <- order(tab$BIC,na.last=TRUE)
  tab <- tab[ord,,drop=FALSE]
  best <- fits[[ord[1]]]
  if(is.null(best)) stop("All Frank local-profile fits failed")
  if(verbose) {
    print(head(tab,12L),row.names=FALSE)
    cat(sprintf("\nOriginal Frank: logLik=%.6f, BIC=%.3f\n",fit$logLik,fit$BIC))
    cat(sprintf("Best audited Frank: logLik=%.6f, BIC=%.3f, n=(%s)\n",
                best$logLik,best$BIC,paste(best$nsize,collapse=",")))
  }
  list(best=best,table=tab,original=fit,
       improved=best$logLik>fit$logLik+1e-4)
}

# Complete integer search
fit_FCB_age_final <- function(df, max_audits=20L, improve_tol=1e-4,
                              verbose=TRUE) {
  stopifnot(max_audits>=1L, improve_tol>0)
  check_FCB_rectangles()

  initial <- fit_FCB_integer(
    df, seed_sizes=NULL, max_n=10000L,
    n_passes=5L, top=4L, maxit=350L, n_starts=4L,
    theta_cap=100, verbose=verbose)
  current <- initial
  history <- data.frame(step=0L, n1=as.integer(current$nsize[1]),
                        n2=as.integer(current$nsize[2]),
                        logLik=current$logLik)
  converged_profile <- FALSE
  for (j in seq_len(as.integer(max_audits))) {
    # A deterministic local integer-profile check in both size coordinates.
    audit <- check_FCB_integer_profile(df, current,
                                      maxit=500L, n_starts=4L,
                                      verbose=FALSE)
    improvement <- audit$best$logLik-current$logLik
    if (is.finite(improvement) && improvement>improve_tol) {
      current <- audit$best
      history <- rbind(history,
        data.frame(step=j,n1=as.integer(current$nsize[1]),
                   n2=as.integer(current$nsize[2]),logLik=current$logLik))
      if(verbose) cat(sprintf('FCB profile step %d: n=(%d,%d), LL=%.9f, gain=%.7g\n',
            j,current$nsize[1],current$nsize[2],current$logLik,improvement))
    } else {
      converged_profile <- TRUE
      if(verbose) cat('FCB profile audit: no further improvement above tolerance.\n')
      break
    }
  }
  if (!converged_profile)
    warning('Local profile search reached max_audits. Increase max_audits if needed.')

  # All continuous parameters were refitted at the candidate integer sizes.
  current$seed_table <- initial$seed_table
  current$age_profile_history <- history
  current$profile_stopped <- converged_profile
  current$profile_tolerance <- improve_tol
  current$integer_search_done <- TRUE
  current$integer_search_cap <- 10000L
  current$at_n_cap <- setNames(current$nsize>=10000L,c('n1','n2'))
  current$final_logLik_recomputed <- fcb_loglik(current$theta_trans,
                                        current$nsize,fcb_data(df))
  if(!is.finite(current$final_logLik_recomputed) ||
     abs(current$final_logLik_recomputed-current$logLik)>1e-5)
    stop('Final FCB log-likelihood was not reproduced.')
  if(any(current$at_n_cap) || current$theta_at_cap || current$conv!=0)
    warning('Check a numerical boundary or convergence flag in the FCB result.')
  current
}

fit_PLN <- function(df, nq=40L, verbose=TRUE) {
  z <- fit_BPLN(df,nq=nq,verbose=verbose)
  p <- z$par
  sigma1 <- unname(p["sigma1"])
  sigma2 <- unname(p["sigma2"])
  rho <- unname(p["rho"])
  z$par_internal <- p
  # Lower-triangular latent Gaussian factor:
  # (tau11, tau21, tau22) = (sigma1, rho*sigma2, sigma2*sqrt(1-rho^2)).
  z$par <- c(mu1=unname(p["mu1"]),mu2=unname(p["mu2"]),
             tau11=sigma1,tau21=rho*sigma2,
             tau22=sigma2*sqrt(pmax(0,1-rho^2)))
  z$model <- "PLN"
  z
}

fit_MOBNB <- function(df,verbose=TRUE) {
  z <- fit_SGF(df,verbose=verbose)
  p <- z$par
  z$par_internal <- p
  kappa <- unname(p["kappa"])
  z$par <- c(alpha=unname(p["lam1"])/kappa,
             beta=unname(p["lam2"])/kappa,r=kappa)
  z$model <- "MOBNB"
  z
}

fit_FCB <- function(df,verbose=TRUE) {
  z <- fit_FCB_age_final(df,max_audits=20L,improve_tol=1e-4,verbose=verbose)
  z$par_internal <- z$par
  names(z$par)[names(z$par)=="theta"] <- "psi"
  z$model <- "FCB"
  z
}

rename_frank_psi <- function(z) {
  if(!is.null(z$par)) {
    z$par_internal <- z$par
    names(z$par)[names(z$par)=="theta"] <- "psi"
  }
  z
}
