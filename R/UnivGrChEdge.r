#################
## Function for univariate extended Gram-Charlier and Edgeworth

# Edg.univ - Edgeworth first term, any n
# hermite_polynomial - recursive formula
# GC.univ - univariate GC - provide cumulants up to any order

# ExpSquGC - Expanded Squared GC density
# psi2ck - used in EXpSquGC
# psi2_constants - provide only the constants (b_k's)
# psi2_direct - used to build the squared form (not expanded)
# LLEGC2 - LL for squared GC - not extended
# LLEGC3 - LL for squared GC - extended
# Edge.squared - Edgeworth squared
# LLEdge2 - Log likelihood function for squared (extended) Edgeworth
# CF_Ext_GC - Cornish Fisher for extended GG
# EM_EGC  - EM for Gyorgy's procedure Extended GC



#' Univariate Edgeworth density
#'
#' Fits the Edgeworth approximation
#'
#'
#' @param w a vector of data,
#' @param n number of terms in the  mean
#' @param cum c(muX,varX,skewX,kurtX) the cumulants of the elements of the sum
#'
#' @return Edgeworth approximation evaluated at sample points w. w can be considered
#' a mean of \eqn{n_0} independent copies of a rv X.
#'
#' @details
#'
#' Computes the Edgeworth density at the points  \eqn{w = \bar{x}_{n_0}= (X_1+ \dots + X_{n_0}}) where
#' \eqn{X_1, \dots, X_{n_0}} are i.i.d. rv with mean \eqn{\mu_X} and
#' variance \eqn{\sigma_X^2}
#' \deqn{
#' f_{{W}^{\left( n_0\right) }}\left( {w}\right) = \left( 1+\sum_{k=1}^{2}\frac{n_0^{-k/2}}{k!}g_{{Y},k}\left(
#' {z}\right) \right) \varphi \left( {w}|\mu_X,{\sigma }^2_{%
#'{X}}\right)
#'  }
#' where
#' \deqn{
#' g_{{Y},1}\left( {z}\right) =\frac{{\kappa }_{%
#' {Y},3}{H}_{3}\left( {{z}}\right) }{6}, \qquad
#' g_{{Y},2}\left( {z}\right) =\frac{{\kappa }_{%
#'  {Y},4}{H}_{4}\left( {{z}}\right) }{12}+\frac{{\kappa }_{{Y},3}^{ 2
#'  }{H}_{6}\left( {{z}}\right) }{36}.
#' }
#' Here \eqn{Y = (X-\mu_X)/\sigma_X} and \eqn{Z=\sqrt{n_0}(w-\mu_X)/\sigma_X}
#'
#' @examples
#' ## GH distribution example
#' param <- c(mu=0, delta= 2, alpha= 1.8, beta= -0.91, lambda=2)
#' ## generate GH random data
#' set.seed(123)
#' xGH <- GeneralizedHyperbolic::rghyp(1000,param=param)
#' xGH <- sort(xGH)
#'
#' ## sample cumulants values
#' Scum <- MultiStatM::SampleMomCum(xGH,r=4,centering=FALSE,scaling=FALSE)$estCum.r
#' ## Mean, variance, sekwness and excess kurtosis
#' ScumGH <- c(Scum[1],Scum[2],Scum[3]/Scum[2]^(3/2),Scum[4]/Scum[2]^(4/2))
#' ## Fit Edgeworth density n=1
#' EdgeFit <- Edge.dens(xGH, n=1, ScumGH)
#' ## plot results
#' hist(xGH, freq=FALSE, breaks=20, main = "xGH data")
#' lines(xGH,EdgeFit, col="red",lwd=2)
#'
#'
#' @export
Edge.dens <- function(w, n=1, cum) {
  # note: w is a sum or a mean of i.i.d X
  muX <- cum[1]
  varX  <- cum[2]
  skewX <- cum[3]
  kurtX <- cum[4]


           scale <- sqrt(n) / sqrt(varX)
           z <- (w - muX) * scale

           fi.z <- 1 + n^(-1/2) * skewX * hermite_polynomial(3, z)/ 6 +
             n^(-1) * (kurtX * hermite_polynomial(4, z)/ 12 + skewX^2 * hermite_polynomial(6, z)/ 36) / 2

           Edg.dens <- scale* fi.z * stats::dnorm(z)


  return(Edg.dens)
}


###################################
#' Univariate Gram Charlier density
#'
#' Fits the Gram Charlier approximation of any order to the
#' points x using the density
#' \deqn{
#' f_{{X}}\left( {x}\right) =\left(
#' 1+\sum_{k=3}^{\infty }\frac{1}{k!}{B}_{k}\left( 0,0,%
#' {\kappa }_{{Y},3},\ldots {\kappa }_{%
#' {Y},k}\right) {H}_{k}\left( {y}|{I}%
#'  \right) \right) \varphi \left( {x}|{\mu}_X,{\sigma }_X^2\right).
#' }
#'
#'
#' @param x a vector of data
#' @param cum c(muX,varX,skewX,kurtX) the cumulants of X
#'
#' @return the GC density evaluate at x
#'
#' @examples
#' ## GH distribution example
#' param <- c(mu=0, delta= 2, alpha= 1.8, beta= -0.91, lambda=2)
#' ## generate GH random data
#' set.seed(123)
#' xGH <- GeneralizedHyperbolic::rghyp(1000,param=param)
#' xGH <- sort(xGH)
#'
#' ## sample cumulants values
#' Scum <- MultiStatM::SampleMomCum(xGH,r=4,centering=FALSE,scaling=FALSE)$estCum.r
#' ## Mean, variance, sekwness and excess kurtosis
#' ScumGH <- c(Scum[1],Scum[2],Scum[3]/Scum[2]^(3/2),Scum[4]/Scum[2]^(4/2))
#' ## Fit Edgeworth density n=1
#' GrChFit <- GrCh.dens(xGH, ScumGH)
#' ## plot results
#' hist(xGH, freq=FALSE, breaks=20, main = "xGH data")
#' lines(xGH,GrChFit, col="red",lwd=2)
#' @export
########## Univ GC #############
GrCh.dens <- function(x, cum=NULL) {

  k = length(cum)

  kappa <- cum
  kappa[1] <- 0
  kappa[2] <- 0

  ### x should be demeaned and with variance VX

  muX <-cum[1]
  VX <-cum[2]
  z <-  (x-muX)/sqrt(VX)

  ## Get moments
  B <- MultiStatM::Cum2Mom(kappa, Type = "Univariate")

  ## Build polynomial part
  gi.z <- 0  #
  for (i in 3:k) {
    gi.z <- gi.z + (B[i])*hermite_polynomial(i, z)/factorial(i)
  }
  GC.dens <- (1+gi.z)*stats::dnorm(x,mean=muX,sd=sqrt(VX))
  return(GC.dens)
}

#' Extended Squared Gram Charlier density,
#'
#' Fits the extended, positive, Gram-Charlier approximation to the data x

#' @param x data
#' @param param c(mu, sig2, alpha3, alpha4)
#'
#' @return the polynomial squared Gram Charlier evaluated at x
#'
#' @details
#'
#' Fits the density
#' \deqn{
#' f_{X,8}\left( x\right) =\left( 1+\sum_{k=1}^{8}\frac{1}{k!}\beta
#'  _{k}H_{k}\left( y\right) \right) \varphi \left( x|\mu _{G},\sigma
#'     _{G}^2\right)
#' }
#' to the data x. The parameters \eqn{\beta_k} are
#' functions of \eqn{\alpha_3,\alpha_4} which are estimated
#' together with \eqn{\mu_G, \sigma^2_G}  by [Min.GC.extended()]
#'
#'
#' @examples
#' ## GH distribution example
#' param <- c(mu=0, delta= 2, alpha= 1.8, beta= -0.91, lambda=2)
#' ## generate GH random data
#' set.seed(123)
#' xGH <- GeneralizedHyperbolic::rghyp(1000,param=param)
#' xGH <- sort(xGH)
#'
#' ## sample cumulants values
#' Scum <- MultiStatM::SampleMomCum(xGH,r=4,centering=FALSE,scaling=FALSE)$estCum.r
#' ## Mean, variance, sekwness and excess kurtosis
#' ScumGH <- c(Scum[1],Scum[2],Scum[3]/Scum[2]^(3/2),Scum[4]/Scum[2]^(4/2))
#'
#' ## Get preliminary estimates from [MLE.GC.square()]
#' MLE <- MLE.GC.square(data=xGH,start=c(0,1,0,3), method="BFGSR")
#' ## Use MLE estimates as starting point for Min-ext estimatin
#' startval <- MLE$estimate
#' startval[2] <- log(startval[2])
#' ## Min estimation
#' Min <- Min.GC.extended(start=startval,cum=ScumGH)
#' ## fit the Gram Charlier exteded
#' GCExt <- GrCh.Extended(xGH,Min$par)
#' # plot results
#' hist(xGH, freq=FALSE, breaks=20, main = "xGH data")
#' lines(xGH, GCExt,  col = "#FF4500", lwd = 2, lty = 2)
#'
#' @export
GrCh.Extended <- function(x, param){
  mu = param[1]
  sig2 = param[2]
  alpha_3 = param[3]
  alpha_4 = param[4]
  GCA <- psi2ck(x, mu, sig2,alpha_3, alpha_4,k=8)*stats::dnorm(x,mu,sqrt(sig2))
  return(GCA)
}





#' Squared Gram Charlier density
#'
#' Fits the positive Gram Charlier with squared polynomial
#' correctionto x. The density is
#' \deqn{
#' f_{X,4}\left( x\right) = \tau\left( 1+\frac{1}{3!}\kappa_{Y,3}H_{3}\left( y\right)
#' +\frac{1}{4!}\kappa_{Y,4}H_{4}\left( y\right) \right)^2 \varphi \left( x|\mu_X
#' ,\sigma_X^{2}\right).
#' }
#' The parameters are estimated by [MLE.GC.square()]
#'
#' @param x data
#' @param param (mu, sig2, alpha3, alpha4)
#'
#' @return the values of squared GC evaluated at x
#'
#' @examples
#' ## GH distribution example
#' param <- c(mu=0, delta= 2, alpha= 1.8, beta= -0.91, lambda=2)
#' ## generate GH random data
#' set.seed(123)
#' xGH <- GeneralizedHyperbolic::rghyp(1000,param=param)
#' xGH <- sort(xGH)
#' ## MLE estimation
#' MLE <- MLE.GC.square(data=xGH,start=c(0,1,0,3), method="BFGSR")
#' ## fit the squared Gram Charlier
#' GCSqu <- GrCh.Squared(xGH, MLE$estimate)
#' ## plot results
#' hist(xGH, freq=FALSE, breaks=20, main = "xGH data")
#' lines(xGH, GCSqu,  col = "#1E90FF", lwd = 2, lty = 2)
#'
#' @export
GrCh.Squared <- function(x, param) {

  fx <- stats::dnorm(x,mean=param[1],sd=sqrt(param[2])) *
  psi2_direct(x,param[1],sqrt(param[2]), param[3], param[4])

  return(fx)
}








#' Squared Edgeworth density
#'
#' Fits the Edgeworth approximation with squared polynomial part.
#' Only the case \eqn{n_0=1} is considered. Parameters are estimated
#' by [MLE.Edge.square()]
#'
#' @param w data vector
#' @param cum  c(muX,varX,skewX,kurtX)
#'
#' @return density evaluate at w
#'
#'
#' @export
Edge.Squared <- function(w,cum) {
  n=1
  muX <- cum[1]
  varX  <- cum[2]
  skewX <- cum[3]
  kurtX <- cum[4]

  tau <- ( 1 + skewX^2 / 6 + kurtX^2 / 6 + skewX^4 * 5 / 9 )^(-1)
           scale <- sqrt(n) / sqrt(varX)
           z <- (w - muX) * scale

           fi.z <- 1 + n^(-1/2) * skewX * hermite_polynomial(3, z)/ 6 +
             n^(-1) * (kurtX * hermite_polynomial(4, z)/ 12 + skewX^2 * hermite_polynomial(6, z)/ 36) / 2

           fi.z <- tau * fi.z^2

           Edg.dens <- scale* fi.z * stats::dnorm(z)


  return(Edg.dens)
}


#' Integrated extended Gram Charlier density
#'
#' Provide the integral for the extended Gram Charlier [GrCh.Extended()]
#' and squared Gram Charlier [GrCh.Squared()] over the region (-infinity,x).
#'
#' @param x vector of upper limits of integration
#' @param param (mu,sig2,alpha3, alpha4)
#'
#' @return the vector of estimated probabilities
#'
#' @examples
#' ## GH distribution example
#' param <- c(mu=0, delta= 2, alpha= 1.8, beta= -0.91, lambda=2)
#' ## generate GH random data
#' set.seed(123)
#' xGH <- GeneralizedHyperbolic::rghyp(1000,param=param)
#' xGH <- sort(xGH)
#' ##  MLE estimation
#' MLE <- MLE.GC.square(data=xGH,start=c(0,1,0,3), method="BFGSR")
#' q<-c(-2,-1,0,1)
#' Probs <- GrCh.Ext.Int(q,MLE$estimate)
#'
#' @export
GrCh.Ext.Int <- function(x,param){
  mu <- param[1]
  sigma2 <- param[2]
  alpha3 <- param[3]
  alpha4 <- param[4]
  Ck <- psi2_constants(mu, sigma2,alpha3, alpha4,k=8)
  sigma <- sqrt(sigma2)
  z <- (x-mu)/sigma
  C28 <- 0
  for (i in 2:8){
    C28 <- C28 + Ck[i] * EQL:: hermite(z,i-1) * stats::dnorm(z)
  }
  Fx <- stats::pnorm(z) - Ck[1] * stats::dnorm(z) - C28
  return(Fx)
}


#' Integrated  Gram Charlier
#'
#' Provide the integral for the Gram Charlier [GrCh.dens()] density truncated
#' at k=4 over the region (-infinity,x)
#'
#' @param x vector of upper limits of integration
#' @param cum vector (mean, variance, skewness, ex-kurtosis)
#'
#' @return the vector of estimated probabilities
#'
#' @examples
#' ## GH distribution example
#' param <- c(mu=0, delta= 2, alpha= 1.8, beta= -0.91, lambda=2)
#' ## generate GH random data
#' set.seed(123)
#' xGH <- GeneralizedHyperbolic::rghyp(1000,param=param)
#' xGH <- sort(xGH)
#'
#' ## sample cumulants values
#' Scum <- MultiStatM::SampleMomCum(xGH,r=4,centering=FALSE,scaling=FALSE)$estCum.r
#' ## Mean, variance, sekwness and excess kurtosis
#' ScumGH <- c(Scum[1],Scum[2],Scum[3]/Scum[2]^(3/2),Scum[4]/Scum[2]^(4/2))
#' ## estimate probabilities on (-infinity,q)
#' q <- c(-1, -2, 0, 1)
#' GrCh.Int(q, ScumGH)
#'
#' @export
GrCh.Int <- function(x,cum){
  sigma <- sqrt(cum[2])
  mu <- cum[1]
  z <- (x-mu)/sigma
  Fx <- stats::pnorm(z) - stats::dnorm(z) * (cum[3] * EQL:: hermite(z,2) / 6 +
    cum[4] * EQL:: hermite(z,3) / 24 )
  return(Fx)
}


#' Integrated  Edgeworth density
#'
#' Provide the integral for the Edgeworth density truncated at k=4
#'
#' Provide the integral for the Edgeworth [Edge.dens()] density truncated
#' at k=4 over the region (-infinity,x)
#'
#' @param x vector of upper limits of integration
#' @param cum vector (mean, variance, skewness, ex-kurtosis)
#'
#' @return the vector of estimated probabilities
#'
#' @examples
#' ## GH distribution example
#' param <- c(mu=0, delta= 2, alpha= 1.8, beta= -0.91, lambda=2)
#' ## generate GH random data
#' set.seed(123)
#' xGH <- GeneralizedHyperbolic::rghyp(1000,param=param)
#' xGH <- sort(xGH)
#'
#' ## sample cumulants values
#' Scum <- MultiStatM::SampleMomCum(xGH,r=4,centering=FALSE,scaling=FALSE)$estCum.r
#' ## Mean, variance, sekwness and excess kurtosis
#' ScumGH <- c(Scum[1],Scum[2],Scum[3]/Scum[2]^(3/2),Scum[4]/Scum[2]^(4/2))
#' ## estimate probabilities on (-infinity,q)
#' q <- c(-1, -2, 0, 1)
#' Edge.Int(q, ScumGH)
#'
#' @export
Edge.Int <- function(x,cum){
  sigma <- sqrt(cum[2])
  mu <- cum[1]
  z <- (x-mu)/sigma
  Fx <- stats::pnorm(z) -  stats::dnorm(z) * ( cum[3] * EQL:: hermite(z,2) / 6 +
    cum[4] * EQL:: hermite(z,3) / 24 + (cum[3])^2 * EQL:: hermite(z,5) / 72 )
  return(Fx)
}

#' MLE estimation of squared Gram Charlier density
#'
#' it uses maxLik to produce MLE estimates for [GrCh.Squared()]
#'
#' @param data vector of data
#' @param start c(mu, sig2, alpha3, alpha4)
#' @param method optimization methods available in maxLik
#' @param ... Additional arguments passed to maxLik()
#'
#' @return an object from maxLik
#'
#' @examples
#' ## GH distribution example
#' param <- c(mu=0, delta= 2, alpha= 1.8, beta= -0.91, lambda=2)
#' ## generate GH random data
#' set.seed(123)
#' xGH <- GeneralizedHyperbolic::rghyp(1000,param=param)
#' xGH <- sort(xGH)
#' ## MLE estimation
#' MLE <- MLE.GC.square(data=xGH,start=c(0,1,0,3), method="BFGSR")
#' ## fit the squared Gram Charlier
#' GCSqu <- GrCh.Squared(xGH, MLE$estimate)
#' ## plot results
#' hist(xGH, freq=FALSE, breaks=20, main = "xGH data")
#' lines(xGH, GCSqu,  col = "#1E90FF", lwd = 2, lty = 2)
#'
#'
#' @export
MLE.GC.square <- function(data, start, method = "BFGSR", ...) {

  if (!requireNamespace("maxLik", quietly = TRUE)) {
    stop("Package 'maxLik' is required.")
  }

  fit <- maxLik::maxLik(
    logLik = LLEGC2,
    start = start,
    method = method,
    data = data,
    ...
  )

  return(fit)
}

#' Least squares estimation of Extended Gram Charlier
#'
#' provides the parameter estimated for [GrCh.Extended()]
#'
#' @param start value c(mu, sig2, k3,k4)
#' @param cum cumulants of x
#'
#' @return estimated values
#'
#' @examples
#' ## GH distribution example
#' param <- c(mu=0, delta= 2, alpha= 1.8, beta= -0.91, lambda=2)
#' ## generate GH random data
#' set.seed(123)
#' xGH <- GeneralizedHyperbolic::rghyp(1000,param=param)
#' xGH <- sort(xGH)
#'
#' ## sample cumulants values
#' Scum <- MultiStatM::SampleMomCum(xGH,r=4,centering=FALSE,scaling=FALSE)$estCum.r
#' ## Mean, variance, sekwness and excess kurtosis
#' ScumGH <- c(Scum[1],Scum[2],Scum[3]/Scum[2]^(3/2),Scum[4]/Scum[2]^(4/2))
#'
#' ## Get preliminary estimates from [MLE.GC.square()]
#' MLE <- MLE.GC.square(data=xGH,start=c(0,1,0,3), method="BFGSR")
#' ## Use MLE estimates as starting point for Min-ext estimatin
#' startval <- MLE$estimate
#' startval[2] <- log(startval[2])
#' ## Min estimation
#' Min <- Min.GC.extended(start=startval,cum=ScumGH)
#' ## fit the Gram Charlier exteded
#' GCExt <- GrCh.Extended(xGH,Min$par)
#' # plot results
#' hist(xGH, freq=FALSE, breaks=20, main = "xGH data")
#' lines(xGH, GCExt,  col = "#FF4500", lwd = 2, lty = 2)
#'
#' @export
Min.GC.extended <- function(start, cum) {

  result <- stats::optim(
    par = start,
    fn = obj_fun_eta,
    cum = cum,
    method = "BFGS"
  )

  converged <- result$convergence == 0

  if (!converged) {
    warning("Optimization failed to converge: ", result$message)
  }

  best_params <- result$par
  best_params[2] <- exp(result$par[2])
  names(best_params) <- c("muG", "sigma2", "alpha3", "alpha4")

  return(list(
    converged = converged,
    objective_value = result$value,
    par = best_params
  ))
}



#' MLE estimation of squared Edgeworth density
#'
#' it uses maxLik to produce MLE estimates for [Edge.Squared()]
#'
#' @param data vector of data
#' @param start c(mu, sig2, alpha3, alpha4)
#' @param method optimization methods available in maxLik
#' @param ... Additional arguments passed to maxLik()
#'
#' @return an object from maxLik
#'
#' @examples
#' ## GH distribution example
#' param <- c(mu=0, delta= 2, alpha= 1.8, beta= -0.91, lambda=2)
#' ## generate GH random data
#' set.seed(123)
#' xGH <- GeneralizedHyperbolic::rghyp(1000,param=param)
#' xGH <- sort(xGH)
#' ## MLE estimation
#' MLE <- MLE.Edge.square(data=xGH,start=c(0,1,0,3), method="BFGSR")
#' ## fit the squared Edgeworth
#' EdgeSqu <- Edge.Squared(xGH, MLE$estimate)
#' ## plot results
#' hist(xGH, freq=FALSE, breaks=20, main = "xGH data")
#' lines(xGH, EdgeSqu,  col = "#1E90FF", lwd = 2, lty = 2)
#'

#'
#' @export
MLE.Edge.square <- function(data, start, method = "BFGSR", ...) {

  if (!requireNamespace("maxLik", quietly = TRUE)) {
    stop("Package 'maxLik' is required.")
  }

  fit <- maxLik::maxLik(
    logLik = LLEdge2,
    start = start,
    method = method,
    data = data,
    ...
  )

  return(fit)
}
