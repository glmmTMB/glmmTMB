## FIXME: I would like to use the following function instead of repeating
## the pattern, but I'm worried that lazy evaluation of arguments will
## cause all kinds of trouble
family_factory <- function(default_link, family, variance) {
    f <- function(link=default_link) {
        r <- list(family=family, link=link, variance=variance)
        r <- c(r,make.link(link))
        class(r) <- "family"
        return(r)
    }
    return(f)
}

## suppress code warnings for nbinom1/nbinom2; can't use .Theta <- NULL trick here ...
utils::globalVariables(".Theta")
utils::globalVariables(".Phi")

## see whether calling function has been called from glm.fit ...
in_glm_fit <- function() {
    up_two <- sys.calls()[[sys.nframe()-2]]
    identical(up_two[[1]], quote(glm.fit))
}

## stats::make.link() plus the links it does not provide
## loglog: mu = exp(-exp(-eta)), the reflection of cloglog
## (loglog(mu) = -cloglog(1 - mu))
make_link <- function(link) {
    if (!identical(link, "loglog")) return(make.link(link))
    eps <- .Machine$double.eps
    structure(list(linkfun = function(mu) -log(-log(mu)),
                   linkinv = function(eta) pmax(pmin(exp(-exp(-eta)), 1 - eps), eps),
                   mu.eta = function(eta) pmax(exp(-eta - exp(-eta)), eps),
                   valideta = function(eta) TRUE,
                   name = "loglog"),
              class = "link-glm")
}

make_family <- function(x, link, needs_nonneg = FALSE, needs_int = FALSE) {
    if (is.character(link)) {
        x <- c(x, list(link=link), make_link(link))
    } else {
        x <- c(x, list(link=link$name), link)
    }
    ## stubs for Effect.default/glm.fit
    if (is.null(x$aic)) {
        x <- c(x,list(aic=function(...) NA_real_))
    }
    if (is.null(x$initialize)) {
        x <- c(x, list(initialize=
                           substitute(env = list(FAMILY=x$family,
                                                 needs_nonneg = needs_nonneg,
                                                 needs_int = needs_int),
            expr = expression({
            ## should handle log-links adequately
            mustart <- y+0.1
            if (needs_int) {
                if (any(abs(y - round(y)) > 0.001)) {
                    warning(gettextf("non-integer counts in a %s response variable", 
                                     FAMILY), domain = NA)
                }
            }
            if (needs_nonneg) {
                if (any(y < 0)) {
                    warning(gettextf("negative values in a %s response variable", 
                                     FAMILY), domain = NA)
                }
            }
            }))))
        ## strip one layer of protection
        ##   str == 'language expression ...' -> 'expression ...'
        x$initialize <- eval(x$initialize)

    }
        
    if (is.null(x$dev.resids)) {
        x <- c(x,list(dev.resids=function(y,mu,wt)  {
            if (in_glm_fit()) {
                ## can't return NA, glm.fit is unhappy
                ## glm() is called by the effects package
                ## cat("in glm.fit\n")
                return(rep(0,length(y)))
            } else {
                warning(warningCondition(
                    paste0("deviance residuals not defined ",
                          "for family ",
                          sQuote(x$family),
                          ": returning NA"),
                    class = c("dev_resids_undefined", "glmmTMB_warn")))
                return(rep(NA_real_, length(y)))
            }
        }))
    }

    class(x) <- "family"
    return(x)
}

## even better (?) would be to have a standalone list including
## name, default link, variance function, (optionally) initialize
## for each family


nbinom_errstr <- function(pname = "theta") {
    sprintf("%s (nbinom parameter) neither passed as an argument nor stored in enviroment", pname)
}
missing_disp <- "stop"

## find dispersion parameter in environment, if possible, or fall back
get_nbinom_disp <- function(disp, pname1 = ".Theta", pname2 = "theta") {
    if (is.null(disp)) {
        ## look in environment
        if (!exists(pname1, parent.frame())) {
            disp <- switch(missing_disp,
                           one=1,
                           na=NA_real_,
                           stop=stop(nbinom_errstr(pname2)))
        } else {
            disp <- get(pname1, parent.frame())
        }
    }
    assign(pname2, disp, parent.frame())
}

##' Family functions for glmmTMB
##'
##'
##'
##' @aliases family_glmmTMB
##' @param link (character) link function for the conditional mean ("log", "logit", "probit", "inverse", "cloglog", "loglog", "cauchit", "identity", or "sqrt"); "loglog" is the link \eqn{\mu=\exp(-\exp(-\eta))}{mu=exp(-exp(-eta))}; the base-R \code{binomial()} family does not accept \code{link = "loglog"}
##' @return returns a list with (at least) components
##' \item{family}{length-1 character vector giving the family name}
##' \item{link}{length-1 character vector specifying the link function}
##' \item{variance}{a function of either 1 (mean) or 2 (mean and dispersion
##' parameter) arguments giving a value proportional to the
##' predicted variance (scaled by \code{sigma(.)})
##' }
##' @details
##' If specified, the dispersion model uses a log link; additional family parameters
##' (Student-t df, Tweedie power parameters, ordered beta cutpoints,
##' skew-normal skew parameters, etc.) use various link functions and
##' are accessible via \code{\link{family_params}}.
##'
##' For \code{ordbeta}, the variance helper requires the interior beta mean
##' \code{mu}, precision \code{phi}, and two \code{cutpoints} on the
##' linear-predictor scale. It returns the full observation variance, including
##' masses at zero and one. The optional \code{eta} defaults to the selected
##' link applied to \code{mu}.
##' A warning indicates that the selected link may not be suitable for
##' \code{ordbeta} because its inverse link can return values outside (0, 1).
##' This warning is issued for links other than \code{logit}, \code{probit},
##' and \code{cloglog}.
##'
##' Denoting the variance as \eqn{V}, the dispersion parameter
##' as \eqn{\phi=\exp(\eta)}{phi=exp(eta)} (where \eqn{\eta}{eta} is the linear predictor from the dispersion model),
##' and the predicted mean as \eqn{\mu}{mu}:
##'  \describe{
##'      \item{gaussian}{(from base R): constant \eqn{V=\phi^2}{V=phi^2}}
##'      \item{Gamma}{(from base R) phi is the shape parameter. \eqn{V=\mu^2/\phi}{V=mu^2/phi}; \code{sigma()} returns the coefficient of variation, \eqn{1/\sqrt{\phi}}{1/sqrt(phi)}}
##'       \item{ziGamma}{a modified version of \code{Gamma} that skips checks for zero values, allowing it to be used to fit hurdle-Gamma models}
##'      \item{nbinom2}{Negative binomial distribution: quadratic parameterization (Hardin & Hilbe 2007). \eqn{V=\mu(1+\mu/\phi) = \mu+\mu^2/\phi}{V=mu*(1+mu/phi) = mu+mu^2/phi}.}
##'      \item{nbinom1}{Negative binomial distribution: linear parameterization (Hardin & Hilbe 2007). \eqn{V=\mu(1+\phi)}{V=mu*(1+phi)}. \emph{Note} that the \eqn{phi} parameter has opposite meanings in the \code{nbinom1} and \code{nbinom2} families. In \code{nbinom1} overdispersion increases with increasing \code{phi} (the Poisson limit is \code{phi=0}); in \code{nbinom2} overdispersion decreases with increasing \code{phi} (the Poisson limit is reached as \code{phi} goes to infinity).}
##'      \item{nbinom12}{Negative binomial distribution: mixed linear/quadratic, as in the \code{DESeq2} package or as described by Lindén and Mäntyniemi (2011). \eqn{V=\mu(1+\phi+\mu/\psi)}{V=mu*(1+phi+mu/\psi)}. (In Lindén and Mäntyniemi's parameterization, \eqn{\omega = 1 + \phi}{omega=1+phi} and \eqn{\theta=1/\psi}{theta=1/\psi}.) If a dispersion model is specified, it applies only to the linear (\code{phi}) term.}
##'      \item{truncated_nbinom1, truncated_genpois, truncated_compois}{Zero-truncated versions of the corresponding families. Their variance helpers take \code{mu} on the untruncated mean scale; Pearson residuals for all five zero-truncated families recover this scale from the fitted link predictor when evaluating variance; the Poisson variance argument is named lambda. With untruncated variance \eqn{V}, zero probability \eqn{p_0}, and \eqn{q=1-p_0}, the conditional-moment identity gives \eqn{V_+=V/q-p_0(\mu/q)^2}. For NB1 this is the zero-truncation case of Shonkwiler (2016, equations 2 and 3 with truncation point zero), with negative binomial size \eqn{\mu/\phi}. The generalized Poisson helper uses the moments in Scollnik (1998, equation 2), transformed to this package's parameters, and supports \eqn{\phi \ge 1}{phi >= 1}. For COM-Poisson, it uses Huang's (2017) mean parameterization, the numerical variance from \code{compois()$variance}, and the zero probability from \code{RTMB::dcompois2}; see \url{https://CRAN.R-project.org/package=RTMB}. The generalized Poisson and COM-Poisson expressions follow by substituting these quantities into the conditional-moment identity.}
##'      \item{truncated_nbinom2}{Zero-truncated version of nbinom2: variance expression from Shonkwiler 2016. Simulation code (for this and the other truncated count distributions) is taken from C. Geyer's functions in the \code{aster} package; the algorithms are described in \href{https://cran.r-project.org/package=aster/vignettes/trunc.pdf}{this vignette}.}
##'      \item{compois}{Conway-Maxwell Poisson distribution: parameterized with the exact mean (Huang 2017), which differs from the parameterization used in the \pkg{COMPoissonReg} package (Sellers & Shmueli 2010, Sellers & Lotze 2015). \eqn{V=\mu\phi}{V=mu*phi}.}
##'      \item{genpois}{Generalized Poisson distribution (Consul & Famoye 1992). \eqn{V=\mu\exp(\eta)}{V=mu*exp(eta)}. (Note that Consul & Famoye (1992) define \eqn{\phi}{phi} differently.) Our implementation is taken from the \code{HMMpa} package, based on Joe and Zhu (2005) and implemented by Vitali Witowski.}
##'      \item{beta}{Beta distribution: parameterization of Ferrari and Cribari-Neto (2004)
##' and the \pkg{betareg} package (Cribari-Neto and Zeileis 2010); \eqn{V=\mu(1-\mu)/(\phi+1)}{V=mu*(1-mu)/(phi+1)}. The \code{"loglog"} link is also available}
##'     \item{betabinomial}{Beta-binomial distribution: parameterized according to Morris (1997). \eqn{V=\mu(1-\mu)(n(\phi+n)/(\phi+1))}{V=mu*(1-mu)*(n*(phi+n)/(phi+1))}}
##'      \item{combinomial}{Conway-Maxwell-Binomial distribution: mean-parameterized as in Huang (2017) but for the binomial. The dispersion parameter \eqn{\nu}{nu} controls under- (\eqn{\nu>1}) and over- (\eqn{\nu<1}) dispersion relative to the binomial; \eqn{\nu=1} recovers the binomial. \eqn{V} has no closed form and is computed numerically.}
##'      \item{tweedie}{Tweedie distribution: \eqn{V=\phi\mu^{power}}{V=phi*mu^power}. The power parameter is restricted to the interval \eqn{1<power<2}, i.e. the compound Poisson-gamma distribution. Code taken from the \code{tweedie} package, written by Peter Dunn. The power parameter (designated \code{psi} in the list of parameters) uses the link function \code{qlogis(psi-1.0)}; thus one can fix the power parameter to a specified value using \code{start = list(psi = qlogis(fixed_power-1.0)), map = list(psi = factor(NA))}.}
##'      \item{t_family}{Student-t distribution with adjustable scale and location parameters (also called a \href{https://en.wikipedia.org/wiki/Pearson_distribution#The_Pearson_type_VII_distribution}{Pearson type VII distribution}). The variance helper requires \code{shape}, the degrees of freedom: \eqn{V=\phi^2\nu/(\nu-2)} for \eqn{\nu>2}; it returns \code{Inf} for \eqn{1<\nu\le2} and \code{NaN} for \eqn{\nu\le1}, where the mean is undefined. The shape (degrees of freedom parameter) is fitted with a log link; it may be often be useful to fix the shape parameter using \code{start = list(psi = log(fixed_df)), map = list(psi = factor(NA))}.}
##'      \item{ordbeta}{Ordered beta regression from Kubinec (2022); fits continuous (e.g. proportion) data in the \emph{closed} interval [0,1]. Unlike the implementation in the \code{ordbeta} package, this family will not automatically scale the data. If your response variable is defined on the closed interval [a,b], transform it to [0,1] via \code{y_scaled <- (y-a)/(b-a)}.}
##'      \item{lognormal}{Log-normal, parameterized by the mean and standard deviation \emph{on the data scale}}
##'      \item{skewnormal}{Skew-normal, parameterized by the mean, standard deviation, and shape (Azzalini & Capitanio, 2014); constant \eqn{V=\phi^2}{V=phi^2}}
##' \item{bell}{Bell distribution (see Castellares et al 2018).
##' }
##'      \item{ordinal}{Cumulative-link model (proportional odds with the logit link) for an ordinal response (Agresti 2010; e.g. \code{MASS::polr}, \code{ordinal::clm}). The available links are \code{"logit"}, \code{"probit"}, \code{"cloglog"}, \code{"loglog"} and \code{"cauchit"}, all of which \code{ordinal::clm} also offers. The response should be an ordered factor (or 1-based integer category codes). The K-1 ordered thresholds (cutpoints) are stored internally in the \code{psi} parameter vector via a softmax parameterization (cf. Koslik et al 2025): \code{psi} contains log-weights relative to the last category (with the logit link, of the K baseline (linear predictor = 0) category probabilities), and \code{theta = qlogis(cumsum(softmax(c(psi, 0))))}, which is increasing by construction; use \code{family_params()} to extract the thresholds on the threshold scale. \code{summary()} and Wald \code{confint()} report the thresholds on the threshold scale with delta-method standard errors; the thresholds have Wald intervals only. \code{vcov(., full = TRUE)}, \code{profile()} and the "profile" and "uniroot" methods of \code{confint()} work with the internal parameters, labelled \code{psi1}, \code{psi2}, .... A formula without an intercept is fitted with one added (with a warning); \code{ordinal::clm} and \code{MASS::polr} give the same warning and the same fit, though they keep the intercept-free coding and drop an aliased column. As in other cumulative-link software, the linear predictor enters the model as \eqn{\theta_j - \eta}{theta_j - eta} (so positive coefficients shift the response toward higher categories) and the fixed-effect intercept is fixed to zero (absorbed into the thresholds). Fitted/predicted mean values are reported as the expected category index \eqn{E[Y] = \sum_j j P(Y=j)}{E[Y] = sum_j j P(Y=j)}. \code{residuals()} works with types \code{"response"} and \code{"dunn-smyth"}. \code{simulate_new()} supports this family, taking the number of categories from \code{newparams$psi}. \code{REML=TRUE} integrates out the fixed effects but not the thresholds, so the appropriate REML correction for this family is unsettled; it is allowed but warns.}
##' }
##' @references
##' \itemize{
##' \item Agresti A (2010). "Analysis of Ordinal Categorical Data." 2nd ed. Hoboken, NJ: Wiley.
##' \item Koslik J-O, Dupont F, Auger-Méthé M, Marcoux M, Hussey N, & Heckman N (2025). "Flexible Unimodal Density Estimation in Hidden Markov Models." arXiv:2511.17071. \doi{10.48550/arXiv.2511.17071}
##' \item Azzalini A & Capitanio A (2014). "The skew-normal and related families." Cambridge: Cambridge University Press.
##' \item Castellares F, Ferrari SLP, & Lemonte AJ (2018) "On the Bell Distribution and Its Associated Regression Model for Count Data" Applied Mathematical Modelling 56: 172–85. \doi{10.1016/j.apm.2017.12.014}
##' \item Consul PC & Famoye F (1992). "Generalized Poisson regression model." Communications in Statistics: Theory and Methods 21:89–109.
##' \item Ferrari SLP, Cribari-Neto F (2004). "Beta Regression for Modelling Rates and Proportions." \emph{J. Appl. Stat.}  31(7), 799-815.
##' \item Hardin JW & Hilbe JM (2007). "Generalized linear models and extensions." Stata Press.
##' \item Huang A (2017). "Mean-parametrized Conway–Maxwell–Poisson regression models for dispersed counts." \emph{Statistical Modelling} 17(6), 359–380. \doi{10.1177/1471082X17697749}.
##' \item Joe H & Zhu R (2005). "Generalized Poisson Distribution: The Property of Mixture of Poisson and Comparison with Negative Binomial Distribution." \emph{Biometrical Journal} 47(2): 219–29. \doi{10.1002/bimj.200410102}.
##' \item Lindén, A & Mäntyniemi S. (2011). "Using the Negative Binomial Distribution to Model Overdispersion in Ecological Count Data." \emph{Ecology} 92 (7): 1414–21. \doi{10.1890/10-1831.1}.
##' \item Morris  W (1997). "Disentangling Effects of Induced Plant Defenses and Food Quantity on Herbivores by Fitting Nonlinear Models." \emph{American Naturalist} 150:299-327.
##' \item Kubinec R (2022). "Ordered Beta Regression: A Parsimonious, Well-Fitting Model for Continuous Data with Lower and Upper Bounds." \emph{Political Analysis}. doi:10.1017/pan.2022.20.
##' \item Sellers K & Lotze T (2015). "COMPoissonReg: Conway-Maxwell Poisson (COM-Poisson) Regression". R package version 0.3.5. https://CRAN.R-project.org/package=COMPoissonReg
##' \item Sellers K & Shmueli G (2010) "A Flexible Regression Model for Count Data." \emph{Annals of Applied Statistics} 4(2), 943–61. \doi{10.1214/09-AOAS306}.
##' \item Scollnik DPM (1998). "On the Analysis of the Truncated Generalized Poisson Distribution Using a Bayesian Method." \emph{ASTIN Bulletin} 28(1), 135–152. \doi{10.2143/AST.28.1.519083}.
##' \item Shonkwiler, J. S. (2016). "Variance of the truncated negative binomial distribution." \emph{Journal of Econometrics} 195(2), 209–210. \doi{10.1016/j.jeconom.2016.09.002}.
##' }
##' @export
##' @importFrom stats make.link
nbinom2 <- function(link="log") {
    r <- list(family="nbinom2",
              variance=function(mu, theta=NULL) {
                  get_nbinom_disp(theta, ".Theta", "theta")
                  return(mu*(1+mu/theta))
              },  ## variance function
              ## full versions needed for effects::mer.to.glm
              ## (so we can evaluate a glm)
              initialize = expression({
                  if (any(y < 0))
                      stop("negative values not allowed for the negative binomial family")
                  n <- rep(1, nobs)
                  mustart <- y + (y == 0)/6
              }),
              dev.resids = function (y, mu, wt, theta = NULL)  {
                  get_nbinom_disp(theta, ".Theta", "theta")
                  return(2 * wt * (y * log(pmax(1, y)/mu) - (y + theta) * log((y + theta)/(mu + theta))))
              })
    return(make_family(r,link))
}

#' @rdname nbinom2
#' @export
nbinom1 <- function(link="log") {
    r <- list(family="nbinom1",
              variance=function(mu, phi=NULL) {
                  get_nbinom_disp(phi, ".Phi", "phi")
                  return(mu*(1+phi))
              },
              initialize = expression({
                  if (any(y < 0))
                      stop("negative values not allowed for the negative binomial family")
                  n <- rep(1, nobs)
                  mustart <- y + (y == 0)/6
              }),
              dev.resids = function (y, mu, wt, phi = NULL)  {
                  get_nbinom_disp(phi, ".Phi", "phi")
                  ## convert phi to theta and use nbinom2 expression
                  ## V = mu*(1+phi) = mu*(1+mu/theta) -> theta = mu/phi
                  theta <- mu/phi
                  return(2 * wt * (y * log(pmax(1, y)/mu) - (y + theta) * log((y + theta)/(mu + theta))))
              })
    return(make_family(r,link))
}

#' @export
#' @rdname nbinom2
nbinom12 <- function(link="log") {
    r <- list(family="nbinom12",
              variance = function(mu, phi, psi) {
                  return(mu*(1+phi + mu/psi))
              }
              )
    return(make_family(r,link, needs_nonneg = TRUE, needs_int = TRUE))
}

#' @rdname nbinom2
#' @export
compois <- function(link="log") {
    r <- list(family="compois",
           variance=function(mu,phi) {
               if (length(phi)==1) phi <- rep(phi, length=length(mu))
               .Call("compois_calc_var", mu, 1/phi, PACKAGE="glmmTMB")
          })
    return(make_family(r, link, needs_nonneg = TRUE, needs_int = TRUE))
}

#' @rdname nbinom2
#' @export
truncated_compois <- function(link="log") {
    r <- list(family="truncated_compois",
           variance=function(mu,phi) {
              n <- max(length(mu), length(phi))
              mu <- rep_len(as.numeric(mu), n)
              phi <- rep_len(phi, n)
              logp0 <- RTMB::dcompois2(0, mean = mu, nu = 1/phi, log = TRUE)
              q <- -expm1(logp0)
              m <- mu/q
              compois()$variance(mu, phi)/q - m * (m * exp(logp0))
           })
    return(make_family(r,link, needs_nonneg = TRUE, needs_int = TRUE))
}

#' @rdname nbinom2
#' @export
genpois <- function(link="log") {
    r <- list(family="genpois",
           variance=function(mu,phi) {
               mu*phi
           })
    return(make_family(r,link, needs_nonneg = TRUE, needs_int = TRUE))
}

#' @rdname nbinom2
#' @export
truncated_genpois <- function(link="log") {
    r <- list(family="truncated_genpois",
           variance=function(mu,phi) {
              if (any(phi < 1, na.rm = TRUE))
                  stop("variance of underdispersed truncated generalized Poisson is not implemented")
              logp0 <- -mu/sqrt(phi)
              m <- mu/(-expm1(logp0))
              m * (phi - m * exp(logp0))
          })
    return(make_family(r,link, needs_nonneg = TRUE, needs_int = TRUE))
}

#' @rdname nbinom2
#' @export
truncated_poisson <- function(link="log") {
	r <- list(family="truncated_poisson",
           variance=function(lambda) {
           (lambda+lambda^2)/(1-exp(-lambda)) - lambda^2/((1-exp(-lambda))^2)
           })
        return(make_family(r,link, needs_nonneg = TRUE, needs_int = TRUE))
}

#' @rdname nbinom2
#' @importFrom stats dnbinom pnbinom
#' @export
truncated_nbinom2 <- function(link="log") {
    theta_errstr <- "theta (nbinom parameter) neither passed as an argument nor stored in enviroment"
    missing_theta <- "one" ## or "stop" or "na"
    r <- list(family="truncated_nbinom2",
              variance=function(mu,theta) {
                      if (missing(theta)) {
                          if (!exists(".Theta")) {
                              theta <- switch(missing_theta, one = 1, na = NA_real_,
                                              stop = stop(theta_errstr))
                          }
                          else {
                              theta <- .Theta
                          }
                      }
                      a <- theta
                      c <- 0 ## truncation point
                      mu_star <- mu + (a+mu)*(c+1)*dnbinom(c+1,mu=mu,size=theta)/
                          (a*(1-pnbinom(c,mu=mu,size=theta)))
                      return(mu_star + c*(mu_star-mu) +mu_star*mu*(1+1/a)-mu_star^2)
              })
    return(make_family(r,link, needs_nonneg = TRUE, needs_int = TRUE))
}

#' @rdname nbinom2
#' @export
truncated_nbinom1 <- function(link="log") {
    r <- list(family="truncated_nbinom1",
           variance=function(mu,alpha) {
               logp0 <- dnbinom(0, mu = mu, size = mu/alpha, log = TRUE)
               m <- mu/(-expm1(logp0))
               m * (1 + alpha - m * exp(logp0))
           })
    return(make_family(r,link, needs_nonneg = TRUE, needs_int = TRUE))
}

## similar to mgcv::betar(), but simplified.
## variance has only one parameter; full variance is mu*(1-mu)/(1+phi) =
## sigma(.)*family(.)$variance(mu)
## initialize() tests for legal response values and sets trivial mustart
#' @rdname nbinom2
#' @export
beta_family <- function(link="logit") {
    ## note *internal* name must still be "beta",
    ## unless/until it's changed in src/glmmTMB.cpp (and R/enum.R is rebuilt)
    r <- list(family="beta",
              variance=function(mu, phi) { (mu*(1-mu))/(1+phi) },
              initialize=expression({
                  if (exists("ziformula") && !ident(ziformula, ~0)) {
                      if (any(y < 0 | y >= 1)) {
                          stop("y values must be 0 <= y < 1")
                      }
                  } else {
                      if (any(y <= 0 | y >= 1))
                          stop("y values must be 0 < y < 1")
                  }
                  mustart <- y
              })
              )
    return(make_family(r,link))
}

#' @rdname nbinom2
#' @export
## variance= (Wikipedia)
## n*alpha*beta*( alpha + beta + n )/ ((alpha+beta)^2*(alpha+beta+1))
## alpha = p*theta
## beta = (1-p)*theta
## -> n*p*(1-p)*theta^2*(theta+n)/(theta^2*(theta+1))
## =  n*p*(1-p)*(theta+n)/(theta+1)
##  *scaled* variance (dependence on mu only) is still just mu*(1-mu);
##  scaling is n*(theta+n)/(theta+1) (vs. simply n for the binomial)
## FIXME:
## we would want to scale by (theta+n)/(theta+1)
## that means variance function would need access to n (model weights)
## that's annoying ...
betabinomial <- function(link="logit") {
    r <- list(family="betabinomial",
              variance = function(mu, phi) {
                message("beta-binomial variance function returns *unscaled* variance")
                mu*(1-mu)
              },
              initialize = our_binom_initialize(binomial()$initialize))
    ## FIXME: should add needs_int = TRUE ??
    return(make_family(r,link))
}

#' @rdname nbinom2
#' @param allow_negative_nu (\code{combinomial} only) if \code{TRUE}, use an
#'   identity link (rather than the default log link) for the dispersion
#'   model, allowing the dispersion parameter \eqn{\nu}{nu} to go negative
#'   (super-dispersion, i.e. over-dispersion beyond \eqn{\nu \to 0}{nu -> 0})
#' @export
combinomial <- function(link="logit", allow_negative_nu=FALSE) {
    r <- list(family="combinomial",
              allow_negative_nu = isTRUE(allow_negative_nu),
              variance = function(mu, phi, size) {
                  ## mu: probability (in (0,1))
                  ## phi: dispersion parameter nu, as returned by
                  ##  sigma()/predict(type = "disp") (under either link)
                  ## size: number of trials per observation
                  ## returns the per-trial variance Var(Y)/size, following
                  ##  the proportion-scale convention of binomial()$variance
                  if (length(phi) == 1) phi <- rep(phi, length = length(mu))
                  if (length(size) == 1) size <- rep(size, length = length(mu))
                  .Call("combinom_calc_var",
                        mu * size,            # mean = n * p
                        phi,                  # nu
                        as.integer(size),     # n
                        PACKAGE = "glmmTMB") / size
              },
              initialize = our_binom_initialize(binomial()$initialize))
    return(make_family(r, link))
}

#' @rdname nbinom2
#' @export
tweedie <- function(link="log") {
    r <- list(family="tweedie",
           variance = function(mu, phi, power) {
               phi * mu ^ power
         })
    return(make_family(r,link, needs_nonneg = TRUE))
}

#' @rdname nbinom2
#' @export
skewnormal <- function(link="identity") {
  r <- list(family="skewnormal",
            variance = function(mu, phi, shape) {
              rep_len(phi^2, max(length(mu), length(phi)))
            })
  return(make_family(r,link))
}


#' @rdname nbinom2
#' @export
lognormal <- function(link="log") {
    r <- list(family="lognormal",
              variance=function(mu, phi) phi^2,
              initialize = expression({
                  if (exists("ziformula") && !ident(ziformula, ~0)) {
                      if (any(y < 0)) {
                          stop("y values must be >= 0")
                      }
                      mustart <- y + 0.1
                  } else {
                      if (any(y <= 0)) {
                          stop("y values must be > 0 (may be =0 if ziformula is specified)")
                      }
                  }
              })
              )
    return(make_family(r,link))
}

#' List model options that glmmTMB knows about
#'
#' @note these are all the options that are \emph{defined} internally; they have not necessarily all been \emph{implemented} (FIXME!)
#' @param what (character) which type of model structure to report on
#' ("all","family","link","covstruct")
#' @param check (logical) do brute-force checking to test whether families are really implemented (only available for \code{what="family"})
#' @return if \code{check==FALSE}, returns a vector of the names (or a list of name vectors) of allowable entries; if \code{check==TRUE}, returns a logical vector of working families
#'
#' @export
getCapabilities <- function(what="all",check=FALSE) {
    if (!check) {
        switch(what,
               all=lapply(list(family=.valid_family,link=.valid_link,
                        covstruct=.valid_covstruct),names),
               family=names(.valid_family),
               link=names(.valid_link),
               covstruct=names(.valid_covstruct),
               stop(sprintf("unknown option %s",what)))
    } else {
        ## run dummy models to see if we get a family-not-implemented error
        if (what!="family") stop("'check' option only available for families")
        families <- names(.valid_family)
        family_OK <- setNames(rep(TRUE,length(.valid_family)),families)
        y <- 1:3 ## dummy
        for (f in families) {
            tt1 <- utils::capture.output(tt0 <- suppressMessages(suppressWarnings(
                try(glmmTMB(y~1,
                            family=list(family=f,link="identity")),
                    silent=TRUE))))
            family_OK[f] <- !(inherits(tt0,"try-error") &&
                              grepl("Family not implemented!",tt0))

        }
        return(family_OK)
    }
}

#' @export
#' @rdname nbinom2
ziGamma <- function(link="inverse") {
    g <- stats::Gamma(link=link)
    ## stats::Gamma does clever deparsing stuff ... need to work around it ...
    if (is.function(link)) {
        g$link <- deparse(substitute(link))
    } else g$link <- link
    ## modify initialization to allow zero values in zero-inflated cases
    g$initialize <- expression({
        if (exists("ziformula") && !ident(ziformula, ~0)) {
            if (any(y < 0)) stop("negative values not allowed for the 'Gamma' family with zero-inflation")
            } else {
                if (any(y <= 0)) stop("zero values not allowed for the 'ziGamma' family unless `ziformula` is specified [and not ~0]")
            }
            n <- rep.int(1, nobs)
            mustart <- y
    })

   return(g)
}

#' @export
#' @rdname nbinom2
t_family <- function(link="identity") {
    r <- list(family="t",
           variance=function(mu, phi, shape) {
               shape <- rep_len(shape, max(length(mu), length(phi), length(shape)))
               ifelse(shape > 2, phi^2 * (1 + 2/(shape - 2)),
                      ifelse(shape > 1, Inf, NaN))
           })
    return(make_family(r,link))
}


#' @export
#' @rdname nbinom2
ordbeta <- function(link="logit") {
    r <- list(family="ordbeta",
                            initialize=expression({
                                if (any(y < 0 | y > 1))
                                    stop("y values must be 0 <= y <= 1")
                                mustart <- y
                            }),
              ## Full mixture variance, including endpoint masses and precision.
              variance=function(mu, phi, cutpoints,
                                eta=if (is.character(link)) make.link(link)$linkfun(mu)
                                    else link$linkfun(mu)) {
                  p0 <- plogis(cutpoints[1] - eta)
                  p1 <- plogis(eta - cutpoints[2])
                  pc <- plogis(eta - cutpoints[1]) - p1
                  M <- p1 + pc * mu
                  ## Within-class variance plus squared distance from M for each class.
                  pc * (mu * (1 - mu) / (phi + 1) + (mu - M)^2) +
                      p0 * M^2 + p1 * (1 - M)^2
              }
              )
    r <- make_family(r, link)
    if (!r$link %in% c("logit", "probit", "cloglog")) {
      warning(
        "The '", r$link,
        "' link may not be suitable for the ordbeta family, ",
        "because its inverse link can return values outside (0, 1)."
      )
    }
    return(r)
}

#' @export
#' @rdname nbinom2
ordinal <- function(link="logit") {
    okLinks <- c("logit", "probit", "cloglog", "loglog", "cauchit")
    link_nm <- if (is.character(link)) link else link$name
    if (!link_nm %in% okLinks) {
        stop("the ordinal family only supports these links: ",
             paste(okLinks, collapse = ", "),
             " (got ", sQuote(link_nm, FALSE), ")")
    }
    r <- list(family="ordinal",
              initialize=expression({
                  if (is.factor(y)) {
                      if (nlevels(y) < 2)
                          stop("ordinal response must have at least two levels")
                      if (!is.ordered(y))
                          warning("ordinal response is an unordered factor; ",
                                  "levels will be treated as ordered in their current order")
                  } else {
                      if (!is.numeric(y) || any(y != round(y) | y < 1, na.rm = TRUE))
                          stop("ordinal response must be an ordered factor ",
                               "or positive (1-based) integer category codes")
                  }
                  mustart <- rep(0, length(y))
              }),
              ## mean/variance of the category index are not generally
              ## meaningful; defined here for compatibility only
              variance=function(mu) {
                  warning("variance is not well-defined for the ordinal family")
                  rep(NA_real_, length(mu))
              }
              )
    return(make_family(r,link))
}

#' @export
#' @rdname nbinom2
bell <- function(link="log") {
    ## can we get away with Suggests: gsl for this?
    ## or do we need Imports: ?
    if (!requireNamespace("gsl", quietly = TRUE)) {
        stop("the gsl package must be installed in order to use the Bell family")
    }
    r <- list(family="bell",
              variance = function(mu) {
                  mu*(1+gsl::lambert_W0(mu))
              }
              )
    ## Link <- list(linkfun = function(x) log(gsl::lambert_W0(x)),
    ##              linkinv = function(x) exp(x)*exp(exp(x)),
    ##              name = link ## mild hack to avoid make_family passing to make.link, which has hard-coded options
    ##              )
    return(make_family(r, link, needs_nonneg = TRUE, needs_int = TRUE))
}

## Conditional variance of the response, per unit prior weight, for a family
##  (excluding zero-inflation).
## For binomial-type families (binomial, betabinomial, combinomial) the
##  response is a proportion and the value is size*Var(Y/size), the per-trial
##  variance on the proportion scale (the convention of binomial()$variance);
##  for other families it is Var(Y).
## mu: conditional mean (a probability for binomial-type families)
## phi: dispersion parameter, as returned by predict(type = "disp")
## shape: extra family parameter(s), as returned by family_params()
## size: number of trials (binomial-type families)
## cutpoints: ordered-beta cutpoints on the linear-predictor scale
## eta: linear predictor, evaluated only when used by the variance function
full_variance <- function(fam, mu, phi = NULL, shape = NULL, size = NULL,
                          cutpoints = NULL, eta = fam$linkfun(mu)) {
    if (is.null(v <- fam$variance)) {
        stop("variance function undefined for family ", sQuote(fam$family))
    }
    vformals <- names(formals(v))
    ## argument names for the same quantity differ across families
    vargs <- list()
    vargs$mu <- vargs$lambda <- mu
    vargs$theta <- vargs$phi <- vargs$alpha <- phi
    vargs$shape <- vargs$power <- vargs$psi <- unname(shape)
    vargs$size <- size
    if ("cutpoints" %in% vformals) vargs$cutpoints <- cutpoints
    if ("eta" %in% vformals) vargs$eta <- eta
    if (length(miss <- setdiff(vformals, names(vargs))) > 0) {
        stop("variance function for family ", sQuote(fam$family),
             " needs ", paste(sQuote(miss), collapse = ", "))
    }
    ## beta-binomial $variance() announces that it is unscaled; the
    ##  scaling is applied below
    vv <- suppressMessages(do.call(v, vargs[vformals]))
    ## variance functions of classical GLM families take only mu, and return
    ##  the variance up to the dispersion factor; Bell's is complete
    if (identical(vformals, "mu") && fam$family != "bell") {
        vv <- vv * phi^2
    }
    if (fam$family == "betabinomial") {
        if (is.null(size)) stop("beta-binomial variance needs 'size'")
        vv <- vv * (phi + size)/(phi + 1)
    }
    vv
}
