mk_pop_pred <- function(re.form) {
    pop_pred <- (!is.null(re.form) && ((re.form==~0) ||
                           identical(re.form, NA)))
    if (!(is.null(re.form) || pop_pred)) {
        stop("re.form must equal NULL, NA, or ~0")
    }
    pop_pred
}


##' Extract Fixed Effects
##'
##' Extract fixed effects from a fitted \code{glmmTMB} model.
##' @name fixef
##' @title Extract fixed-effects estimates
##' @aliases fixef fixef.glmmTMB
##' @docType methods
##' @param object any fitted model object from which fixed effects estimates can
##' be extracted.
##' @param \dots optional additional arguments. Currently none are used in any
##' methods.
##' @return an object of class \code{fixef.glmmTMB} comprising a list of components (\code{cond}, \code{zi}, \code{disp}), each containing a (possibly zero-length) numeric vector of coefficients
##' @keywords models
##' @details The print method for \code{fixef.glmmTMB} object \emph{only displays non-trivial components}: in particular, the dispersion parameter estimate is not printed for models with a single (intercept) dispersion parameter (see examples)
##' @examples
##' data(sleepstudy, package = "lme4")
##' fm1 <- glmmTMB(Reaction ~ Days, sleepstudy)
##' (f1 <- fixef(fm1))
##' f1$cond
##' ## show full coefficients, including empty z-i model and
##' ## constant dispersion parameter
##' print(f1, print_trivials = TRUE)
##' @importFrom nlme fixef
##' @export fixef
##' @export
fixef.glmmTMB <- function(object, ...) {

  pl <- object$obj$env$parList(object$fit$par, object$fit$parfull)
  X <- Map(function(m) getME(object, paste0("X", m)), c("", "zi", "disp"))

  get_vec <- function(vals, X) {
    dropped <- attr(X, "col.dropped")
    if (is.null(dropped) || inherits(X, "sparseMatrix")) {
      return(setNames(vals, colnames(X)))
    }
    n_tot <- ncol(X) + length(dropped)
    cc <- numeric(n_tot)
    cc[-dropped] <- vals
    cc[ dropped] <- NA_real_
    nm <- character(n_tot)
    nm[-dropped] <- colnames(X)
    nm[ dropped] <- names(dropped)
    setNames(cc, nm)
  }

  r <- Map(get_vec,
           pl[c("beta", "betazi", "betadisp")],
           X)
  names(r) <- c("cond", "zi", "disp")
  class(r) <- "fixef.glmmTMB"
  r
}

## general purpose matching between component names and printable names
cNames <- list(cond = "Conditional model",
               zi = "Zero-inflation model",
               disp = "Dispersion model")

## check identity without worrying about environments etc.
ident <- function(x,target) isTRUE(all.equal(x,target))

formComp <- function(object,type="dispformula",target) {
    ident(object$modelInfo$allForm[[type]],target) ||
        ident(object$call[[type]],target)
}
## FIXME: this is a bit ugly. On the other hand, a single-parameter
## dispersion model without a (... ?)

trivialDisp <- function(object) {
    formComp(object, "dispformula", ~1)
}

zeroDisp <- function(object) {
    formComp(object, "dispformula", ~0)
}

## TRUE if a dispersion parameter is actually estimated: 'betadisp' survives
## into the fitted (post-'map') parameter vector. This is about the parameters,
## whereas trivialDisp()/zeroDisp() are about the structure of dispformula;
## 'map' pinning to a shared level still estimates one parameter, so it's TRUE
estDisp <- function(object) {
    pnames <- names(object$obj$env$par)
    ## unusable or pre-'betadisp' parameter vector (see up2date()): assume it
    ## was estimated, the historical assumption, rather than guessing otherwise
    if (length(pnames) == 0 ||
        !"betadisp" %in% names(object$obj$env$parameters)) return(TRUE)
    "betadisp" %in% pnames
}

## TRUE if Pearson residuals follow the base-R (lm()/glm()) convention of
## leaving out the overall dispersion: a variance function of the mean alone
## (except Bell's, which is complete) and a trivial dispersion model
pearson_unscaled <- function(object) {
    fam <- family(object)
    identical(names(formals(fam$variance)), "mu") && fam$family != "bell" &&
        trivialDisp(object)
}

noZI <- function(object) {
  formComp(object, "ziformula", ~0)
}

## no roxygen for now ...
# @param xnm vector of fixed-effect parameter names (e.g. names(fixef(m)$disp))
# @param nm name of component (e.g. "disp")
trivialFixef <- function(xnm,nm) {
    length(xnm)==0 ||
        (nm %in% c('d','disp') && identical(xnm,'(Intercept)'))
    ## FIXME: inconsistent tagging; should change 'Xdisp' to 'Xdisp'?
}

##' @method print fixef.glmmTMB
##' @export
print.fixef.glmmTMB <- function(x, digits = max(3, getOption("digits") - 3), print_trivials = FALSE, ...)
{
  for(nm in names(x)) {
      if (print_trivials || !trivialFixef(names(x[[nm]]),nm)) {
          cat(sprintf("\n%s:\n", cNames[[nm]]))
          print.default(format(x[[nm]], digits=digits), print.gap = 2L, quote = FALSE)
      }
  }
  invisible(x)
}

##' Extract Random Effects
##'
##' Extract random effects from a fitted \code{glmmTMB} model, both
##' for the conditional model and zero inflation.
##'
##' @param object a \code{glmmTMB} model.
##' @param condVar whether to include conditional variances in result.
##' @param \dots some methods for this generic function require additional
##'   arguments (they are unused here and will trigger an error)
##' @return
##' \itemize{
##' \item For \code{ranef}, an object of class \code{ranef.glmmTMB} with two components:
##' \describe{
##'   \item{cond}{a list of data frames, containing random effects
##'     for the conditional model.}
##'   \item{zi}{a list of data frames, containing random effects for
##'     the zero inflation.}
##'   \item{disp}{a list of data frames, containing random effects
##'     for the dispersion model.}
##' }
##' If \code{condVar=TRUE}, the individual list elements within the
##' \code{cond}, \code{zi}, and \code{disp} components (corresponding to individual
##' random effects terms) will have associated \code{condVar} attributes
##' giving the conditional variances of the random effects values.
##' These are in the form of three-dimensional arrays: see
##' \code{\link[lme4]{ranef.merMod}} for details. The only difference between
##' the packages is that the attributes are called \sQuote{postVar}
##' in \pkg{lme4}, vs. \sQuote{condVar} in \pkg{glmmTMB}.
##' \item For \code{coef.glmmTMB}: a similar list, but containing
##' the overall coefficient value for each level, i.e., the sum of
##' the fixed effect estimate and the random effect value for that
##' level. \emph{Conditional variances are not yet available as
##' an option for} \code{coef.glmmTMB}.
##' \item For \code{as.data.frame}: a data frame with components
##' \describe{
##' \item{component}{part of the model to which the random effects apply (conditional or zero-inflation)}
##' \item{grpvar}{grouping variable}
##' \item{term}{random-effects term (e.g., intercept or slope)}
##' \item{grp}{group, or level of the grouping variable}
##' \item{condval}{value of the conditional mode}
##' \item{condsd}{conditional standard deviation}
##' }
##' }
##'
##' @note When a model has no zero inflation, the
##' \code{ranef} and \code{coef} print methods simplify the
##' structure shown, by default. To show the full list structure, use
##' \code{print(ranef(model),simplify=FALSE)} or the analogous
##' code for \code{coef}.
##' In all cases, the full list structure is used to access
##' the data frames, see example.
##'
##' @seealso \code{\link{fixef.glmmTMB}}.
##'
##' @examples
##' if (requireNamespace("lme4")) {
##'    data(sleepstudy, package="lme4")
##'    model <- glmmTMB(Reaction ~ Days + (1|Subject), sleepstudy)
##'    rr <- ranef(model)
##'    print(rr, simplify=FALSE)
##'    ## extract Subject conditional modes for conditional model
##'    rr$cond$Subject
##'    as.data.frame(rr)
##' }
##' @aliases ranef ranef.glmmTMB
##' @importFrom nlme ranef
##' @export ranef
##' @export
ranef.glmmTMB <- function(object, condVar=TRUE, ...) {
  check_dots(...)
  ## The arrange() function converts a vector of random effects to a list of
  ## data frames, in the same way as lme4 does.
  ## FIXME: add condVar, make sure format matches lme4
  arrange <- function(x, sd, listname) {
    cnms <- object$modelInfo$reTrms[[listname]]$cnms   ## list of (named) terms and X columns
    reStruc <- object$modelInfo$reStruc[[paste0(listname, "ReStruc")]] ## random-effects structure
    flist <- object$modelInfo$reTrms[[listname]]$flist ## list of grouping variables
    levs <- lapply(flist, levels)
    if (is.null(cnms)) return(list())     ## model with no random effects ...
    asgn <- attr(flist, "assign")
    ## FIXME: blockReps/blockSize etc. _should_ be stored as integers ...
    nc <- vapply(reStruc, function(x) x$blockSize, numeric(1)) ## number of RE params per block
    nb <- vapply(reStruc, function(x) x$blockReps, numeric(1)) ## number of blocks per RE (may != nlevs in some cases)
    nbseq <- rep.int(seq_along(nb), nb * nc)       ## splitting vector
    ml <- split(x, nbseq)
    for (i in seq_along(ml)) {
        ml[[i]] <- matrix(ml[[i]], ncol = nc[i], byrow = TRUE,
                          dimnames = list(NULL, cnms[[i]]))
    }
    if (!is.null(sd)) {
        sd <- split(sd, nbseq)
        for (i in seq_along(sd)) {
            a <- array(NA, dim=c(nc[i], nc[i], nb[i]))
            ## fill in diagonals: off-diagonals will stay NA (!)
            ## unless we bother to retrieve conditional covariance info
            ## from the fit
            ## when nc>1, what order is the sd vector in?
            ## guessing, level-wise
            for (j in seq(nb[i])) {
                a[cbind(seq(nc[i]),seq(nc[i]),j)] <-
                    (sd[[i]][nc[i]*(j-1)+seq(nc[i])])^2
            }
            sd[[i]] <- a
        }
    } ## !is.null(sd)
    ## combine RE matrices from all terms with the same grouping factor
    x <- lapply(seq_along(flist),
                function(i) {
                    m <- ml[asgn == i]
                    b2 <- vapply(m, nrow, numeric(1))
                    ub2 <- unique(b2)
                    if (length(ub2)>1)
                      stop("differing numbers of b per group")
                    ## if number of sets of modes != number of levels (e.g. Gaussian process/phyloglmm),
                    ##   generate numeric sequence for names
                    rnms <- if (ub2==length(levs[[i]])) levs[[i]] else seq(ub2)
                    d <- data.frame(do.call(cbind, m),
                               row.names = rnms,
                               check.names = FALSE)

                    if (!is.null(sd)) {
                        ## attach conditional variance info
                        ## called "condVar", *not* "postVar" (contrast to lme4)
                        attr(d, "condVar") <- if (length(w <- which(asgn==i))>1) {
                                                  ## FIXME: set names?
                                                  sd[w]  ## if more than one term, list
                                              } else sd[[w]]  ## else just the array
                    }
                    return(d)
                })
    names(x) <- names(flist)
    return(x)
  } ## arrange()

  pl <- getParList(object)  ## see VarCorr.R

  all_blockcodes <- unlist(lapply(object$modelInfo$reStruc,
                                function(x) vapply(x, function(y) y[["blockCode"]],
                                                   numeric(1))))
  has_rr <- any(all_blockcodes == .valid_covstruct[["rr"]])
  ## FIXME: test what happens if condVar is FALSE and/or we run this on a model without RE?
  ## FIXME: could probably simplify/collapse further.
  ##  Use predict("latent") unconditionally?
  if (condVar && hasRandom(object))  {
      ss <- summary(object$sdr, "random")
      ## use sapply instead of lapply for USE.NAMES
      ## use sapply instead of vapply for uneven-length results
      inds <- sapply(c("b", "bzi", "bdisp"),
                     function(x) which(rownames(ss)==x),
                     simplify = FALSE,
                     USE.NAMES = TRUE)
      if (has_rr) {
          ## for rr(), we need to fill in the *computed* latent variables and their SE
          pred <- predict(object, type = "latent", se.fit = TRUE)
          sdl <- list()
          for (x in names(inds)) {
              sdl[[x]] <- pred$se.fit[inds[[x]]]
              pl[[x]] <- pred$fit[inds[[x]]]
          }
      } else {
          sdl <- lapply(inds, function(x) ss[x, "Std. Error"])
      }
  } else sdl <- NULL
  structure(list(cond = arrange(pl$b, sdl$b, "cond"),
                 zi   = arrange(pl$bzi, sdl$bzi, "zi"),
                 disp = arrange(pl$bdisp, sdl$bdisp, "disp")),
            class = "ranef.glmmTMB")
}

##' @method print ranef.glmmTMB
##' @export
print.ranef.glmmTMB <- function(x, simplify=TRUE, ...) {
    print(if (simplify && length(x$zi) == 0L && length(x$disp) == 0L)
              unclass(x$cond) else unclass(x),
          ...)
    invisible(x)
}

##' @method print coef.glmmTMB
##' @export
print.coef.glmmTMB <- print.ranef.glmmTMB

##' Extract or Get Generalize Components from a Fitted Mixed Effects Model
##'
##' @aliases getME
##' @param object a fitted \code{glmmTMB} object
##' @param name of the component to be retrieved
##' @param \dots ignored, for method compatibility
##'
##' @note The \code{"cnms"} and \code{"flist"} values are specific to the
##' conditional component of the model (i.e., they do not include
##' zero-inflation or dispersion terms). Users can extract the analogous
##' values for those components via \code{object$modelInfo$reTrms[[component]]$cnms}
##' (or \code{...$flist}), where \code{component} is \code{"zi"} or \code{"disp"}.
##' See \code{\link[lme4]{getME}} for definitions of individual components.
##'
##' @seealso \code{\link[lme4]{getME}}
##' @importFrom lme4 getME
##' @export getME
##'
##' @method getME glmmTMB
##' @export
getME.glmmTMB <- function(object,
                          name = c("X", "Xzi","Z", "Zzi",
                                   "Xdisp", "theta", "beta", "b", "Gp",
                                   "cnms", "flist"),
                          ...)
{
  if(missing(name)) stop("'name' must not be missing")
  ## Deal with multiple names -- "FIXME" is inefficiently redoing things
  if (length(name <- as.character(name)) > 1) {
    names(name) <- name
    return(lapply(name, getME, object = object))
  }
  if(name == "ALL") ## recursively get all provided components
      return(sapply(eval(formals()$name),
                    getME.glmmTMB, object=object, simplify=FALSE))

  stopifnot(inherits(object, "glmmTMB"))
  name <- match.arg(name)

  oo.env <- object$obj$env
  ## note, commit f35509f3c97909d07854946
  ##  changed args of parList() from internal/dynamically changing objects
  ##  to these stored parameters
  allpars <- oo.env$parList(object$fit$par, object$fit$parfull)
  isSparse <- function(component) {
      if (is.null(om <- object$modelInfo$sparseX)) FALSE else om[[component]] }
  switch(name,
         "X"     = if (!isSparse("cond")) oo.env$data$X else oo.env$data$XS,
         "Xzi"   = if (!isSparse("zi")) oo.env$data$Xzi else oo.env$data$XziS,
  			 "Xdisp" = if (!isSparse("disp")) oo.env$data$Xdisp else oo.env$data$XdispS,
  			 "Z"     = oo.env$data$Z,
         "Zzi"   = oo.env$data$Zzi,
  			 "Zdisp" = oo.env$data$Zdisp,
  			 "theta" = allpars$theta ,
         "beta"  = unlist(allpars[c("beta","betazi","betadisp")]),
         "b" = unlist(allpars[c("b", "bzi", "bdisp")]),
         "Gp" = {
             cc <- object$modelInfo$reStruc$condReStruc
             if (is.null(cc)){
                 NULL
             } else {
                 v <- vapply(cc, function(x) x$blockReps*x$blockSize, FUN.VALUE = numeric(1))
                 unname(cumsum(c(0,v)))
             }
         },
         "cnms" = object$modelInfo$reTrms$cond$cnms,
         "flist" = object$modelInfo$reTrms$cond$flist,
         "..foo.." = # placeholder!
           stop(gettextf("'%s' is not implemented yet",
                         sprintf("getME(*, \"%s\")", name))),
         ## otherwise
         stop(sprintf("Mixed-Effects extraction of '%s' is not available for class \"%s\"",
                      name, class(object))))
}## {getME}

## FIXME: (1) why is this non-standard (containing nobs, nall?)
##        (2) do we really need to document it??
## Extract the log likelihood of a glmmTMB model
##
## @return object of class \code{logLik} with attributes
## \item{val}{log likelihood}
## \item{nobs,nall}{number of non NA observations initially supplied to TMB}
## \item{df}{number of parameters}
##' @importFrom stats logLik
##' @export
logLik.glmmTMB <- function(object, ...) {
  if(!is.null(object$sdr)){
    val <- if(object$sdr$pdHess){-object$fit$objective}else{NA}
  }else val <- -object$fit$objective

  nobs <- nobs.glmmTMB(object)
  df <- npar(object)
  structure(val, nobs = nobs, nall = nobs, df = df,
            class = "logLik")
}

##' @importFrom stats nobs
##' @export
nobs.glmmTMB <- function(object, ...) {
    sum(!is.na(object$obj$env$data$yobs))
}

##  TODO: not clear whether the effective number of parameters should be based
##  on p=length(beta) or p=length(c(theta,beta,psi)) ... but
##  this is just to allow things like aods3::gof to work ...
npar <- function(object) {
    sum(!names(object$fit$parfull) %in% c("b", "bzi", "bdisp"))
}

##' @importFrom stats df.residual
##' @method df.residual glmmTMB
##' @export
df.residual.glmmTMB <- function(object, ...) {
  nobs(object) - npar(object)
}


## Covariance matrix of the estimated fixed-effect parameters (beta,
## betazi, betadisp, in TMB's order), conditional on the covariance
## parameters (theta) but marginal over the random effects. For use when the
## full Hessian can't be inverted, typically because it is NaN or singular in
## the theta direction. Family parameters (psi) can be strongly correlated
## with beta (e.g. ordinal thresholds), so they are conditioned on only if
## the matrix including them can't be inverted either.
## 'Q' is the joint precision matrix (with dimnames) for REML fits, where
## beta is integrated out and so is absent from the outer Hessian.
## Returns NULL if no finite, positive definite matrix is available
.fixef_vcov_cond <- function(object, sdr, Q = NULL) {
    cache <- sdr$env
    if (!is.null(cache$fixef_vcov_cond)) return(cache$fixef_vcov_cond$V)
    nms <- if (is.null(Q)) names(sdr$par.fixed) else rownames(Q)
    hess <- if (is.null(Q)) {
        function(keep) .outer_hessian(object$obj, sdr$par.fixed, keep)
    } else {
        function(keep) {
            b <- nms %in% c("b", "bzi", "bdisp")
            Qk <- Q[b | keep, b | keep, drop = FALSE]
            GMRFmarginal(Qk, which(keep[b | keep]))
        }
    }
    V <- NULL
    for (tag in c("^(beta|psi)", if (any(nms == "psi")) "^beta")) {
        keep <- grepl(tag, nms)
        V <- tryCatch({
            H <- as.matrix(hess(keep))
            ## chol() fails for matrices that aren't positive definite, but
            ## not reliably for non-finite ones
            if (all(is.finite(H))) chol2inv(chol((H + t(H))/2))
        }, error = function(e) NULL)
        if (!is.null(V) && all(is.finite(V))) {
            i <- grepl("^beta", nms[keep])
            V <- V[i, i, drop = FALSE]
            break
        }
        V <- NULL
    }
    ## wrapped in a list so that a failure (NULL) is cached too
    if (is.environment(cache)) cache$fixef_vcov_cond <- list(V = V)
    V
}

## Hessian of the (Laplace-approximated) marginal negative log-likelihood for
## a subset of the top-level parameters, with the others fixed
.outer_hessian <- function(obj, par, keep) {
    ee <- obj$env
    ## evaluating fn/gr changes the stored parameter values
    vars <- intersect(c("last.par", "last.par.best", "last.par.ok",
                        "last.par1", "last.par2", "value.best"), ls(ee))
    orig <- mget(vars, envir = ee)
    on.exit(list2env(orig, envir = ee))
    full <- function(p) replace(par, which(keep), p)
    suppressWarnings(
        optimHess(par[keep],
                  fn = function(p) obj$fn(full(p)),
                  gr = function(p) obj$gr(full(p))[keep])
    )
}

##' Calculate Variance-Covariance Matrix for a Fitted glmmTMB model
##'
##' @param object a \dQuote{glmmTMB} fit
##' @param full return a full variance-covariance matrix?
##' @param include_nonest include variables that are mapped \emph{or} dropped due to rank-deficiency? (those fixed via \code{map} or dropped are given variances and covariances of NA; those tied to each other via \code{map} get identical, perfectly correlated rows and columns)
##' @param sandwich use the sandwich estimator for the variance-covariance matrix? (this only works for ML fits, but not for REML fits)
##' @param cluster grouping factor for the sandwich estimator, only used if \code{sandwich==TRUE}.
##' @param \dots ignored, for method compatibility
##' @return By default (\code{full==FALSE}), a list of separate variance-covariance matrices for each model component (conditional, zero-inflation, dispersion).  If \code{full==TRUE}, a single square variance-covariance matrix for \emph{all} top-level model parameters (conditional, dispersion, and variance-covariance parameters)
##' @param fixef_vcov_fallback what to do when the covariance matrix of the fixed-effect parameters contains \code{NA}/\code{NaN} values: see \code{\link{glmmTMBControl}}. The default is the value set in \code{\link{glmmTMBControl}} when the model was fitted (\code{"warning"} for fits that do not store one). Ignored if \code{sandwich==TRUE}.
##' @importFrom TMB MakeADFun sdreport
##' @importFrom stats vcov optimHess
##' @importFrom utils combn
##' @export
vcov.glmmTMB <- function(object, full = FALSE, include_nonest = TRUE, 
                         sandwich = FALSE, cluster = getGroups(object),
                         fixef_vcov_fallback = object$modelInfo$fixef_vcov_fallback,
                         ...) {
  ## NULL (fits that do not store a setting) gives the first choice
  fixef_vcov_fallback <- match.arg(fixef_vcov_fallback,
                                   c("warning", "auto", "none"))
  check_dots(..., .ignore = "complete")
  REML <- isREML(object)
  stopifnot(is.logical(sandwich) && length(sandwich) == 1L)
  if(is.null(sdr <- object$sdr)) {
    warning("Calculating sdreport. Use se=TRUE in glmmTMB to avoid repetitive calculation of sdreport")
    sdr <- sdreport(object$obj, getJointPrecision=REML)
  }
  ## a REML fit with no free fixed effects to integrate out (e.g. y ~ 0, or
  ## any model whose whole 'beta' vector is map-fixed) leaves sdreport()
  ## without a joint precision matrix; such a fit is numerically identical
  ## to the ML fit, so fall through to the ordinary path rather than
  ## setting dimnames on a NULL Q
  if (REML && sandwich) {
    stop("sandwich estimator is not available for REML fits")
  }
  Q <- NULL
  if (REML && !is.null(sdr$jointPrecision)) {
      ## NOTE: This code would also work in non-REML case provided
      ## that jointPrecision is present in the object.
      Q <- sdr$jointPrecision
      if (is.null(rownames(Q))) { ## may be missing??
          dimnames(Q) <- list(names(sdr$par.random), names(sdr$par.random))
      }
      ## keep "beta" here (include_beta = FALSE): the joint precision
      ## carries it under REML, and the fixed-effect rows must survive
      ## the marginalization because they are what vcov() returns
      ## (the keepTag grep below selects the "beta*" columns)
      Qm <- GMRFmarginal(Q, whichNotRandom(rownames(Q)))
      cov.all.parms <- try(solve(as.matrix(Qm)), silent = TRUE)
      if (inherits(cov.all.parms, "try-error")) {
          cov.all.parms <- matrix(NA_real_, nrow = nrow(Qm), ncol = ncol(Qm),
                                  dimnames = dimnames(Qm))
      }
  } else {
      cov.all.parms <- if (sandwich) {
        sandwich(object, full = TRUE, cluster = cluster, rawnames = TRUE)
      } else {
        sdr$cov.fixed
      }
  }
  ## cov.all.parms has only estimated parameters, so NAs for mapped or
  ## rank-deficient coefficients (added below) don't trigger the fallback
  if (!sandwich && fixef_vcov_fallback != "none") {
      is_beta <- grepl("^beta", colnames(cov.all.parms))
      if (anyNA(cov.all.parms[is_beta, is_beta])) {
          V <- .fixef_vcov_cond(object, sdr, Q)
          if (!is.null(V)) {
              cov.all.parms[is_beta, ] <- NA_real_
              cov.all.parms[, is_beta] <- NA_real_
              cov.all.parms[is_beta, is_beta] <- V
          }
          if (fixef_vcov_fallback == "warning") {
              msg <- "covariance matrix of the fixed effects contains NA values; "
              msg <- paste0(msg, if (is.null(V)) {
                  "the fallback computation also failed. See help('diagnose')"
              } else {
                  paste("using a fallback that treats the estimated covariance",
                        "parameters as known, so standard errors may be too small.",
                        "See 'fixef_vcov_fallback' in help('glmmTMBControl'),",
                        "help('diagnose')")
              })
              warning(msg, call. = FALSE)
          }
      }
  }
  keepTag <- if (full) { "."
             } else if (!trivialDisp(object)) { "beta*"
             } else "beta($|[^d])"
  to_keep <- grep(keepTag,colnames(cov.all.parms)) # only keep betas
  covF <- cov.all.parms[to_keep,to_keep,drop=FALSE]

  ## include mapped *and* dropped
  fullNameList <- getParnames(object, full)
  ## only actually estimated
  estNameList <- getParnames(object, full, include_mapped = FALSE, include_dropped = FALSE)

  map <- object$obj$env$map
  parnms <- c("beta","betazi", "betadisp")     ## parameter names
  if (full) {
      ## return a matrix
      nl <- unlist(estNameList)
      fnl <- unlist(fullNameList)
      if (!include_nonest || identical(nl, fnl)) {
          ## work around naming for now ...
          try(colnames(covF) <- rownames(covF) <- unlist(estNameList),
              silent = TRUE)
          res <- covF
          ## end if (!include_nonest)
      } else {
          ## one row per parameter: lift the estimated block as A V A'
          ## (est_lift()), built by position, not by name: a name can
          ## repeat across blocks (a fixed-effect column named like an
          ## internal parameter such as "psi2", or the theta names of a
          ## dispersion-model random effect). Parameters tied via 'map'
          ## get identical rows and columns, as in vcov(full = FALSE);
          ## those fixed via 'map' or dropped for rank deficiency get NA
          A <- est_lift(object, fullNameList)
          if (ncol(A) != nrow(covF)) {
              stop("internal error: ", nrow(covF), " estimated parameters",
                   " but ", ncol(A), " in the map")
          }
          res <- A %*% as.matrix(covF) %*% t(A)
          nonest <- rowSums(A) == 0
          res[nonest, ] <- NA_real_
          res[, nonest] <- NA_real_
          dimnames(res) <- list(fnl, fnl)
      }
      ## end if (full)
  } else {
      ## extract matrix blocks
      ss <- split(seq_along(colnames(covF)), colnames(covF))
      covList <- vector("list",3)
      names(covList) <- names(cNames) ## component names
      parnms <- c("beta","betazi", "betadisp")     ## parameter names

      for (i in seq_along(covList)) {
          nm <- parnms[[i]]
          m <- covF[ss[[nm]],ss[[nm]], drop=FALSE]
          cnm <- names(covList)[[i]]
          xnms <- estNameList[[cnm]]
          ## a dispersion model without fixed-effect parameters (e.g.
          ## dispformula = ~0 + offset(.) or ~0 + (1|g), or a dispformula
          ## for a family without dispersion) has an empty block here,
          ## while getParnames() still returns a placeholder ("disp~")
          if (nrow(m) == 0L) xnms <- character(0)
          fnm <- fullNameList[[cnm]]
          if (!include_nonest ||
              (nrow(m) == length(fnm) && is.null(map[[nm]]))) {
              dimnames(m) <- list(xnms,xnms)
          } else if (nrow(m) == 0L) {
              ## nothing estimated (every coefficient fixed via 'map', or
              ## the placeholder of an empty dispersion model)
              m <- matrix(NA_real_, length(fnm), length(fnm),
                          dimnames = list(fnm, fnm))
          } else {
              ## one row per coefficient: lift the block of estimated
              ## parameters as A V A' (.beta_spaces()). TMB orders the
              ## estimated parameters by factor level of the 'map', which
              ## need not be the order of the coefficients; A also gives
              ## coefficients tied via 'map' identical rows and columns.
              ## Coefficients fixed via 'map' or dropped for rank
              ## deficiency get NA
              sp <- .beta_spaces(object, cnm)
              m <- .lift_vcov_nominal(m, sp)
              fixed <- which(sp$keep)[sp$pinned]
              m[fixed, ] <- NA_real_
              m[, fixed] <- NA_real_
              dimnames(m) <- list(fnm, fnm)
          }
          covList[[i]] <- m
      }
      res <- covList[lengths(covList)>0]
      ##  FIXME: should vcov always return a three-element list
      ## (with NULL values for trivial models)?
      class(res) <- c("vcov.glmmTMB", "matrix")
  }
  return(res)
}

    

##' @method print vcov.glmmTMB
##' @export
print.vcov.glmmTMB <- function(x,...) {
    for (nm in names(x)) {
        cat(cNames[[nm]],":\n",sep="")
        print(x[[nm]])
        cat("\n")
    }
    invisible(x)
}

cat.f <- function(...) cat(..., fill = TRUE)

.prt.call.glmmTMB <- function(call, long = TRUE) {
  pass <- 0
  if (!is.null(cc <- call$formula)){
    cat.f("Formula:         ", deparse(cc))
    rhs <- cc[[2]]
    if (!is.null(rhs)) {
        pass<-nchar(deparse(rhs))
    }
  }
  if(!identical(cc <- deparse(call$ziformula),"~0"))
    cat.f("Zero inflation:  ",rep(' ',pass+2), cc, sep='')
  if(!identical(cc <- deparse(call$dispformula),"~1"))
    cat.f("Dispersion:      ",rep(' ',pass+2), cc, sep='')
  if (!is.null(cc <- call$data))
    cat.f("Data:", deparse(cc))
  if (!is.null(cc <- call$weights))
    cat.f("Weights:", deparse(cc))
  if (!is.null(cc <- call$offset))
    cat.f(" Offset:", deparse(cc))
#  if (long && length(cc <- call$control) &&
#      !identical((dc <- deparse(cc)), "lmerControl()"))
    ## && !identical(eval(cc), lmerControl()))
#    cat.f("Control:", dc)
#  if (!is.null(cc <- call$subset))
#    cat.f(" Subset:", deparse(cc))
}


### FIXME: attempted refactoring ...
cat.f2 <- function(call,component,label,lwid,fwid=NULL,cind=NULL) {
    if (!is.null(cc <- call[[component]])) {
        if (!is.null(cind)) {
            ## try to extract component (of formula)
            if (!is.null(ccc <- cc[[cind]]))
                cc <- ccc
        }
        f1 <- format(paste0(label,":"),width=lwid,justify="right")
        f2 <- deparse(cc)
        if (!is.null(fwid)) {
            f2 <- format(f2,width=fwid,justify="right")
        }
        cat(f1,f2,fill=TRUE)
    }
}

## reworked version
.prt.call.glmmTMB2 <- function(call, long = TRUE) {
  labs <- c("Formula","Zero inflation","Dispersion","Data",
            "Weights","Offset","Control","Subset")
  components <- c("formula","ziformula","dispformula",
                  "data","weights","offset","control","subset")

  lwid1 <- max(nchar(labs[1:3]))+2
  for (i in 1:3) {
      cat.f2(call,components[i],labs[i],lwid1,cind=2)
  }
  lwid2 <- max(nchar(labs[-(1:3)]))+1
  for (i in 4:6) {
      cat.f2(call,components[i],labs[i],lwid2)
  }
  if (long && length(cc <- call$control) &&
      (deparse(cc) != "lmerControl()"))
      cat.f2(call,"Control","control",lwid2)
  cat.f2(call,"Subset","subset",lwid2)
}

## following https://github.com/glmmTMB/glmmTMB/issues/134#issuecomment-160805926
## don't use ##' until we're ready to generate a man page
## @param ff name of family (character)
## @param s dispersion (results of sigma(x) for original object
printDispersion <- function(ff,s) {
    ## dispersion
    if (usesDispersion(ff)) {
        if (ff %in% .classicDispersionFamilies) {
            dname <- "Dispersion estimate"
            sname <- "sigma^2"
            sval <- s^2
        } else {
            dname <- "Dispersion parameter"
            sname <- ""
            sval <- s
        }
        cat(sprintf("\n%s for %s family (%s): %s",
                    dname,ff,sname,
                    formatC(sval,digits=3)),"\n")
    }
    NULL
}

## 0/1 matrix A (n x number of estimated parameters) for a parameter
## vector of length n under the 'map' factor 'map' (NULL: no map), with
## x = A x_est + (fixed values). TMB orders the estimated parameters by
## factor level of the map, so tied elements share a column and fixed
## (NA) elements get a zero row; with no map A is the identity
.map_A <- function(map, n = length(map)) {
    idx <- if (is.null(map)) seq_len(n) else as.integer(map)
    lev <- sort(unique(idx[!is.na(idx)]))
    A <- matrix(0, nrow = n, ncol = length(lev))
    A[cbind(which(!is.na(idx)), match(idx[!is.na(idx)], lev))] <- 1
    A
}

## ---- coefficient spaces --------------------------------------------------
## A fixed-effect component's coefficients live in three nested spaces:
## nominal (one per model-matrix column: fixef(), vcov(include_nonest =
## TRUE), the ddf vectors), X-space (columns of getME(., "X"), i.e. minus
## the columns dropped for rank deficiency: what emmeans and car::Anova
## work with) and estimated (after 'map': tied coefficients are one
## parameter, fixed ones none: vcov(include_nonest = FALSE), the
## Kenward-Roger matrices, the Satterthwaite Jacobians). 'keep' selects
## X-space within nominal; the 0/1 matrix 'A' (ncol(X) x n_est) satisfies
## beta_X = A beta_est + (fixed values), so a contrast c becomes t(A) c and
## a covariance matrix V_est becomes A V_est A'. The map is read from
## obj$env$map rather than modelInfo$map because the ordinal family maps
## its intercept internally without a user-supplied map.
.beta_spaces <- function(object, component = "cond") {
    map_nm <- switch(component, cond = "beta", zi = "betazi", disp = "betadisp")
    X_nm <- switch(component, cond = "X", zi = "Xzi", disp = "Xdisp")
    bhat <- fixef(object)[[component]]
    X <- getME(object, X_nm)
    p_nom <- length(bhat)
    keep <- rep(TRUE, p_nom)
    dropped <- attr(X, "col.dropped")
    ## (fixef() ignores col.dropped for sparse X; mirror that)
    if (!is.null(dropped) && !inherits(X, "sparseMatrix")) keep[dropped] <- FALSE
    p_X <- sum(keep)
    A <- .map_A(object$obj$env$map[[map_nm]], p_X)
    list(p_nom = p_nom, p_X = p_X, p_est = ncol(A),
         names_nom = names(bhat), names_X = names(bhat)[keep],
         keep = keep, A = A, pinned = rowSums(A) == 0,
         ## anything to do beyond the rank-deficiency bookkeeping? (a map
         ## that only permutes the parameters still reorders them)
         mapped = ncol(A) < p_X || any(diag(A) != 1))
}

## names of the estimated parameters, in the order TMB uses for them
## (bread(), estfun()): getParnames() with include_mapped = FALSE and
## include_dropped = FALSE, which lists a mapped block by map level and
## names parameters tied via 'map' after the first element they map; with
## full = FALSE only the conditional fixed effects. A fixed-effect block
## with nothing estimated has no names (getParnames() gives the
## placeholder "disp~" for a dispformula without fixed effects)
.est_parnames <- function(object, full = TRUE) {
    nl <- getParnames(object, full = TRUE, include_mapped = FALSE,
                      include_dropped = FALSE)
    for (cmp in c("cond", "zi", "disp")) {
        if (.beta_spaces(object, cmp)$p_est == 0L) nl[[cmp]] <- character(0)
    }
    if (full) unlist(nl, use.names = FALSE) else nl[["cond"]]
}

## A %*% V_est %*% t(A): lift an estimated-space covariance matrix to the
## X-space. Tied coefficients get identical (perfectly correlated)
## rows/columns, map-fixed coefficients zero variance (they are known
## constants); with no 'map' this is the identity
.lift_vcov_X <- function(V, sp) {
    V <- as.matrix(V)
    if (sp$mapped) V <- sp$A %*% V %*% t(sp$A)
    dimnames(V) <- list(sp$names_X, sp$names_X)
    V
}

## ... and further to the nominal space, with NA rows/columns for
## coefficients dropped for rank deficiency (not estimable), matching
## vcov(include_nonest = TRUE)
.lift_vcov_nominal <- function(V, sp) {
    Vn <- matrix(NA_real_, sp$p_nom, sp$p_nom,
                 dimnames = list(sp$names_nom, sp$names_nom))
    Vn[sp$keep, sp$keep] <- .lift_vcov_X(V, sp)
    Vn
}

## Bring a fixed-effect covariance matrix into line with the coefficient
## vector for downstream consumers (emmeans, car::Anova, ...) when
## coefficients were tied or fixed via 'map' (internally, e.g. the ordinal
## family intercept, or by the user). A reduced matrix (vcov(include_nonest
## = FALSE)) is lifted to the X-space via .lift_vcov_X(); in a full-size
## (nominal) matrix the NA rows/columns of map-fixed coefficients are
## replaced by zeros (known constants, zero sampling variance) so they do
## not propagate through linear-hypothesis algebra. No-op when no
## coefficients are mapped. 'reduced' says which of the two V is; by
## default it is guessed from the size, which cannot tell them apart for
## a 'map' that only permutes the coefficients, so a caller with a nominal
## matrix passes reduced = FALSE
pad_mapped_vcov <- function(object, V, component = "cond", reduced = NULL) {
    map_nm <- switch(component, cond = "beta", zi = "betazi", disp = "betadisp")
    if (is.null(dim(V)) || is.null(object$obj$env$map[[map_nm]])) return(V)
    sp <- .beta_spaces(object, component)
    if (!sp$mapped) return(V)
    if (is.null(reduced)) reduced <- nrow(V) == sp$p_est
    if (reduced) return(.lift_vcov_X(V, sp))
    if (nrow(V) == sp$p_nom) {
        fixed <- which(sp$keep)[sp$pinned]
        V[fixed, ] <- 0
        V[, fixed] <- 0
    }
    V
}

#' Retrieve family-specific parameters
#'
#' Most conditional distributions have only parameters governing their location
#' (retrieved via \code{predict}) and scale (\code{sigma}). A few (e.g. Tweedie, Student t, ordered beta)
#' are characterized by one or more additional parameters.
#' @param object glmmTMB object
#' @return a named numeric vector
#' @details For \code{nbinom12}, returns the positive quadratic dispersion
#' parameter \eqn{\psi}{psi} in \eqn{V = \mu(1 + \phi + \mu/\psi)}.
#' @export
family_params <- function(object) {
    ff <- object$modelInfo$family$family
    tf <- get_pars(object)
    tf <- unname(split(tf, names(tf))[["psi"]])
    switch(ff,
           tweedie = c("Tweedie power" = plogis(tf) + 1),
           t = c("Student-t df" = exp(tf)),
           ordbeta = setNames(plogis(tf), c("lower cutoff", "upper cutoff")),
           skewnormal = c("Skewnormal shape" = tf),
           nbinom12 = c("NB12 quadratic dispersion" = exp(tf)),
           ordinal = {
               ## thresholds from softmax-parameterized psi:
               ## theta_j = qlogis(cumsum(softmax(c(psi, 0)))_j)
               ##         = logsumexp(psi[1..j]) - logsumexp(c(psi[-(1..j)], 0))
               ## (prefix/suffix form is exact even when one weight dominates)
               lse <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }
               theta <- vapply(seq_along(tf), function(j)
                   lse(tf[seq_len(j)]) - lse(c(tf[-seq_len(j)], 0)),
                   numeric(1))
               lv <- object$modelInfo$ord_levels
               setNames(theta, paste(lv[-length(lv)], lv[-1], sep = "|"))
           },
           numeric(0)
           )
}

## ordinal family: Jacobian of the thresholds with respect to the
## internal (softmax) parameters psi. The thresholds are a joint
## function of *all* psi elements,
## theta_j = qlogis(cumsum(softmax(c(psi, 0)))_j), so univariate
## transformation of the psi-scale variances does not apply; use the
## analytic Jacobian
## J[j, m] = s[m] * ((m <= j) - C_j) / (C_j * (1 - C_j)),
## where s = softmax(c(psi, 0)) and C_j = cumsum(s)[j].
## Returns the (K-1) x (K-1) matrix J = d theta / d psi, used to
## delta-method the psi block of vcov(., full = TRUE) onto the
## threshold scale (ordinal_thresholds(), emm_basis.glmmTMB())
ordinal_threshold_jacobian <- function(object) {
    pars <- get_pars(object)
    tf <- unname(pars[names(pars) == "psi"])
    w <- exp(c(tf, 0) - max(tf, 0))
    s <- w / sum(w)
    Cj <- cumsum(s)[seq_along(tf)]
    outer(seq_along(tf), seq_along(tf),
          function(j, m) s[m] * ((m <= j) - Cj[j]) /
                         (Cj[j] * (1 - Cj[j])))
}

## ordinal family: thresholds and their delta-method standard errors
## (see ordinal_threshold_jacobian() for the transformation)
ordinal_thresholds <- function(object) {
    fp <- family_params(object)
    J <- ordinal_threshold_jacobian(object)
    Vpsi <- ordinal_psi_vcov(object)
    se <- sqrt(diag(J %*% Vpsi %*% t(J)))
    cbind("Estimate" = fp, "Std. Error" = se)
}

## ordinal family: covariance matrix of the internal psi parameters.
## The covariance of the estimated psi parameters (the psi block of
## vcov(., full = TRUE, include_nonest = FALSE), taken by position with
## psi_block_pos()) is lifted to all K-1 elements as A V A' (.map_A()):
## elements tied via a user 'map' get identical rows and columns, and
## fixed elements, which are known constants, get zero rows and columns;
## with every element fixed the thresholds get standard error 0
ordinal_psi_vcov <- function(object) {
    vi <- psi_block_pos(object, include_nonest = FALSE)
    V <- as.matrix(vcov(object, full = TRUE, include_nonest = FALSE,
                        fixef_vcov_fallback = "none"))[vi, vi, drop = FALSE]
    k <- length(object$modelInfo$ord_levels) - 1L
    A <- .map_A(object$obj$env$map[["psi"]], k)
    V <- A %*% V %*% t(A)
    dimnames(V) <- list(paste0("psi", seq_len(k)), paste0("psi", seq_len(k)))
    V
}

## obsolete
.tweedie_power <- function(object) {
    warning(".tweedie_power is deprecated in favor of family_params()")
    unname(plogis(get_pars(object)["psi"]) + 1)
}

## Print family specific parameters
## @param object glmmTMB output
#' @importFrom stats plogis qlogis
printFamily <- function(object) {
    val <- family_params(object)
    if (object$modelInfo$family$family == "ordinal") {
        cat("\nThreshold coefficients:",
            paste(names(val), formatC(val, digits = 3), sep = " = ",
                  collapse = ", "), "\n")
    } else if (object$modelInfo$family$family == "ordbeta") {
        cat("\nOrdered beta cutoffs:\n",
            paste(names(val), formatC(val, digits = 3), sep = " = ",
                  collapse = "\n"), "\n", sep = "")
    } else if (length(val) > 0) {
        cat(sprintf("\n%s estimate: %s",
                    names(val)[1],
                    paste(formatC(val, digits=3),
                          collapse = ", ")), "\n")
    }
    invisible(NULL)
}

##' @importFrom lme4 .prt.aictab
##' @method print glmmTMB
##' @export
print.glmmTMB <-
    function(x, digits = max(3, getOption("digits") - 3),
             correlation = NULL, symbolic.cor = FALSE,
             signif.stars = getOption("show.signif.stars"),
             longCall = TRUE, ranef.comp = "Std.Dev.", ...)
{
  ## Type Of Model fit --- REML? ---['class']  & Family & Call
  .prt.call.glmmTMB(x$call, long=longCall)
  ## the 'digits' argument should have an action here
  aictab <- llikAIC(x)$AICtab
  .prt.aictab(aictab, digits=digits+1)
  ## varcorr
  if (!all(sapply(vc <- VarCorr(x),is.null))) {
      cat("Random-effects (co)variances:\n")
      print(VarCorr(x), digits=digits, comp = ranef.comp)
  }
  ## ngroups
  gvec <- list(obs=sprintf("\nNumber of obs: %d",nobs(x)))
  ng <- ngrps.glmmTMB(x)
  for (i in seq_along(ng)) {
      if (length(ng[[i]])>0) {
          nm <- names(ng)[i]
          gvec[[nm]] <- paste0(cNames[nm],": ",
                      paste(paste(names(ng[[i]]), ng[[i]], sep=", "), collapse="; "))
      }
  }
  cat(do.call(paste,c(gvec,list(sep=" / "))),fill=TRUE)

  if(trivialDisp(x)) {# if trivial print here, else below(~x) or none(~0)
    printDispersion(x$modelInfo$family$family,sigma(x))
  }
  ## Family specific parameters
  printFamily(x)
  ## Fixed effects:
  if(length(cf <- fixef(x)) > 0) {
    cat("\nFixed Effects:\n")
    print(cf, ...)
  } else
      cat("No fixed effect coefficients\n")

  if (!is.null(x$modelInfo$priors)) {
      cat("\nPriors: ")
      print(x$modelInfo$priors, compact = TRUE)
      cat("\n")
  }
  invisible(x)
}

##' @export
model.frame.glmmTMB <- function(formula, ...) {
    formula$frame
}

##' Compute residuals for a glmmTMB object
##'
##' @param object a \dQuote{glmmTMB} object
##' @param type (character) residual type
##' @param \dots for method compatibility (unused arguments will throw an error)
##' @inheritParams predict.glmmTMB
##' @importFrom stats fitted model.response residuals
##' @details
##' \itemize{
##' \item Residuals are based on predictions of type \code{"response"},
##' which equal the conditional mean \code{mu} without zero inflation and
##' \code{mu * (1 - p)} with zero inflation, where \code{p} is the probability
##' of an extra zero. For \code{ordbeta}, \code{mu} is the mean of the full
##' ordered-beta distribution, including zeros and ones.
##' \item Computing deviance residuals depends on the implementation of the \code{dev.resids}
##' function from the object's \code{family} component; at present this returns \code{NA} for most
##' "exotic" families (i.e. deviance residuals are currently only
##' implemented for families built into base R plus \code{nbinom1}, \code{nbinom2}). Deviance residuals are based on the conditional distributions only, i.e. ignoring zero-inflation components.
##' \item Deviance is computed as the sum of squared deviance residuals, so is available only
##' for the families listed in the bullet point above. See \link[lme4]{deviance.merMod} for more
##' details on the definition of the deviance for GLMMs.
##' \item for distributions in the exponential dispersion family (Gaussian, Poisson, binomial, Gamma), for models with a fixed dispersion parameter (Poisson, binomial) or constant \code{dispformula} component, reported Pearson residuals are only scaled by a factor proportional to the residual standard deviation (for compatibility with base R); divide these values by \code{sigma(fitted_model)} to get raw residuals scaled by the standard deviation. For all other distributions/models, Pearson residuals are scaled by the residual standard deviation.
##' }
##' @export
residuals.glmmTMB <- function(object, type=c("response", "pearson", "working", "deviance", "dunn-smyth"), re.form = NULL, ...) {
    check_dots(...)
    pop_pred <- mk_pop_pred(re.form)
    type <- match.arg(type)
    na.act <- attr(object$frame,"na.action")
    mr <- napredict(na.act, model.response(object$frame))
    mu <- predict(object, re.form = re.form, fast = !pop_pred, type = "response")
    ## the model frame is never padded, unlike mr (na.exclude)
    wts <- napredict(na.act, model.weights(model.frame(object)))
    if (is.null(wts)) wts <- rep(1, length(mr))
    ## binomial model specified as (success,failure)
    if (!is.null(dim(mr))) {
        wts <- mr[,1]+mr[,2]
        mr <- mr[,1]/wts
    } else if (is.factor(mr)) {
        if (family(object)$family == "ordinal") {
            ## ordinal: residuals are computed on the category-index scale
            nn <- names(mr)
            mr <- as.numeric(mr)
            names(mr) <- nn
        } else {
            ## ?binomial:
            ## "‘success’ is interpreted as the factor not having the first level"
            nn <- names(mr)
            mr <- as.numeric(as.numeric(mr)>1)
            names(mr) <- nn  ## restore stripped names
        }
    }
    r <- mr - mu
    fam <- family(object)
    if (type == "working" && fam$family == "ordinal") {
        ## r is on the category-index scale and mu.eta() of the link is
        ## not the derivative of E[Y] for a cumulative-link model
        stop("working residuals are not defined for the ordinal family; ",
             "use type = \"response\" or type = \"dunn-smyth\"")
    }
    res <- switch(type,
           response=r,
           working = {
               mu.eta <- fam$mu.eta
                if (fam$family == "ordbeta") {
                    ## Working residual = (y-M) divided by the slope of M.
                    ## Differentiate M = p1 + pc * interior at fixed cutoffs.
                    ## pc' = p0*(1-p0) - p1*(1-p1). Collect both gate slopes, then add pc*interior'.
                    p <- predict(object, type = "link", re.form = re.form,
                                 fast = !pop_pred)
                    cutpoints <- getParList(object)$psi
                    interior <- fam$linkinv(p)
                    p0 <- plogis(cutpoints[1] - p)
                    p1 <- plogis(p - cutpoints[2])
                    pc <- plogis(p - cutpoints[1]) - p1
                    derivative <- p1 * (1 - p1) * (1 - interior) +
                        p0 * (1 - p0) * interior + pc * mu.eta(p)
                    if (!noZI(object)) {
                        derivative <- derivative * (1 - predict(
                            object, type = "zprob", re.form = re.form))
                    }
                    r/derivative
                } else {
                    p <- predict(object, type = "link", fast = TRUE)
                    r/mu.eta(p)
                }
           },
           "dunn-smyth" = {
               if (fam$family == "ordinal") {
                   ## discrete PIT residuals from the cumulative-link CDF:
                   ## P(Y <= j) = linkinv(theta_j - eta)
                   eta <- predict(object, re.form = re.form,
                                  fast = !pop_pred, type = "link")
                   theta <- unname(family_params(object))
                   K <- length(theta) + 1L
                   cump <- function(j) {
                       ifelse(j <= 0, 0,
                       ifelse(j >= K, 1,
                              fam$linkinv(theta[pmin(pmax(j, 1), K - 1L)] - eta)))
                   }
                   pit_norm_resids(cump(mr - 1), cump(mr))
               } else {
                   phi <- predict(object, type = "disp")
                   zprob <- 0
                   if (!noZI(object) && fam$family != "gaussian") {
                       ## the CDF needs the conditional mean, not mu * (1 - zprob)
                       mu <- predict(object, type = "conditional", re.form = re.form)
                       zprob <- predict(object, type = "zprob", re.form = re.form)
                   }
                   ## wts holds the number of trials for binomial-type responses
                   ## (cbind two-column or proportion-plus-weights specifications)
                   dunnsmyth_resids(mr, mu, fam$fam, phi = phi, size = wts,
                                    zprob = zprob)
               }
           },
           deviance = {
               if (is.null(dr <- fam$dev.resids)) {
                   warning(
                       warningCondition(paste0("deviance residuals undefined for family ",
                                              sQuote(fam$family),": returning NA"),
                                        class = c("dev_resids_undefined", "glmmTMB_warn")))
                   return(rep(NA_real_, length(r)))
               }
               d.res <- sqrt(pmax(dr(mr, mu, wts), 0))
               ifelse(mr < mu, -d.res, d.res)
           },
           pearson = {
             ## for classical GLM families, and in base R,
             ## the family$variance() function returns the *scaled* variance (i.e., the
             ## component of the variance that is purely a function of the mean)
             ## this is the case if formals(v) is just "mu"
             mu <- predict(object, type = "conditional", re.form = re.form)
             theta <- predict(object, type = "disp", re.form = re.form)
             if (!noZI(object)) {
               zprob <- predict(object, type = "zprob", re.form = re.form)
             }
             if (is.null(fam$variance)) {
               stop("variance function undefined for family ",
                    sQuote(fam$family),"; cannot compute",
                    " Pearson residuals")
             }
             ## variance functions of truncated families take the mean of
             ##  the untruncated distribution, not the (truncated) conditional mean
             vmu <- if (grepl("^truncated", fam$family)) {
                      fam$linkinv(predict(object, type = "link", re.form = re.form))
                    } else mu
             ## wts holds the number of trials for binomial-type responses
             vv <- full_variance(fam, vmu, phi = theta,
                                 shape = family_params(object), size = wts,
                                 cutpoints = getParList(object)$psi,
                                 eta = predict(object, type = "link", re.form = re.form))
             if (!noZI(object)) {
               ## if Y = [X * B], B ~ Bernoulli(1 - zprob), then:
               ##   Var[Y] = Var[X] * E[B^2] + E[X]^2 * Var[B]
               ##          = Var[X] * E[B] + E[X]^2 * Var[B]
               ##          = Var[X] * (1 - zprob) + E[X]^2 * zprob * (1 - zprob)
                if (fam$family == "ordbeta") {
                  ## Use M = p1 + pc*mu for observations from the non-extra-zero group.
                  ## The Bernoulli mixture below weights its variance by 1-zprob and adds between-group variance.
                  eta <- predict(object, type = "link", re.form = re.form)
                  cutpoints <- getParList(object)$psi
                  p1 <- plogis(eta - cutpoints[2])
                  pc <- plogis(eta - cutpoints[1]) - p1
                  mu <- p1 + pc * mu
                }
               vv <- vv * (1 - zprob) + mu^2 * zprob * (1 - zprob)
             } ## noZI
             if (pearson_unscaled(object)) {
               ## handle convention that Pearson residuals (in base-R lm()/glm())
               ## are NOT scaled by the overall dispersion factor;
               ## applied to the complete variance (after zero-inflation)
               vv <- vv/(sigma(object)^2)
             }
             r <- r/sqrt(vv)
             if (!is.null(wts)) {
               r <- r * sqrt(wts)
             }
             r
           } ## end pearson
           ) ## end switch
    return(res)
}

## Helper to get CI of simple *univariate monotone* parameter
## function, i.e. a function of 'fit$par' and/or 'fit$parfull'.
## Examples: 'sigma.glmmTMB' and some parts of 'VarCorr.glmmTMB'.

## NOT roxygen (##') comments, as we don't want to trigger Rd file creation
## @param object fitted model
## @param f function
## @param reduce
## @param name.prepend
## @param estimate

##' @importFrom stats qchisq
.CI_univariate_monotone <- function(object,
                                    f,
                                    reduce=NULL,
                                    level=0.95,
                                    name.prepend=NULL,
                                    estimate = TRUE) {
    x <- object
    par <- x$fit$par
    i <- seq_along(x$fit$parfull) ## Pointers into long par vector
    r <- x$obj$env$random
    if(!is.null(r)) i <- i[-r]    ## Pointers into short par subset
    sdr <- x$sdr
    sdpar <- summary(sdr, "fixed")[,2]
    q <- sqrt(qchisq(level, df=1))
    ans <- list()
    x$fit$parfull[i] <- x$fit$par <- par - q * sdpar
    ans$lower <- f(x)
    x$fit$parfull[i] <- x$fit$par <- par + q * sdpar
    ans$upper <- f(x)
    if (estimate) {
        ans$Estimate <- f(object)
    }
    if(is.null(reduce)) reduce <- function(x) x
    ans <- lapply(ans, reduce)
    nm <- names(ans)
    tmp <- cbind(ans$lower, ans$upper)
    if (is.null(tmp) || nrow(tmp) == 0L) return (NULL)
    sort2 <- function(x) if(any(is.na(x))) x*NA else sort(x)
    ans <- cbind( t( apply(tmp, 1, sort2) ) , ans$Estimate )
    colnames(ans) <- nm
    if (!is.null(name.prepend))
        name.prepend <- rep(name.prepend, length.out = nrow(ans))
    rownames(ans) <- paste(name.prepend,
                           rownames(ans), sep="")
    ans
}

## copied from 'stats'; renamed to avoid false-positive check as
## an 'apparent method'
format_perc <- function (probs, digits) {
    paste(format(100 * probs, trim = TRUE, scientific = FALSE, digits = digits),
    "%")
}

##' Calculate confidence intervals
##'
##' @details
##' Available methods are
##' \describe{
##' \item{"wald"}{These intervals are based on the standard errors
##' calculated for parameters on the scale
##' of their internal parameterization depending on the family. Derived
##' quantities such as standard deviation parameters and dispersion
##' parameters are back-transformed. It follows that confidence
##' intervals for these derived quantities are typically asymmetric.}
##' \item{"profile"}{This method computes a likelihood profile
##' for the specified parameter(s) using \code{profile.glmmTMB};
##' fits a spline function to each half of the profile; and
##' inverts the function to find the specified confidence interval.}
##' \item{"uniroot"}{This method uses the \code{\link{uniroot}}
##' function to find critical values of one-dimensional profile
##' functions for each specified parameter.}
##' }
##' At present, "wald" returns confidence intervals for variance
##' parameters on the standard deviation/correlation scale, while
##' "profile" and "uniroot" report them on the underlying ("theta")
##' scale: for each random effect, the first set of parameter values
##' are standard deviations on the log scale, while remaining parameters
##' represent correlations on the scaled Cholesky scale. For a random
##' effects model with two elements (such as a random-slopes model,
##' or a random effect of factor with two levels), there is a single
##' correlation parameter \eqn{\theta}{theta}; the correlation is
##' equal to \eqn{\rho = \theta/\sqrt{1+\theta^2}}{rho = theta/sqrt{1+theta^2}}.
##' For random-effects terms with more than two elements, the mapping
##' is more complicated: see https://github.com/glmmTMB/glmmTMB/blob/master/misc/glmmTMB_corcalcs.ipynb
##'
##' For the \code{ordinal} family, "wald" reports the thresholds on the
##' threshold scale (rows labelled by the adjacent response levels,
##' e.g. \code{Low|Medium}), with delta-method standard errors; the
##' thresholds have Wald intervals only. "profile" and "uniroot" report
##' the internal threshold parameters (\code{psi1}, \code{psi2}, ...,
##' the softmax parameterization described in \code{\link{ordinal}}),
##' as does \code{\link{profile.glmmTMB}}.
##'
##' @importFrom stats qnorm confint
##' @export
##' @param object \code{glmmTMB} fitted object.
##' @param parm which parameters to profile, specified
#' \itemize{
#' \item by index (position) [\emph{after} component selection for \code{confint}, if any]
#' \item by name (matching the row/column names of \code{vcov(object,full=TRUE)});
#'   for the \code{ordinal} family a threshold label (e.g. \code{"Low|Medium"})
#'   selects the threshold for Wald intervals and the internal \code{psi}
#'   parameter it is derived from for profile and uniroot intervals; in
#'   Wald intervals \code{"psi_"} and the names of estimated \code{psi}
#'   elements also select the corresponding thresholds
#' \item as \code{"theta_"} (random-effects variance-covariance parameters), \code{"beta_"} (conditional and zero-inflation parameters), or \code{"disp_"} or \code{"sigma"} (dispersion parameters)
#' }
#'  Parameter indexing by number may give unusual results when
#'  some parameters have been fixed using the \code{map} argument:
#'  please report surprises to the package maintainers.
##' @param level Confidence level.
##' @param method 'wald', 'profile', or 'uniroot': see Details
##' function)
##' @param component Which of the three components 'cond', 'zi' or
##'     'other' to select. Default is to select 'all'.
##' @param estimate (logical) add a third column with estimate ?
##' @param parallel method (if any) for parallel computation
##' @param ncpus number of CPUs/cores to use for parallel computation
##' @param cl cluster to use for parallel computation
##' @param full CIs for all parameters (including dispersion) ?
##' @param include_nonest include dummy rows for non-estimated (mapped, rank-deficient) parameters?
##' @param ... arguments may be passed to \code{\link{profile.glmmTMB}} (and possibly from there to \code{\link[TMB]{tmbprofile}}) or
##' \code{\link[TMB]{tmbroot}}
##' @examples
##' data(sleepstudy, package="lme4")
##' model <- glmmTMB(Reaction ~ Days + (1|Subject), sleepstudy)
##' model2 <- glmmTMB(Reaction ~ Days + (1|Subject), sleepstudy,
##'     dispformula= ~I(Days>8))
##' confint(model)  ## Wald/delta-method CIs
##' confint(model,parm="theta_")  ## Wald/delta-method CIs
##' confint(model,parm=1,method="profile")
confint.glmmTMB <- function (object, parm = NULL, level = 0.95,
                             method=c("wald",
                                      "Wald",
                                      "profile",
                                      "uniroot"),
                             component = c("all", "cond", "zi", "other"),
                             estimate = TRUE,
                             include_nonest = FALSE,
                             parallel = c("no", "multicore", "snow"),
                             ncpus = getOption("profile.ncpus", 1L),
                             cl = NULL,
                             full = FALSE,
                             ...) {
    
    method <- tolower(match.arg(method))
    if (method=="wald") {
        dots <- list(...)
        if (length(dots)>0) {
            if (is.null(names(dots))) {
                warning("extra (unnamed) arguments ignored")
            } else {
                warning(paste("extra arguments ignored: ",
                              paste(names(dots),collapse=", ")))
            }
        }
    }
    components <- match.arg(component, several.ok = TRUE)
    components.has <- function(x)
        any(match(c(x, "all"), components, nomatch=0L)) > 0L

    ## expand CI matrix to include mapped parameters
    expand_ci_with_mapped <- function(ci, parm0) {
        parm_all <- getParms(parm0, object, full, include_nonest = TRUE)
        pn <- unlist(getParnames(object, full))[parm_all]
        ci_full <- matrix(NA_real_, ncol = 2, nrow = length(parm_all),
                          dimnames = list(pn, colnames(ci)))
        ci_full[rownames(ci), ] <- ci
        return(ci_full)
    }
    
    a <- (1 - level)/2
    a <- c(a, 1 - a)
    pct <- format_perc(a, 3)
    fac <- qnorm(a)
    estimate <- as.logical(estimate)
    ci <- matrix(NA, nrow=0, ncol=2 + estimate,
                 dimnames=list(NULL,
                               if (!estimate) pct else c(pct, "Estimate")))

    ord_sel <- NULL
    if (!is.null(parm) || method != "wald") {
        parm0 <- parm
        if (method == "wald" && is.character(parm) &&
            object$modelInfo$family$family == "ordinal") {
            ## ordinal thresholds are derived from psi and keep their Wald
            ## rows when a user 'map' fixes psi, so a threshold label (and
            ## "psi_", all of them) selects its row by name below; each
            ## other element, a name or a keyword such as "theta_", gives
            ## all its vcov(full = TRUE) positions via getParms()
            thr <- names(family_params(object))
            ord_sel <- lapply(parm, function(p) {
                if (identical(p, "psi_")) thr
                else if (p %in% thr) p
                else getParms(p, object, full, include_nonest = include_nonest)
            })
        } else {
            parm <- getParms(parm, object, full, include_nonest = include_nonest)
        }
    }

    ## uniroot and profile intervals: put the positions of the estimated
    ## parameters (getParms(), in the order TMB estimates them) in
    ## coefficient order, as for the Wald rows; a numeric 'parm' and
    ## several names keep the order given
    coef_order <- function(p) {
        if (!is.null(parm0) && !(is.character(parm0) && length(parm0) == 1L)) {
            return(p)
        }
        ep <- est_positions(object, getParnames(object, full = TRUE))
        p[order(ep[p])]
    }

    wald_comp <- function(component) {
        vv <- vcov(object, include_nonest = include_nonest)[[component]]
        cf <- fixef(object)[[component]]
        ## strip tag (only really necessary for zi~, d~)
        tag <- if (component=="disp") "disp" else component
        nn <- gsub(paste0(tag,"~"),"",colnames(vv))
        ## vcov only includes estimated (not mapped/fixed)
        ##  fixed-effect parameters
        cf <- cf[nn]
        ss <- diag(vv)
        ## using [[-extraction; need to add component name explicitly
        ci.tmp <- NULL
        if (length(cf)>0) {
            names(cf) <- names(ss) <-
                paste(component, names(cf), sep=".")
            ses <- sqrt(ss)
            ci.tmp <- cf + ses %o% fac
            if (estimate) ci.tmp <- cbind(ci.tmp, cf)
        }
        return(ci.tmp)
    }

    wald_ci_comp <- function(component) {
        ## VarCorr -> stddev
        cfun <- function(x) {
            ss <- attr(x, "stddev")
            names(ss) <- paste(component, "Std.Dev", names(ss),sep=".")
            cc <- attr(x, "correlation")
            if (length(cc)>1) {
                nn <- outer(colnames(cc), rownames(cc), paste, sep=".")
                cc <- cc[lower.tri(cc)]
                nn <- paste(component, "Cor", nn[lower.tri(nn)], sep=".")
                names(cc) <- nn
                ss <- c(ss,cc)
            }
            return(ss)
        }
        reduce <- function(VC) {
            L <- lapply(VC[[component]], cfun)
            L2 <- Map(function(x, n) setNames(x, paste(names(x), n, sep = "|")),
                      L, names(L))
            return(unlist(unname(L2)))
        }
        ci.sd <- .CI_univariate_monotone(object,
                                         VarCorr,
                                         reduce = reduce,
                                         level = level,
                                         estimate = estimate)
        
        ## would consider excluding mapped parameters here
        ## (works automatically for fixed effects via vcov)
        ## but tough because of theta <-> sd/corr mapping;
        ## instead, eliminate rows below where lowerCI==upperCI
        return(ci.sd)
    }

    if (method=="wald") {
        map <- object$modelInfo$map
        thr_names <- character(0)
        for (component in c("cond", "zi") ) {
            if (components.has(component) &&
                length(fixef(object)[[component]])>0) {
                ## variance and estimates
                ci <- rbind(ci, wald_comp(component))
            }
        } ## cond and zi components
        if (components.has("other")) {
            ## sigma
            component <- "disp"
            ff <- object$modelInfo$family$family
            if (usesDispersion(ff)) {
                if (!trivialDisp(object) &&
                    length(fixef(object)[[component]])>0) {
                    ci <- rbind(ci, wald_comp(component))
                } else {
                    ci.sigma <- .CI_univariate_monotone(object,
                                                    sigma,
                                                    reduce = NULL,
                                                    level=level,
                                                    name.prepend="sigma",
                                                    estimate = estimate)
                    ci <- rbind(ci, ci.sigma)
                }
            }
            ## shape parameters
            fp <- family_params(object)
            if (length(fp)>0) {
                if (ff == "ordinal") {
                    ## delta-method threshold SEs (see ordinal_thresholds)
                    se_th <- ordinal_thresholds(object)[, "Std. Error"]
                    qn <- qnorm((1 + level) / 2)
                    ci.shape <- cbind(fp - qn * se_th, fp + qn * se_th)
                    if (estimate) ci.shape <- cbind(ci.shape, fp)
                    ci <- rbind(ci, ci.shape)
                    thr_names <- names(fp)
                } else {
                    ci.shape <- .CI_univariate_monotone(object,
                                                    family_params,
                                                    reduce = NULL,
                                                    level=level,
                                                    name.prepend="Tweedie.power", ## FIXME
                                                    estimate = estimate)
                    ci <- rbind(ci, ci.shape)
                }
            } ## family (shape) parameters
        }  ## model has 'other' component
        ## NOW add 'theta' components (match order of params in vcov-full)
        ## FIXME: better to have more robust ordering
        for (component in c("cond", "zi", "disp") ) {
            if (components.has(component) &&
                length(ranef(object)[[component]])>0) {
                ci <- rbind(ci, wald_ci_comp(component))
            }
        }

        ## Take subset

        ## identify mapped values: lwr and upr CIs equal but *not NaN
        ##  (which indicates a failed fit instead)
        mapped <- !(is.na(ci[, 1] & is.na(ci[, 2]))) & (ci[,1] == ci[,2])
        ## ordinal thresholds are derived from psi rather than mapped
        ## themselves: keep their rows even when every psi element is
        ## fixed by the user and the interval has width 0 (as
        ## summary()$thresholds reports them with standard error 0)
        mapped <- mapped & !(rownames(ci) %in% thr_names)
        if (!include_nonest) {
            ## drop mapped values (where lower == upper)
            ci <- ci[!mapped, , drop=FALSE]
        } else {
            ci[mapped, 1:2] <- NA_real_
        }
        
        ## the fixed-effect rows follow vcov(include_nonest = FALSE), in
        ## the order TMB estimates the parameters (by the levels of a
        ## 'map'): 'perm' puts each component's rows in coefficient order.
        ## getParms() positions (from a character 'parm') index the rows
        ## before this reordering, a numeric 'parm' the rows after it
        perm <- seq_len(nrow(ci))
        for (cmp in c("cond", "zi", "disp")) {
            k <- match(rownames(ci),
                       paste(cmp, names(fixef(object)[[cmp]]), sep = "."))
            i <- which(!is.na(k))
            perm[i] <- i[order(k[i])]
        }
        new_row <- order(perm)

        ## now get selected parameters
        if (!is.null(parm)) {
            if (!is.null(ord_sel)) {
                ## ordinal, parameters named: getParms() gave positions in
                ## vcov(full = TRUE), where the psi block comes last, but
                ## the rows above put the thresholds before the
                ## random-effect SDs. Map psi positions ("psi2") to the
                ## threshold each gives and the other positions to the
                ## remaining rows in order; threshold labels match by name.
                ## (A numeric 'parm' indexes the rows above directly.)
                is_thr <- rownames(ci) %in% thr_names
                psi_pos <- psi_block_pos(object, include_nonest)
                thr_row <- which(is_thr)[ordinal_psi_present(object, include_nonest)]
                other_row <- which(!is_thr)
                rows <- lapply(ord_sel, function(p) {
                    if (is.character(p)) return(match(p, rownames(ci)))
                    j <- match(p, psi_pos)
                    as.integer(ifelse(is.na(j), other_row[p], thr_row[j]))
                })
                bad <- vapply(rows, anyNA, logical(1))
                if (any(bad)) {
                    stop("parameters not in the selected component(s): ",
                         paste(parm0[bad], collapse = ", "))
                }
                ## each element (a keyword may select several rows) in
                ## coefficient order
                parm <- unlist(lapply(rows, function(r) sort(new_row[r])))
            } else if (is.character(parm0) &&
                       any(lengths(object$modelInfo$reStruc) > 0) &&
                       any(parm %in% psi_block_pos(object, include_nonest))) {
                ## other families: the rows above put the family parameter
                ## before the random-effect SDs, so its vcov(full = TRUE)
                ## position does not index them
                stop("selecting the family parameter by name in Wald",
                     " intervals is not supported for this family in models",
                     " with random effects")
            } else if (is.character(parm0)) {
                parm <- new_row[parm]
                ## a keyword ("beta_", ...) selects its rows in coefficient
                ## order; several names keep the order given
                if (length(parm0) == 1L) parm <- sort(parm)
            }
            ci <- ci[perm, , drop = FALSE][parm, , drop = FALSE]
        } else {
            ci <- ci[perm, , drop = FALSE]
            ## drop residual std dev/trivial dispersion parameter
            if (!full) {
                ci <- ci[rownames(ci) != "sigma",, drop=FALSE]
            }
        }

        ## end Wald method
    } else if (method=="uniroot") {
        parm <- coef_order(getParms(parm0, object, full, include_nonest = FALSE))
        if (isREML(object)) stop("can't compute profiles for REML models at the moment (sorry)")
        ## FIXME: allow greater flexibility in specifying different
        ##  ranges, etc. for different parameters
        plist <- parallel_default(parallel,ncpus)
        parallel <- plist$parallel
        do_parallel <- plist$do_parallel
        FUN <- function(n) {
          n_orig <- do.call(openmp, object$modelInfo$parallel)
          on.exit(do.call(openmp, n_orig))
          TMB::tmbroot(obj=object$obj, name=n, target=0.5*qchisq(level,df=1),
                       ...)
        }
        if (do_parallel) {
            if (parallel == "multicore") {
                L <- parallel::mclapply(parm, FUN, mc.cores = ncpus)
            } else if (parallel=="snow") {
                if (is.null(cl)) {
                    cl <- parallel::makeCluster(ncpus)
                    on.exit(parallel::stopCluster(cl))
                }
                ## run
                L <- parallel::clusterApply(cl, parm, FUN)
            }
        } else { ## non-parallel
            L <- lapply(as.list(parm), FUN)
        }
        L <- do.call(rbind,L)
        ## parm indexes the estimated parameters, so the names must come
        ## from the estimated-only vcov: the default include_nonest = TRUE
        ## also lists mapped parameters, which shifts the labels
        rownames(L) <- rownames(vcov(object, full = TRUE,
                                     include_nonest = FALSE,
                                     fixef_vcov_fallback = "none"))[parm]
        if (estimate) {
            ee <- object$obj$env
            par <- ee$last.par.best
            if (!is.null(ee$random))
                par <- par[-ee$random]
            par <- par[parm]
            L <- cbind(L,par)
        }
        ci <- rbind(ci,L) ## really just adding column names!
        if (include_nonest) {
            ci <- expand_ci_with_mapped(ci, parm0)
        }
    }
    else {  ## profile CIs
        parm <- coef_order(getParms(parm0, object, full, include_nonest = FALSE))
        pp <- profile(object, parm=parm, level_max=level,
                      parallel=parallel,ncpus=ncpus, cl=cl,
                      ...)
        ci <- confint(pp)
        if (include_nonest) {
            ci <- expand_ci_with_mapped(ci, parm0)
        }
    }
    ## if only conditional, strip component prefix
    if (all(substr(rownames(ci),1,5)=="cond.")) {
        rownames(ci) <- sub("^cond\\.","",rownames(ci))
    }
    return(ci)
}

##' @rdname glmmTMB_methods
##' @param x a fitted \code{glmmTMB} object
##' @export
##  modified because e.g. "disp" component didn't get a $reTrms
##  component (updated fitTMB to save a separate "terms" component)
terms.glmmTMB <- function(x, component="cond", part="fixed", ...) {
    if (part != "fixed") stop("only fixed terms currently available")
    if ("terms" %in% names(x$modelInfo)) {
        tt <- x$modelInfo$terms[[component]]
    } else {
        ## allow back-compatibility
        tt <- x$modelInfo$reTrms[[component]]$terms
    }
    return(tt[[part]])
}

##' @export
extractAIC.glmmTMB <- function(fit, scale, k = 2, ...) {
    L <- logLik(fit)
    edf <- attr(L,"df")
    return(c(edf,c(-2*L + k*edf)))
}

## deparse(.) returning \bold{one} string
## previously safeDeparse;
## Protects against the possibility that results from deparse() will be
##       split after 'width.cutoff' (by default 60, maximally 500)
## R >= 4.0.0's deparse1() is a generalization
if((Rv <- getRversion()) < "4.1.0") {
  deparse1 <- function (expr, collapse = " ", width.cutoff = 500L, ...)
      paste(deparse(expr, width.cutoff, ...), collapse = collapse)
}

abbrDeparse <- function(x, width=60) {
    r <- deparse(x, width)
    if(length(r) > 1) paste(r[1], "...") else r
}

sort_termlabs <- function(labs) {
     if (length(labs)==0) return(labs)
     ss <- strsplit(labs, ":")
     ss <- sapply(ss, function(s) { if (length(s)==1) return(s); return(paste(sort(s),collapse=":")) })
     return(sort(ss)) ## sort vector
}

## see whether mod1, mod2 are appropriate for Likelihood ratio testing
## (for F-ratio tests, i.e. ddf != "asymptotic", REML fits with different
## fixed-effect components are fine -- that's the standard use case for
## Kenward-Roger/Satterthwaite F-tests)
CompareFixef <- function (mod1, mod2, component="cond", ddf = "asymptotic") {
     mr1 <- isREML(mod1)
     mr2 <- isREML(mod2)
     if (mr1 != mr2) {
        stop("Can't compare REML and ML fits", call.=FALSE)
     }
     if (mr1 && mr2 && ddf == "asymptotic") {
           tmpf <- function(obj) {   sort_termlabs(attr(terms(obj, component=component),"term.labels")) }
           if (!identical(tmpf(mod1), tmpf(mod2))) {
                stop("Can't compare REML fits with different fixed-effect components", call.=FALSE)
           }
     }
     return(TRUE) ## OK
}

##' anova method for glmmTMB fits, comparing two or more nested models
##' @param object a fitted \code{glmmTMB} model
##' @param ... additional \code{glmmTMB} model(s) to compare against \code{object}
##' @param model.names optional vector of names for the models being compared
##' @param ddf denominator degrees-of-freedom calculation, as in \code{\link{summary.glmmTMB}}.
##' The default \code{"asymptotic"} gives a likelihood ratio test; any other value
##' gives an F-ratio test, with the numerator df equal to the difference in the
##' number of fixed-effect parameters between each pair of nested models and the
##' denominator df computed via the Kenward-Roger or Satterthwaite approximation
##' (see \code{\link{dof_KR}}, \code{\link{dof_satt}})
##' @importFrom methods is
##' @importFrom stats var getCall pchisq anova
##' @method anova glmmTMB
##' @export
anova.glmmTMB <- function (object, ..., model.names = NULL,
                            ddf = c("asymptotic", "kenward-roger", "satterthwaite"))
{
    mCall <- match.call(expand.dots = TRUE)
    dots <- list(...)
    ddf <- match.arg(ddf)
    ## 'consistent' sapply, i.e. always unlist
    .sapply <- function(L, FUN, ...) unlist(lapply(L, FUN, ...))
    ## detect multiple models, i.e. models in ...
    modp <- as.logical(vapply(dots, FUN=is, "glmmTMB", FUN.VALUE=NA))
    if (any(modp)) {
        mods <- c(list(object), dots[modp])
        lapply(mods, check_ddf, ddf = ddf)
        nobs.vec <- vapply(mods, nobs, 1L)
        ## compare all models against first for being fitted consistently;
        ## if all REML, fixed effects must be identical
        vapply(mods[-1], CompareFixef, mod1=mods[[1]], ddf=ddf, FUN.VALUE=TRUE)
        if (var(nobs.vec) > 0)
            stop("models were not all fitted to the same size of dataset")
        if (is.null(mNms <- model.names)) {
            ## the arguments matched to 'object' and '...' (match.call()
            ## puts them first, before 'model.names' and 'ddf')
            margs <- as.list(mCall)[-1L]
            margs <- margs[!names(margs) %in% c("model.names", "ddf")]
            mNms <- vapply(margs[c(TRUE, modp)], deparse1, "")
        }
        if (any(duplicated(mNms))) {
            warning("failed to find unique model names, assigning generic names")
            mNms <- paste0("MODEL", seq_along(mNms))
        }
        if (length(mNms) != length(mods))
            stop("model names vector and model list have different lengths")
        names(mods) <- sub("@env$", "", mNms)
        llks <- lapply(mods, logLik)
        ii <- order(Df <- vapply(llks, attr, FUN.VALUE = numeric(1),
            "df"))
        mods <- mods[ii]
        llks <- llks[ii]
        Df <- Df[ii]
        calls <- lapply(mods, getCall)
        data <- lapply(calls, `[[`, "data")
        if (!all(vapply(data, identical, NA, data[[1]])))
            stop("all models must be fit to the same data object")
        header <- paste("Data:", abbrDeparse(data[[1]]))
        subset <- lapply(calls, `[[`, "subset")
        if (!all(vapply(subset, identical, NA, subset[[1]])))
            stop("all models must use the same subset")
        if (!is.null(subset[[1]]))
            header <- c(header, paste("Subset:", abbrDeparse(subset[[1]])))
        llk <- unlist(llks)
        commonCols <- data.frame(Df = Df, AIC = .sapply(llks, AIC),
            BIC = .sapply(llks, BIC), logLik = llk, deviance = -2 * llk,
            row.names = names(mods), check.names = FALSE)
        if (ddf != "asymptotic" && isREML(mods[[1]])) {
            ## F-ratio-test mode allows comparing REML fits with *different*
            ## fixed-effect components (see CompareFixef); REML (log-)likelihoods
            ## are not comparable across such models, so AIC/BIC/logLik/deviance
            ## are not meaningful here and would be misleading if shown
            commonCols[c("AIC", "BIC", "logLik", "deviance")] <- NA_real_
        }
        if (ddf == "asymptotic") {
            chisq <- 2 * pmax(0, c(NA, diff(llk)))
            dfChisq <- c(NA, diff(Df))
            val <- cbind(commonCols,
                         data.frame(Chisq = chisq, `Chi Df` = dfChisq,
                                    `Pr(>Chisq)` = pchisq(chisq, dfChisq, lower.tail = FALSE),
                                    check.names = FALSE))
        } else {
            ddfFun <- switch(ddf, "kenward-roger" = .joint_ddf_KR, "satterthwaite" = .joint_ddf_satt)
            n <- length(mods)
            Fstat <- numDf <- denDf <- pval <- rep(NA_real_, n)
            for (i in seq_len(n)[-1]) {
                ## with no random effects there is no variance-component
                ## uncertainty for KR/Satterthwaite to correct for; fall back
                ## to a classical Wald F-test with residual df
                res <- if (hasRandom(mods[[i]])) {
                    ddfFun(mods[[i]], mods[[i - 1]])
                } else {
                    .joint_ddf_none(mods[[i]], mods[[i - 1]])
                }
                Fstat[i] <- res$Fstat
                numDf[i] <- res$ndf
                denDf[i] <- res$ddf
                pval[i] <- res$p.value
            }
            val <- cbind(commonCols,
                         data.frame(F = Fstat, `Num Df` = numDf, `Den Df` = denDf,
                                    `Pr(>F)` = pval, check.names = FALSE))
        }
        class(val) <- c("anova", class(val))
        forms <- lapply(lapply(calls, `[[`, "formula"), deparse)
        ziforms <- lapply(lapply(calls, `[[`, "ziformula"), deparse)
        dispforms <- lapply(lapply(calls, `[[`, "dispformula"), deparse)
        #FIXME only output nontrivial ziforms and dispforms
        structure(val, heading = c(header, "Models:",
            paste(paste(paste(rep(names(mods), times = lengths(forms)), unlist(forms), sep = ": "),
                unlist(ziforms), sep=", zi="),
                unlist(dispforms), sep=", disp=")))
    } else stop("no single-model anova() method for glmmTMB")
}

#' @importFrom stats predict
#' @export
fitted.glmmTMB <- function(object, ...) {
    predict(object,type="response", fast=TRUE)
}

.noSimFamilies <- NULL

noSim <- function(x) {
    !is.na(match(x, .noSimFamilies))
}

##' Simulate from a glmmTMB fitted model
##' @method simulate glmmTMB
##' @param object glmmTMB fitted model
##' @param nsim number of response lists to simulate. Defaults to 1.
##' @param seed random number seed
##' @param re.form (Not yet implemented)
##' @param ... extra arguments
##' @details Random effects are also simulated from their estimated distribution.
##' Currently, it is not possible to condition on estimated random effects.
##' @return returns a list of vectors. The list has length \code{nsim}.
##' Each simulated vector of observations is the same size as the vector of response variables in the original data set.
##' In the binomial family case each simulation is a two-column matrix with success/failure.
##' @importFrom stats simulate
##' @export
simulate.glmmTMB<-function(object, nsim=1, seed=NULL, re.form = NULL, ...) {
    if(noSim(object$modelInfo$family$family))
    {
    	stop("Simulation code has not been implemented for this family")
    }

    pop_pred <- (!is.null(re.form) && ((re.form==~0) ||
                                       identical(re.form, NA)))
    if (!(is.null(re.form) || pop_pred)) {
        stop("re.form must equal NULL, NA, or ~0")
    }

    if (pop_pred) stop("conditional simulation is not currently implemented")

    ## copied from stats::simulate.lm
    if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        runif(1)
    if (is.null(seed))
        RNGstate <- get(".Random.seed", envir = .GlobalEnv)
    else {
        R.seed <- get(".Random.seed", envir = .GlobalEnv)
        set.seed(seed)
        RNGstate <- structure(seed, kind = as.list(RNGkind()))
        on.exit(assign(".Random.seed", R.seed, envir = .GlobalEnv))
    }
    family <- object$modelInfo$family$family
    ret <- replicate(nsim,
                     object$obj$simulate(par = object$fit$parfull)$yobs,
                     simplify=FALSE)
    if ( binomialType(family) ) {
        size <- object$obj$env$data$size
        ret <- lapply(ret, function(x) cbind(x, size - x, deparse.level=0) )
        class(ret) <- "data.frame"
        rownames(ret) <- as.character(seq_len(nrow(ret[[1]])))
    } else if (family == "ordinal" &&
               isTRUE(attr(lv <- object$modelInfo$ord_levels,
                           "factor_response"))) {
        ## response was an (ordered) factor: map simulated category codes
        ## back to its levels; integer-coded responses stay numeric
        ret <- lapply(ret, function(x) ordered(lv[x], levels = lv))
        ret <- as.data.frame(ret, col.names = paste0("sim_", seq_len(nsim)))
    } else {
        ret <- as.data.frame(ret)
    }
    names(ret) <- paste0("sim_", seq_len(nsim))
    attr(ret, "seed") <- RNGstate
    ret
}

#' Extract the formula of a glmmTMB object
#'
#' @param x a \code{glmmTMB} object
#' @param component formula for which component of the model to return (conditional, zero-inflation, or dispersion)
#' @param fixed.only (logical) drop random effects, returning only the fixed-effect component of the formula?
#' @param ... unused, for generic consistency
#' @importFrom reformulas nobars
#' @export
formula.glmmTMB <- function(x, fixed.only=FALSE,
                            component=c("cond", "zi", "disp"),
                            ...) {
    if (!fixed.only && missing(component)) {
        ## stats::formula.default extracts formula from call
        return(NextMethod(x, ...))
    }
    component <- match.arg(component)
    af <- x$modelInfo$allForm
    ff <- if (component=="cond") af[["formula"]] else af[[paste0(component,"formula")]]
    if (fixed.only) {
        ff <- nobars(ff)
    }
    return(ff)
}

## need this so we can get contrasts carried through properly to model.matrix


#' Methods for extracting developer-level information from \code{glmmTMB} models
#' @rdname glmmTMB_methods
#' @param object a fitted \code{glmmTMB} object
#' @param component model component ("cond", "zi", or "disp"; not all models contain all components)
#' @param part whether to return results for the fixed or random effect part of the model (at present only \code{part="fixed"} is implemented for most methods)
#' @param include_rankdef include all columns of a rank-deficient model matrix?
#' @param \dots additional arguments (ignored or passed to \code{\link{model.frame}})
#' @export

model.matrix.glmmTMB <- function (object, component="cond", part="fixed",
                                  include_rankdef = FALSE, ...)
{
    ## FIXME: model.matrix.lm has this stuff -- what does it do/do we want it?
    ## if (n_match <- match("x", names(object), 0L))
    ##    object[[n_match]]
    ## else {
    ## data <- model.frame(object, xlev = object$xlevels, ...)

    ## was calling NextMethod() on the model frame: failed after messing
    ##   with terms structure
    ## could be more efficient to extract $X, $Z rather than re-building
    ## model matrix??
    if (part != "fixed") stop("only fixed model matrices currently available")

    if (!include_rankdef) {
        m <- switch(component,
                    cond =  "",
                    zi = "zi",
                    disp = "disp")
        
        X <- getME(object, paste0("X", m))
    } else {
        ff <- object$modelInfo$allForm
        form <- ff[[switch(component,
                           cond="formula",
                           zi="ziformula",
                           disp="dispformula")]]
        X <- model.matrix(lme4::nobars(form), model.frame(object, ...),
                          contrasts.arg = object$modelInfo$contrasts)
        X
    }
}

## convert ranef object to a long-format data frame, e.g. suitable
##  for ggplot2 (or homemade lattice plots)
## FIXME: have some gymnastics to do if terms, levels are different
##  for different grouping variables - want to maintain ordering
##  but still allow rbind()ing
##' @export
##' @rdname ranef.glmmTMB
##' @param x a \code{ranef.glmmTMB} object (i.e., the result of running \code{ranef} on a fitted \code{glmmTMB} model)
as.data.frame.ranef.glmmTMB <- function(x, ...) {
    check_dots(..., .ignore = "stringsAsFactors")
    tmpf <- function(x) do.call(rbind,lapply(names(x),asDf0,x=x,id=TRUE))
    x0 <- lapply(x,tmpf)
    x1 <- Map(function(x,n) {
        if (!is.null(x)) x$component <- n; x }, x0, names(x))
    xD <- do.call(rbind,x1)
    ## rename ...
    oldnames <- c("values","ind",".nn","se","id","component")
    newnames <- c("condval","term","grp","condsd","grpvar","component")
    names(xD) <- newnames[match(names(xD),oldnames)]
    ## reorder ...
    neworder <- c("component","grpvar","term","grp","condval")
    if ("condsd" %in% names(xD)) neworder <- c(neworder,"condsd")
    return(xD[neworder])
}

#' @rdname bootmer_methods
#' @title support methods for parametric bootstrapping
#' @param x a fitted glmmTMB object
#' @param ... extra args (required for method compatibility)
#' @param newresp a new response vector
#' @export
#' @importFrom lme4 isLMM
#' @importFrom lme4 refit
## don't export refit ...
#' @description see \code{\link[lme4]{refit}} and \code{\link[lme4:isREML]{isLMM}} for details
isLMM.glmmTMB <- function(x, ...) {
    check_dots(...)
    fam <- family(x)
    fam$family=="gaussian" && fam$link=="identity"
}

#' @export
lme4::refit

#' @export
#' @rdname bootmer_methods
#' @importFrom stats formula
#' @param object a fitted glmmTMB object
#' @param ... additional arguments (for generic consistency; ignored)
#' @examples
#' if (requireNamespace("lme4")) {
#' \dontrun{
#'    fm1 <- glmmTMB(count~mined+(1|spp),
#'                   ziformula=~mined,
#'                   data=Salamanders,
#'                   family=nbinom1)
#'    ## single parametric bootstrap step: refit with data simulated from original model
#'    fm1R <- refit(fm1, simulate(fm1)[[1]])
#'    ## the bootMer function from lme4 provides a wrapper for doing multiple refits
#'    ##   with a specified summary function
#'    b1 <- lme4::bootMer(fm1, FUN=function(x) fixef(x)$zi, nsim=20, .progress="txt")
#'    if (requireNamespace("boot")) {
#'       boot.ci(b1,type="perc")
#'     }
#'    ## can run in parallel: may need to set up cluster explicitly,
#'    ## use clusterEvalQ() to load packages on workers
#'    if (requireNamespace("parallel")) {
#'       cl <- parallel::makeCluster(2)
#'       parallel::clusterEvalQ(cl, library("lme4"))
#'       parallel::clusterEvalQ(cl, library("glmmTMB"))
#'       b2 <- lme4::bootMer(fm1, FUN = function(x) fixef(x)$cond,
#'               nsim = 10, ncpus = 2, cl = cl, parallel = "snow")
#'    }
#' }
#' }
#' @details
#' These methods are still somewhat experimental (check your results carefully!), but they should allow parametric bootstrapping.  They work by copying and replacing the original response column in the data frame passed to \code{glmmTMB}, so they will only work properly if (1) the data frame is still available in the environment and (2) the response variable is specified as a single symbol (e.g. \code{proportion} or a two-column matrix constructed on the fly with \code{cbind()}. Untested with binomial models where the response is specified as a factor.
#'
refit.glmmTMB <- function(object, newresp, ...) {
  cc <- getCall(object)
  newdata <- eval.parent(cc$data)
  if (is.null(newdata)) stop("can't locate original 'data' value")
  fresp <- formula(object)[[2]]
  mf0 <- model.frame(object)
  rcol <- attr(attr(mf0, "terms"), "response")
  rnm <- deparse(fresp)
  ## accept simulate() output directly
  if (is.data.frame(newresp) && length(newresp) == 1) newresp <- newresp[[1]]
  ## newresp is inserted into the original data, so a response with one
  ## value per observation used in the fit must be padded with NAs in the
  ## rows dropped by na.action (napredict() only pads for class "exclude")
  na.act <- attr(mf0, "na.action")
  if (length(na.act) > 0 && NROW(newresp) == nrow(mf0) &&
      nrow(mf0) + length(na.act) == nrow(newdata)) {
      class(na.act) <- "exclude"
      newresp <- napredict(na.act, newresp)
  }
  if (NROW(newresp) != nrow(newdata)) {
      stop(sprintf(paste("'newresp' has %d rows but the original data has %d;",
                         "refit() does not work for models fitted with 'subset',",
                         "or if the data have changed since fitting"),
                   NROW(newresp), nrow(newdata)))
  }
  if (binomialType(family(object)$family)) {
      ## FIXME: check for factor column?
      if ("(weights)" %in% names(mf0)) {
          if (!rnm %in% names(newdata)) stop("can't find response in data")
          w <- rowSums(newresp)
          newdata[[rnm]] <- newresp[,1]/w
          newdata[["(weights)"]] <- w
      } else if (is.matrix(mf0[[rnm]])) {
          if (is.symbol(fresp)) {
              if (!rnm %in% names(newdata)) stop("can't find response in data")
              newdata[[rnm]] <- newresp
          }
          ## matrix response
          else if (identical(quote(cbind),fresp[[1]])) {
              rnm1 <- deparse(fresp[[2]])
              rnm2 <- deparse(fresp[[3]])
              if (!all(c(rnm1,rnm2) %in% names(newdata)))
                  stop("can't find response in data")
              newdata[[rnm1]] <- newresp[,1]
              newdata[[rnm2]] <- newresp[,2]
          } else {
              stop("can't handle this data format, sorry ...")
          }
      } else {
          if (is.matrix(newresp)) newresp <- newresp[,1]
          newdata[[deparse(fresp)]] <- newresp
      }
  } else {
      newdata[[deparse(fresp)]] <- newresp
  }
  cc$data <- quote(newdata)
  return(eval(cc))
}


## copied from lme4, with addition of 'component' argument
## FIXME: migrate back to lme4? component is NULL for back-compat.
## FIXME:
## coef() method for all kinds of "mer", "*merMod", ... objects
## ------  should work with fixef() + ranef()  alone
coefMer <- function(object, component=NULL, ...)
{
    check_dots(..., .action = "warning")
    fef <- fixef(object)
    if (!is.null(component)) fef <- fef[[component]]
    fef <- data.frame(rbind(fef), check.names = FALSE)
    ref <- ranef(object)
    if (!is.null(component)) ref <- ref[[component]]
    ## check for variables in RE but missing from FE, fill in zeros in FE accordingly
    refnames <- unlist(lapply(ref,colnames))
    nmiss <- length(missnames <- setdiff(refnames,names(fef)))
    if (nmiss > 0) {
        fillvars <- setNames(data.frame(rbind(rep(0,nmiss))),missnames)
        fef <- cbind(fillvars,fef)
    }
    val <- lapply(ref, function(x)
                  fef[rep.int(1L, nrow(x)),,drop = FALSE])
    for (i in seq(a = val)) {
        refi <- ref[[i]]
        row.names(val[[i]]) <- row.names(refi)
        nmsi <- colnames(refi)
        if (!all(nmsi %in% names(fef)))
            stop("unable to align random and fixed effects")
        for (nm in nmsi) val[[i]][[nm]] <- val[[i]][[nm]] + refi[,nm]
    }
    class(val) <- "coef.mer"
    val
} ##  {coefMer}

#' @rdname ranef.glmmTMB
#' @export
coef.glmmTMB <- function(object,
                         condVar=FALSE, ...) {
    model.has.component <- function(x) {
        !is.null(object$modelInfo$reTrms[[x]]$cnms)
    }
    get.coef <- function(x) {
        if (!model.has.component(x)) return(list())
        return(coefMer(object, component=x))
    }
    res <- list(
        cond = get.coef("cond"),
        zi = get.coef("zi"),
        disp = get.coef("disp")
    )
    if (condVar) {
        stop("condVar not (yet) available for coefficients")
        sdr <- TMB::sdreport(object$obj, getJointPrecision=TRUE)
        v <- solve(sdr$jointPrecision)
        ## FIXME:: sort out variance calculation, using Z and X
    }
    class(res) <- "coef.glmmTMB"
    return(res)
}


##' Extract weights from a glmmTMB object
##'
##' @details
##' Returns the \emph{prior weights} used in fitting, i.e. weights
##' specified in the \code{weights} argument. For binomial-type families
##' fit with a two-column matrix response (\code{cbind(successes, failures)}),
##' the total number of trials is included as well (multiplied by the
##' \code{weights} argument, if specified), matching the behaviour of
##' \code{\link{glm}} and \code{\link[lme4]{glmer}}.
##' Since \code{glmmTMB} does not fit models via iteratively
##' weighted least squares, \code{working weights} (see \code{\link[stats:glm]{weights.glm}}) are unavailable.
##' @importFrom stats model.frame model.response
##' @importFrom stats weights
##' @param object a fitted \code{glmmTMB} object
##' @param type weights type
##' @param ... additional arguments (not used; for methods compatibility)
##' @export
weights.glmmTMB <- function(object, type="prior", ...) {
    type <- match.arg(type)  ## other types are *not* OK
  
    check_dots(..., .action = "warning")
    fr <- stats::model.frame(object)
    w <- fr[["(weights)"]]
    mr <- model.response(fr)
    if (!is.null(dim(mr))) {
        ## binomial-type response given as cbind(successes, failures):
        ## total trials are an implicit weight, as in glm/glmer
        n <- unname(mr[, 1] + mr[, 2])
        w <- if (is.null(w)) n else w * n
    }
    w
}

# would like to export this only as a method, but not sure how ...
# https://stackoverflow.com/questions/29079179/does-using-package-generics-require-the-package-to-be-in-depends-or-imports

# extract model parameters
#
# This is a utility function for multcomp::glht
#
## @param model fitted glmmTMB model
## @param coef. function for retrieving coefficients
## @param vcov. function for retrieving covariance matrix
## @param df degrees of freedom
## @param component which model component to test (cond, zi, or disp)

##' @rawNamespace if(getRversion() >= "3.6.0") { S3method(multcomp::modelparm, glmmTMB) } else {  export(modelparm.glmmTMB) }
modelparm.glmmTMB <- function (model, coef. = function(x) fixef(x)[[component]],
                               vcov. = function(x) vcov(x)[[component]],
                               df = NULL, component="cond", ...) {
    beta <- coef.(model)
    sigma <- vcov.(model)
    estimable <- unname(!is.na(beta))
    if (is.null(df)) df <- 0
    RET <- list(coef = beta, vcov = sigma, df = df, estimable = estimable)
    class(RET) <- "modelparm"
    return(RET)
}

#' @rdname residuals.glmmTMB
#' @export
deviance.glmmTMB <- function(object, ...) {
    check_dots(...)
    ## consider suppressing warning of class 'na_dev_resids' ?
    sum(residuals(object, type = "deviance")^2)
}

## randomized-quantile (discrete PIT) step: given lower/upper CDF values
## draw u ~ U(a, b) and transform to the normal scale; shared by
## dunnsmyth_resids() and the ordinal branch of residuals.glmmTMB()
pit_norm_resids <- function(a, b) {
    resid <- rep(NA_real_, length(a))
    ok <- !is.na(a) & !is.na(b)
    resid[ok] <- qnorm(runif(sum(ok), min = a[ok], max = b[ok]))
    resid[is.infinite(resid) | is.nan(resid)] <- 0
    resid
}

## mu: mean of the conditional distribution (without zero-inflation)
## zprob: probability of an extra zero
dunnsmyth_resids <- function(yobs, mu, family, phi=NULL, size=NULL, zprob=0) {
    res.families <- c("poisson", "nbinom2", "nbinom1", "binomial", "genpois", "bell",
                      "combinomial")
    if (family == "gaussian") return(yobs-mu)
    if (!family %in% res.families) {
        stop("can't compute Dunn-Smyth residuals for family ",
             sQuote(family))
    }
    if (family == "combinomial" && is.null(size)) {
        stop("'size' (number of trials) is required for combinomial Dunn-Smyth residuals")
    }
    ## binomial-type families arrive with yobs and mu on the proportion scale
    ## (see residuals.glmmTMB); rescale the observations to counts
    if (family %in% c("binomial", "combinomial") && !is.null(size)) {
        yobs <- round(yobs * size)
    }
    args <- switch(family,
                   nbinom2  = list(size = phi),
                   nbinom1  = list(size = mu/(phi + 1e-5)),
                   binomial = list(size = if (is.null(size)) 1 else size),
                   combinomial = list(phi = phi, size = size),
                   genpois  = list(phi = phi),
                   NULL)
    pfun <- switch(family,
                   nbinom2  = pnbinom0,
                   nbinom1  = pnbinom0,
                   poisson  = ppois,
                   binomial = pbinom,
                   combinomial = pcombinom_mu,
                   genpois  = pgenpois_mu,
                   bell     = pbell)
    a <- do.call(pfun, c(list(yobs - 1, mu), args))
    b <- do.call(pfun, c(list(yobs, mu), args))
    ## zero-inflated CDF: 0 below zero, zprob + (1 - zprob) * G(y) from zero on
    a <- (yobs > 0) * zprob + (1 - zprob) * a
    b <- zprob + (1 - zprob) * b
    pit_norm_resids(a, b)
}

#' Extract Grouping Factors from an Object
#' 
#' This (simplified) method for \code{\link[nlme]{getGroups}} extracts the grouping factor
#' for a specified level of the random effects structure in a \code{glmmTMB} object.
#' 
#' @param object a fitted \code{glmmTMB} object.
#' @param form ignored (included for compatibility).
#' @param level integer indicating the level of the random effects structure to extract, 
#'   defaults to 1 if missing.
#' @param data ignored (included for compatibility).
#' @param sep ignored (included for compatibility).
#' @param ... additional arguments (not used).
#' @return A factor representing the grouping structure at the specified level,
#'   with a \code{group} attribute indicating the name of the grouping factor.
#' 
#' @importFrom nlme getGroups
#' @export getGroups
#' @aliases getGroups
#' @export
#' 
#' @examples
#' model <- glmmTMB(count ~ mined + (1 | spp), data = Salamanders, family = nbinom1)
#' getGroups(model)
getGroups.glmmTMB <- function(object, form = formula(object), level, data, sep = "/", ...) {
    if (missing(level)) {
        level <- 1L
    }
    flist <- object$modelInfo$reTrms$cond$flist
    n_flist <- length(flist)
    if (level > n_flist) {
        stop("level cannot be greater than number of random effect groups (", n_flist, ")")
    }
    names_flist <- names(flist)
    structure(
        flist[[level]],
        group = names_flist[level]
    )
}

#' Bread Matrix for Sandwich Estimator
#' 
#' This method for \code{\link[sandwich]{bread}} returns the variance-covariance
#' matrix (bread) for a fitted \code{glmmTMB} model.
#' 
#' @param x a fitted \code{glmmTMB} object.
#' @inheritParams vcov.glmmTMB
#' @param rawnames logical; if \code{TRUE}, return the raw names of the parameters as in the \code{TMB} object.
#'   By default, \code{FALSE} such that the names are sanitized to user friendly names.
#' @param ... ignored additional arguments (only for methods compatibility).
#' 
#' @return The bread matrix, which is just the variance-covariance matrix
#'   of the estimated parameters, in the order that
#'   \code{\link[sandwich]{estfun}} uses: \code{vcov(x, include_nonest =
#'   FALSE)$cond} with \code{full = FALSE}, \code{vcov(x, full = TRUE,
#'   include_nonest = FALSE)} with \code{full = TRUE}. TMB orders the
#'   estimated parameters by the levels of a \code{map} factor; each row is
#'   named after the first coefficient (with \code{full = TRUE}, the first
#'   parameter) that its estimated parameter belongs to. Coefficients or
#'   parameters tied via \code{map} share one row; those fixed via
#'   \code{map}, and coefficients dropped for rank deficiency, have no row.
#' 
#' @importFrom sandwich bread
#' @export bread
#' @aliases bread
#' @export
#'
#' @examples 
#' m <- glmmTMB(count ~ mined + (1 | spp), data = Salamanders, family = nbinom1)
#' bread(m)
#' bread(m, full = TRUE)
bread.glmmTMB <- function(x, full = FALSE, rawnames = FALSE, ...) {
    check_dots(..., .ignore = "complete")

    stopifnot(is.logical(full) && length(full) == 1L)
    stopifnot(is.logical(rawnames) && length(rawnames) == 1L)
    
    ## the estimated parameters, in the order TMB uses for them, as
    ## estfun() does (the default vcov() follows the coefficients and has
    ## rows for coefficients fixed via 'map' or dropped); its rows are
    ## named as in .est_parnames()
    ## no fallback: the sandwich needs the covariance of all parameters
    res <- vcov(x, full = full, include_nonest = FALSE,
                fixef_vcov_fallback = "none")
    if (full) {
        parnames <- if (rawnames) names(x$fit$par) else .est_parnames(x)
        rownames(res) <- colnames(res) <- parnames
        res
    } else {
        res_cond <- res$cond
        if (is.null(res_cond)) {
            res_cond <- matrix(numeric(0), 0, 0,
                               dimnames = list(character(0), character(0)))
        }
        if (rawnames) rownames(res_cond) <- colnames(res_cond) <- rep("beta", nrow(res_cond))
        res_cond
    }
}

#' Extract Empirical Estimating Functions
#' 
#' This method for \code{\link[sandwich]{estfun}} extracts the
#' clusterwise score vectors (empirical estimating functions)
#' from a fitted \code{glmmTMB} model.
#' 
#' @param x a \code{glmmTMB} object fitted with ML (REML is not supported).
#' @param full logical; if \code{TRUE}, return the full score vectors including random effects,
#'   otherwise only the fixed effects part.
#' @param cluster a factor indicating the cluster structure of the data.
#' @param rawnames logical; if \code{TRUE}, return the raw names of the parameters as in the \code{TMB} object.
#'   By default, \code{FALSE} such that the names are sanitized to user friendly names.
#' @param ... additional arguments (ignored).
#' @return A matrix where each row corresponds to a cluster and each column
#'   corresponds to a parameter in the model. The values are the empirical estimating functions
#'  (score vectors) for each parameter in each cluster.
#'   The columns are named and ordered as the rows of
#'   \code{\link{bread.glmmTMB}} with the same \code{full}: the estimated
#'   conditional fixed-effect parameters with \code{full = FALSE}, all
#'   estimated parameters with \code{full = TRUE}.
#' 
#' @note If crossed random effects are used in the model, this function will not correctly 
#'   calculate the score vectors in general, and warnings will be issued. In general,
#'   this function should be used with models with a single level of random effects
#'   or nested random effects only.
#' 
#' @importFrom sandwich estfun
#' @export estfun
#' @aliases estfun
#' @export
#' 
#' @examples 
#' m <- glmmTMB(count ~ mined + (1 | spp), data = Salamanders, family = nbinom1)
#' estfun(m)
#' estfun(m, full = TRUE)
estfun.glmmTMB <- function(x, full = FALSE, cluster = getGroups(x), rawnames = FALSE, ...) {
    check_dots(..., .ignore = "complete")

    stopifnot(!isREML(x))
    stopifnot(is.logical(full) && length(full) == 1L)
    stopifnot(is.factor(cluster) && !any(is.na(cluster)) && length(cluster) == nobs(x))
    stopifnot(is.logical(rawnames) && length(rawnames) == 1L)
    
    # Save original weights, negative log-likelihood
    # and gradient.
    original_data <- x$obj$env$data
    original_weights <- original_data$weights
    original_neg_log_lik <- x$obj$fn(x$fit$par)
    env_vars <- c("par", "last.par", "last.par.best", "last.par.ok",
                  "parameters")
    env_vars <- intersect(env_vars, ls(x$obj$env)) ## drop nonexistent values
    orig_env_vars <- lapply(env_vars,
                            function(n) x$obj$env[[n]])
    names(orig_env_vars) <- env_vars

    # Prepare zero weights vector for below.
    zero_weights <- rep(0, stats::nobs(x))

    # Make sure that we will restore the weights
    # at exit of this function.
    on.exit({
        # Reset the weights to the original values.
        original_data$weights <- original_weights
        .setObjData(x$obj, original_data)
        for (n in env_vars) {
            assign(n, orig_env_vars[[n]],
                   envir = x$obj$env)
        }
        ## Retape the TMB object to apply the changes.
        x$obj$retape(set.defaults = FALSE)
    })

    # Obtain results across all clusters.
    cluster_results <- lapply(levels(cluster), function(this_cluster) {
        # Which observations belong to this cluster?
        belongs_cluster <- cluster == this_cluster

        # Define new weights.
        new_weights <- ifelse(belongs_cluster, original_weights, zero_weights)    

        # Modify the weights in the TMB object.
        new_data <- original_data
        new_data$weights <- new_weights
        .setObjData(x$obj, new_data)

        # Retape the TMB object to apply the changes.
        x$obj$retape(set.defaults = FALSE)

        # Compute the negative log-likelihood and the gradient for this cluster.
        neg_log_lik <- x$obj$fn(x$fit$par)
        gradient <- x$obj$gr(x$fit$par)

        list(
            neg_log_lik = neg_log_lik, 
            gradient = gradient
        )
    })
    
    # Check that the sum of the negative log-likelihoods is equal to the
    # original negative log-likelihood of the whole model.
    sum_neg_log_lik <- sum(sapply(cluster_results, `[[`, "neg_log_lik"))
    compare_neg_log_lik <- all.equal(sum_neg_log_lik, original_neg_log_lik, check.attributes = FALSE, tolerance = 1e-6)
    
    if (!isTRUE(compare_neg_log_lik)) {
        warning(
            "The sum of the negative log-likelihoods of the clusters ", signif(sum_neg_log_lik), 
            " does not match the joint negative log-likelihood of the whole model ", signif(original_neg_log_lik),
            ", please check whether the random effects are indeed nested."
        )
    }

    # Calculate score vectors.
    gradient_matrix <- do.call(rbind, lapply(cluster_results, `[[`, "gradient"))
    cluster_score_vectors <- - gradient_matrix

    # Assign names: clusters for the rows, parameters for the columns.
    rownames(cluster_score_vectors) <- levels(cluster)
    colnames(cluster_score_vectors) <- names(x$fit$par)
    
    # If we don't want the full score vectors,
    # only keep the fixed effects part, named as in bread().
    if (!full) {
        beta_inds <- which(names(x$fit$par) == "beta")
        cluster_score_vectors <- cluster_score_vectors[, beta_inds, drop = FALSE]
        if (!rawnames) colnames(cluster_score_vectors) <- .est_parnames(x, full = FALSE)
    } else if (!rawnames) {
        colnames(cluster_score_vectors) <- .est_parnames(x)
    }
    cluster_score_vectors
}

#' Simple Cluster Based Meat Matrix Estimator
#' 
#' This (simplified) method for a new S3 generic based on \code{\link[sandwich]{meatHC}} computes 
#' the meat matrix for a fitted \code{glmmTMB} model, which is the cross-product of the cluster-wise 
#' score vectors (empirical estimating functions) extracted by \code{\link[sandwich]{estfun}}.
#' 
#' @param x a \code{glmmTMB} object fitted with ML (REML is not supported).
#' @param ... additional arguments passed to \code{\link[sandwich]{estfun}}, in particular
#'   \code{full}, \code{cluster} and \code{rawnames} arguments.
#' @return A square matrix where each element represents the cross-product of the score vectors
#'  for the parameters in the model. The rows and columns are named according to the parameter names.
#' 
#' @note This meat matrix is not scaled by the number of clusters.
#' @export
meatHC <- function(x, ...) {
    UseMethod("meatHC")
}

#' @export
#' @rdname meatHC
meatHC.default <- function(x, ...) {
    sandwich::meatHC(x, ...)
}

#' @export
#' @examples
#' m <- glmmTMB(count ~ mined + (1 | spp), data = Salamanders, family = nbinom1)
#' meatHC(m)
#' meatHC(m, full = TRUE)
#' @rdname meatHC
meatHC.glmmTMB <- function(x, ...) {
    score_vectors <- estfun(x, ...)
    res <- crossprod(score_vectors)
    rownames(res) <- colnames(res) <- colnames(score_vectors)
    res
}

#' Sandwich Estimator based on Bread and Meat Matrices
#' 
#' This (simplified) method for a new S3 generic based on \code{\link[sandwich]{sandwich}} 
#' computes the sandwich estimator for a fitted \code{glmmTMB} model.
#' 
#' @param x a \code{glmmTMB} object fitted with ML (REML is not supported).
#' @param full logical; if \code{TRUE}, return the full sandwich matrix including variance components,
#'  otherwise only the fixed effects part (if the model was fit with ML).
#' @param cluster a factor indicating the cluster structure of the data.
#' @param rawnames logical; if \code{TRUE}, keep the original names of the parameters as in the 
#'  \code{TMB} object. By default, \code{FALSE} such that the names are sanitized to user friendly names.
#' @param ... ignored by the \code{glmmTMB} method.
#' @return A square matrix representing the sandwich estimator.
#' 
#' @export
#' @rdname sandwich
sandwich <- function(x, ...) {
    UseMethod("sandwich")
}

#' @export
#' @rdname sandwich
sandwich.default <- function(x, ...) {
    sandwich::sandwich(x, ...)
}

#' @export
#' @rdname sandwich
#' @examples 
#' m <- glmmTMB(count ~ mined + (1 | site), data = Salamanders, family = nbinom1)
#' sandwich(m)
#' sandwich(m, full = TRUE)
sandwich.glmmTMB <- function(x, full = FALSE, cluster = getGroups(x), rawnames = FALSE, ...) {
    check_dots(..., .ignore = "complete")

    stopifnot(is.logical(full) && length(full) == 1L)
    stopifnot(is.logical(rawnames) && length(rawnames) == 1L)

    # Note that we always start from the full sandwich, and then subset
    # below if we don't want the full sandwich.
    bread_matrix <- bread(x, full = TRUE, rawnames = rawnames, ...)
    if (anyNA(bread_matrix)) {
        warning("covariance matrix of the model parameters contains NA values, ",
                "so the sandwich estimator is not available ",
                "('fixef_vcov_fallback' does not apply to it). ",
                "See help('diagnose')", call. = FALSE)
    }
    meat_matrix <- meatHC(x, full = TRUE, cluster = cluster, rawnames = rawnames, ...)
    res <- bread_matrix %*% meat_matrix %*% bread_matrix

    if (!full) {
        # If we don't want the full sandwich, only keep the fixed effects part.
        beta_inds <- which(names(x$fit$par) == "beta")
        res <- res[beta_inds, beta_inds, drop = FALSE]
    }

    res
}

#' Cluster Robust Variance-Covariance Matrix Estimator
#' 
#' This method for \code{\link[sandwich]{vcovHC}} computes the cluster-robust 
#' variance-covariance matrix for a \code{glmmTMB} model fitted with ML.
#' 
#' @details The sandwich estimator is computed as \code{B * M * B} where
#'   \code{B} is the bread matrix and \code{M} is the meat matrix.
#'   The bread matrix is just the usual inverse Hessian obtained by
#'   \code{vcov()}. The meat matrix is calculated as the sum of the cluster-wise
#'   score vector cross-products.
#' 
#' @param x a \code{glmmTMB} object fitted with ML (REML is not supported).
#' @param type only "HC0" is currently supported for \code{glmmTMB} models.
#' @param sandwich logical; if \code{TRUE}, return the sandwich estimator,
#'   otherwise only the meat matrix is returned.
#' @param ... additional arguments passed to \code{\link{meatHC}} and
#'   \code{\link{sandwich}}, in particular the \code{full} and \code{cluster} arguments are useful.
#' @return A square matrix representing the cluster-robust variance-covariance matrix.
#' 
#' @importFrom sandwich vcovHC
#' @export vcovHC
#' @aliases vcovHC
#' @export
#'
#' @examples
#' m <- glmmTMB(count ~ mined + (1 | spp), data = Salamanders, family = nbinom1)
#' 
#' # Standard variance-covariance matrix:
#' vcov(m)$cond
#' 
#' # Cluster-robust variance-covariance matrix:
#' vcovHC(m)
#' 
#' # Include the variance parameters:
#' vcovHC(m, full = TRUE)
#' 
#' # This can be compared with:
#' vcov(m, full = TRUE)
#' 
#' # Only look at the meat part:
#' vcovHC(m, sandwich = FALSE)
vcovHC.glmmTMB <- function(x, type = "HC0", sandwich = TRUE, ...) {
    type <- match.arg(type)
    stopifnot(is.logical(sandwich) && length(sandwich) == 1L)
    if (sandwich) {
        sandwich(x, ...)
    } else {
        meatHC(x, ...)
    }
}

#' @importFrom lme4 isGLMM
#' @export
lme4::isGLMM

#' @export
isGLMM.glmmTMB <- function(x,...) {
  check_dots(...)
  f <- family(x)
  !(f$family == "gaussian" && f$link == "identity")
}
