## internal flag for debugging OpenMP behaviour
openmp_debug <- function() {
    getOption("glmmTMB_openmp_debug", FALSE)
}

## glmmTMB openmp controller copied from TMB (Windows needs it),
## and it also lets us have more control of debug tracing etc.
openmp <- function (n = NULL, autopar = get_autopar()) {
    report <-  (openmp_debug() && (!is.null(n) || !is.null(autopar)))
    ## use deparse() etc. to handle cat(NULL), possible attributes/naming
    prefix <- if (is.null(n) && is.null(autopar)) "current OpenMP settings:" else "setting OpenMP:"
    if (report) cat(prefix, " threads = ", deparse(unname(c(n))),
                    ", autopar = ", deparse(autopar), "\n",
                    sep = "")
    ## FIXME: redundant with integer-setting within omp_num_threads C++ def in utils.cpp
    null_arg <- is.null(n)
    if (!null_arg) n <- as.integer(n)
    ## only want to warn if attempt to set >1 threads in absence
    ## of OpenMP support ..
    if (null_arg || n <= 1) {
      w <- options(warn = -1)
      on.exit(options(warn = w[["warn"]]))
    }
    tt <- TMB::openmp(n, autopar = autopar, DLL="glmmTMB")
    return(list(n = c(tt), autopar = attr(tt, "autopar")))
}

##' Change starting parameters, either by residual method or by user input (start)
##' @inheritParams mkTMBStruc
##' @param formula current formula, containing both fixed & random effects
##' @param ziformula a \emph{one-sided} (i.e., no response variable) formula for zero-inflation combining fixed and random effects: the default \code{~0} specifies no zero-inflation. Specifying \code{~.} sets the zero-inflation formula identical to the right-hand side of \code{formula} (i.e., the conditional effects formula); terms can also be added or subtracted. \strong{When using \code{~.} as the zero-inflation formula in models where the conditional effects formula contains an offset term, the offset term will automatically be dropped}. The zero-inflation model uses a logit link.
##' @param dispformula a \emph{one-sided} formula for dispersion combining fixed and random effects: the default \code{~1} specifies the standard dispersion given any family. The argument is ignored for families that do not have a dispersion parameter. For an explanation of the dispersion parameter for each family, see \code{\link{sigma}}. The dispersion model uses a log link. In Gaussian mixed models, \code{dispformula=~0} fixes the residual variance to be 0 (actually a small non-zero value), forcing variance into the random effects. The precise value can be controlled via \code{control=glmmTMBControl(zero_dispval=...)}; the default value is \code{sqrt(.Machine$double.eps)}.
##' @param fr model frame
##' @param yobs observed y
##' @param size number of trials in binomial and betabinomial families
##' @param family family object
##' @param start starting values, expressed as a list with possible components \code{beta}, \code{betazi}, \code{betadisp} (fixed-effect parameters for conditional, zero-inflation, dispersion models); \code{b}, \code{bzi} (conditional modes for conditional and zero-inflation models); \code{theta}, \code{thetazi} (random-effect parameters, on the standard deviation/Cholesky scale, for conditional and z-i models); \code{psi} (extra family parameters, e.g., shape for Tweedie models).
##' @param sparseX see \code{\link{glmmTMB}}
##' @param start_method Options to initialise the starting values for rr parameters; jitter.sd adds variation to the starting values of latent variables when start = "res".
##' @keywords internal
##' @importFrom stats ppois pbinom rnorm
startParams <- function(parameters,
                        formula, ziformula, dispformula,
                        fr,
                        yobs,
                        weights,
                        size = NULL,
                        Xdisp = NULL,
                        XdispS = NULL,
                        family,
                        condReStruc,
                        start = NULL,
                        sparseX = NULL,
                        start_method = list(method = NULL, jitter.sd = 0)) {

  start.met <- start_method$method
  jitter.sd <- ifelse(!is.null(start_method$jitter.sd),
                        start_method$jitter.sd, 0)

    ## rrValues calculates residuals from the fixed model,
    ## fits a reduced rank model to obtain starting values for the latent variables and the factor loadings
    rrValues <- function(yobs, weights, fr, mu,
                       family, formula, ziformula, dispformula, condReStruc,
                       phi = NULL, jitter.sd = 0){
    nobs <- length(yobs)
    resid <- rep(NA, nobs)

    # get either dunn-smyth residuals or
    fam <- family$family
    res.families <- c("poisson", "nbinom1", "nbinom2", "binomial", "gaussian")
    if (fam %in% res.families) {
        resid <- dunnsmyth_resids(yobs, mu, fam, phi)
    } else {
      resid <- family$dev.resids(y = yobs, mu = mu, wt = weights)
    }
    resid <- as.data.frame(resid)

    get_rank <- function(x) {
      if (x[["blockCode"]] != .valid_covstruct[["rr"]]) return(0)
      p <- x$blockSize
      nt <- x$blockNumTheta
      rank <- (2*p + 1 - sqrt((2*p+1)^2 - 8*nt))/2
      return(rank)
    }

    rank <- vapply(condReStruc,
                   get_rank,
                   FUN.VALUE=numeric(1))
    nlv <- rank[rank > 0]
    namBlk <- names(nlv)

    par.list <- vector("list", length = 3)
    names(par.list) <- c("theta", "b", "fact_load")
    # Use glmmTMB to get initial starting values for factor loadings and latent variables
    fr.res <- cbind(fr, resid)
    ranForm <- no_specials(findbars_x(RHSForm(formula)))
    nrr <- length(namBlk)
    rrTrm <- lapply(1:length(namBlk), function(x) as.character(ranForm[ranForm == namBlk][[x]]))
    x <- sapply(1:nrr, function(x) paste(rrTrm[[x]][2], rrTrm[[x]][1], rrTrm[[x]][3]))
    resForm <- formula(paste("resid ~ 0 "))
    for(i in 1:nrr){
      rrForm <- formula(paste("~ rr(", x[i], ",", nlv[i], ")"))
      resForm <- addForm(resForm, rrForm)
    }
    # residual model; assuming gaussian and fixing sd to 1
    fit.res <- glmmTMB(resForm, data = fr.res,
                       family = gaussian,
                       start = list(betadisp = c(log(1))),
                       map = list(betadisp = factor(c(NA))),
                       control = glmmTMBControl(conv_check = "skip"))
    par.list$theta <- fit.res$obj$env$parList(fit.res$fit$par, fit.res$fit$parfull)$theta
    par.list$b <- fit.res$obj$env$parList(fit.res$fit$par, fit.res$fit$parfull)$b
    # Add jitter to latent variables
    par.list$b <- par.list$b + rnorm(length(par.list$b), 0, jitter.sd)

    return(par.list)
  }

  # Fit a fixed model to get the starting values for the fixed parameters, call rrValues to get starting parameters for the rr cov struct (theta and b)
  startVals <-  function(yobs, weights, fr, Xdisp, XdispS, sparseX,
                         family, formula, ziformula, dispformula, condReStruc,
                         parameters, jitter.sd){
    start <- parameters #starting parameters
    fam <- family$family
    ### fit a fixed model
    fixedform <- formula
    RHSForm(fixedform) <- nobars(RHSForm(fixedform))
    # FIX ME: Need to add offset?
    fit.fixed <- glmmTMB(fixedform, data = fr, family = fam,
                         ziformula = ziformula, dispformula = dispformula,
                         weights = weights, sparseX = sparseX,
                         control = glmmTMBControl(conv_check = "skip"))
    fixed.pars <- fit.fixed$obj$env$parList(fit.fixed$fit$par, fit.fixed$fit$parfull)
    nu <- predict(fit.fixed)
    mu <- family$linkinv(nu)

    sparseXdisp <- ifelse(dim(Xdisp)[1] == 0 && dim(Xdisp)[2] == 0, 1, 0)
    if(length(fixed.pars$betadisp) != 0){
      ## combinomial with allow_negative_nu uses identity link on disp; otherwise log
      disp_transform <- if (isTRUE(family$allow_negative_nu)) identity else exp
      if(!sparseXdisp)
        phi <- as.matrix(Xdisp) %*% disp_transform(fixed.pars$betadisp)
      else
        phi <- as.vector(XdispS %*% disp_transform(fixed.pars$betadisp))
    }
    # obtain residuals and get starting values for rr
    rrStart <- rrValues(yobs, weights, fr, mu,
                        family, formula, ziformula, dispformula, condReStruc,
                        phi, jitter.sd)

    start.fixed <- fixed.pars
    # Set starting values for fixed parameters from model fit.fixed
    fix.names <- !(names(start) %in% c("b", "theta"))
    for (i in names(start)[fix.names]) {
      if (length(start[[i]]) > 0 & (length(start.fixed[[i]]) == length(start[[i]])))
        start[[i]] <- start.fixed[[i]]
    }

    # Change starting parameters for b and theta for the rr structure
    tp <- trrp <- 1  #theta position for full model, and for model with only rr
    bp <- brrp <- 1  #b position for full model, and for model with only rr
    for (j in seq_along(condReStruc)) {
      nt <- condReStruc[[j]]$blockNumTheta
      nb <- condReStruc[[j]]$blockReps * condReStruc[[j]]$blockSize
      if (condReStruc[[j]]$blockCode == .valid_covstruct[["rr"]]) {
        start$b[bp:(bp + nb - 1)] <- rrStart$b[brrp:(brrp + nb - 1)]
        start$theta[tp:(tp + nt - 1)] <- rrStart$theta[trrp:(trrp + nt - 1)]
        brrp <- brrp + nb; trrp <- trrp + nt
      }
      bp <- bp + nb
      tp <- tp + nt
    }

    return(start)
  }

  if(!is.null(start.met)){
    start <- startVals(yobs, weights, fr, Xdisp, XdispS, sparseX,
                       family, formula, ziformula, dispformula, condReStruc,
                       parameters, jitter.sd)
  }

  expected_params <- paste(sprintf("'%s'", names(parameters)), collapse = ", ")
  if (!is.null(start) && !(is.list(start) && !is.null(names(start)))) {
    stop(sprintf("'start' should be a named list (with some subset of elements %s)", expected_params),
         call. = FALSE)
  }
  for (p in names(start)) {
    if (!(p %in% names(parameters))) {
      stop(sprintf("unrecognized vector '%s' in %s (expected elements are %s)", p, sQuote("start"), expected_params),
           call. = FALSE)
    }
    if ((Lp <- length(parameters[[p]])) !=  (Ls <- length(start[[p]]))) {
      stop(sprintf("parameter vector length mismatch: in %s, length(%s)==%d, should be %d", sQuote("start"), p, Ls, Lp),
           call. = FALSE)
    }
    parameters[[p]] <- start[[p]]
  }

  return(parameters)
}

##' Extract info from formulas, reTrms, etc., format for TMB
##' @inheritParams glmmTMB
##' @param combForm combined formula
##' @param mf call to model frame
##' @param fr model frame
##' @param yobs observed y
##' @param respCol response column
##' @param weights model weights (for binomial-type models, used as size/number of trials)
##' @param family family object
##' @param se (logical) compute standard error?
##' @param call original \code{glmmTMB} call
##' @param ziPredictCode zero-inflation code
##' @param doPredict flag to enable sds of predictions
##' @param whichPredict which observations in model frame represent predictions
##' @param sparseX see \code{\link{glmmTMB}}
##' @param old_smooths (optional) smooth components from a previous fit: used when constructing a new model structure for prediction
##' from an existing model. A list of smooths for each model component; each smooth has sm and re elements
##' @param priors see \code{\link{priors}}
##' @keywords internal
mkTMBStruc <- function(formula, ziformula, dispformula,
                       combForm,
                       mf, fr,
                       yobs,
                       respCol,
                       ## no conditional offset argument
                       ##  (should be stored in model frame)
                       weights = NULL,
                       contrasts,
                       family,
                       se=NULL,
                       call=NULL,
                       verbose=NULL,
                       ziPredictCode="corrected",
                       doPredict=0,
                       whichPredict=integer(0),
                       aggregate=factor(),
                       REML=FALSE,
                       start=NULL,
                       map=NULL,
                       sparseX=NULL,
                       control=glmmTMBControl(),
                       old_smooths = NULL,
                       priors = NULL) {


  if (is.null(sparseX)) sparseX <- logical(0)
  for (component in c("cond", "zi", "disp")) {
      if (!component %in% names(sparseX)) {
          sparseX[[component]] <- FALSE
      }
  }
  ## make sure the order is right!
  sparseX <- sparseX[c("cond","zi","disp")]

  ## FIXME: (1) should use proper tryCatch below
  if (!is(family,"family")) {
      ## if family specified as list
      ## if specified as character or function, should have been converted
      ## to a list with class "family" upstream ...

      if (is.list(family)) {
          warning("specifying ",sQuote("family")," as a plain list is deprecated")
      }
      fname <- family$family
      args <- family["link"]
      ff <- try(do.call(fname,args),silent=TRUE)
      if (!inherits(ff,"try-error")) {
          family <- ff
      } else {
          ## fallback: add link information to family
          ## FIXME: is this ever used?
          if (is.null(family$linkfun)) {
              family <- c(family,make_link(family$link))
          }
      }
  }

    ## Handle ~0 dispersion for gaussian family.
    mapArg <- map
    dispformula.orig <- dispformula ## Restore when done
    # family$family contains the *name* of the family
    if ( usesDispersion(family$family) && (dispformula == ~0) ) {
        if (family$family != "gaussian")
            stop("~0 dispersion not implemented for ",
                 sQuote(family$family),
                 " family")
        ## FIXME: Depending on the final estimates, we should somehow
        ## check that this fixed dispersion is small enough.
        betadisp_init <- control$zerodisp_val
        dispformula[] <- ~1
        mapArg <- c(mapArg,list(betadisp = factor(NA))) ## Fix betadisp
    } else {
        betadisp_init <- 0
    }

    ## Ignore 'dispformula' argument for non-dispersion families.
    if ( ! usesDispersion(family$family) ) {
        ## if ( dispformula != ~0 &&
        ##      dispformula != ~1 )
        ##     warning(sprintf("dispersion parameter ignored for family %s",
        ##                     sQuote(family)))
        dispformula[] <- ~0
    }

    ## ordinal family: the thresholds take the place of the intercept, so
    ## the model matrix must carry an intercept column (fixed to zero
    ## below). An intercept-free formula is fitted with the intercept
    ## added; ordinal::clm and MASS::polr give the same warning and the
    ## same fit but keep the intercept-free coding and drop an aliased
    ## column. The amended formula is what modelInfo$allForm stores, so
    ## predict() with newdata uses it
    if (family$family == "ordinal" &&
        attr(terms(formula), "intercept") == 0) {
        ## a user 'beta' map or start vector is sized and ordered for the
        ## intercept-free model matrix; the added intercept column would
        ## shift it onto the wrong coefficients
        if (!is.null(mapArg[["beta"]]) ||
            (is.list(start) && !is.null(start[["beta"]]))) {
            stop("the ordinal family needs an intercept in 'formula' ",
                 "(it is fixed to zero and absorbed into the thresholds): ",
                 "include it before supplying 'beta' in 'map' or 'start', ",
                 "since the intercept column changes the coefficient ",
                 "positions")
        }
        warning("an intercept is needed and assumed in 'formula' for the ",
                "ordinal family (it is fixed to zero and absorbed into ",
                "the thresholds)")
        ## predict() passes a one-sided formula, which update() would
        ## otherwise turn into `. ~ x`
        formula <- if (length(formula) == 3L) {
                       update(formula, . ~ . + 1)
                   } else update(formula, ~ . + 1)
    }

    ## fixme: may need to modify here, or modify getXReTrms, for smooth-term prediction
    condList  <- getXReTrms(formula, mf, fr, type="conditional", contrasts=contrasts, sparse=sparseX[["cond"]],
                            old_smooths = old_smooths$cond)
    ziList    <- getXReTrms(ziformula, mf, fr, type="zero-inflation", contrasts=contrasts, sparse=sparseX[["zi"]],
                            old_smooths = old_smooths$zi)
    dispList  <- getXReTrms(dispformula, mf, fr, type="dispersion", contrasts=contrasts, sparse=sparseX[["disp"]],
    												old_smooths = old_smooths$disp)

    nRE <- vapply(list(condList, ziList, dispList),
                  function(x) length(x[["ss"]]), FUN.VALUE = numeric(1))
    nREtot <- sum(nRE)
    full_cor <- control$full_cor %||% TRUE
    if (!length(full_cor) %in% c(1, nREtot)) stop("length of control$full_cor should be 1 or equal to the total number of random effect terms ",
                                               sprintf("%d != 1 or %d", length(full_cor), nREtot))
    full_cor <- rep(full_cor, length.out = nREtot)
    fc_list <- split(full_cor, factor(rep(1:3, times = nRE), levels=1:3))
    condReStruc <- with(condList, getReStruc(reTrms, ss, aa, reXterms, fr, fc_list[[1]]))
    ziReStruc <- with(ziList, getReStruc(reTrms, ss, aa, reXterms, fr, fc_list[[2]]))
    dispReStruc <- with(dispList, getReStruc(reTrms, ss, aa, reXterms, fr, fc_list[[3]]))
    
    grpVar <- with(condList, getGrpVar(reTrms$flist))

   nobs <- nrow(fr)
    
   if (is.null(weights)) weights <- rep(1, nobs)

  size <- numeric(0)
    
  ## binomial family:
  ## binomial()$initialize was only executed locally
  ## yobs could be a factor -> treat as binary following glm
  ## yobs could be cbind(success, failure)
  ## yobs could be binary
  ## (yobs, weights) could be (proportions, size)
  ## On the C++ side 'yobs' must be the number of successes.
  if ( binomialType(family$family) ) {
    if (is.factor(yobs)) {
      ## following glm, ‘success’ is interpreted as the factor not
      ## having the first level (and hence usually of having the
      ## second level).
      yobs <- pmin(as.numeric(yobs)-1,1)
      size <- rep(1, nobs)
    } else {
      if(is.matrix(yobs)) { # yobs=cbind(success, failure)
        size <- yobs[,1] + yobs[,2]
        yobs <- yobs[,1] #successes
      } else {
          ## previously tested for binary data
          ## shouldn't need to do this, as weights is a vector of ones
          ## by default (see NEWS for 1.1.8-9000/1.1.9)
          yobs <- weights*yobs
          size <- weights
          weights <- rep(1.0, nobs)
      }
    }
  }

  ## ordinal family: response is an ordered factor (or 1-based integer
  ## codes); convert to numeric category codes 1..K for the TMB side and
  ## keep the level labels for prediction/simulation
  ord_levels <- NULL
  if (family$family == "ordinal") {
    if (is.factor(yobs)) {
      ord_levels <- levels(yobs)
      yobs <- as.numeric(yobs)
      attr(ord_levels, "factor_response") <- TRUE
    } else {
      ord_levels <- as.character(seq_len(max(yobs, na.rm = TRUE)))
      attr(ord_levels, "factor_response") <- FALSE
      if (length(whichPredict) == 0) {
        warning("ordinal response given as integer codes: the number of ",
                "categories is inferred as max(response) = ",
                length(ord_levels), "; use an ordered factor to declare ",
                "the levels explicitly (e.g. if the top category is ",
                "unobserved in these data)")
      }
    }
    if (length(ord_levels) < 2) {
      stop("ordinal response must have at least two levels")
    }
  }


  denseXval <- function(component,lst) if (sparseX[[component]]) matrix(nrow=0,ncol=0) else lst$X
  ## need a 'dgTMatrix' (double, general, Triplet representation)
  sparseXval <- function(component,lst) {
    if (sparseX[[component]]) lst$X else nullSparseMatrix()
  }

  ## don't want to destroy user-specified prior info by writing
  ##  over; we want the user-spec version in modelInfo

  Xlist <- list(X = denseXval("cond",condList),
                  XS = sparseXval("cond",condList),
                  Xzi = denseXval("zi",ziList),
                  XziS = sparseXval("zi",ziList),
                  Xdisp = denseXval("disp",dispList),
                  XdispS = sparseXval("disp",dispList))

  if (control$rank_check %in% c('warning','stop','adjust')) {
      Xlist <- .checkRankX(Xlist, control$rank_check)
  }

  ## FIXME: would be nice to be able to get this with less info
  ## (for external testing etc.) but ... ??

  comb_re <- function(component) {
      restruc <- get(paste0(component, "ReStruc"))
      rList <- get(paste0(component, "List"))
      res <- lapply(seq_along(restruc), function(i) c(restruc[[i]], list(cnms = rList$reTrms$cnms[[i]])))
      names(res) <- names(restruc)
      res
  }
  re_info <- list(cond = comb_re("cond"), zi = comb_re("zi"))

  ## isolate names for localizing priors
  get_fixnm <- function(x) c(colnames(x[[1]]), colnames(x[[2]]))
    
  fix_nms <- list(cond = get_fixnm(Xlist[c("X", "XS")]),
                  zi = get_fixnm(Xlist[c("Xzi", "XziS")]),
                  disp = get_fixnm(Xlist[c("Xdisp", "XdispS")]))

  ## easy way to get lengths of theta of individual components??
  prior_struc <- proc_priors(priors, info = list(fix = fix_nms, re = re_info))

  data.tmb <- namedList(
    ## random-effect (Z), dense and sparse model matrices    
    Z = condList$Z,
    Zzi = ziList$Z,
    Zdisp=dispList$Z,
    
    ## use c() on yobs, size to strip attributes such as 'AsIs'
    ##  (which confuse MakeADFun)
    yobs = c(yobs),
    respCol,
    ## strip attributes from various components ...
    offset = c(condList$offset),
    zioffset = c(ziList$offset),
    dispoffset = c(dispList$offset),
    weights = c(weights),
    size = c(size),
    
    ## information about random effects structure
    terms = condReStruc,
    termszi = ziReStruc,
    termsdisp = dispReStruc,
    family = .valid_family[family$family],
    link = .valid_link[family$link],
    family_name = family$family,
    link_name = family$link,
    ## combinomial: 0 = log link on dispersion (default, nu > 0),
    ##               1 = identity link (allows nu in R, U-shape regime)
    ## defined as 'disp_Link' rather than 'disp_link' to avoid
    ##  confusing `make enum-update`
    combinom_disp_Link = if (family$family == "combinomial" &&
                              isTRUE(family$allow_negative_nu)) 1L else 0L,
    ziPredictCode = .valid_zipredictcode[ziPredictCode],
    doPredict = doPredict,
    whichPredict = whichPredict,
    aggregate = aggregate
  )

    ## add X matrices, prior info
    data.tmb <- c(data.tmb, Xlist, prior_struc)

  ## identify covariance structures that have non-default theta values
  ndThetaStruc <- function(lst) any(lst$ss %in% c("rr", "propto", "equalto"))

  getVal <- function(obj, component)
    vapply(obj, function(x) x[[component]], numeric(1))

  ## safer initialization for link functions that might give
  ##  illegal predictions for certain families
  ##  (sqrt() behaves weirdly for beta=0
  ##    [because inverse-link is symmetric around 0?]
  beta_init <-  if (family$link %in% c("identity","inverse","sqrt")) 1 else 0

  rr0 <- function(n) {
     if (is.null(n)) numeric(0) else rep(0, n)
  }

  ## Extra family specific parameters

  if (family$family == "ordinal") {
      ## K-1 increasing thresholds via a softmax parameterization:
      ## psi are log-weights (with the logit link, of the K baseline category
      ## probabilities; last fixed to 0) and theta = qlogis(cumsum(softmax(c(psi, 0)))).
      ## psi = 0 starts from equiprobable categories (cf. ordinal::clm)
      psi_init <- rr0(length(ord_levels) - 1L)
  } else {
      psiLength <- find_psi(family$family)
      psi_init <- if (family$family == "ordbeta") c(-1, 1) else rr0(psiLength)
  }

  # theta is 0, 1 for rr_covstruct
  # theta is parameterised to corr matrix for propto
  t01 <- function(ndTheta, ReStruc, List = NULL){

    nt <- sum(getVal(ReStruc, "blockNumTheta"))
    theta <- rr0(nt)
    
    if (ndTheta) {
      blockNumTheta <- getVal(ReStruc,"blockNumTheta")
      blockCode  <- getVal(ReStruc, "blockCode")
      thetaseq <- rep.int(seq_along(blockNumTheta), blockNumTheta)
      tl <- split(theta, thetaseq)
      for(i in 1:length(blockCode)){
        if(names(.valid_covstruct)[match(blockCode[i], .valid_covstruct)]=="rr") # if rr start theta at 1
          tl[[i]] <- rep(1, blockNumTheta[i])
        else if(names(.valid_covstruct)[match(blockCode[i], .valid_covstruct)]=="propto") { # if propto then set theta to be transformed values
          a <- List[["aa"]][[i]]
          tl[[i]] <- c(as.theta.vcov(a), 0) # last theta is lambda (proportional parameter)
        } #end else if propto
        
        else if(names(.valid_covstruct)[match(blockCode[i], .valid_covstruct)]=="equalto") { # if equalto then get vcov values
          a <- List[["aa"]][[i]]
          tl[[i]] <- as.theta.vcov(a) 
        } #end else if equalto
      } #end for loop
      theta <- unlist(tl, use.names = F)
    }
    return(theta)
  }

  parameters <- with(data.tmb,
                     list(
                       beta    = rep(beta_init, max(ncol(X), ncol(XS))),
                       betazi  = rr0(max(ncol(Xzi),ncol(XziS))),
                       betadisp= rep(betadisp_init, max(ncol(Xdisp),ncol(XdispS))),
                       b       = rep(beta_init, ncol(Z)),
                       bzi     = rr0(ncol(Zzi)),                       
                       bdisp   = rep(betadisp_init, ncol(Zdisp)),
                       theta   = t01(ndTheta = ndThetaStruc(condList), condReStruc, condList),
                       thetazi = t01(ndTheta = ndThetaStruc(ziList), ziReStruc, ziList),                       
                       thetadisp = t01(ndTheta = ndThetaStruc(dispList), dispReStruc, dispList),
                       psi  = psi_init
                     ))

  parameters <- smoothStart(parameters, condList, condReStruc, data.tmb,
                            family, mapArg)

  ## ordinal family: a fixed-effect intercept is redundant with the
  ## thresholds; fix it to zero (it is absorbed into the thresholds)
  if (family$family == "ordinal") {
      Xnames <- colnames(if (sparseX[["cond"]]) data.tmb$XS else data.tmb$X)
      icpt <- which(Xnames == "(Intercept)")
      ## [["beta"]], not $beta: $ would partially match a user map on
      ## betazi or betadisp and skip the intercept map (GH #1348)
      if (length(icpt) == 1L && is.null(mapArg[["beta"]])) {
          betamap <- seq_along(parameters$beta)
          betamap[icpt] <- NA
          mapArg <- c(mapArg, list(beta = factor(betamap)))
          parameters$beta[icpt] <- 0
      }
  }

  if(!is.null(start) || !is.null(control$start_method$method)){
    parameters <- startParams(parameters,
                              formula, ziformula, dispformula,
                              fr,
                              yobs = data.tmb$yobs,
                              weights = data.tmb$weights,
                              size = data.tmb$size,
                              Xdisp = data.tmb$Xdisp,
                              XdispS = data.tmb$XdispS,
                              family,
                              condReStruc,
                              start = start,
                              sparseX = sparseX,
                              start_method = control$start_method)
  }

  
  ### Change mapping for propto 
  for (component in c("cond", "zi", "disp")) {
    rList <- get(paste0(component, "List"))
    if(length(rList$ss) > 0 && any(rList$ss %in% c("propto", "equalto") )){
      restruccomp <- get(paste0(component, "ReStruc"))
      mapArg.orig <- mapArg
      mapArg <- map.theta.propto(restruccomp, mapArg.orig, component)
    }
  }

  randomArg <- c(if(ncol(data.tmb$Z)   > 0) "b",
                 if(ncol(data.tmb$Zzi) > 0) "bzi",
  							 if(ncol(data.tmb$Zdisp) > 0) "bdisp")
  ## REML
  if (REML) randomArg <- c(randomArg, "beta")
  dispformula <- dispformula.orig ## May have changed - restore
  return(namedList(data.tmb, parameters, mapArg, randomArg, grpVar,
            condList, ziList, dispList,
  					condReStruc, ziReStruc, dispReStruc,
            family, contrasts, respCol, ord_levels,
            allForm=namedList(combForm,formula,ziformula,dispformula),
            fr, se, call, verbose, REML, map, sparseX, priors))
}

##' Create X and random effect terms from formula
##' @param formula current formula, containing both fixed & random effects
##' @param mf matched call
##' @param fr full model frame
##' @param ranOK random effects allowed here?
##' @param type label for model type
##' @param contrasts a list of contrasts (see ?glmmTMB)
##' @param sparse (logical) return sparse model matrix?
##' @param old_smooths smooth information from a prior model fit (for prediction)
##' @return a list composed of
##' \item{X}{design matrix for fixed effects}
##' \item{Z}{design matrix for random effects}
##' \item{reTrms}{output from \code{\link[reformulas]{mkReTrms}}, possibly augmented with information about \code{mgcv}-style smooth terms}
##' \item{ss}{splitform of the formula}
##' \item{aa}{additional arguments, used to obtain rank}
##' \item{terms}{terms for the fixed effects}
##' \item{offset}{offset vector, or vector of zeros if offset not specified}
##' \item{reXterms}{terms for the model matrix in each RE term}
##'
##' @importFrom stats model.matrix contrasts
##' @importFrom methods new
##' @importFrom mgcv smoothCon smooth2random s PredictMat
##' @importFrom reformulas inForm findbars nobars noSpecials sub_specials addForm findbars_x anySpecial RHSForm RHSForm<- extractForm reOnly no_specials splitForm addForm0 makeOp
##' @importFrom utils head
##' @importFrom methods as
getXReTrms <- function(formula, mf, fr, ranOK=TRUE, type="",
                       contrasts, sparse=FALSE, old_smooths = NULL) {

    has_re <- !is.null(findbars_x(formula))
    has_smooths <- anySpecial(formula, specials = "s")

    ## fixed-effects model matrix X -
    ## remove random effect parts from formula:
    fixedform <- formula
    RHSForm(fixedform) <- nobars(RHSForm(fixedform))

    terms <- NULL ## make sure it's empty in case we don't set it

    nobs <- nrow(fr)

    ## check for empty fixed form
    ## need to ignore environments when checking!
    ##  ignore.environment= arg only works with closures
    idfun <- function(x,y) {
        environment(x) <- emptyenv()
        environment(y) <- emptyenv()
        return(identical(x,y))
    }

    if (idfun(RHSForm(fixedform, as.form=TRUE), ~ 0) ||
        idfun(RHSForm(fixedform, as.form=TRUE), ~ -1)) {
        X <- matrix(ncol=0, nrow=nobs)
        offset <- rep(0,nobs)
    } else {
        ## check for mgcv-style smooth terms, adjust accordingly ...
        if (has_smooths) {

            ## extract s() terms
            smooth_terms <- findbars_x(fixedform, default.special = NULL, target = "s")
            ## *remove* s() terms from fixed formula
            fixedform <- noSpecials(fixedform, specials = "s")

            ## FIXME: could be fragile about eval environments (how
            ##  far up do we have to go with eval.parent? Or do we
            ##  use the environment of the formula?
            if (!is.null(old_smooths)) {
                ## we are predicting, want to use old smooths rather than constructing new ones
                smooth_terms2 <- lapply(old_smooths[lengths(old_smooths)>0],
                                        function(s) {
                                            if (is.null(s)) return(NULL)
                                            X <- PredictMat(s$sm, fr)   ## get prediction matrix for new data
                                            ## transform to r.e. parameterization
                                            if (!is.null(s$re$trans.U)) X <- X%*%s$re$trans.U
                                            X <- t(t(X)*s$re$trans.D)
                                            ## re-order columns according to random effect re-ordering...
                                            X[,s$re$rind] <- X[,s$re$pen.ind!=0] 
                                            ## re-order penalization index in same way  
                                            pen.ind <- s$re$pen.ind; s$pen.ind[s$re$rind] <- pen.ind[pen.ind>0]
                                            ## start return object...
                                            s_new <- list(re = list(rand=list(), Xf=X[,which(s$re$pen.ind==0),drop=FALSE]))
                                            for (i in 1:length(s$re$rand)) { ## loop over random effect matrices
                                                s_new$re$rand[[i]] <- X[, which(pen.ind==i), drop=FALSE]
                                                attr(s_new$re$rand[[i]], "s.label") <- attr(s$re$rand[[i]], "s.label")
                                            }
                                            names(s_new$re$rand) <- names(s$re$rand)
                                            return(s_new)
                                        })
            } else {
                ## new smooths
                smooth_terms2 <- lapply(smooth_terms,
                    function(tt) {
                        ## ‘smoothCon’ returns a list of smooths because factor ‘by’
                        ## variables result in multiple copies of a smooth, each multiplied
                        ## by the dummy variable associated with one factor level.

                        sm <- eval(bquote(mgcv::smoothCon(.(tt),
                                                          ## don't want intercept etc ...
                                                          absorb.cons = TRUE,
                                                          data=fr)))
                        if (length(sm)>1) stop("can't handle 'by' arguments in smooths yet")
                        sm <- sm[[1]]
                        list(sm = sm,
                             ## FIXME: will vnames ("a vector of names
                             ## to avoid as dummy variable names in the
                             ## random effects form") ever be non-empty?
                             re = mgcv::smooth2random(sm, vnames = "", type = 2))
                    })
                    
            } ## create (new) smooth terms
        } ## has_smooths

        
        tt <- terms(fixedform)
        pv <- attr(mf$formula,"predvars")
        attr(tt, "predvars") <- fix_predvars(pv,tt)
        mf$formula <- tt
        terms_fixed <- terms(eval(mf,envir=environment(fixedform)))
        terms <- list(fixed=terms(terms_fixed))
        if (!sparse) {
            X <- model.matrix(noSpecials(fixedform, specials = "offset"),
                              fr, contrasts)
        } else {
            X <- Matrix::sparse.model.matrix(noSpecials(fixedform, specials = "offset"), fr, contrasts)
            ## FIXME? ?sparse.model.matrix recommends MatrixModels::model.Matrix(*,sparse=TRUE)
            ##  (but we may not need it, and would add another dependency etc.)
        }
        if (has_smooths) {
            if (sparse) warning("smooth terms may not be compatible with sparse X matrices")
            for (si in seq_along(smooth_terms2)) {
                cnm <- colnames(X)  ## need to update cnm after each added term ...
                s <- smooth_terms2[[si]]
                ## indices within the beta vector corresponding to this smooth
                ## (where do we put this?)
                beta_ind <- ncol(X) + seq(ncol(s$re$Xf))
                if (ncol(s$re$Xf) == 0) next
                snm <- attr(s$re$rand$Xr, "s.label")
                X <- cbind(X, s$re$Xf)
                colnames(X) <- c(cnm, paste0(snm, seq.int(ncol(s$re$Xf))))
                ## store indices in smooth object
                ## FIXME: where does this get stored?
                smooth_terms2[[si]]$re$beta_ind <- beta_ind
            }
        }
        
        ## will be 0-column matrix if fixed formula is empty
        offset <- rep(0,nobs)
        if (inForm(fixedform,quote(offset))) {
            ## hate to match offset terms with model frame names
            ##  via deparse, but since that what was presumably done
            ##  internally to get the model frame names in the first place ...
            for (o in extractForm(fixedform,quote(offset))) {
                offset_nm <- deparse1(o)
                ## don't think this will happen, but ...
                if (length(offset_nm)>1) {
                    stop("trouble reconstructing offset name")
                }
                offset <- offset + fr[[offset_nm]]
            }
        }
    }

    ## ran-effects model frame (for predvars)
    ## important to COPY formula (and its environment)?
    ranform <- formula

    if (!has_re && !has_smooths) {
        reTrms <- reXterms <- NULL
        Z <- new("dgCMatrix",Dim=c(as.integer(nobs),0L)) ## matrix(0, ncol=0, nrow=nobs)
        aa <- integer(0) #added for rr to get rank
        ss <- integer(0)
    } else {

        ## FIXME: check whether predvars are carried along correctly in terms
        if (!ranOK) stop("no random effects allowed in ", type, " term")
        ## FIXME: could use doublevert_split = FALSE here to preserve
        ##  || -> diag() behaviour if we wanted (with new reformulas version)
        RHSForm(ranform) <- subbars(RHSForm(reOnly(formula)))

        if (has_re) {
            mf$formula <- ranform
            ## no_specials so that mkReTrms can handle it
            reTrms <- mkReTrms(no_specials(
                findbars_x(formula)),
                fr, reorder.terms=FALSE, calc.lambdat=FALSE, sparse = TRUE)
        } else {
            ## dummy elements
            reTrms <- list(Ztlist = list(), flist = list(), cnms = list(),
                           theta = list())
        }

        ## formula <- Reaction ~ s(Days) + (1|Subject)
        ss <- splitForm(formula, specials = c(names(.valid_covstruct), "s"))

        ## contains: c("Zt", "theta", "Lind", "Gp", "lower", "Lambdat", "flist", "cnms", "Ztlist", "nl")
        ## we only need "Zt", "flist", "Gp", "cnms", "Ztlist" (I think)
        ##
        ## "theta", "Lind", "lower", "Lambdat", "nl" (?) are lme4-specific

        ## need to fill in smooth terms in **correct locations**
        ## do we need to reconstitute
        ## post-process mkReTrms to add smooths (incorporate in mkReTrms?)
        if (has_smooths) {
            ns <- length(ss$reTrmClasses)
            augReTrms <- list(Ztlist = vector("list", ns),
                              flist = vector("list", ns),
                              cnms = vector("list", ns),
                              smooth_info = vector("list", ns))
            barpos <- which(ss$reTrmClasses != "s")
            nonbarpos <- which(ss$reTrmClasses == "s")
            for (p in c("Ztlist", "flist", "cnms")) {
                ## fill in values from traditional (bar-containing) REs
                augReTrms[[p]][barpos] <- reTrms[[p]]
                names(augReTrms[[p]])[barpos] <- names(reTrms[[p]])
            }
            ## This code *would* set one theta value for each smooth
            ## glmmTMB doesn't use the theta component anyway --
            ## and these computations break because mkReTrms doesn't know
            ## about specials, assumes ntheta = (nlev*(nlev+1)/2)
            ## for each smooth
            ##
            ## augReTrms$theta <- rep(0, ## default value 
            ##                        sum(lengths(reTrms$theta)) +
            ##                        length(nonbarpos))
            ## augReTrms$theta[barpos] <- reTrms$theta

            ## only need one 'dummy' factor for all the smooth terms
            ff <- factor(rep(1, nobs))
            augReTrms$flist <- c(reTrms$flist, list(dummy = ff))
            avec <- rep(NA_integer_, ns)
            avec[barpos] <- attr(reTrms$flist, "assign")
            ## mkReTrms returns more than we need (some is for lme4)
            ##  ... which bits are actually used hereafter?
            avec[nonbarpos] <-  length(augReTrms$flist)
            attr(augReTrms$flist, "assign") <- avec
            ## Zt has coefficients in rows, observations in columns.
            ncoef_fun <- function(x) if (is.null(x)) 0L else nrow(x)
            b_lens <- vapply(augReTrms$Ztlist, ncoef_fun, FUN.VALUE = integer(1))
            for (i in seq_along(smooth_terms2)) {
                s <- smooth_terms2[[i]]
                pos <- nonbarpos[i]
                Zt <- as(t(s$re$rand$Xr), "dgCMatrix")
                b_lens[pos] <- nrow(Zt)
                b_ind <- sum(b_lens[seq_along(b_lens) < pos]) + seq_len(nrow(Zt))
                ## perhaps redundant with b indices stored elsewhere
                smooth_terms2[[i]]$re$b_ind <- b_ind
                npar <- nrow(Zt)
                augReTrms$Ztlist[[pos]] <- Zt
                nm <- attr(s$re$rand$Xr, "s.label")
                names(augReTrms$Ztlist)[pos] <- nm
                ## cnms
                augReTrms$cnms[[pos]] <- paste0("dummy", seq(npar))
                names(augReTrms$cnms)[pos] <- "dummy"
            }
            ## store smooth info in relevant spots
            for (i in seq_along(nonbarpos)) {
                augReTrms$smooth_info[[nonbarpos[i]]] <- smooth_terms2[[i]]
            }
            ## reconstitute other pieces
            augReTrms$Zt <- do.call(rbind, augReTrms$Zt)
            augReTrms$Gp <- cumsum(c(0, vapply(augReTrms$Ztlist, nrow, 0L)))

            ##
            reTrms <- augReTrms
        }

        ss$reTrmClasses[ss$reTrmClasses == "s"] <- "homdiag"
        # FIX ME: migrate this (or something like it) down to reTrms,
        ##    allow for more different covstruct types that have additional arguments
        ##  e.g. phylo(.,tree); fixed(.,Sigma)
        # FIX ME: use NA rather than 0 as a placeholder in aa?
        ## FIXME: make sure that eval() happens in the right environment/
        ##    document potential issues
        ## Changed from getting rank to extracting additional argument for propto
        get_arg <- function(v) {
          if (length(v) == 1) return(NA_real_)
          payload <- v[[2]]
          ## rabbit-hole alert. Try to evaluate payload first in model frame,
          ##  then in formula environment (... then in parent env of
          ##  formula env ... ??)
          res <- tryCatch(eval(payload, envir = fr,
                               enclos = environment(formula)),
                          error = function(e)
                            stop("can't evaluate argument ",
                                 sQuote(deparse(payload)),
                                 call. = FALSE))
          return(res)
        }
        aa <- lapply(ss$reTrmAddArgs, get_arg)

        ## terms for the model matrix in each RE term
        ## this is imperfect: it should really be done in mkReTrms/mkBlist,
        ## where we are generating these terms anyway on the way
        ## to constructing Z, but that's in lme4 so we can't change it
        ## unless absolutely necessary
        termsfun <- function(x) {
            ## this is a little magic: copying lme4:::mkBlist approach
            ff <- eval(substitute( ~ foo, list(foo = x[[2]]))) ## make formula from LHS
            tt <- try(terms(ff, data=fr), silent=TRUE)         ## construct terms
            if (inherits(tt,"try-error")) {
                stop(
                    sprintf("can't evaluate RE term %s: simplify?",
                            sQuote(deparse(ff)))
                )
            }
            tt
        }

        ## HACK: should duplicate 'homdiag' definition, keep it as 's' (or call it 'mgcv_smooth")
        ##  so we can recognize it.
        ## Here, we're using the fact that the ...AddArgs stuff is still in an unevaluated form
        drop_s <- function(f, a) {
            if (identical(a[[1]], as.symbol('s'))) NA else termsfun(f)
        }
        reXterms <- Map(drop_s, ss$reTrmFormulas, ss$reTrmAddArgs)
        
        for (i in seq_along(ss$reTrmAddArgs)) {
          if(ss$reTrmClasses[i] == "rr") {
            if (!is.na(aa[i]) & is.na(suppressWarnings(as.numeric( aa[i] )))) {
              stop("non-numeric value for reduced-rank dimension", call. = FALSE)
            }
          }
          else if(ss$reTrmClasses[i] == "propto"){
            aa[[i]] <- checkMatrix(aa = aa[[i]], cnms = reTrms$cnms[[i]], label = "propto", reXtrm = reXterms[[i]])
          }
          else if(ss$reTrmClasses[i] == "equalto"){
            aa[[i]] <- checkMatrix(aa = aa[[i]], cnms = reTrms$cnms[[i]], label = "equalto", reXtrm = reXterms[[i]])
          }
        }

        ss <- unlist(ss$reTrmClasses)

        Z <- t(reTrms$Zt)   ## still sparse ...
    }

    ## if(is.null(rankX.chk <- control[["check.rankX"]]))
    ## rankX.chk <- eval(formals(lmerControl)[["check.rankX"]])[[1]]
    ## X <- chkRank.drop.cols(X, kind=rankX.chk, tol = 1e-7)
    ## if(is.null(scaleX.chk <- control[["check.scaleX"]]))
    ##     scaleX.chk <- eval(formals(lmerControl)[["check.scaleX"]])[[1]]
    ## X <- checkScaleX(X, kind=scaleX.chk)

    ## list(fr = fr, X = X, reTrms = reTrms, family = family, formula = formula,
    ##      wmsgs = c(Nlev = wmsgNlev, Zdims = wmsgZdims, Zrank = wmsgZrank))

    namedList(X, Z, reTrms, ss, aa, terms, offset, reXterms)
}

##' Get theta parameterisation of a covariance structure
## from Balint Tamasi, TMB user's group list
## FIXME: names based on dimnames of Sigma?
#' @param Sigma a covariance matrix
#' @param corrs.only return only values corresponding to the correlation matrix parameters?
#' @return the corresponding \code{theta} parameter vector
#' @importFrom stats cov2cor
as.theta.vcov <- function(Sigma, corrs.only=FALSE) {
  logsd <- log(diag(Sigma))/2
  cr <- cov2cor(Sigma)
  cc <- chol(cr)
  cc <- cc %*% diag(1 / diag(cc))
  corrs <- cc[upper.tri(cc)]
  if (corrs.only) return(corrs)
  ret <- c(logsd,corrs)
  return(ret)
}

##' Set map values for theta to be fixed (NA) for propto
## FIXME: Will need to adjust if map is already used
#' @param ReStruc a random effects structure
#' @param map a list of mapped elements
#' @param component a character string specifying the parameter component to map
#' @return the corresponding \code{theta} parameter vector
map.theta.propto <- function(ReStruc, map, component) {
  if (is.null(map))
      params <- list()
  else
      params <- map
  
  getVal <- function(obj, component)
    vapply(obj, function(x) x[[component]], numeric(1))

  nt <- sum(getVal(ReStruc, "blockNumTheta"))
  map.theta <- c(1:nt) #initialises all parameters as separate values

  blockTheta <- getVal(ReStruc,"blockNumTheta")
  cov_code <- getVal(ReStruc, "blockCode")
  thetaseq <- rep.int(seq_along(blockTheta), blockTheta)
  tl <- split(map.theta, thetaseq)
  for(i in 1:length(cov_code)){
    if(cov_code[[i]] == 11) {
      tl[[i]][1:(blockTheta[i] - 1)] <- rep(NA, blockTheta[i] - 1)
    } else if(cov_code[[i]] == 15) { #for equalto
      tl[[i]][1:(blockTheta[i])] <- rep(NA, blockTheta[i])
    }
  }
  map.theta <- unlist(tl, use.names = FALSE)
  if(component == "cond")
    params$theta <- factor(map.theta)
  else
      params[[paste0("theta", component)]] <- factor(map.theta)

  return(params)
}

##' Extract grouping variables for random effect terms from a factor list
##' @title Get Grouping Variable
##' @param x "flist" object; a data frame of factors including an \code{assign} attribute
##' matching columns to random effect terms
##' @return character vector of grouping variables
##' @keywords internal
##' @examples
##' data(cbpp,package="lme4")
##' cbpp$obs <- factor(seq(nrow(cbpp)))
##' rt <- lme4::glFormula(cbind(size,incidence-size)~(1|herd)+(1|obs),
##'   data=cbpp,family=binomial)$reTrms
##' getGrpVar(rt$flist)
##' @export
getGrpVar <- function(x)
{
  assign <- attr(x,"assign")
  names(x)[assign]
}

##' Calculate random effect structure
##' Calculates number of random effects, number of parameters,
##' block size and number of blocks.  Mostly for internal use.
##' @param reTrms random-effects terms list
##' @param ss a vector of character strings indicating a valid covariance structure (one for each RE term).
##' Must be one of \code{names(glmmTMB:::.valid_covstruct)};
##' default is to use an unstructured  variance-covariance
##' matrix (\code{"us"}) for all blocks).
##' @param reXterms terms objects corresponding to each RE term
##' @param fr model frame
##' @param aa additional arguments (i.e. rank, or var-cov matrix)
##' @inheritParams glmmTMBControl
##' @return a list
##' \item{blockNumTheta}{number of variance covariance parameters per term}
##' \item{blockSize}{size (dimension) of one block}
##' \item{blockReps}{number of times the blocks are repeated (levels)}
##' \item{covCode}{structure code}
##' \item{simCode}{simulation code; should we "zero" (set to zero/ignore), "fix" (set to existing parameter values), "random" (draw new random deviations)?}
##' \item{fullCor}{logical vector (compute/store full correlation matrix?)}
##' @examples
##' data(sleepstudy, package="lme4")
##' rt <- lme4::lFormula(Reaction~Days+(1|Subject)+(0+Days|Subject),
##'                     sleepstudy)$reTrms
##' rt2 <- lme4::lFormula(Reaction~Days+(Days|Subject),
##'                     sleepstudy)$reTrms
##' getReStruc(rt)
##' getReStruc(rt2)
##' @importFrom stats setNames dist .getXlevels
##' @export
getReStruc <- function(reTrms, ss=NULL, aa=NULL, reXterms=NULL, fr=NULL, full_cor=NULL) {

    ## information from ReTrms is contained in cnms, flist elements
    ## cnms: list of column-name vectors per term
    ## flist: data frame of grouping variables (factors)
    ##   'assign' attribute gives match between RE terms and factors
    if (is.null(reTrms)) return(list())
    
    ## Get info on sizes of RE components

    assign <- attr(reTrms$flist,"assign")
    nreps <- vapply(assign,
                    function(i) length(levels(reTrms$flist[[i]])),
                    0)
    blksize <- diff(reTrms$Gp) / nreps
    ## figure out number of parameters from block size + structure type

    if (is.null(ss)) {
        ss <- rep("us",length(blksize))
    }

    if (is.null(aa)) {
        aa <- rep(NA, length(blksize))
    }

    getRank <- function(cov_name, a) {
        if (cov_name != "rr") return(0) 
        if (is.na(a)) return(2) #default rank is 2 [FIXME: don't hard-code here; specify upstream]
        return(a)
    }

    blkrank <- mapply(getRank, ss, aa)
    
    parFun <- function(struc, blksize, blkrank) {
        switch(as.character(struc),
               "diag" = blksize, # (heterogenous) diag
               "us" = blksize * (blksize+1) / 2,
               "cs" = blksize + 1,
               "ar1" = 2,
               "hetar1" = blksize + 1,
               "ou" = 2,
               "exp" = 2,
               "gau" = 2,
               "mat" = 3, 
               "toep" = 2 * blksize - 1,
               "rr" = blksize * blkrank - (blkrank - 1) * blkrank / 2, #rr
               "homdiag" = 1,  ## (homogeneous) diag
               "propto" = blksize * (blksize+1) / 2 + 1, #propto (same as us, plus one extra for proportional param)
               "homcs" = 2,
               "homtoep" = blksize,
               "equalto" = blksize * (blksize+1) / 2, #equalto (same as us)
               "indisting" = {
                 k_ind <- blksize / 2
                 k_ind + k_ind^2
               },
               stop(sprintf("undefined number of parameters for covstruct '%s'", struc))
               )
    }
    blockNumTheta <- mapply(parFun, ss, blksize, blkrank, SIMPLIFY=FALSE)

    covCode <- .valid_covstruct[ss]

    ## set simulation code to 'random' for all RE by default
    simCode <- rep(.valid_simcode[["random"]], length(ss))

    ans <- list()
    for (i in seq_along(ss)) {
        tmp <- list(blockReps = nreps[i],
                    blockSize = blksize[i],
                    blockNumTheta = blockNumTheta[[i]],
                    blockCode = covCode[i],
                    blockName = ss[i],
                    simCode = simCode[i],
                    fullCor = as.integer(full_cor[i])
                    )
        if(ss[i] %in% c("ar1", "hetar1")) {
            ## FIXME: Keep this warning ?
            if (any(reTrms$cnms[[i]][1] == "(Intercept)") )
                warning(paste0(ss[i], "() not meaningful with intercept"))
            if (length(.getXlevels(reXterms[[i]],fr))!=1) {
                stop(paste0(ss[i], "() expects a single, factor variable as the time component"))
            }
        } else if(ss[i] == "ou") {
            times <- parseNumLevels(reTrms$cnms[[i]])
            if (ncol(times) != 1)
                stop("'ou' structure is for 1D coordinates only.")
            if (is.unsorted(times, strictly=TRUE))
                stop("'ou' is for strictly sorted times only.")
            tmp$times <- drop(times)
        } else if(ss[i] %in% c("exp", "gau", "mat")){
            coords <- parseNumLevels(reTrms$cnms[[i]])
            tmp$dist <- as.matrix( dist(coords) )
        }
        ans[[i]] <- tmp
    }
    names(ans) <- names(reTrms$Ztlist)

    return(ans)
}

.noDispersionFamilies <- c("binomial", "poisson", "truncated_poisson", "bell", "ordinal")

## number of additional/shape parameters (default = 0)
## NOTE: the ordinal family is not registered here because its psi length
## is data-dependent (n. of response levels - 1); it is handled separately
## in mkTMBStruc()
.extraParamFamilies <- list('1' = c('t', 'tweedie', 'nbinom12', 'skewnormal'),
                            '2' = 'ordbeta')
find_psi <- function(f) {
    for (i in seq_along(.extraParamFamilies)) {
        if (f %in% .extraParamFamilies[[i]]) return(as.numeric(i))
    }
    return(0)
}

## BMB: why not just sigma(x)!=1.0 ... ? (redundant with sigma.glmmTMB)
usesDispersion <- function(x) {
    is.na(match(x, .noDispersionFamilies))
    ## !x %in% .noDispersionFamilies
}

.classicDispersionFamilies <- c("gaussian","Gamma","t")

## select only desired pieces from results of getXReTrms
stripReTrms <- function(xrt, whichReTrms = c("cnms","flist","smooth_info"), which="terms") {
    whichReTrms <- intersect(whichReTrms, names(xrt$reTrms)) ## not all models will have smooth_info
    c(xrt$reTrms[whichReTrms],setNames(xrt[which],which))
}

#.okWeightFamilies <- c("binomial", "betabinomial")

okWeights <- function(x) {
	TRUE
  #!is.na(match(x, .okWeightFamilies))
  ## x %in% .okWeightFamilies
}

## Families for which binomial()$initialize is used
.binomialFamilies <- c("binomial", "betabinomial", "combinomial")
binomialType <- function(x) {
  !is.na(match(x, .binomialFamilies))
}

##' Fit Models with TMB
##'
##' Fit a generalized linear mixed model (GLMM) using Template Model Builder (TMB).
##' @param formula combined fixed and random effects formula, following lme4 syntax.
##' @param data data frame (tibbles are OK) containing model variables. Not required, but strongly recommended; if \code{data} is not specified, downstream methods such as prediction with new data (\code{predict(fitted_model, newdata = ...)}) will fail. If it is necessary to call \code{glmmTMB} with model variables taken from the environment rather than from a data frame, specifying \code{data=NULL} will suppress the warning message.
##' @param family a family function, a character string naming a family function, or the result of a call to a family function (variance/link function) information. See \code{\link{family}} for a generic discussion of families or \code{\link{family_glmmTMB}} for details of \code{glmmTMB}-specific families.
##' @param ziformula a \emph{one-sided} (i.e., no response variable) formula for zero-inflation combining fixed and random effects: the default \code{~0} specifies no zero-inflation. Specifying \code{~.} sets the zero-inflation formula identical to the right-hand side of \code{formula} (i.e., the conditional effects formula); terms can also be added or subtracted. \strong{When using \code{~.} as the zero-inflation formula in models where the conditional effects formula contains an offset term, the offset term will automatically be dropped}. The zero-inflation model uses a logit link.
##' @param dispformula a \emph{one-sided} formula for dispersion combining fixed and random effects: the default \code{~1} specifies the standard dispersion given any family. The argument is ignored for families that do not have a dispersion parameter. For an explanation of the dispersion parameter for each family, see \code{\link{sigma}}. The dispersion model uses a log link. In Gaussian mixed models, \code{dispformula=~0} fixes the residual variance to be 0 (actually a small non-zero value), forcing variance into the random effects. The precise value can be controlled via \code{control=glmmTMBControl(zero_dispval=...)}; the default value is \code{sqrt(.Machine$double.eps)}.
##' @param weights weights, as in \code{glm}. Not automatically scaled to have sum 1.
##' @param offset offset for conditional model (only).
##' @param contrasts an optional list, e.g., \code{list(fac1="contr.sum")}. See the \code{contrasts.arg} of \code{\link{model.matrix.default}}.
##' @param na.action a function that specifies how to handle observations
##' containing \code{NA}s.  The default action (\code{na.omit},
##' inherited from the 'factory fresh' value of
##' \code{getOption("na.action")}) strips any observations with any
##' missing values in any variables. Using \code{na.action = na.exclude}
##' will similarly drop observations with missing values while fitting the model,
##' but will fill in \code{NA} values for the predicted and residual
##' values for cases that were excluded during the fitting process
##' because of missingness.
##' @param se whether to return standard errors.
##' @param verbose whether progress indication should be printed to the console.
##' @param doFit whether to fit the full model, or (if FALSE) return the preprocessed data and parameter objects, without fitting the model.
##' @param control control parameters, see \code{\link{glmmTMBControl}}.
##' @param REML whether to use REML estimation rather than maximum likelihood.
##' @param start starting values, expressed as a list with possible components \code{beta}, \code{betazi}, \code{betadisp} (fixed-effect parameters for conditional, zero-inflation, dispersion models); \code{b}, \code{bzi}, \code{bdisp} (conditional modes for conditional, zero-inflation, and dispersion models); \code{theta}, \code{thetazi}, \code{thetadisp} (random-effect parameters, on the standard deviation/Cholesky scale, for conditional, z-i, and disp models); \code{psi} (extra family parameters, e.g., shape for Tweedie models).
##' @param map a list specifying which parameter values should be fixed to a constant value rather than estimated. \code{map} should be a named list containing factors corresponding to a subset of the internal parameter names (see \code{start} parameter). Distinct factor values are fitted as separate parameter values, \code{NA} values are held fixed: e.g., \code{map=list(beta=factor(c(1,2,3,NA)))} would fit the first three fixed-effect parameters of the conditional model and fix the fourth parameter to its starting value. In general, users will probably want to use \code{start} to specify non-default starting values for fixed parameters. See \code{\link[TMB]{MakeADFun}} for more details.
##' @param sparseX a named logical vector containing (possibly) elements named "cond", "zi", "disp" to indicate whether fixed-effect model matrices for particular model components should be generated as sparse matrices, e.g. \code{c(cond=TRUE)}. Default is all \code{FALSE}
##' @param priors a data frame of priors, in a similar format to that accepted by the \code{brms} package; see \code{\link{priors}}
##' @param subset an optional vector specifying a subset of observations to be used in the fitting process (see \code{\link{model.frame}})
##' @importFrom stats gaussian binomial poisson nlminb as.formula terms model.weights
##' @importFrom reformulas subbars mkReTrms
##' @importFrom Matrix t
## Deliberately no @importFrom RTMB ADREPORT REPORT: RTMB (<= 2.0) registers
## an overly broad S4 solve() method that drops ... args, breaking solve()
## calls elsewhere in the session once RTMB's namespace loads. Calling
## RTMB::REPORT()/RTMB::ADREPORT() explicitly (in rtmb_tpl.R) instead of
## importing them keeps RTMB's namespace unloaded until useRTMB(TRUE) is
## actually used, instead of on every library(glmmTMB).
##' @importFrom TMB MakeADFun sdreport
##' @details
##' \itemize{
##' \item Binomial models with more than one trial (i.e., not binary/Bernoulli) can either be specified in the form \code{prob ~ ..., weights = N}, or in the more typical two-column matrix \code{cbind(successes,failures)~...} form.
##' \item Behavior of \code{REML=TRUE} for Gaussian responses matches \code{lme4::lmer}. It may also be useful in some cases with non-Gaussian responses (Millar 2011). Simulations should be done first to verify.
##' \item Because the \code{\link{df.residual}} method for \code{glmmTMB} currently counts the dispersion parameter, users should multiply this value by \code{sqrt(nobs(fit) / (1+df.residual(fit)))} when comparing with \code{lm}.
##' \item Although models can be fitted without specifying a \code{data} argument, its use is strongly recommended; drawing model components from the global environment, or using \code{df$var} notation within model formulae, can lead to confusing (and sometimes hard-to-detect) errors.
##' \item By default, vector-valued random effects are fitted with unstructured (general symmetric positive definite) variance-covariance matrices. Structured variance-covariance matrices can be specified in the form \code{struc(terms|group)}, where \code{struc} is one of
##' \itemize{
##' \item \code{diag} (diagonal, heterogeneous variance)
##' \item \code{ar1} (autoregressive order-1, homogeneous variance)
##' \item \code{hetar1} (autoregressive order-1, heterogeneous variance)
##' \item \code{cs} (compound symmetric, heterogeneous variance)
##' \item \code{homcs} (compound symmetric, homogeneous variance)
##' \item \code{ou} (* Ornstein-Uhlenbeck, homogeneous variance)
##' \item \code{exp} (* exponential autocorrelation)
##' \item \code{gau} (* Gaussian autocorrelation)
##' \item \code{mat} (* Matérn process correlation)
##' \item \code{toep} (* Toeplitz, heterogeneous variance)
##' \item \code{homtoep} (* Toeplitz, homogeneous variance)
##' \item \code{rr} (reduced-rank/factor-analytic model)
##' \item \code{homdiag} (diagonal, homogeneous variance)
##' \item \code{propto} (* proportional to user-specified variance-covariance matrix)
##' \item \code{equalto} (* equal to user-specified variance-covariance matrix)
##' \item \code{indisting} (exchangeable covariance for indistinguishable dyads; see the vignette)
##' }
##' Structures marked with * are experimental/untested. See \code{vignette("covstruct", package = "glmmTMB")} for more information.
##' \item For backward compatibility, the \code{family} argument can also be specified as a list comprising the name of the distribution and the link function (e.g. \code{list(family="binomial", link="logit")}). However, \strong{this alternative is now deprecated}; it produces a warning and will be removed at some point in the future. Furthermore, certain capabilities such as Pearson residuals or predictions on the data scale will only be possible if components such as \code{variance} and \code{linkfun} are present, see \code{\link{family}}.
##' \item Smooths taken from the \code{mgcv} package can be included in \code{glmmTMB} formulas using \code{s}; these terms will appear as additional components in both the fixed and the random-effects terms. This functionality is \emph{experimental} for now. We recommend using \code{REML=TRUE}. See \code{\link[mgcv]{s}} for details of specifying smooths (and \code{\link[mgcv]{smooth2random}} and the appendix of Wood (2004) for technical details).
##' To help models with smooths converge, starting values for the amount of
##' smoothing in the main (conditional) model are chosen using the variation in
##' the response and the smooth terms.
##' This applies to Gaussian models with an identity link; Poisson,
##' \code{nbinom1}, \code{nbinom2}, and Tweedie models with a log link;
##' binomial and beta models with a logit link; and Gamma models with a log or
##' inverse link. For Gaussian models, these starting values are used only when
##' dispersion is constant and estimated, and there is no zero inflation.
##' The new smoothing starts are not used with zero-truncated count families.
##'
##' Starting values for all other parameters,
##' including smooths in the zero-inflation and dispersion models, are unchanged.
##' If you supply \code{map = list(theta = ...)}, the automatic choice of starting
##' values is skipped for all smooths in the main model, even if your mapping only
##' refers to ordinary random effects. The previous default starts are then used.
##' Values supplied through \code{start} always take precedence.
##'
##' For non-Gaussian models, these smoothing starts are practical initial guesses.
##' They do not estimate dispersion or change its starting values.
##' The starting values for the mean and the zero-inflation part of the model are
##' unchanged. Inverse-link Gamma models can still have invalid starting means.
##' Some models, including zero-inflated models, may still benefit from values
##' supplied through \code{start}. Successful convergence is not guaranteed,
##' and trying different starts can sometimes improve the fit even when the
##' model reports convergence.
##' }
##'
##' @note
##' For more information about the \pkg{glmmTMB} package, see Brooks et al. (2017) and the \code{vignette(package="glmmTMB")} collection. For the underlying \pkg{TMB} package that performs the model estimation, see Kristensen et al. (2016).
##' @references
##' Brooks, M. E., Kristensen, K., van Benthem, K. J., Magnusson, A., Berg, C. W., Nielsen, A., Skaug, H. J., Mächler, M. and Bolker, B. M. (2017). glmmTMB balances speed and flexibility among packages for zero-inflated generalized linear mixed modeling. \emph{The R Journal}, \bold{9}(2), 378--400.
##'
##' Kristensen, K., Nielsen, A., Berg, C. W., Skaug, H. and Bell, B. (2016). TMB: Automatic differentiation and Laplace approximation. \emph{Journal of Statistical Software}, \bold{70}, 1--21.
##'
##' Millar, R. B. (2011). \emph{Maximum Likelihood Estimation and Inference: With Examples in R, SAS and ADMB.} Wiley, New York.
##' Wood, S. N. (2004) Stable and Efficient Multiple Smoothing Parameter Estimation for Generalized Additive Models. \emph{Journal of the American Statistical Association} \bold{99}(467): 673–86. \doi{10.1198/016214504000000980}

##' @useDynLib glmmTMB
##' @importFrom stats update
##' @export
##' @examples
##' \donttest{
##' (m1 <- glmmTMB(count ~ mined + (1|site),
##'   zi=~mined,
##'   family=poisson, data=Salamanders))
##' summary(m1)
##' ##' ## Zero-inflated negative binomial model
##' (m2 <- glmmTMB(count ~ spp + mined + (1|site),
##'   zi=~spp + mined,
##'   family=nbinom2, data=Salamanders))
##'
##' ## Hurdle Poisson model
##' (m3 <- glmmTMB(count ~ spp + mined + (1|site),
##'   zi=~spp + mined,
##'   family=truncated_poisson, data=Salamanders))
##'
##' ## Binomial model
##' data(cbpp, package="lme4")
##' (bovine <- glmmTMB(cbind(incidence, size-incidence) ~ period + (1|herd),
##'   family=binomial, data=cbpp))
##'
##' ## Dispersion model
##' sim1 <- function(nfac=40, nt=100, facsd=0.1, tsd=0.15, mu=0, residsd=1)
##' {
##'   dat <- expand.grid(fac=factor(letters[1:nfac]), t=1:nt)
##'   n <- nrow(dat)
##'   dat$REfac <- rnorm(nfac, sd=facsd)[dat$fac]
##'   dat$REt <- rnorm(nt, sd=tsd)[dat$t]
##'   dat$x <- rnorm(n, mean=mu, sd=residsd) + dat$REfac + dat$REt
##'   dat
##' }
##' set.seed(101)
##' d1 <- sim1(mu=100, residsd=10)
##' d2 <- sim1(mu=200, residsd=5)
##' d1$sd <- "ten"
##' d2$sd <- "five"
##' dat <- rbind(d1, d2)
##' m0 <- glmmTMB(x ~ sd + (1|t), dispformula=~sd, data=dat)
##' fixef(m0)$disp
##' c(log(5), log(10)-log(5)) # expected dispersion model coefficients
##'
##'
##' ## Using 'map' to fix random-effects SD to 10
##' m1_map <- update(m1, map=list(theta=factor(NA)),
##'                  start=list(theta=log(10)))
##' VarCorr(m1_map)
##'
##' ## smooth terms
##' data("Nile")
##' ndat <- data.frame(time = c(time(Nile)), val = c(Nile))
##' sm1 <- glmmTMB(val ~ s(time), data = ndat,
##'                REML = TRUE, start = list(theta = 5))
##' plot(val ~ time, data = ndat)
##' lines(ndat$time, predict(sm1))
##'
##' ## reduced-rank model
##' m1_rr <- glmmTMB(abund ~ Species + rr(Species + 0|id, d = 1),
##'                               data = spider_long)
##' }
glmmTMB <- function(
    formula,
    data = NULL,
    family = gaussian(),
    ziformula = ~0,
    dispformula= ~1,
    weights=NULL,
    offset=NULL,
    contrasts=NULL,
    na.action,
    se=TRUE,
    verbose=FALSE,
    doFit=TRUE,
    control=glmmTMBControl(),
    REML=FALSE,
    start=NULL,
    map=NULL,
    sparseX=NULL,
    priors=NULL,
    subset=NULL
    )
{

    ## edited copy-paste from glFormula
    ## glFormula <- function(formula, data=NULL, family = gaussian,
    ##                       subset, weights, na.action, offset,
    ##                       contrasts = NULL, mustart, etastart,
    ##                       control = glmerControl(), ...) {
    call <- mf <- mc <- match.call()

    f_name <- deparse(substitute(family))
    family <- get_family(family, f_name)
    
    fnames <- names(family)
    if (!all(c("family","link") %in% fnames))
        stop("'family' must contain at least 'family' and 'link' components")
    if (length(miss_comp <- setdiff(c("linkfun","variance"), fnames))>0) {
        warning("some components missing from ",sQuote("family"),
                ": downstream methods may fail")
    }
    if (grepl("^quasi", family$family))
        stop('"quasi" families cannot be used in glmmTMB')

    if (family$family == "ordinal" && ziformula != ~0) {
        stop("zero-inflation is not implemented for the ordinal family")
    }

    if (family$family == "ordinal" && REML) {
        ## REML integrates out 'beta' only; the thresholds (psi) are treated
        ## as fixed even though they play a role analogous to an intercept,
        ## so the correct REML definition for this family is unsettled
        warning("REML for the ordinal family integrates out the fixed effects ",
                "but not the thresholds; treat the result with caution")
    }

    if (inForm(formula, quote(`$`))) {
        warning("use of the ", sQuote("$"), " operator in formulas is not recommended")
    }

    if (missing(data)) {
        warning("use of the ", sQuote("data"), " argument is recommended")
    }

    ## extract family and link information from family object
    link <- family$link

    ## lme4 function for warning about unused arguments in ...
    ## ignoreArgs <- c("start","verbose","devFunOnly",
    ##   "optimizer", "control", "nAGQ")
    ## l... <- list(...)
    ## l... <- l...[!names(l...) %in% ignoreArgs]
    ## do.call(checkArgs, c(list("glmer"), l...))

    # substitute evaluated versions

    ## Use a private child environment (rather than parent.frame() itself)
    ## so that later code can stash objects (e.g. weights/offset, below) where
    ## model.frame() will find them without leaking them into the caller's
    ## actual environment (GH #1296). Variables not found here still resolve
    ## via the parent.frame() enclosure, so lookup behaviour is unaffected.
  validate_indisting <- function(formula, data) {
    parsed <- reformulas::splitForm(formula, allowFixedOnly = FALSE,
                                    specials = names(.valid_covstruct))
    for (i in seq_along(parsed$reTrmClasses)) {
      if (parsed$reTrmClasses[i] != "indisting") next
      re_formula <- parsed$reTrmFormulas[[i]]
      group_var  <- deparse(re_formula[[3]])
      re_lhs     <- re_formula[[2]]
      lhs_str    <- gsub("\\s+", " ",
                         paste(deparse(re_lhs), collapse = ""))
      lhs_terms  <- terms(as.formula(paste("~", lhs_str)))
      if (attr(lhs_terms, "intercept") == 1)
        stop(paste0(
          "indisting(): formula must not include an intercept.\n",
          "Use: indisting(0 + memberVar + memberVar:x | ", group_var, ")",
          "\nwhere memberVar is a factor variable with exactly 2 levels."
        ))
      re_terms <- attr(lhs_terms, "term.labels")
      if (length(re_terms) == 0)
        stop(paste0(
          "indisting(): formula has no terms.\n",
          "Use: indisting(0 + memberVar + memberVar:x | ", group_var, ")",
          "\nwhere memberVar is a factor variable with exactly 2 levels."
        ))
      member_var <- re_terms[1]
      if (!member_var %in% names(data))
        stop(paste0(
          "indisting(): first term \"", member_var, "\" not found in data.\n",
          "Use: indisting(0 + memberVar + memberVar:x | ", group_var, ")",
          "\nwhere memberVar is a factor variable with exactly 2 levels."
        ))
      if (!is.factor(data[[member_var]]))
        stop(paste0(
          "indisting(): \"", member_var, "\" must be a factor variable.\n",
          "Use: indisting(0 + memberVar + memberVar:x | ", group_var, ")",
          "\nwhere memberVar is a factor variable with exactly 2 levels."
        ))
      if (nlevels(data[[member_var]]) != 2L)
        stop(paste0(
          "indisting(): \"", member_var, "\" must have exactly 2 levels.\n",
          "Use: indisting(0 + memberVar + memberVar:x | ", group_var, ")",
          "\nwhere memberVar is a factor variable with exactly 2 levels."
        ))
      if (length(re_terms) > 1) {
        slope_terms <- re_terms[-1]
        bad <- slope_terms[!grepl(paste0("^", member_var, ":"), slope_terms)]
        if (length(bad) > 0)
          stop(paste0(
            "indisting(): all slope terms must interact with \"",
            member_var, "\".\n",
            "Unexpected terms: ", paste(bad, collapse = ", "), ".\n",
            "Use: indisting(0 + ", member_var, " + ",
            member_var, ":x | ", group_var, ")"
          ))
      }
    }
    invisible(NULL)
  }
  if (!is.null(data)) {
    for (fm in list(formula, ziformula, dispformula))
      if (inherits(fm, "formula") && length(all.vars(fm)) > 0L)
        validate_indisting(fm, data)
  }
    environment(formula) <- new.env(parent = parent.frame())
    call$formula <- mc$formula <- formula
    ## add offset-specified-as-argument to formula as + offset(...)
    ## need to evaluate offset within environment
    ## how do we figure out where offset exists/whether it has
    ## been prematurely evaluated?
    offsub <- substitute(offset)
    if (is.numeric(offsub)) {
        ## length may cause problems in formula
        data[["..offset"]] <- offset
        offsub <-quote(..offset)
    }
    if (!is.null(eval(offsub,data,
                      enclos=environment(formula)))) {
        formula <- addForm0(formula,makeOp(offsub,
                                           op=quote(offset)))
    }

    environment(ziformula) <- environment(formula)
    call$ziformula <- ziformula

    environment(dispformula) <- environment(formula)
    call$dispformula <- dispformula

    ## now work on evaluating model frame
    m <- match(c("data", "subset", "weights", "na.action", "offset"),
               names(mf), 0L)
    ## FIXME: could break if formula is not specified first ???
    mf <- mf[c(1L, m)]
    mf$drop.unused.levels <- control$drop_unused_levels
    mf[[1]] <- as.name("model.frame")
    mf$data <- data ## propagate ..offset modification?

    ## replace . in ziformula with conditional formula, ignoring offset
    if (inForm(ziformula,quote(.))) {
        ziformula <-
            update(RHSForm(noSpecials(formula, specials = "offset"),
                           as.form=TRUE),
                   ziformula)
    }

    ## want the model frame to contain the union of all variables
    ## used in any of the terms
    ## combine all formulas
    formList <- list(formula, ziformula, dispformula)
    for (i in seq_along(formList)) {
        f <- formList[[i]] ## abbreviate
        ## substitute "|" by "+"; drop specials
        f <- noSpecials(sub_specials(f), delete=FALSE, specials = c(names(.valid_covstruct), "s"))
        formList[[i]] <- f
    }
    combForm <- do.call(addForm,formList)
    environment(combForm) <- environment(formula)
    ## NB: model.frame.default() resolves 'weights'/'offset' expressions
    ## against 'data' first and environment(combForm) (== environment(formula),
    ## whose enclosure is the caller's frame) second, so no extra setup is
    ## needed here for the ordinary case where those expressions refer to
    ## columns of 'data' or objects visible to the caller. (A previous version
    ## of this code tried to pre-populate environment(combForm) with objects
    ## literally named "weights"/"offset", but that only ever matched calls of
    ## the form 'weights = weights' -- itself already resolvable through the
    ## caller's frame -- while its buggy lookup leaked stats::weights into the
    ## caller's environment when it fell through; see GH #1296.)

    mf$formula <- combForm
    fr <- eval(mf,envir=environment(formula),enclos=parent.frame())

    ## FIXME: throw an error *or* convert character to factor
    ## convert character vectors to factor (defensive)
    ## fr <- factorize(fr.form, fr, char.only = TRUE)
    ## store full, original formula & offset
    ## attr(fr,"formula") <- combForm  ## unnecessary?
    nobs <- nrow(fr)
    weights <- as.vector(model.weights(fr))

    if(!is.null(weights) & !okWeights(family$family)) {
      stop("'weights' are not available for this family.")
    }

    if (is.null(weights)) weights <- rep(1,nobs)

    ## sanity checks (skipped!)
    ## wmsgNlev <- checkNlevels(reTrms$ flist, n=n, control, allow.n=TRUE)
    ## wmsgZdims <- checkZdims(reTrms$Ztlist, n=n, control, allow.n=TRUE)
    ## wmsgZrank <- checkZrank(reTrms$Zt, n=n, control, nonSmall=1e6, allow.n=TRUE)

    ## store info on location of response variable
    respCol <- attr(terms(fr), "response")
    names(respCol) <- names(fr)[respCol]

    ## extract response variable
    ## (name *must* be 'y' to match guts of family()$initialize
    y <- drop(fr[[respCol]])
    ## extract response variable
    ## (name *must* be 'y' to match guts of family()$initialize
    if (is.matrix(y)) {
        if ( ! binomialType(family$family) ) {
            stop("matrix-valued responses are not allowed")
        }
    }

    ## (1) transform 'y' appropriately for binomial models
    ##     (2-column matrix, factor, logical -> numeric)
    ## (2) warn on non-integer values
    ## 'start' should *not* be (reset) to NULL here
    ## as far as we know (i.e. searching src/library/stats/R/family.R
    ##  in the R source), 'start' is only referred to when family="gaussian"
    ##  AND (inverse-link  & any(y==0)) OR (log-link & any(y<=0))
    ##  and then only to check whether it's NULL or not ...
    etastart <- mustart <- NULL

    ## hack initialization method to flag negative values
    if (family$family == "binomial") {
        family$initialize <- our_binom_initialize(family$family)
    }

    if (!is.null(family$initialize)) {
        local(eval(family$initialize))  ## 'local' so it checks but doesn't modify 'y' and 'weights'
    }

    if (family$family == "ordinal") {
        ## unused factor levels are gone from 'fr' if drop_unused_levels is TRUE
        y0 <- y
        if (is.factor(y)) {
            mf0 <- mf
            mf0$drop.unused.levels <- FALSE
            y0 <- eval(mf0, envir = environment(formula),
                       enclos = parent.frame())[[respCol]]
        }
        cats <- if (is.factor(y0)) levels(y0) else seq_len(max(y0, na.rm = TRUE))
        empty <- setdiff(cats, y0[weights > 0])
        if (length(empty) > 0) {
            warning("no observations in ordinal response ",
                    if (is.factor(y0)) "level(s) " else "category(ies) ",
                    paste(empty, collapse = ", "))
        }
    }

   if (grepl("^truncated", family$family) &&
       (!is.factor(y) && any(y<0.001)) && (ziformula == ~0)) {
        stop(paste0("'", names(respCol), "'", " contains zeros (or values close to zero). ",
             "Zeros are compatible with a truncated distribution only when zero-inflation is added"))
   }

    if (grepl("(nbinom|pois)",family$family)) {
        ## see enum.R: this should cover nbinom1, nbinom2,
        ## poisson, genpois, compois, and the truncated variants
        ## binomial()$initialize already has its own check
        ## (shared by betabinomial)
        if (any(abs(y-round(y))>0.001)) {
            warning(sprintf("non-integer counts in a %s model",
                            family$family))
        }
    }

    TMBStruc <-
        mkTMBStruc(formula, ziformula, dispformula,
                   combForm,
                   mf, fr,
                   yobs=y,
                   respCol,
                   weights,
                   contrasts=contrasts,
                   family=family,
                   se=se,
                   call=call,
                   verbose=verbose,
                   REML=REML,
                   start=start,
                   map=map,
                   sparseX=sparseX,
                   control=control,
                   priors = priors)

    ## Allow for adaptive control parameters
    TMBStruc$control <- lapply(control, eval, envir = TMBStruc)

    ## short-circuit
    if (!doFit) return(TMBStruc)

    ## pack all the bits we will need for fitTMB
    res <- fitTMB(TMBStruc)
    return(res)
}

##' Control parameters for glmmTMB optimization
##' @param optCtrl   Passed as argument \code{control} to optimizer. Default value (if default \code{nlminb} optimizer is used): \code{list(iter.max=300, eval.max=400)}
##' @param optArgs   additional arguments to be passed to optimizer function (e.g.: \code{list(method="BFGS")} when \code{optimizer=optim})
##' @param profile   (logical) Experimental option to improve speed and
##'                  robustness when a model has many fixed effects. The
##'                  model must have at least one free fixed-effect
##'                  parameter (e.g., not \code{~ 0}, and not with the
##'                  entire \code{beta} vector fixed via \code{map}, and
##'                  not an intercept-only \code{ordinal} model, whose
##'                  intercept is fixed internally); otherwise
##'                  \code{glmmTMB} stops with an error.
##'                  Profiling is exact for linear mixed models with a
##'                  Gaussian conditional response and Gaussian random effects.
##'                  For non-Gaussian models, profiling is generally approximate.
##'                  Standard errors use a Hessian derived from the profiled
##'                  fit before Newton refinement. They may differ from those
##'                  obtained with \code{profile = FALSE}.
##'                  See the \href{https://kaskr.github.io/adcomp/Appendix.html}{TMB appendix}
##'                  for the assumptions behind profiling.
##' @param collect   (logical) Experimental option to improve speed by
##'                  recognizing duplicated observations.
##' @param parallel  (named list with an integer value \code{n} and a logical value \code{autopar},
##' e.g. \code{list(n=4L, autopar=TRUE)}) Set number of OpenMP threads to evaluate
##' the negative log-likelihood in parallel, and determine whether to use auto-parallelization
##' (see \code{\link[TMB]{openmp}}). The default is to evaluate
##' models serially (i.e. single-threaded); users can set default values
##' for an R session via \code{options(glmmTMB.cores=<value>, glmmTMB.autopar=<value>)}.
##' An integer number of cores (only) can be passed instead of a list, in which case the default or
##' previously set value of \code{autopar} will be used.
##' At present reduced-rank models (i.e., a covariance structure using \code{rr(...)})
##' cannot be fitted in parallel unless \code{autopar=TRUE}; the number of threads will be automatically
##' set to 1, with a warning if this overrides the user-specified value.
##' To trace OpenMP settings, use \code{options(glmmTMB_openmp_debug = TRUE)}.
##' @param optimizer Function to use in model fitting. See \code{Details} for required properties of this function.
##' @param eigval_check Check eigenvalues of variance-covariance matrix? (This test may be very slow for models with large numbers of fixed-effect parameters.)
##' @param zerodisp_val value of the dispersion parameter when \code{dispformula=~0} is specified
##' @param start_method (list) Options to initialize the starting values when fitting models with reduced-rank (\code{rr}) covariance structures; \code{jitter.sd} adds variation to the starting values of latent variables when \code{method = "res"}.
##' @param rank_check Check whether all parameters in fixed-effects models are identifiable? This test may be slow for models with large numbers of fixed-effect parameters, therefore default value is 'warning'. Alternatives include 'skip' (no check), 'stop' (throw an error), and 'adjust' (drop redundant columns from the fixed-effect model matrix).
##' @param conv_check Do basic checks of convergence (check for non-positive definite Hessian and non-zero convergence code from optimizer). Default is 'warning'; 'skip' ignores these tests (not recommended for general use!)
##' @param full_cor compute full correlation matrices? can be either a length-1 logical vector (TRUE/FALSE) to include full correlation matrices for all or none of the random-effect terms in the model, or a logical vector with length equal to the number of correlation matrices, to include/exclude correlation matrices individually
##' @param drop_unused_levels drop unused levels in grouping variables?
##' @param use_rtmb override the global \code{\link{useRTMB}} setting for this fit only? \code{NULL} leaves the current setting unchanged; \code{TRUE} uses the RTMB backend for this fit and then restores the previous setting; \code{FALSE} similarly uses the TMB backend for this fit and then restores the previous setting.
##' @details
##' By default, \code{\link{glmmTMB}} uses the nonlinear optimizer
##' \code{\link{nlminb}} for parameter estimation. Users may sometimes
##' need to adjust optimizer settings in order to get models to
##' converge. For instance, the warning \sQuote{iteration limit reached
##' without convergence} may be fixed by increasing the number of
##' iterations using (e.g.)
##'
##' \code{glmmTMBControl(optCtrl=list(iter.max=1e3,eval.max=1e3))}.
##'
##' Setting \code{profile=TRUE} allows \code{glmmTMB} to use some special
##' properties of the optimization problem in order to speed up estimation
##' in cases with many fixed effects.
##'
##' Control parameters may depend on the model specification. The value
##' of the controls is evaluated inside an R object that is derived from
##' the output of the \code{\link{mkTMBStruc}} function. For example,
##' to specify that \code{profile} should be enabled if the model has
##' more than 5 fixed-effect parameters, specify
##'
##' \code{profile=quote(length(parameters$beta)>=5)}
##'
##' The \code{optimizer} argument can be any optimization (minimizing) function, provided that:
##' \itemize{
##' \item the first three arguments, in order, are the starting values, objective function, and gradient function;
##' \item the function also takes a \code{control} argument;
##' \item the function returns a list with elements (at least) \code{par}, \code{objective}, \code{convergence} (0 if convergence is successful) and \code{message}
##' (\code{glmmTMB} automatically handles output from \code{optim()}, by renaming the \code{value} component to \code{objective})
##'
##' }
##' @examples
##' ## fit with default (nlminb) and alternative (optim/BFGS) optimizer
##' m1 <- glmmTMB(count~ mined, family=poisson, data=Salamanders)
##' m1B <- update(m1, control=glmmTMBControl(optimizer=optim,
##'                optArgs=list(method="BFGS")))
##' ## estimates are *nearly* identical:
##' all.equal(fixef(m1), fixef(m1B))
##' @export
glmmTMBControl <- function(optCtrl=NULL,
                           optArgs=list(),
                           optimizer=nlminb,
                           profile=FALSE,
                           collect=FALSE,
                           parallel = list(n = getOption("glmmTMB.cores", 1L), autopar = getOption("glmmTMB.autopar", get_autopar())),
                           eigval_check = TRUE,
                           ## want variance to be sqrt(eps), so sd = eps^(1/4)
                           zerodisp_val=log(.Machine$double.eps)/4,
                           start_method = list(method = NULL, jitter.sd = 0),
                           rank_check = c("adjust", "warning", "stop", "skip"),
                           conv_check = c("warning", "skip"),
                           full_cor = TRUE,
                           drop_unused_levels = TRUE,
                           use_rtmb = NULL) {

    if (is.null(optCtrl) && identical(optimizer,nlminb)) {
        optCtrl <- list(iter.max=300, eval.max=400)
    }
    ## Make sure that we specify at least one thread
    if (!is.null(parallel)) {
        if (length(parallel) == 1 && is.numeric(parallel[[1]])) {
            parallel <- list(n = parallel[[1]], autopar = getOption("glmmTMB.autopar", get_autopar()))
        }
        ## if (typically first) arg is unnamed, fill it in
        ## would like to replicate function argument-matching rules
        ## (assign unmatched names to blank names in order)
        if (length(parallel) > 1 && any(blank_names <- !nzchar(names(parallel)))) {
            names(parallel)[blank_names] <- setdiff(c("n", "autopar"),
                                                    names(parallel))
        }
        if (is.null(names(parallel))) stop(sQuote("parallel"), "list passed to glmmTMBControl() must be named")
        ## FIXME: more elegant way to handle possible parallel arg cases (e.g. n only, autopar only)
        if (length(parallel$n) == 0) {
            parallel$n <- getOption("glmmTMB.cores", 1L)
        } else {
            if (is.na(parallel$n) || parallel$n < 1) {
                stop("Number of parallel threads must be a numeric >= 1")
            }
            parallel$n <- as.integer(parallel$n)
        }
    }
    
    rank_check <- match.arg(rank_check)
    conv_check <- match.arg(conv_check)
    if (!is.null(use_rtmb) &&
        (!is.logical(use_rtmb) || length(use_rtmb) != 1L || is.na(use_rtmb))) {
        stop("'use_rtmb' in glmmTMBControl() must be NULL, TRUE, or FALSE")
    }

    ## FIXME: Change defaults - add heuristic to decide if 'profile' is beneficial.
    ##        Something like
    ## profile = (length(parameters$beta) >= 2) &&
    ##           (family$family != "tweedie")
    ## (TMB tweedie derivatives currently slow)
    namedList(optCtrl, profile, collect, parallel, optimizer, optArgs,
              eigval_check, zerodisp_val, start_method, rank_check, conv_check,
              full_cor, drop_unused_levels, use_rtmb)
}

##' collapse duplicated observations
##' @keywords internal
##' @importFrom stats runif xtabs
.collectDuplicates <- function(data.tmb) {
    nm <- c("X", "Z", "Xzi", "Zzi", "Xdisp", "Zdisp", 
    				"offset", "zioffset", "dispoffset", "yobs",
            "size"[length(data.tmb$size) > 0])
    A <- do.call(cbind, data.tmb[nm])
    ## Restore random seed on exit
    ## FIXME: Simplify ?
    seed <- .GlobalEnv$.Random.seed
    on.exit({
        if (is.null(seed))
            rm(".Random.seed", envir=.GlobalEnv)
        else
            .GlobalEnv$.Random.seed <- seed
    })
    ## Generate hash code for data terms
    hash <- as.vector(A %*% runif(ncol(A)))
    hash <- format(hash, nsmall=20)
    keep <- !duplicated(hash)
    collect <- factor(hash, levels=hash[keep])
    ## Check for collisions
    rownames(A) <- NULL
    A0 <- A[keep, , drop=FALSE]
    if( ! identical (A,
                     A0[unclass(collect), ]) )
        stop("Hash code collision !")
    ## Reduce
    nm <- c("X", "Z", "Xzi", "Zzi", "Xdisp", "Zdisp")
    data.tmb[nm] <- lapply(data.tmb[nm],
                           function(x) x[keep, , drop=FALSE])
    nm <- c("offset", "zioffset", "dispoffset", "yobs", "size")
    data.tmb[nm] <- lapply(data.tmb[nm],
                           function(x) x[keep])
    ## Update weights
    data.tmb$weights <- xtabs(data.tmb$weights ~ collect)
    data.tmb
}

##' Adjust a model matrix
##' When not rank deficient, do nothing.
##' When rank deficient matrix, drop columns.
##'
##' @param X               model matrix
##' @param tol             non-negative tolerance for testing for "practically zero" singular values (passed to Matrix::rankMatrix())
##' @param why_dropped     logical indicating whether or not to provide information about sets of collinear predictors (not yet implemented)
##'
##' @importFrom Matrix crossprod diag qr qr2rankMatrix
##' @keywords internal
.adjustX <- function(X, tol=NULL, why_dropped=FALSE){
  # perform QR decomposition
  qr_X <- Matrix::qr(X[Matrix::rowSums(is.na(X)) == 0, , drop = FALSE])
  # check if adjustment is necessary
  if(Matrix::qr2rankMatrix(qr_X) < ncol(X)){
    # base qr
    if(is.qr(qr_X)){
      # use column pivoting from base::qr() to identify which columns to keep and which to drop
      to_keep <- qr_X$pivot[1L:qr_X$rank]
      to_drop <- qr_X$pivot[(qr_X$rank+1L):length(qr_X$pivot)]
    } # sparseQR
    else{
      # diagonal elements of R from QR decomposition to identify which columns to keep and which to drop
      R_diag <- abs(Matrix::diag(qr_X@R))
      # borrowing tolerance criterion from that specified in Matrix::qr2rankMatrix
      if(is.null(tol)) tol <- max(dim(X)) * .Machine$double.eps * max(R_diag)
      to_keep <- which(R_diag >= tol)
      to_drop <- which(R_diag < tol)
    }
    ## drop columns; save and restore attributes (ugh)
    aa <- attributes(X)
    X <- X[,to_keep,drop=FALSE]
    ## ??? FIXME: not sure whether it's best to drop elements of
    ##   assign here or later ...
    ## aa$assign <- aa$assign[to_keep]
    ## aa$assign.dropped <- aa$assign[to_drop]  
    for (nm in c("assign", "contrasts")) {
        attr(X, nm) <- aa[[nm]]
    }
    # if(why_dropped){
    # #   TODO: add message describing WHY columns were dropped
    # #   current idea is to follow process outlined at https://stackoverflow.com/a/74103797/20267047 or derivative thereof
    # #   we will eventually use t(X) %*% X to determine collinearity among predictors
    #   tXX <- Matrix::crossprod(X)
    # }
  }
  return(X)
}

##' Check for identifiability of fixed effects matrices X, Xzi, Xdisp.
##' When rank_check='adjust', drop columns in X and remove associated parameters.
##' @importFrom Matrix rankMatrix
##' @keywords internal
.checkRankX <- function(Xlist, rank_check=c('warning','adjust','stop','skip')) {
  rank_check <- match.arg(rank_check)
  Xnames <- c(conditional = "X", conditional = "XS", "zero-inflation" = "Xzi", "zero-inflation" = "XziS", dispersion = "Xdisp", dispersion = "XdispS")
  betanames <- gsub("X", "beta",
                    gsub("S", "", Xnames))
  # use svd-based Matrix::rankMatrix(X) if we wish to abort or warn
  # FIXME: possibly should be an lapply? but I wanted easy access to nm to make error and warnings more informative
  if(rank_check %in% c('stop', 'warning')){
    for (whichX in Xnames) {
      # only attempt rankMatrix if the X matrix contains info
      if(prod(dim(Xlist[[whichX]])) == 0) next
        ## if X is rank deficient, stop or throw a warning
        if (Matrix::rankMatrix(Xlist[[whichX]]) < ncol(Xlist[[whichX]])){
          # determine the model type for a more indicative error or warning message
          model_type <- names(Xnames)[match(whichX, Xnames)]
          action <- get(rank_check, "package:base")
          action("fixed effects in ", model_type," model are rank deficient")
        } ## if rank-deficient
      } ## loop over X components
  } else
    if(rank_check == 'adjust'){
      for(whichX in Xnames){
        # only attempt adjustment if the X matrix contains info
        if(prod(dim(Xlist[[whichX]])) == 0) next
        curX <- Xlist[[whichX]]
        # use .adjustX to only keep linearly dependent columns of X matrix
        adjX <- .adjustX(curX)
        # if columns were dropped, update variables accordingly
        if(ncol(adjX) != ncol(curX)){
          # inform the user that columns were dropped
          model_type <- names(Xnames)[match(whichX, Xnames)]

          # use colnames of curX and adjX to identify which columns were dropped
          dropped_names   <- setdiff(colnames(curX), colnames(adjX))
          dropped_indices <- match(dropped_names, colnames(curX))

          message("dropping columns from rank-deficient ", model_type," model: ",
                    paste(dropped_names, collapse = ", "))

          # retain names of dropped column for use in model output
          attr(adjX, "col.dropped") <- setNames(dropped_indices, dropped_names)

          Xlist[[whichX]] <- adjX

        } ## if matrix was adjusted
      } ## loop over X components
    } ## if rank_check == 'adjust'
  return(Xlist)
}

##' Checks a user-supplied covariance matrix (equalto/propto) against cnms:
##' matrix type, missing values, dimensions, symmetry,and row/column name agreement.
##' The supplied matrix row/column names are mandatory, and must match the cnms of the corresponding random effect term.
##' @param aa additional argument of a RE term (expecting a cov matrix)
##' @param cnms column-names of Z for a random effect term
##' @param label "equalto" or "propto", used for error messages
##' @param reXtrm terms object corresponding to a RE term (for prefix match)
##' @noRd
checkMatrix <- function(aa, cnms, label = c("equalto", "propto"), reXtrm) {
  label <- match.arg(label)
  #cases where aa is the utils::vi() function (more for equalto if the metafor vi naming is used)
  if (identical(aa, utils::vi))
    stop(sprintf("%s() matrix cannot be found", label), call. = FALSE)
  if (!is.matrix(aa) || !is.numeric(aa))
    stop(sprintf("%s() matrix must be a numeric matrix", label), call. = FALSE)
  if (anyNA(aa))
    stop(sprintf("%s() matrix contains missing values", label), call. = FALSE)
  if (nrow(aa) != length(cnms) || ncol(aa) != length(cnms))
    stop(sprintf("%s() matrix has dimensions %d x %d, but the random effect term has %d levels. These must match.",
                  label, nrow(aa), ncol(aa), length(cnms)), call. = FALSE)
  if (!isSymmetric(unname(aa)))
    stop(sprintf("%s() matrix must be symmetric", label), call. = FALSE)

  cn <- colnames(aa)
  rn <- rownames(aa)
  if (is.null(cn) || is.null(rn)) {
      stop(sprintf("the %s() matrix must have row and column names (matching the random effect level names)",
      label), call. = FALSE)
  }
  if (!identical(cn, rn)) {
      stop(sprintf("row and column names of the %s() matrix differ", label), call. = FALSE)
  }
  matNames <- cn
  if (anyDuplicated(matNames))
    stop(sprintf("row/column names of the %s() matrix must be unique", label), call. = FALSE)
  if (!identical(matNames, cnms)) {
      reTrmLabs <- attr(terms(reXtrm), "term.labels")
      aaLabs <- paste0(reTrmLabs, matNames) #paste factor name
      if (!identical(aaLabs, cnms)) {
        use_aaLabs <- identical(sort(aaLabs), sort(cnms))
        use_matNames <- identical(sort(matNames), sort(cnms))
          if (use_aaLabs || use_matNames) { 
              # Reorder instead of error
              ord <- match(cnms, if (use_aaLabs) aaLabs else matNames)
              aa <- aa[ord, ord, drop = FALSE]
              warning(sprintf("row/column names of the %s() matrix match the random effect level names but were in a different order; reordering", label), call. = FALSE)
          } else {
            stop(sprintf("row/column names of the %s() matrix do not match the random effect level names. Expecting names: ", label),
              paste(sQuote(head(cnms, 5)), collapse = ", "), if (length(cnms) > 5) ", ...", call. = FALSE)
          }
        }
  }
  return(aa)
}

##' Optimize TMB models and package results, modularly
##'
##' These functions (called internally by \code{\link{glmmTMB}}) perform
##' the actual model optimization, after all of the appropriate structures
##' have been set up (\code{fitTMB}), and finalize the model after
##' optimization (\code{finalizeTMB}). It can be useful to run \code{\link{glmmTMB}} with
##' \code{doFit=FALSE}, adjust the components as required, and then
##' finish the fitting process with \code{fitTMB} (however, it is the
##' user's responsibility to make sure that any modifications
##' create an internally consistent final fitted object).
##'
##' @param TMBStruc a list containing lots of stuff ...
##' @param doOptim logical; do optimization? If FALSE, return TMB object
##' @examples
##' ## 1. regular (non-modular) model fit:
##' m0 <- glmmTMB(count ~ mined + (1|site),
##'              family=poisson, data=Salamanders)
##' ## 2. the equivalent fit, done modularly:
##' ##  a. 
##' m1 <- glmmTMB(count ~ mined + (1|site),
##'              family=poisson, data=Salamanders,
##'              doFit = FALSE)
##' ## result is a list of elements (data to be passed to TMB,
##' ## random effects structures, etc.) needed to fit the model
##' names(m1)
##' ## b. The next step calls TMB to set up the automatic differentiation
##' ## machinery
##' m2 <- fitTMB(m1, doOptim = FALSE)
##' ## The result includes initial parameter values, objective function
##' ## (fn), gradient function (gr), etc.
##' names(m2)
##' ## Optionally, one could choose to 
##' ## modify the components of m1$env$data at this point ...
##' ## updating the TMB structure as follows may be necessary:
##' m2 <- with(m2$env,
##'                TMB::MakeADFun(data,
##'                                parameters,
##'                                map = map,
##'                                random = random,
##'                                silent = silent,
##'                                DLL = "glmmTMB"))
##' ## c. Use the starting values, objective function, and gradient
##' ## function set up in the previous step to do the nonlinear optimization
##' m3 <- with(m2, nlminb(par, objective = fn, gr = gr))
##' ## the resulting object contains the fitted parameters, value of
##' ## the objective function, information on convergence, etc.
##' names(m3)
##' ## d. The last step is to combine the information from the previous
##' ## three steps into a \code{glmmTMB} object that is equivalent to
##' ## the original fit
##' m4 <- finalizeTMB(m1, m2, m3)
##' m4$call$doFit <- NULL ## adjust 'call' element to match
##' all.equal(m0, m4)
##' @export
fitTMB <- function(TMBStruc, doOptim = TRUE) {

    control <- TMBStruc$control
    data.tmb.old <- h <- NULL  ## these *may* be computed here/used in finalizeTMB
    has_any_rr <- function(x) {
        any(vapply(x, function(z) z$blockCode == .valid_covstruct[["rr"]],
                   FUN.VALUE = logical(1)))
    }

    if ((has_any_rr(TMBStruc$condReStruc) ||
        has_any_rr(TMBStruc$ziReStruc) ||
    		 has_any_rr(TMBStruc$dispReStruc)) &&
        TMBStruc$control$parallel$n > 1 && !isTRUE(TMBStruc$control$parallel$autopar)) {
        warning("rr() not compatible with parallel execution unless parallel$autopar=TRUE: setting ncores to 1")
        TMBStruc$control$parallel$n <- 1
    }

    ## Assign OpenMP threads
    n_orig <- openmp(NULL)
    ## Only proceed farther if OpenMP *is* supported ...
    if (n_orig$n > 0) {
        with(control$parallel, openmp(n = n, autopar = autopar))
        on.exit({
            do.call(openmp, n_orig)
        })
    }

    if (!is.null(control$use_rtmb)) {
        old_use_rtmb <- useRTMB()
        useRTMB(control$use_rtmb)
        on.exit(useRTMB(old_use_rtmb), add = TRUE)
    }

    if (control $ collect) {
        ## To avoid side-effects (e.g. nobs.glmmTMB), we restore
        ## original data (with duplicates) after fitting.
        data.tmb.old <- TMBStruc$data.tmb
        TMBStruc$data.tmb <- .collectDuplicates(TMBStruc$data.tmb)
    }

    ## avoid repetition; rely on environment for parameters
    optfun <- function() {
        res <- with(obj,
             if( length(par) ) {
                 do.call(control$optimizer,
                         c(list(par, fn, gr,
                                control = control $ optCtrl),
                           control $ optArgs))
             } else {
                 list( par=par, objective=fn(par))
             })
        ## make optim() results look like nlminb() results (which is
        ## what glmmTMB is expecting downstream)
        ## FIXME: what does nloptr output look like?
        ## nlminb components: par, objective, convergence, message
        ## optim components: par, value, counts, convergence, message
        if ("value" %in% names(res)) {
            res$objective <- res$value
            res$value <- NULL
        }
        return(res)
    }

    if (control $ profile) {
        ## profiling needs at least one free fixed-effect parameter;
        ## with none, sdreport() below returns no jointPrecision (GH #1317)
        ## only the conditional fixed effects count, because profile = "beta"
        ## below profiles that vector alone ([["beta"]], not $beta: '$'
        ## would partially match 'betazi' or 'betadisp')
        n_free_beta <- with(TMBStruc,
                            if (is.null(mapArg[["beta"]])) length(parameters[["beta"]])
                            else length(unique(na.omit(mapArg[["beta"]]))))
        if (n_free_beta == 0) {
            stop("profile = TRUE requires at least one free fixed-effect ",
                 "parameter, but this model has no free fixed-effect ",
                 "parameters (the formula has no fixed effects, e.g. ",
                 "'~ 0'; every element of 'beta' is fixed via 'map'; or ",
                 "the family fixes the only fixed effect internally, as ",
                 "'ordinal' does for an intercept-only model); ",
                 "use glmmTMBControl(profile = FALSE)")
        }
        ## MakeADFun() adds the profiled parameters to 'random' itself,
        ## so drop "beta" (present under REML) to avoid its
        ## "Duplicates in 'random'" message
        obj <- with(TMBStruc,
                    MakeADFun(data.tmb,
                              parameters,
                              map = mapArg,
                              random = setdiff(randomArg, "beta"),
                              profile = "beta",
                              silent = !verbose,
                              DLL = "glmmTMB"))
        if (!doOptim) return(obj)
        optTime <- system.time(fit <- optfun(), gcFirst = FALSE)

        sdr <- sdreport(obj, getJointPrecision=TRUE)
        parnames <- names(obj$env$par)
        Q <- sdr$jointPrecision; dimnames(Q) <- list(parnames, parnames)
        ## under REML the TMB objective treats "beta" as random too
        ## (see mkTMBStruc/randomArg), so drop it here: 'h' must match
        ## the par vector of the rebuilt objective below, which excludes it
        Qm <- GMRFmarginal(Q, whichNotRandom(parnames,
                                             include_beta = isTRUE(TMBStruc$REML)))
        h <- as.matrix(Qm) ## Hessian of *all* (non-random) parameters
        TMBStruc$parameters <- obj$env$parList(fit$par, obj$env$last.par.best)
        ## Build object
        obj <- with(TMBStruc,
                    MakeADFun(data.tmb,
                              parameters,
                              map = mapArg,
                              random = randomArg,
                              profile = NULL,
                              silent = !verbose,
                              DLL = "glmmTMB"))
        ## Run up to 5 Newton iterations with fixed (off-mode) hessian
        oldpar <- par <- obj$par; iter <- 0
        ## FIXME: Make configurable ?
        max.newton.steps <- 5
        newton.tol <- 1e-10
        ## (under REML with no other non-random parameters, e.g. a Poisson
        ##  model with no random effects, 'par' is empty: nothing to refine)
        if (sdr$pdHess && length(par) > 0) {
            ## pdHess can be FALSE (FIXME: neither of these fallback options is implemented?)
          ##  * Happens for boundary fits (e.g. dispersion close to 0 - see 'spline' example)
          ##    * Option 1: Fall back to old method
          ##    * Option 2: Skip Newton iterations
          for (iter in seq_len(max.newton.steps)) {
            g <- as.numeric( obj$gr(par) )
            if (any(is.na(g)) || max(abs(g)) < newton.tol) break
            par <- par - solve(h, g)
          }
          if (any(is.na(g))) {
            warning("a Newton step failed in profiling")
            par <- oldpar
          }
        }
        fit$par <- par
        fit$objective <- obj$fn(par)
        fit$newton.steps <- iter
    } else {
        obj <- with(TMBStruc,
                    MakeADFun(data.tmb,
                              parameters,
                              map = mapArg,
                              random = randomArg,
                              profile = NULL,
                              silent = !verbose,
                              DLL = "glmmTMB"))
        if (!doOptim) return(obj)
        if (is.na(obj$fn(obj$par))) {
            stop("negative log-likelihood is NaN at starting parameter values")
        }
        if (any(is.na(obj$gr(obj$par)))) {
            stop("some elements of gradient are NaN at starting parameter values")
        }
        optTime <- system.time(fit <- optfun(), gcFirst = FALSE)
    }

    attr(fit, "optTime") <- optTime
    finalizeTMB(TMBStruc, obj, fit, h, data.tmb.old)
}

#' @rdname fitTMB
#' @param obj object created by \code{fitTMB(., doOptim = FALSE)}
#' @param fit a fitted object returned from \code{nlminb}, or more generally
#' a similar list (i.e. containing elements \code{par}, \code{objective}, \code{convergence},
#' \code{message}, \code{iterations}, \code{evaluations})
#' @param h Hessian matrix for fit, if computed in previous step
#' @param data.tmb.old stored TMB data, if computed in previous step
#' @export
finalizeTMB <- function(TMBStruc, obj, fit, h = NULL, data.tmb.old = NULL) {

    control <- TMBStruc$control

    fit$parfull <- obj$env$last.par.best ## This is in sync with fit$par

    ## FIXME: not clear why this is here
    ## (fitted method uses predict(...), not stats::fitted.default)
    ## could assign this value with predict(), save a little bit??
    ## (but would have to add $na.action to the object, instead of retrieving it
    ##  from attr(x$frame, "na.action")), or continue with our own fitted.glmmTMB version
    
    fitted <- NULL

    if (TMBStruc$se) {
        if(control$profile)
            sdr <- sdreport(obj, hessian.fixed = h,
                            getJointPrecision = TMBStruc$REML)
        else
            sdr <- sdreport(obj, getJointPrecision = TMBStruc$REML)
        ## FIXME: assign original rownames to fitted?
    } else {
        sdr <- NULL
    }
    ## generic complex eigenvalue checker
    e_complex_check <- function(ev, tol=sqrt(.Machine$double.eps)) {
        if (is.complex(ev)) {
            if ((maxim <- max(abs(Im(ev)))) > tol) {
                ev <- Re(ev)
            } else {
                stop(sprintf("detected complex eigenvalues of covariance matrix (max(abs(Im))=%g: try se=FALSE?",
                             maxim))
            }
        }
        return(ev)
    }
    if(!is.null(sdr$pdHess) && control$conv_check != "skip") {
        if(!sdr$pdHess) {
          ## double-check (slower, more accurate hessian)
          env <- environment(obj$fn)
          par <- env$last.par.best
          if (!is.null(rr <- env$random)) {
              par <- par[-rr]
          }
          h <- numDeriv::jacobian(obj$gr, par)
          ## fall back to solve(optimHess(par, obj$fn, obj$gr)) ? 
          h <- .5 * (h + t(h))  ## symmetrize
          if (!any(is.na(h))) {
              ev <- try(
                  e_complex_check(eigen(h)$values),
                  silent = TRUE)
              if (!inherits(ev, "try-error") && min(ev)>.Machine$double.eps) {
                  ## apparently fit is OK after all ...
                  sdr$pdHess <- TRUE
                  Vtheta <- try(solve(h), silent=TRUE)
                  if (!inherits(Vtheta,"try-error")) {
                      sdr$cov.fixed[] <- Vtheta
                  } else {
                      warning("failed to invert Hessian from numDeriv::jacobian(), falling back to internal vcov estimate")
                  }
              } ## eig check OK
          } ## !any(is.na(h))
        } ## !sdr$pdHess          
        if (!sdr$pdHess) { ## still bad after trying numDeriv ...
              warning(paste0("Model convergence problem; ",
                             "non-positive-definite Hessian matrix. ",
                             "See vignette('troubleshooting')"))
        }
    } else if (control$eigval_check && length(sdr$cov.fixed)>0) {
        eigval <- try(1/eigen(sdr$cov.fixed)$values, silent=TRUE)
        if( is(eigval, "try-error") || ( min(e_complex_check(eigval)) < .Machine$double.eps*10 ) ) {
            warning(paste0("Model convergence problem; ",
                           "extreme or very small eigenvalues detected. ",
                           "See vignette('troubleshooting')"))
        } ## extreme eigval
    }  ## do eigval check

    if ( !is.null(fit$convergence) && fit$convergence != 0 && control$conv_check != "skip") {
        warning("Model convergence problem; ",
                fit$message, ". ",
                "See vignette('troubleshooting'), help('diagnose')")
    }

    if (control $ collect) {
        ## Undo changes made to the data
        TMBStruc$data.tmb <- data.tmb.old
        obj$env$data <- obj$env$dataSanitize(data.tmb.old)
        obj$retape()
    }

    modelInfo <- with(TMBStruc,
                      namedList(nobs=nrow(data.tmb$X),
                                respCol,
                                grpVar,
                                family,
                                contrasts,
                                ## FIXME:apply condList -> cond earlier?
                                reTrms = lapply(list(cond=condList, zi=ziList, 
                                										 disp=dispList),
                                                stripReTrms),
                                terms = lapply(list(cond=condList, zi=ziList,
                                                    disp=dispList),
                                               "[[", "terms"),
                                reStruc = namedList(condReStruc, ziReStruc, dispReStruc),
                                ord_levels,
                                allForm,
                                REML,
                                map,
                                sparseX,
                                parallel = control$parallel,
                                priors = set_class(priors, "glmmTMB_prior"),
                                packageVersion = packageVersion("glmmTMB")))

    ## FIXME: are we including obj and frame or not?
    ##  may want model= argument as in lm() to exclude big stuff from the fit
    ## If we don't include obj we need to get the basic info out
    ##    and provide a way to regenerate it as necessary
    ## If we don't include frame, then we may have difficulty
    ##    with predict() in its current form

    ## FIXME (rank_check): ret needs to know about dropped columns to use
    ##  them in the summary, etc. At this point in the code, this information
    ##  only remains in condList, ziList, and dispList.

    ret <- structure(namedList(obj, fit, sdr, call=TMBStruc$call,
                        frame=TMBStruc$fr, modelInfo,
                        fitted),
              class = "glmmTMB")

    ## fill in dispersion parameters in environments of family variance
    ## functions, if possible (for glm/effects compatibility)
    ff <- ret$modelInfo$family
    ## family has variance component with extra parameters
    xvarpars <- (length(fv <- ff$variance)>0 &&
                 length(formals(fv))>1)
    nbfam <- ff$family=="negative.binomial" ||  grepl("nbinom",ff$family)
    if (nbfam || xvarpars) {
        ## combinomial with allow_negative_nu uses identity link; others use log
        theta <- if (isTRUE(ff$allow_negative_nu)) {
                     fit$parfull["betadisp"]              ## identity link
                 } else {
                     exp(fit$parfull["betadisp"])         ## log link
                 }
        ## variance() and dev.resids() share an environment
        dnm <- if (ff$family=="nbinom1") ".Phi" else ".Theta"
        assign(dnm,
               theta,
               environment(ret[["modelInfo"]][["family"]][["variance"]]))
    }
    return(ret)
}

##' @importFrom stats AIC BIC
llikAIC <- function(object) {
    llik <- logLik(object)
    AICstats <-
        c(AIC = AIC(llik), BIC = BIC(llik), logLik = c(llik),
          `-2*log(L)` = -2*llik,
          df.resid = df.residual(object))
    list(logLik = llik, AICtab = AICstats)
}

## FIXME: export/import from lme4?
ngrps <- function(object, ...) UseMethod("ngrps")

#' @export
ngrps.default <- function(object, ...) stop("Cannot extract the number of groups from this object")

#' @export
ngrps.glmmTMB <- function(object, ...) {
    res <- lapply(object$modelInfo$reTrms,
           function(x) vapply(x$flist, nlevels, 1))
    ## FIXME: adjust reTrms names for consistency rather than hacking here
    names(res) <- gsub("List$","",names(res))
    return(res)

}

#' @export
ngrps.factor <- function(object, ...) nlevels(object)

## how do emmeans, lmerTest, etc. specify ddf?
## lmerTest: ddf = c("Satterthwaite", "Kenward-Roger", "lme4")
## emmeans:  lmer.df = c("kenward-roger", "satterthwaite", "asymptotic")

##' @importFrom stats pnorm pt
##' @method summary glmmTMB
##' @title summary for glmmTMB fits
##' @param object a fitted \code{glmmTMB} object
##' @param ddf denominator degrees-of-freedom calculation. Default "asymptotic" gives standard Z-statistics
##' (i.e., 'infinite' denominator df); \code{"kenward-roger"} uses the Kenward-Roger approximation
##' (see \code{\link{dof_KR}}), which requires a REML fit (an error is thrown otherwise) and a family
##' with an estimated dispersion parameter (an error is thrown for families such as \code{binomial} or
##' \code{poisson} that lack one); \code{"satterthwaite"} uses a Satterthwaite approximation, with no such
##' restrictions. For families other than \code{gaussian}, both approximations are allowed but emit a
##' warning, because their performance (and theoretical justification) for GLMMs is poorly understood
##' @param ... unused, for method compatibility
##' @inheritParams vcov.glmmTMB
##' @details For the \code{ordinal} family, the returned object has a
##' \code{thresholds} element (a matrix of threshold estimates, delta-method
##' standard errors, and z values), printed as \dQuote{Threshold coefficients};
##' the thresholds are estimated internally via a softmax parameterization, so
##' the corresponding rows of \code{vcov(., full = TRUE)} are not on the
##' threshold scale
##'
##' For \code{ordbeta}, a \code{cutoffs} matrix contains the two inverse-logit
##' cutoff estimates and model-based delta-method standard errors.
##' Standard errors respect fixed, shared, and reordered cutoff maps. These
##' standard errors use the fitted model covariance, including when
##' \code{sandwich = TRUE} is requested for the regression coefficients
##' @export
summary.glmmTMB <- function(object, sandwich = FALSE, ddf=c("asymptotic", "kenward-roger", "satterthwaite"), cluster = getGroups(object), ...) {
    check_dots(...)
    ddf <- match.arg(ddf)
    ## figure out useSc
    sig <- sigma(object)

    famL <- family(object)

    check_ddf(object, ddf)

    mkCoeftab <- function(coefs, vcovs, type) {
        p <- length(coefs)
        coefs <- cbind("Estimate" = coefs,
                       "Std. Error" = sqrt(diag(vcovs)))
        if (p > 0) {
            stat <- coefs[,1]/coefs[,2]
            statType <- if (ddf!="asymptotic" && type == "cond") "t" else "z"
            stat_lab <- paste(statType, "value")
            pval_lab <- sprintf("Pr(>|%s|)", statType)
            ## ??? should we provide Wald p-values???
            if (statType == "z") {
                pvals <- 2*pnorm(abs(stat), lower.tail = FALSE)
                labs <- c(stat_lab, pval_lab)
                cc <- cbind(stat, pvals)
            } else {
                if (!hasRandom(object)) {
                    df_val <- rep(stats::df.residual(object), p)
                } else if (ddf == "kenward-roger") {
                    df_val <- c(dof_KR(object))
                } else if (ddf == "satterthwaite") {
                    df_val <- c(dof_satt(object))
                }
                pvals <- 2*stats::pt(abs(stat), df = df_val, lower.tail = FALSE)
                labs <- c(stat_lab, "ddf", pval_lab)
                cc <-  cbind(stat, df_val, pvals)
            }
            coefs <- cbind(coefs, cc)
            colnames(coefs)[2+seq_along(labs)] <- labs
        }
        attr(coefs, "ddf") <- ddf
        coefs
    }

    ff <- fixef(object)
    vv <- vcov(object, include_nonest=TRUE, sandwich = sandwich, cluster = cluster)
    ## default value is NULL, so preallocate list and assign to elements rather than
    ##  lapply()ing
    coefs <- vector("list", length = length(ff))
    names(coefs) <- names(ff)
    for (nm in names(ff)) {
        if (!trivialFixef(names(ff[[nm]]),nm)) {
            coefs[[nm]] <- mkCoeftab(ff[[nm]], vv[[nm]], nm)
        }
    }

    ## ordinal family: drop the internally-mapped intercept (fixed to 0,
    ## absorbed into the thresholds) from the coefficient table; keep it
    ## if the user supplied their own beta map
    if (famL$family == "ordinal" && is.null(object$modelInfo$map[["beta"]]) &&
        !is.null(coefs$cond)) {
        bmap <- object$obj$env$map[["beta"]]
        icpt <- which(rownames(coefs$cond) == "(Intercept)")
        if (length(icpt) == 1 && !is.null(bmap) && is.na(bmap[icpt])) {
            coefs$cond <- coefs$cond[-icpt, , drop = FALSE]
        }
    }

    ## ordinal family: thresholds with delta-method SEs (GH #1323). Kept
    ## separate from 'coefficients' so downstream code iterating over
    ## cond/zi/disp tables is unaffected. Sandwich vcov is not used here
    thresholds <- NULL
    if (famL$family == "ordinal") {
        thresholds <- ordinal_thresholds(object)
        thresholds <- cbind(thresholds,
                            "z value" = thresholds[, "Estimate"] /
                                thresholds[, "Std. Error"])
    }

    if (famL$family == "ordbeta") {
        estimate <- family_params(object)
        map <- object$modelInfo$map[["psi"]]
        free <- if (is.null(map)) seq_along(estimate) else as.integer(map)
        estimated <- !is.na(free)
        se <- numeric(length(estimate))
        if (any(estimated)) {
            V <- vcov(object, full = TRUE, include_nonest = FALSE)
            ## psi is the final parameter block; index the actual covariance rows.
            i <- utils::tail(seq_len(nrow(V)), length(unique(free[estimated])))
            se[estimated] <- sqrt(diag(V)[i])[free[estimated]]
        }
        ## Multiply each raw cutoff SE by the slope a*(1-a) at a = plogis(cutoff).
        cutoffs <- cbind(Estimate = estimate,
                            "Std. Error" = estimate * (1 - estimate) * se)
    }

    llAIC <- llikAIC(object)

    ## FIXME: You can't count on object@re@flist,
    ##	      nor compute VarCorr() unless is(re, "reTrms"):
    varcor <- VarCorr(object)
					# use S3 class for now
    structure(c(list(logLik = llAIC[["logLik"]],
                   family = famL$family, link = famL$link,
		   ngrps = ngrps(object),
                   nobs = nobs(object),
		   coefficients = coefs,
                   thresholds = thresholds,
                   sigma = sig,
		   vcov = vv, # No need to potentially recompute here anything.
		   varcor = varcor, # and use formatVC(.) for printing.
		   AICtab = llAIC[["AICtab"]],
                   call = object$call,
                   priors = object$modelInfo$priors
                   ## residuals = residuals(object,"pearson",scaled = TRUE),
		   ## fitMsgs = .merMod.msgs(object),
                   ## optinfo = object@optinfo
		   ), if (famL$family == "ordbeta") list(cutoffs = cutoffs)),
              class = "summary.glmmTMB")
}

## copied from lme4:::print.summary.merMod (makes use of
##' @importFrom lme4 .prt.family .prt.call .prt.resids .prt.VC .prt.grps
##' @importFrom stats printCoefmat
##' @method print summary.glmmTMB
##' @export
print.summary.glmmTMB <- function(x, digits = max(3, getOption("digits") - 3),
                                 signif.stars = getOption("show.signif.stars"),
                                 ranef.comp = c("Variance", "Std.Dev."),
                                 show.resids = FALSE, ...)
{
    .prt.family(x)
    .prt.call.glmmTMB(x$call); cat("\n")
    .prt.aictab(x$AICtab); cat("\n")
    if (show.resids)
        .prt.resids(x$residuals, digits = digits)

    if (any(whichRE <- !sapply(x$varcor,is.null))) {
        cat("Random effects:\n")
        for (nn in names(x$varcor[whichRE])) {
            cat("\n",cNames[[nn]],":\n",sep="")
            ## lme4:::.prt.VC is not quite what we want here
            print(formatVC(x$varcor[[nn]],
                           digits = digits,
                           comp = ranef.comp),
                  quote=FALSE, digits=digits)
            ## FIXME: redundant nobs output
            .prt.grps(x$ngrps[[nn]],nobs=x$nobs)
        }
    }
    if(trivialDisp(x)) {# if trivial print here, else below(~x) or none(~0)
        printDispersion(x$family,x$sigma)
    }
    for (nn in names(x$coefficients)) {
        cc <- x$coefficients[[nn]]
        p <- length(cc)
        if (p > 0) {
            cat("\n",cNames[[nn]],":\n",sep="")
            printCoefmat(cc, zap.ind = 3, #, tst.ind = 4
                         digits = digits, signif.stars = signif.stars)
        } ## if (p>0)
    }
    if (!is.null(x$thresholds)) {
        cat("\nThreshold coefficients:\n")
        printCoefmat(x$thresholds, digits = digits, has.Pvalue = FALSE,
                     signif.stars = FALSE)
    }
    if (!is.null(x$cutoffs)) {
        cat("\nOrdered beta cutoffs:\n")
        printCoefmat(x$cutoffs, digits = digits, has.Pvalue = FALSE,
                     signif.stars = FALSE)
    }
    if (!is.null(x$priors)) {
        cat("\nPriors:\n")
        print(x$priors)
    }
    invisible(x)
}## print.summary.glmmTMB
