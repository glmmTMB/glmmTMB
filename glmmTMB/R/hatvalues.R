#' Hat values (and other influence measures) for glmmTMB objects
#'
#' The hat values are the derivatives of the fitted values (on the response
#' scale) with respect to the corresponding observations.
#' \code{rstudent} returns studentized residuals based on them.
#'
#' The conditional version is much faster and uses much less memory when the
#' model has many covariance parameters (e.g. reduced-rank (\code{rr}) terms),
#' since the memory used by the full version scales with (number of
#' observations) x (number of top-level parameters).
#'
#' For non-Gaussian responses the fixed-effect estimates are not exactly the
#' joint conditional mode (glmmTMB maximizes the Laplace-approximated marginal
#' likelihood), so the conditional hat values are an approximation to the
#' leverage holding the covariance parameters fixed.
#'
#' For binomial-type families the response is a number of successes out of
#' \code{size} trials and the fitted value a probability; the hat values are
#' scaled to the proportion scale, as in \code{glm}.
#'
#' The derivatives use the observed Hessian of the log-likelihood. For
#' models without random effects and a canonical link they equal the
#' \code{glm} hat values; for non-canonical links they differ slightly from
#' \code{glm}'s, which use the Fisher (expected) weights.
#'
#' \code{rstudent} follows \code{stats:::rstudent.glm}: Pearson residuals
#' divided by \eqn{\sqrt{1 - h_i}}{sqrt(1 - h_i)}. For families whose Pearson
#' residuals leave out an estimated dispersion (Gaussian and Gamma with a
#' constant dispersion; see \code{\link{residuals.glmmTMB}}), they are also
#' divided by \eqn{\sigma_{(i)}}{sigma_(i)}, the dispersion estimated
#' without observation \eqn{i}, computed from the Pearson residuals with
#' \eqn{n - p - 1} degrees of freedom, where \eqn{p} is the sum of the hat
#' values (the rank of the model matrix, for models without random effects).
#' For models with random effects \eqn{\sigma_{(i)}}{sigma_(i)} is an
#' approximation that does not refit the model.
#'
#' With \code{na.action = na.exclude} the results are padded with \code{NA}
#' for the omitted observations; \code{rstudent} also gives \code{NA} for
#' observations with zero weight.
#'
#' @param model a \code{glmmTMB} model
#' @param diag Get diagonal only?
#' @param type \code{"conditional"} (the default) or \code{"full"}.
#' \code{"conditional"}: covariance, dispersion and other non-fixed-effect
#' top-level parameters are held at their estimates, and the fixed effects
#' (conditional and zero-inflation) are treated jointly with the random effects,
#' i.e. as the joint conditional mode given the covariance parameters (the
#' definition used by \code{lme4}).
#' \code{"full"}: all top-level parameters (fixed effects,
#' covariance and dispersion parameters) are treated as functions of the data.
#' The full version is not yet available for models fitted with the RTMB
#' back end. See Details.
#' For \code{rstudent}, the type of hat values used.
#' @param \dots unused: for method compatibility only
#' @examples
#' fm0 <- glmmTMB(weight ~ Time, data=ChickWeight)
#' fm1 <- lm(weight ~ Time, data = ChickWeight)
#' all.equal(hatvalues(fm0), unname(hatvalues(fm1)))
#' fm2 <- glmmTMB(weight ~ Time + diag(Time | Chick), data=ChickWeight)
#' fm3 <- lme4::lmer(weight ~ Time + (Time || Chick), data = ChickWeight, REML = FALSE)
#' all.equal(hatvalues(fm2), unname(hatvalues(fm3)), tolerance = 1e-5)
#' @importFrom stats hatvalues
#' @export
hatvalues.glmmTMB <- function(model, diag=TRUE, type = c("conditional", "full"), ...) {
    check_dots(...)
    type <- match.arg(type)
    if (type == "full" && !is.null(model$obj$env$rtmb_data_env)) {
        stop("type = \"full\" is not yet available for models fitted with ",
             "the RTMB back end (useRTMB(TRUE)); use type = \"conditional\"",
             call. = FALSE)
    }
    h <- switch(type,
                conditional = hatvalues_conditional(model, diag = diag),
                full = hatvalues_full(model, diag = diag))
    ## for binomial-type families yobs is a count out of 'size' but the
    ## fitted value is a probability; scale to d(fitted)/d(observed proportion)
    size <- binomial_size(model)
    if (!is.null(size)) {
        h <- if (diag) h * size else sweep(as.matrix(h), 2, size, "*")
    }
    if (diag) h <- napredict(attr(model$frame, "na.action"), h)
    h
}

## the binomial 'size' of each observation, or NULL for families whose
## response is not a count out of 'size'
binomial_size <- function(model) {
    if (!family(model)$family %in% c("binomial", "betabinomial", "combinomial")) {
        return(NULL)
    }
    env <- model$obj$env
    if (is.null(env$rtmb_data_env)) env$data$size else env$rtmb_data_env$d$size
}

## full version: all top-level parameters are functions of the data
hatvalues_full <- function(model, diag = TRUE) {
    has.random <- any(model$obj$env$lrandom())
    obj <- model$obj
    ## We mess with these... (cleanup on exit!)
    restore <- tmb_restorer(obj)  ## save the state before changing it
    on.exit(restore())
    ## #################################################################
    ## Get derivatives of prediction
    ##
    ##    mu_hat( b_hat( theta_hat(yobs), yobs) , theta_hat(yobs) )
    ##
    ## wrt. yobs.
    ## Note the three partial derivative 'paths' to consider.
    ## We can get this derivative by
    ##  1. yobs -> theta_hat(yobs)
    ##  2. theta -> mu_hat( b_hat( theta, yobs) , theta ) [fixed yobs]
    ##  3. yobs -> mu_hat( b_hat( theta, yobs) , theta ) [fixed theta]
    ## #################################################################
    ##parhat <- obj$env$last.par.best
    parhat <- model$fit$parfull
    yobs <- obj$env$data$yobs
    obj$env$parameters <- set_par_values(obj$env$parameters, parhat)
    theta <- parhat[!obj$env$lrandom()]  ## ALL top-level parameters
    b <- parhat[obj$env$lrandom()]
    if (!is.null(obj$env$spHess)) {
        Hbb <- obj$env$spHess(parhat, random=TRUE) ## Needed later for RE models
    }
    ## #################################################################
    ## 1. Get partial derivatives of theta_hat wrt to yobs
    ## Note: length(yobs) much greater that length(theta)
    ##       ==> Reverse mode AD is suitable !
    ## #################################################################
    ## Only the ADFun tapes are used: building ADGrad (and, with ADreport =
    ## TRUE below, ADGrad for the nobs-dimensional mu) costs several GB on
    ## large models
    obj$env$type <- "ADFun"
    ## Move 'yobs' from data -> parameters (preserve C++ template order!)
    obj$env$parameters <- c(list(yobs = yobs), obj$env$parameters)
    obj$env$data$yobs <- NULL
    obj$retape()
    ## New objective parameters: (yobs, b, theta)
    nobs <- length(obj$env$parameters$yobs)
    nb <- length(obj$env$random)
    ntheta <- length(obj$env$par) - nobs - nb
    TMB::config(tmbad.atomic_sparse_log_determinant=0, DLL="RTMB") ## TMB FIXME
    F <- RTMB::GetTape(obj)
    r <- obj$env$random ## Which are random
    p <- (nobs+1):(nobs + ntheta) ## Which are parameters *after* removing random
    ThetaHat <- F$laplace(r)$newton(p)
    J <- ThetaHat$jacobian(ThetaHat$par())
    ## Extra stuff we need in (3)
    F. <- F$jacfun() ## (yobs, [b], theta) -> (yobs, [b], theta)
    F. <- RTMB::MakeTape(function(y) F.( c(y, parhat) ) [r] , yobs) ## yobs -> b
    Hby <- F.$jacfun(sparse=TRUE)(yobs)
    ## #################################################################
    ## 2. Get partial derivatives of mu_hat wrt to theta for *fixed* yobs
    ## Note: length(mu) much greater that length(theta)
    ##       ==> Forward mode AD is suitable !
    ## #################################################################
    obj$env$data$yobs <- yobs
    obj$env$parameters$yobs <- NULL
    obj$retape()
    r <- obj$env$random ## Which are now random
    F <- RTMB::GetTape(obj)
    Bhat <- F$newton(r) ## theta -> bhat
    obj$env$data$doPredict <- as.double(1) ## Enable prediction of 'mu'
    obj$env$data$whichPredict <- as.double(1:nobs)
    obj$env$ADreport <- TRUE ## Modify return value from Cpp
    obj$retape()
    F <- RTMB::GetTape(obj) ## (b, theta) -> mu
    ## This doesn't work:
    ## MuHat <- MakeTape(function(theta)F(c(Bhat(theta), theta)), theta)
    MuHat <- RTMB::MakeTape(function(theta) {
        par <- RTMB::advector(nb + ntheta) ## glmmTMB mixes order of parameters and random effects...
        r <- obj$env$lrandom()
        par[r] <- Bhat(theta)
        par[!r] <- theta
        F(par)
    } , theta)
    ## 'Adjoint trick'
    T2 <- RTMB::MakeTape(function(weight) {
        WT <- RTMB::MakeTape(function(th) sum(MuHat(th) * weight), theta)
        WT$jacfun()(RTMB::advector(theta))
    }, rep(1,nobs))
    J2 <- T2$jacobian(yobs)
    if (diag) {
        term1 <- colSums(J*J2)
    } else {
        term1 <- t(J) %*% J2
    }
    ## #################################################################
    ## 3. Get partial derivatives of mu_hat wrt yobs for fixed theta
    ## Note: Tricky!
    ##       
    ## #################################################################
    term2 <- 0
    if (has.random) {
        F2 <- RTMB::MakeTape(function(b) {
            par <- RTMB::advector(nb + ntheta) ## glmmTMB mixes order of parameters and random effects...
            r <- obj$env$lrandom()
            par[r] <- b
            par[!r] <- theta
            F(par)
        }, b) ## (b) -> mu
        Hmb <- F2$jacfun(sparse=TRUE)(b) ## sparse deriv mu wrt b
        ## Implicit function theorem gives final partial deriv matrix:
        ##   - Hby %*% solve(Hbb) %*% Hbm
        ## of which we need the diagonal.
        ## Because mu and yobs link to the same random effects, all required b-cliques are part of Hbb !
        ## It follows that we can replace solve(Hbb) by its subset iH !
        if (diag) {
            iH <- TMB:::solveSubset(Hbb)
            ## FIXME: not quite sure why this coercion is needed?
            ## Error: no more error handlers available (recursive errors?); invoking 'abort' restart
            tmpM <- Hby * (  iH %*% t(Hmb) )
            term2 <- -colSums( as(tmpM, "matrix") )
        } else {
            term2 <- -t(Hby) %*% solve(Hbb, t(Hmb))
        }
    }
    term1 + term2
}

## TMB back end: put the values of the parameter vector 'par' (as
## model$fit$parfull: estimated and random parameters, named by
## parameter) into the parameter list 'params' (obj$env$parameters) in
## place. TMB keeps a mapped parameter there as its reduced vector, with
## 'map' and 'shape' attributes, which parList() drops, so that retaping
## with parList()'s output would lose the map
set_par_values <- function(params, par) {
    for (nm in names(params)) {
        v <- par[names(par) == nm]
        if (length(v) > 0L) params[[nm]][] <- v
    }
    params
}

## Conditional hat values: covariance/dispersion parameters held fixed;
## x = (fixed effects, random effects) is the joint conditional mode, so by the
## implicit function theorem
##    d mu_hat / d y = - M Hxx^{-1} Hxy,
## M = d mu / d x (nobs x nx), Hxx, Hxy = blocks of the Hessian of the joint nll.
## All three are sparse. Each observation's mu and y-gradient involve the same
## clique of x's, which lies inside the sparsity pattern of Hxx, so only the
## sparse subset of Hxx^{-1} given by TMB:::solveSubset() is needed for the diagonal.
hatvalues_conditional <- function(model, diag = TRUE) {
    obj <- model$obj
    env <- obj$env
    parhat <- model$fit$parfull
    lr <- env$lrandom()
    ix <- which(lr | names(parhat) %in% c("beta", "betazi"))  ## inner parameters
    yobs <- env$data$yobs
    nobs <- length(yobs)
    tapes <- if (is.null(env$rtmb_data_env)) {
                 lev_tapes_tmb(obj, parhat)
             } else {
                 lev_tapes_rtmb(obj, parhat)
             }
    on.exit(tapes$restore())
    ## Hessian blocks of the joint nll wrt (yobs, x)
    G <- tapes$G
    full0 <- c(yobs, parhat)
    iyx <- c(seq_len(nobs), nobs + ix)
    Gx <- RTMB::MakeTape(function(z) {
        full <- RTMB::advector(full0)
        full[iyx] <- z
        G(full)[nobs + ix]
    }, full0[iyx])
    H <- Gx$jacfun(sparse = TRUE)(full0[iyx])  ## rows: x; cols: (yobs, x)
    Hxy <- H[, seq_len(nobs), drop = FALSE]
    Hxx <- Matrix::forceSymmetric(H[, -seq_len(nobs), drop = FALSE])
    ## M = d mu / d x
    Fmu <- tapes$Fmu
    Mx <- RTMB::MakeTape(function(x) {
        par <- RTMB::advector(parhat)
        par[ix] <- x
        Fmu(par)
    }, parhat[ix])
    M <- Mx$jacfun(sparse = TRUE)(parhat[ix])  ## nobs x nx
    if (!diag) {
        return(-as.matrix(M %*% Matrix::solve(Hxx, Hxy)))
    }
    iH <- as(TMB:::solveSubset(as(Hxx, "CsparseMatrix")), "generalMatrix")
    ## diag(M iH Hxy)[i] = sum_k (M iH)[i, k] Hxy[k, i], over the nonzeros of Hxy only
    nz <- Matrix::summary(as(Hxy, "TsparseMatrix"))  ## columns i (x index), j (obs), x
    MiH <- Matrix::rowSums(M[nz$j, , drop = FALSE] * Matrix::t(iH[, nz$i, drop = FALSE]))
    h <- -tapply(MiH * nz$x, factor(nz$j, levels = seq_len(nobs)), sum)
    h[is.na(h)] <- 0
    unname(as.vector(h))
}

## tapes for hatvalues_conditional(), at the parameters 'parhat'
## (model$fit$parfull): G, (yobs, par) -> gradient of the joint nll (yobs
## first, as a parameter), and Fmu, par -> mu (ADREPORTed predictions);
## 'restore' undoes any changes to the object, and must run only after the
## tapes are no longer used (retaping replaces the ADFun they point into)

## TMB back end: return a function that undoes the changes hatvalues()
## makes to 'obj' (settings and data, then a retape). retape() also resets
## the stored fit (last.par.best etc.) to the starting values; fitted(),
## residuals() and predict() use last.par.best, so those are put back after
## the retape
tmb_restorer <- function(obj) {
    env <- obj$env
    settings <- mget(c("ADreport", "parameters", "data", "type"), envir = env)
    fit_state <- mget(c("par", "last.par", "last.par1", "last.par2",
                        "last.par.ok", "last.par.best", "value.best"),
                      envir = env)
    function() {
        for (v in names(settings)) assign(v, settings[[v]], envir = env)
        obj$retape()
        for (v in names(fit_state)) assign(v, fit_state[[v]], envir = env)
    }
}

## TMB back end: retape the object, with yobs moved from data to parameters
## (in C++ template order), then with mu reported
lev_tapes_tmb <- function(obj, parhat) {
    env <- obj$env
    restore <- tmb_restorer(obj)
    done <- FALSE
    on.exit(if (!done) restore())  ## on error
    ## only the ADFun tape is used; building ADGrad for the
    ## nobs-dimensional ADreport function costs several GB on large models
    env$type <- "ADFun"
    yobs <- env$data$yobs
    env$parameters <- c(list(yobs = yobs),
                        set_par_values(env$parameters, parhat))
    env$data$yobs <- NULL
    obj$retape()
    G <- RTMB::GetTape(obj)$jacfun()
    env$data$yobs <- yobs
    env$parameters$yobs <- NULL
    env$data$doPredict <- as.double(1)
    env$data$whichPredict <- as.double(seq_len(length(yobs)))
    env$ADreport <- TRUE
    obj$retape()
    done <- TRUE
    list(G = G, Fmu = RTMB::GetTape(obj), restore = restore)
}

## RTMB back end: the objective closes over its data (cmb()), which
## obj$retape() cannot change, so build new objects from modified copies of
## that data, with the same map. yobs as a parameter keeps its values in
## data$yobs_value for the template's NA and structural-zero checks
lev_tapes_rtmb <- function(obj, parhat) {
    env <- obj$env
    d <- env$rtmb_data_env$d
    yobs <- d$yobs
    pars <- env$parList(par = parhat)
    mk <- function(data, parameters, ...) {
        RTMB::MakeADFun(cmb(rtmb_tpl, data), parameters, map = env$map,
                        silent = TRUE, ...)
    }
    dy <- d
    dy$yobs <- NULL
    dy$yobs_value <- yobs
    obj_y <- mk(dy, c(list(yobs = yobs), pars))
    dm <- d
    dm$doPredict <- as.double(1)
    dm$whichPredict <- as.double(seq_len(length(yobs)))
    obj_mu <- mk(dm, pars, ADreport = TRUE)
    ## the objects are kept so that their tapes stay valid while in use
    list(G = RTMB::GetTape(obj_y)$jacfun(), Fmu = RTMB::GetTape(obj_mu),
         restore = function() NULL, objects = list(obj_y, obj_mu))
}

#' @rdname hatvalues.glmmTMB
#' @importFrom stats rstudent napredict
#' @export
rstudent.glmmTMB <- function(model, type = c("conditional", "full"), ...) {
    check_dots(...)
    type <- match.arg(type)
    na.act <- attr(model$frame, "na.action")
    ## all on the padded scale (NA for observations omitted by na.exclude)
    rp <- residuals(model, type = "pearson")
    h <- hatvalues(model, type = type)
    w <- model.weights(model$frame)  ## (the model frame is never padded)
    if (is.null(w)) w <- rep(1, nrow(model$frame))
    w <- napredict(na.act, w)
    ok <- !is.na(h) & w != 0
    r <- rep(NA_real_, length(rp))
    names(r) <- names(rp)
    r[ok] <- rp[ok] / sqrt(1 - h[ok])
    if (pearson_unscaled(model) && estDisp(model)) {
        ## leave-one-out dispersion, as influence(<glm>)$sigma
        e2 <- rp[ok]^2
        df <- sum(ok) - sum(h[ok]) - 1
        r[ok] <- r[ok] / sqrt((sum(e2) - e2 / (1 - h[ok])) / df)
    }
    r[is.infinite(r)] <- NaN
    r
}

