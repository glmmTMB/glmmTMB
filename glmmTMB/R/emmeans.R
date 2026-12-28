## methods for extending emmeans to handle glmmTMB objects

## NOTE: methods are dynamically exported by emmeans utility -- see code in zzz.R

##' Downstream methods
##'
##' @name downstream_methods
##' @aliases emmeans.glmmTMB
##'
##' @description
##' Methods have been written that allow \code{glmmTMB} objects to be used with
##' several downstream packages that enable different forms of inference.
##' For some methods (\code{Anova} and \code{emmeans}, but \emph{not} \code{effects} at present),
##' set the \code{component} argument
##' to "cond" (conditional, the default), "zi" (zero-inflation) or "disp" (dispersion) in order to produce results
##' for the corresponding part of a \code{glmmTMB} model. 
##' Support for \pkg{emmeans} also allows additional options 
##' \code{component = "response"} (response means taking both the \code{cond} and
##' \code{zi} components into account), and \code{component = "cmean"} (mean of the 
##' [possibly truncated] conditional distribution). 
##'
##' In particular,
##' \itemize{
##' \item \code{car::Anova} constructs type-II and type-III Anova tables
##' for the fixed effect parameters of any component
##' \item the \code{emmeans} package computes estimated marginal means (previously known as least-squares means)
##' for the fixed effects of any component, or predictions with \code{type = "response"} or
##' \code{type = "component"}. Note: In hurdle models, 
##' \code{component = "cmean"} produces means
##' of the truncated conditional distribution, while 
##' \code{component = "cond", type = "response"} produces means of the \emph{untruncated}
##' conditional distribution.
##' \item the \code{effects} package computes graphical tabular effect displays
##' (only for the fixed effects of the conditional component)
##' }
##' @section Cumulative-link (ordinal) fits in \code{emmeans}:
##' For models fitted with the \code{ordinal} family, \code{emmeans()} accepts
##' the same \code{mode} and \code{rescale} arguments as for \code{MASS::polr} fits
##' (\code{ordinal::clm}'s method additionally offers \code{"scale"}, which
##' does not apply here; see the \code{clm}/\code{polr} entries in
##' \code{vignette("models", package = "emmeans")}): \code{"latent"} (the default; means on the latent scale,
##' centered on the average threshold, with no back-transformation, so
##' \code{type = "response"} has no effect), \code{"linear.predictor"}
##' (\eqn{\theta_j - x'\beta} for each threshold \eqn{j}, with a grid
##' variable \code{cut}), \code{"cum.prob"} (cumulative probabilities
##' \eqn{P(Y \le j)}), \code{"exc.prob"} (exceedance probabilities
##' \eqn{P(Y > j)}), \code{"prob"} (probabilities of each response
##' category, indexed by the response variable) and \code{"mean.class"}
##' (the expected category index). Standard errors combine the
##' fixed-effect covariance with the delta-method covariance of the
##' thresholds (as in \code{summary()}), and denominator degrees of freedom
##' are always asymptotic (a \code{ddf} request for
##' \code{"satterthwaite"} or \code{"kenward-roger"} warns and is
##' ignored). In \code{"latent"} mode, \code{rescale = c(a, b)} reports
##' \eqn{a + b \mu} in place of the latent mean \eqn{\mu}, as for
##' \code{MASS::polr}. A user-supplied \code{vcov.} must be the joint
##' covariance matrix of the conditional fixed effects (in the order of
##' \code{fixef(.)$cond}, omitting coefficients dropped for rank
##' deficiency) followed by the \eqn{K-1} thresholds on the threshold
##' scale, as in the \code{thresholds} element of \code{summary(.)}.
##' @section Denominator degrees of freedom in \code{emmeans}:
##' For models with random effects, the \code{ddf} argument to \code{emmeans()}
##' (default taken from \code{getOption("glmmTMB.df", "asymptotic")}) additionally accepts
##' \code{"satterthwaite"} and \code{"kenward-roger"} (see \code{\link{dof_KR}} and
##' \code{\link{dof_satt}} for the underlying calculations), matching the same argument
##' to \code{\link{summary.glmmTMB}} and \code{\link{anova.glmmTMB}}. \code{ddf = "kenward-roger"}
##' requires a model fitted with \code{REML = TRUE}: for an ML fit (\pkg{glmmTMB}'s default),
##' it throws an error rather than silently substituting another method; it also requires a
##' family with an estimated dispersion parameter, and throws an error for families such as
##' \code{binomial} or \code{poisson} that lack one. For families other than \code{gaussian},
##' \code{"kenward-roger"} and \code{"satterthwaite"} are allowed but emit a warning, because
##' their performance (and theoretical justification) for GLMMs is poorly understood.
##'
##' For Gaussian models \emph{without} random effects, \code{emmeans()} defaults
##' to the residual degrees of freedom for a plain fit, i.e. one with
##' \code{dispformula = ~1} and an estimated dispersion parameter. Any other such
##' fit defaults to \code{"asymptotic"} (infinite df): a non-trivial
##' \code{dispformula}, \code{dispformula = ~0}, or a dispersion parameter held
##' fixed via the \code{map} argument to \code{\link{glmmTMB}}. In the last case
##' there is no variance parameter left to estimate, so the residual variance is
##' known and the Wald statistics are exactly standard normal. (As elsewhere in
##' \pkg{glmmTMB}, the residual degrees of freedom count the dispersion
##' parameter, so they are one lower than \code{lm()} reports for the same
##' fixed-effect model.) Those are defaults, as is a value taken from
##' \code{getOption("glmmTMB.df")}; a \code{ddf} passed in the call itself is
##' respected where possible. \code{"kenward-roger"} and \code{"satterthwaite"}
##' need random effects, so for models without them they fall back to the
##' residual degrees of freedom with a message, exactly as in
##' \code{\link{summary.glmmTMB}}. That fallback also applies to a model whose
##' dispersion parameter is fixed, where it overrides the infinite-df default
##' described above, so that \code{emmeans()} and \code{summary()} give the same
##' answer to the same request.
##' @param mod a glmmTMB model
##' @param component which component of the model to test/analyze ("cond", "zi", or "disp")
##'     or, in \pkg{emmeans} only, "response" or "cmean" as described in Details.
##' @param \dots Additional parameters that may be supported by the method.
##' @details While the examples below are disabled for earlier versions of
##' R, they may still work; it may be necessary to refer to private
##' versions of methods, e.g. \code{glmmTMB:::Anova.glmmTMB(model, ...)}.
##' @importFrom stats delete.response
##' @examples
##' warp.lm <- glmmTMB(breaks ~ wool * tension, data = warpbreaks)
##' salamander1 <- up2date(readRDS(system.file("example_files","salamander1.rds",package="glmmTMB")))
##' if (require(emmeans)) withAutoprint({
##'     emmeans(warp.lm, poly ~ tension | wool)
##'     emmeans(salamander1, ~ mined, type="response")  # conditional means
##'     emmeans(salamander1, ~ mined, component="cmean")     # same as above, but re-gridded
##'     emmeans(salamander1, ~ mined, component="zi", type="response")  # zero probabilities
##'     emmeans(salamander1, ~ mined, component="response")  # response means including both components
##' })
##' if (getRversion() >= "3.6.0") {
##'    if (require(car)) withAutoprint({
##'        Anova(warp.lm,type="III")
##'        Anova(salamander1)
##'        Anova(salamander1, component="zi")
##'    })
##'    if (require(effects)) withAutoprint({
##'        plot(allEffects(warp.lm))
##'        plot(allEffects(salamander1))
##'    })
##' }
NULL  ## don't document the files here!


## recover_data method -- DO NOT export -- see zzz.R
## do not document either

##' @exportS3Method NULL
recover_data.glmmTMB <- function (object, component = c("cond", "zi", "disp", "response", "cmean"), ...) {
    if (!requireNamespace("emmeans")) 
        stop("please install (if necessary) and load the emmeans package")
    
    component <- match.arg(component)
    # which terms to use?
    tcomp <- ifelse(component %in% c("response", "cmean"), "cond", component)
    trms <- delete.response(terms(object, component = tcomp))
    nbasis <- estimability::all.estble
    if (component %in% c("response", "cmean")) {  # may need add'l terms for response mode
        if(!is.null(ztrms <- terms(object, component = "zi")) && (length(all.vars(ztrms)) > 0))
            trms <- emmeans::.combine.terms(trms, ztrms)
        if(!is.null(dtrms <- terms(object, component = "disp")) && (length(all.vars(dtrms)) > 0))
            trms <- emmeans::.combine.terms(trms, dtrms)
    }
    else if (component != "cond") {
        if (is.null(trms) || (length(all.vars(trms)) == 0))
            stop("No reference grid is available for the '", component, "' component")
    }
    fcall <- getCall(object)
    emmeans::recover_data(fcall, trms, 
                          attr(model.frame(object), "na.action"), ...)
}


## emmeans looks up a link given by name in stats::make.link(); pass a
## link it does not know there as a link object
emm_tran <- function(fam) {
    if (identical(fam$link, "loglog")) make_link("loglog") else fam$link
}

##' @exportS3Method NULL
emm_basis.glmmTMB <- function (object, trms, xlev, grid, component = c("cond", "zi",
                                                                       "disp", "response", "cmean"), vcov.,
                               ddf = getOption("glmmTMB.df", "asymptotic"),
                               mode = c("latent", "linear.predictor", "cum.prob",
                                        "exc.prob", "prob", "mean.class"),
                               rescale = c(0, 1),
                               ...) {

    ## FIXME: implement a 'KR limit' argument/option that determines whether to use KR for large problems ... ??
    component <- match.arg(component)
    check_dots(.ignore = c("misc", "options"))
    misc <- list()
    ## ddf-processing
    ## 1. no random effects
    fam <- family(object)$family
    ## cumulative-link (ordinal) fits get their own basis below, built
    ## from the fixed effects *and* the thresholds; only asymptotic
    ## (Wald z) inference is available for it
    ordinal_basis <- (fam == "ordinal" && component == "cond")
    if (ordinal_basis) {
        mode <- match.arg(mode)
    } else if (!missing(mode) || !missing(rescale)) {
        stop("'mode' and 'rescale' are only available for ordinal fits with component = \"cond\"")
    }

    ## did the caller actually ask for a particular ddf in this call, or are we
    ## falling back on the default? only the latter may be silently overridden
    ## below. A ddf coming from getOption("glmmTMB.df") is a default, not a
    ## request: summary()/anova()/Anova() don't read that option at all, so
    ## treating it as a request here would make emmeans() disagree with them
    ## whenever it is set. NB has to be evaluated before the match.arg() below,
    ## which would make missing(ddf) FALSE
    ddf_explicit <- !missing(ddf)
    ## same choices as summary()/anova()/Anova(); without this an unrecognized
    ## string silently ended up as residual df. "df.residual" is what get_ddf()
    ## returns internally and has always been accepted here too, so keep it
    ## working, but don't offer it as a choice: the other entry points don't
    ## take it
    if (!identical(ddf, "df.residual")) {
        ddf <- match.arg(ddf, c("asymptotic", "kenward-roger", "satterthwaite"))
    }

    ddf_set <- function(used, requested = ddf) {
        if (requested != used) {
            warning(gettextf("ddf '%s' specified, using ddf '%s' instead", requested, used))
        }
        return(used)
    }
    get_ddf <- function() {

        if (component != "cond") return(ddf_set("asymptotic"))
        if (ordinal_basis) return(ddf_set("asymptotic"))

        if (!hasRandom(object)) {
            if (fam != "gaussian") return(ddf_set("asymptotic"))
            if (!ddf_explicit) {
                ## default: residual df for a plain LM-like fit (nobs - npar,
                ## which counts the dispersion parameter, so one fewer than
                ## lm() would report) -- but *not* when no dispersion
                ## parameter is estimated at all (e.g. pinned via 'map'). The
                ## residual variance is known then, the Wald statistics are
                ## exactly normal, and residual df would only make the
                ## intervals spuriously wide
                if (trivialDisp(object) && estDisp(object)) {
                    return("df.residual")  ## don't want to warn here
                }
                return("asymptotic")
            }
            ## an explicit request is honoured where it can be, and otherwise
            ## downgraded through the same check_ddf() that
            ## summary()/anova()/Anova() use, so emmeans gives the same
            ## message and the same df instead of silently ignoring the
            ## request (trivial dispformula) or erroring inside
            ## GMRFmarginal() on its way through dof_satt() (non-trivial
            ## one), which needs the joint precision matrix of a model with
            ## random effects
            if (ddf %in% c("asymptotic", "df.residual")) return(ddf)
            check_ddf(object, ddf)
            return("df.residual")
        }

        ## hard error (not a silent downgrade) for KR + non-REML, matching
        ## summary.glmmTMB()/anova.glmmTMB() via check_ddf()
        if (ddf == "kenward-roger") {
            .check_KR_reml(object)
            ## Kenward-Roger's variance-component machinery only supports
            ## families with an estimated dispersion parameter (see the
            ## matching check in check_ddf()); without this, families such
            ## as binomial/poisson fail with an opaque error instead
            if (!usesDispersion(fam)) {
                stop(sprintf(
                    "ddf='kenward-roger' is not supported for family '%s' (no estimated dispersion parameter); use ddf='satterthwaite' or ddf='asymptotic' instead",
                    fam), call. = FALSE)
            }
        }

        if (fam != "gaussian" && ddf != "asymptotic") .warn_ddf_glmm(ddf)
        return(ddf)
    }

    ddf <- get_ddf()

    if (ddf == "kenward-roger") {
        ## the Kenward-Roger matrices live in the estimated space (see
        ## .beta_spaces()); emmeans supplies contrasts on the non-NA
        ## coefficients, so each one is carried over by t(A)
        sp <- .beta_spaces(object, component)
        Phi <- .Phi_est(object, component)
        dfargs <- list(unadjV = Phi, A = sp$A,
                       adjV = if (sp$p_est > 0 && .Phi_ok(Phi, "Kenward-Roger")) .vcov_kenward_adjusted(object, sp, Phi))
        dffun <- function(k, dfargs) {
            k <- drop(crossprod(dfargs$A, k))
            ## a contrast involving only map-fixed coefficients is a known
            ## constant: no variance, no df
            if (is.null(dfargs$adjV) || all(k == 0)) return(NA_real_)
            pbkrtest::Lb_ddf(k, dfargs$unadjV, dfargs$adjV)
        }
    } else if (ddf == "satterthwaite") {
        ## emmeans::ref_grid() strips dffun's enclosing environment
        ## (sets it to baseenv()), so dffun can't rely on free variables
        ## such as a captured dof_satt (glmmTMB#1304) -- stash it in
        ## dfargs instead, where it's reached via the 'dfargs' argument
        dfargs <- list(object = object, dof_satt = dof_satt)
        ## emmeans calls dffun() once per contrast, passing a bare
        ## vector k rather than a full contrast matrix; dof_satt()
        ## expects a matrix (one row per contrast), so wrap k accordingly
        dffun <- function(k, dfargs) suppressMessages(dfargs$dof_satt(dfargs$object, L = matrix(k, nrow = 1)))
    } else if (ddf == "df.residual") {
        dfargs <- list(object = object)
        dffun <- function(k, dfargs) stats::df.residual(dfargs$object)
    } else if (ddf == "asymptotic") {
        dfargs <- list()
        dffun <- function(k, dfargs) Inf
    } else stop(sprintf("unknown ddf specification '%s'", ddf))

    # internal fcn for identifying non-estimable components
    .which.nonest <- function(cmp) {
        bh <- fixef(object)[[cmp]]
        if (!any(is.na(bh)))
            return(numeric(0))  # no estimability issues
        tms <- delete.response(terms(object, component = cmp))
        bas <- emm_basis.glmmTMB(object, tms, xlev, grid, component = cmp)
        which(!estimability::is.estble(bas$X, bas$nbasis))
    }
    
    nbasis <- estimability::all.estble
    if (ordinal_basis) {
        ## modeled on emmeans:::emm_basis.polr: the linear predictor for
        ## P(Y <= j) is theta_j - x'beta, so the basis carries the
        ## fixed effects and the K-1 thresholds, with the thresholds'
        ## covariance obtained by the delta method from the internal
        ## (softmax) parameters. The intercept is kept: by default it is
        ## fixed to zero via 'map' (its vcov rows are then zero, see
        ## below), but a user-supplied map may leave it free
        contrasts <- attr(model.matrix(object, component = "cond"),
                          "contrasts")
        m <- model.frame(trms, grid, na.action = na.pass, xlev = xlev)
        X <- model.matrix(trms, m, contrasts.arg = contrasts)
        beta <- fixef(object)[["cond"]]
        theta <- family_params(object)
        k <- length(theta)
        if (missing(vcov.)) {
            ## the joint covariance of the estimated (beta, psi)
            ## parameters, lifted to the X-space coefficients and all K-1
            ## psi elements with a block-diagonal 0/1 matrix
            ## (.beta_spaces(), .map_A()): coefficients and psi elements
            ## tied via 'map' get identical rows and columns, map-fixed
            ## ones (such as the default intercept) zero rows and columns.
            ## The conditional coefficients come first in the full vcov;
            ## the psi block is taken by position (a fixed-effect column
            ## may also be called "psi2")
            ## no fallback for NA values: it doesn't provide the (beta, psi)
            ## covariances
            Vest <- as.matrix(vcov(object, full = TRUE,
                                   include_nonest = FALSE,
                                   fixef_vcov_fallback = "none"))
            sp <- .beta_spaces(object, "cond")
            Apsi <- .map_A(object$obj$env$map[["psi"]], k)
            vi <- c(seq_len(sp$p_est),
                    psi_block_pos(object, include_nonest = FALSE))
            ti <- sp$p_X + seq_len(k)
            A <- matrix(0, sp$p_X + k, sp$p_est + ncol(Apsi))
            A[seq_len(sp$p_X), seq_len(sp$p_est)] <- sp$A
            A[ti, sp$p_est + seq_len(ncol(Apsi))] <- Apsi
            ## delta method onto the thresholds: bdiag(I, J)
            B <- diag(1, sp$p_X + k)
            B[ti, ti] <- ordinal_threshold_jacobian(object)
            BA <- B %*% A
            VX <- BA %*% Vest[vi, vi, drop = FALSE] %*% t(BA)
            ## NA rows and columns for coefficients dropped for rank
            ## deficiency, as .lift_vcov_nominal() gives (removed below)
            keepX <- c(sp$keep, rep(TRUE, k))
            V <- matrix(NA_real_, length(keepX), length(keepX))
            V[keepX, keepX] <- VX
            dimnames(V) <- list(c(names(beta), names(theta)),
                                c(names(beta), names(theta)))
        } else {
            V <- vcov.
        }
        if (any(is.na(beta))) {
            modmat <- model.matrix(trms, model.frame(object),
                                   contrasts.arg = contrasts)
            nb <- estimability::nonest.basis(modmat)
            nbasis <- rbind(nb, matrix(0, nrow = k, ncol = ncol(nb)))
            ## emmeans expects V over the estimable coefficients only
            ## (columns dropped for rank deficiency are NA in bhat)
            if (missing(vcov.)) {
                keep <- c(!is.na(beta), rep(TRUE, k))
                V <- V[keep, keep, drop = FALSE]
            }
        }
        bhat <- c(beta, theta)
        if (mode == "latent") {
            ## latent-scale mean: x'beta - mean(theta), reported as
            ## rescale[1] + rescale[2] * (.) as in emm_basis.polr
            X <- rescale[2] * cbind(X, matrix(-1/k, nrow = nrow(X), ncol = k))
            bhat <- c(beta, theta - rescale[1] / rescale[2])
            misc <- list(offset.mult = rescale[2])
        } else {
            ## one row per (grid point, threshold): theta_j - x'beta
            j <- matrix(1, nrow = k, ncol = 1)
            J1 <- matrix(1, nrow = nrow(X), ncol = 1)
            X <- cbind(kronecker(-j, X), kronecker(diag(1, k), J1))
            misc <- list(ylevs = list(cut = names(theta)),
                         tran = emm_tran(family(object)),
                         inv.lbl = "cum.prob", offset.mult = -1)
            if (mode != "linear.predictor") {
                misc$mode <- mode
                misc$postGridHook <- ".clm.postGrid"
            }
        }
        misc$respName <- as.character.default(terms(object))[2]
    }
    else if (component %in% c("response", "cmean")) {
        ptype <- ifelse(component == "cmean", "conditional",
                        "response")
        for (nm in object$modelInfo$grpVar) grid[[nm]] <- NA
        tmp <- predict(object, newdata = grid, type = ptype, 
                       re.form = NA, se.fit = TRUE, cov.fit = TRUE)
        bhat <- tmp$fit
        X <- diag(1, length(bhat))
        V <- tmp$cov.fit
        if(component == "response")
            bhat[.which.nonest("zi")] <- NA
        bhat[.which.nonest("cond")] <- NA
        bhat[.which.nonest("disp")] <- NA
        if (length(w <- which(is.na(bhat))) > 0) {
            nbasis <- matrix(0, nrow = length(bhat), ncol = length(w))
            for (j in seq_along(w))
                nbasis[w[j], j] <- 1
            V <- V[-w, -w, drop = FALSE]
        }
    }
    else {
	## combinomial with allow_negative_nu uses identity link on dispersion;
        ## other families always use log link on dispformula
        disp_link <- if (isTRUE(object$modelInfo$family$allow_negative_nu)) "identity" else "log"
        fam <- switch(component, cond = family(object), zi = list(link = "logit"), 
                      disp = list(link = disp_link))
        misc <- emmeans::.std.link.labels(fam, misc)
        if (!is.null(misc$tran)) misc$tran <- emm_tran(fam)
        if (missing(vcov.)) {
            V <- as.matrix(vcov(object, include_nonest = FALSE)[[component]])
            ## coefficients fixed via 'map' are known constants: pad the
            ## covariance matrix with zero rows/columns so its dimension
            ## matches the full coefficient vector used for the grid
            V <- pad_mapped_vcov(object, V, component, reduced = TRUE)
        }
        else {
            V <- vcov.
        }
        contrasts <- attr(model.matrix(object, component = component), 
                          "contrasts")
        m <- model.frame(trms, grid, na.action = na.pass, xlev = xlev)
        X <- model.matrix(trms, m, contrasts.arg = contrasts)
        bhat <- fixef(object)[[component]]
        if(any(is.na(bhat))) {
            modmat <- model.matrix(trms, model.frame(object), 
                                   contrasts.arg = contrasts)
            nbasis <- estimability::nonest.basis(modmat)
        }
    }
    namedList(X, bhat, nbasis, V, dffun, dfargs, misc)
}
