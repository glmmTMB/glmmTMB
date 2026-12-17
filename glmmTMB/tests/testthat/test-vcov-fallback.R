stopifnot(require("testthat"),
          require("glmmTMB"))

data("sleepstudy", package = "lme4")

## Boundary fits whose covariance matrix contains NaN differ among platforms,
## so make one from a good fit: a NaN Hessian element for the first theta
## (or, without theta, the last) parameter. Copies sdr$env, which caches the
## fallback
break_fit <- function(fit) {
    fit$sdr$env <- list2env(as.list(fit$sdr$env), parent = emptyenv())
    if (!is.null(Q <- fit$sdr$jointPrecision)) {
        Q <- as.matrix(Q)
        i <- which(rownames(Q) == "theta")[1]
        Q[i, i] <- NaN
        fit$sdr$jointPrecision <- as(Q, "CsparseMatrix")
    }
    fit$sdr$cov.fixed[] <- NaN
    fit
}
se <- function(V) sqrt(diag(as.matrix(V)))
fb <- function(fit, ...) vcov(break_fit(fit), fixef_vcov_fallback = "auto", ...)

f_ml <- glmmTMB(Reaction ~ Days + (Days | Subject), sleepstudy)
f_reml <- update(f_ml, REML = TRUE)

test_that("fallback SEs are close to the usual ones (ML and REML)", {
    for (f in list(f_ml, f_reml)) {
        expect_equal(se(fb(f)$cond), se(vcov(f)$cond), tolerance = 1e-2)
    }
})

test_that("fixef_vcov_fallback options", {
    b <- break_fit(f_ml)
    ## default setting comes from the fit
    expect_identical(b$modelInfo$fixef_vcov_fallback, "warning")
    expect_warning(v <- vcov(b), "contains NA values; using a fallback")
    expect_false(anyNA(v$cond))
    expect_no_warning(va <- vcov(b, fixef_vcov_fallback = "auto"))
    expect_equal(va, v)
    expect_no_warning(vn <- vcov(b, fixef_vcov_fallback = "none"))
    expect_true(all(is.na(vn$cond)))
    expect_error(vcov(b, fixef_vcov_fallback = "junk"), "should be one of")

    f_none <- update(f_ml,
                     control = glmmTMBControl(fixef_vcov_fallback = "none"))
    b_none <- break_fit(f_none)
    expect_no_warning(v0 <- vcov(b_none))
    expect_true(all(is.na(v0$cond)))
    expect_equal(vcov(b_none, fixef_vcov_fallback = "auto"), v,
                 tolerance = 1e-5)

    ## fits that don't store a setting
    b$modelInfo$fixef_vcov_fallback <- NULL
    expect_warning(vcov(b), "using a fallback")
    ## no effect on a good fit
    expect_no_warning(vcov(f_ml))
    expect_identical(vcov(f_ml), vcov(f_ml, fixef_vcov_fallback = "none"))
})

test_that("summary and confint use the fallback and warn once", {
    b <- break_fit(f_ml)
    w <- capture_warnings(s <- summary(b))
    expect_length(grep("using a fallback", w), 1)
    expect_equal(coef(s)$cond[, "Std. Error"], se(fb(f_ml)$cond))
    w <- capture_warnings(ci <- confint(b, parm = "beta_"))
    expect_length(grep("using a fallback", w), 1)
    expect_false(anyNA(ci))
})

test_that("full = TRUE: only the fixed-effect block is filled in", {
    V0 <- vcov(f_ml, full = TRUE)
    V <- fb(f_ml, full = TRUE)
    expect_identical(dimnames(V), dimnames(V0))
    expect_equal(unname(V[1:2, 1:2]), unname(fb(f_ml)$cond))
    expect_false(anyNA(V[1:3, 1:3]))
    expect_true(all(is.na(V[1:3, 4:6])))
    expect_true(all(is.na(V[4:6, 1:3])))
})

test_that("mapped and rank-deficient coefficients", {
    dd <- transform(sleepstudy, x = rep_len(c(0, 1, 1, 0, 1, 0, 0), 180))
    dd$x2 <- dd$x
    form <- Reaction ~ Days + x + (1 | Subject)
    mfit <- function(m) glmmTMB(form, dd, map = list(beta = factor(m)),
                                start = list(beta = c(250, 5, 5)))
    fits <- list(fixed = mfit(c(1, NA, 2)),
                 tied = mfit(c(1, 2, 2)),
                 reordered = mfit(c(3, 1, 2)),
                 rankdef = suppressMessages(
                     glmmTMB(Reaction ~ Days + x + x2 + (1 | Subject), dd)))
    for (n in names(fits)) {
        for (inc in c(TRUE, FALSE)) {
            expect_no_warning(v0 <- vcov(fits[[n]], include_nonest = inc)$cond)
            v <- fb(fits[[n]], include_nonest = inc)$cond
            expect_identical(is.na(v), is.na(v0), info = n)
            expect_equal(v, v0, tolerance = 1e-2, info = n)
        }
    }
})

test_that("zero-inflation and dispersion models, no random effects", {
    skip_on_cran()
    f_zi <- glmmTMB(count ~ mined + (1 | site), ziformula = ~ mined,
                    dispformula = ~ DOY, family = nbinom2, data = Salamanders)
    for (f in list(f_zi, update(f_zi, REML = TRUE),
                   glmmTMB(count ~ mined, ziformula = ~ 1, family = nbinom2,
                           data = Salamanders))) {
        v0 <- vcov(f)
        v <- fb(f)
        expect_identical(lapply(v, dimnames), lapply(v0, dimnames))
        for (n in names(v0)) {
            expect_equal(se(v[[n]]), se(v0[[n]]), tolerance = 0.1, info = n)
        }
    }
})

test_that("family parameters are not conditioned on", {
    skip_on_cran()
    set.seed(20261215)
    dd <- data.frame(x = rnorm(300), g = factor(rep(1:15, 20)))
    dd$y <- cut(dd$x + rnorm(15)[dd$g] + rlogis(300), c(-Inf, 1, 2, Inf),
                labels = c("a", "b", "c"), ordered_result = TRUE)
    f <- glmmTMB(y ~ x + (1 | g), family = ordinal(), data = dd)
    v0 <- vcov(f)$cond
    v <- fb(f)$cond
    expect_identical(is.na(v), is.na(v0))
    expect_equal(v, v0, tolerance = 0.1)
})

test_that("no fallback for sandwich estimators and ddf", {
    b <- break_fit(f_ml)
    expect_warning(v <- vcov(b, sandwich = TRUE), "sandwich estimator is not available")
    expect_true(all(is.na(v$cond)))
    expect_true(all(is.na(bread(b))))
    b <- break_fit(f_reml)
    expect_warning(d <- dof_satt(b), "degrees of freedom set to NA")
    expect_true(all(is.na(d)))
})

test_that("fallback doesn't change the fitted object's parameters", {
    b <- break_fit(f_ml)
    ee <- b$obj$env
    old <- mget(c("last.par", "last.par.best"), envir = ee)
    p <- predict(b)
    vcov(b, fixef_vcov_fallback = "auto")
    expect_identical(mget(c("last.par", "last.par.best"), envir = ee), old)
    expect_identical(predict(b), p)
})

test_that("NAs are kept, with a warning, if the fallback fails", {
    b <- break_fit(f_reml)
    Q <- b$sdr$jointPrecision
    Q[rownames(Q) == "beta", ] <- 0
    Q[, colnames(Q) == "beta"] <- 0
    b$sdr$jointPrecision <- Q
    expect_warning(v <- vcov(b), "fallback computation also failed")
    expect_true(all(is.na(v$cond)))
})
