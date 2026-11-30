stopifnot(require("testthat"),
          require("glmmTMB"))

## fit the same model with the TMB and RTMB back ends
fit_both <- function(...) {
    old <- glmmTMB::useRTMB()
    on.exit(glmmTMB::useRTMB(old))
    glmmTMB::useRTMB(FALSE)
    m_tmb <- glmmTMB(...)
    glmmTMB::useRTMB(TRUE)
    m_rtmb <- glmmTMB(...)
    list(tmb = m_tmb, rtmb = m_rtmb)
}

test_that("conditional hat values match lme4 for an LMM, on both back ends", {
    data("sleepstudy", package = "lme4")
    ff <- fit_both(Reaction ~ Days + (Days | Subject), data = sleepstudy,
                   REML = TRUE)
    h_lme4 <- unname(hatvalues(lme4::lmer(Reaction ~ Days + (Days | Subject),
                                          data = sleepstudy)))
    expect_equal(hatvalues(ff$tmb, type = "conditional"), h_lme4,
                 tolerance = 1e-5)
    expect_equal(hatvalues(ff$rtmb, type = "conditional"), h_lme4,
                 tolerance = 1e-5)
})

## lme4:::hatvalues.merMod() with working instead of prior weights: for
## GLMMs lme4 scales by the prior weights, inconsistently with L, RX and RZX
## (which come from the final IRLS step), lme4/lme4#1034
hat_lme4_working <- function(model) {
    sqrtW <- Matrix::Diagonal(x = sqrt(weights(model, type = "working")))
    v <- lme4::getME(model, c("L", "Lambdat", "Zt", "RX", "X", "RZX"))
    CL <- with(v, Matrix::solve(L, Matrix::solve(L, Lambdat %*% Zt %*% sqrtW,
                                                 system = "P"),
                                system = "L"))
    CR <- with(v, Matrix::solve(t(RX), t(X) %*% sqrtW - Matrix::crossprod(RZX, CL)))
    Matrix::colSums(CR^2) + Matrix::colSums(CL^2)
}

test_that("conditional hat values match lme4 (working weights) for GLMMs", {
    data("cbpp", package = "lme4")
    cases <- list(
        binomial = list(cbind(incidence, size - incidence) ~ period + (1 | herd),
                        binomial, cbpp),
        poisson = list(count ~ mined + (1 | site), poisson, Salamanders))
    for (nm in names(cases)) {
        cc <- cases[[nm]]
        g <- lme4::glmer(cc[[1]], family = cc[[2]], data = cc[[3]])
        m <- glmmTMB(cc[[1]], family = cc[[2]], data = cc[[3]])
        expect_equal(hatvalues(m), unname(hat_lme4_working(g)),
                     tolerance = 1e-4, info = nm)
    }
})

test_that("conditional hat values agree between back ends for GLMMs", {
    cases <- list(
        poisson = list(count ~ mined + (1 | site), family = poisson),
        zi = list(count ~ mined + (1 | site), ziformula = ~ mined,
                  family = poisson),
        ## the map fixes 'cover' at zero, so the fit is that of count ~ mined
        map = list(count ~ mined + cover + (1 | site), family = poisson,
                   map = list(beta = factor(c(1, 2, NA))),
                   start = list(beta = c(0, 0, 0)))
    )
    for (nm in names(cases)) {
        ff <- do.call(fit_both, c(cases[[nm]], list(data = Salamanders)))
        h_tmb <- hatvalues(ff$tmb, type = "conditional")
        expect_length(h_tmb, nrow(Salamanders))
        expect_equal(hatvalues(ff$rtmb, type = "conditional"), h_tmb,
                     tolerance = 1e-8, info = nm)
    }
    h_map <- hatvalues(ff$tmb, type = "conditional")
    h0 <- hatvalues(glmmTMB(count ~ mined + (1 | site), family = poisson,
                            data = Salamanders), type = "conditional")
    expect_equal(h_map, h0, tolerance = 1e-6)
})

test_that("binomial hat values with size > 1 match glm, on both back ends", {
    data("cbpp", package = "lme4")
    cbpp$prop <- cbpp$incidence / cbpp$size
    f <- cbind(incidence, size - incidence) ~ period
    h_glm <- unname(hatvalues(glm(f, family = binomial, data = cbpp)))
    ff <- fit_both(f, family = binomial, data = cbpp)
    fp <- fit_both(prop ~ period, weights = cbpp$size, family = binomial,
                   data = cbpp)
    for (m in c(ff, fp)) {
        expect_equal(hatvalues(m), h_glm, tolerance = 1e-8)
    }
    expect_equal(hatvalues(ff$tmb, type = "full"), h_glm, tolerance = 1e-6)
    fre <- fit_both(update(f, . ~ . + (1 | herd)), family = binomial,
                    data = cbpp)
    h_re <- hatvalues(fre$tmb)
    expect_true(all(h_re > 0 & h_re < 1))
    expect_equal(hatvalues(fre$rtmb), h_re, tolerance = 1e-8)
})

test_that("the default type is \"conditional\"", {
    m <- glmmTMB(count ~ mined + (1 | site), family = poisson,
                 data = Salamanders)
    expect_identical(hatvalues(m), hatvalues(m, type = "conditional"))
})

test_that("type = \"full\" gives a clear error on the RTMB back end", {
    old <- glmmTMB::useRTMB()
    on.exit(glmmTMB::useRTMB(old))
    glmmTMB::useRTMB(TRUE)
    m <- glmmTMB(count ~ mined + (1 | site), family = poisson,
                 data = Salamanders)
    expect_error(hatvalues(m, type = "full"), "not yet available")
})

test_that("hatvalues() and rstudent() leave the fitted object unchanged", {
    old <- glmmTMB::useRTMB()  ## (useRTMB(flag) returns the new setting)
    on.exit(glmmTMB::useRTMB(old))
    state_vars <- c("par", "last.par", "last.par.best", "value.best",
                    "parameters", "data", "type", "ADreport", "random")
    for (rtmb in c(FALSE, TRUE)) {
        glmmTMB::useRTMB(rtmb)
        m <- glmmTMB(count ~ mined + (1 | site), family = poisson,
                     data = Salamanders)
        out0 <- list(fitted = fitted(m), resid = residuals(m, "pearson"),
                     predict = predict(m, se.fit = TRUE), vcov = vcov(m),
                     ranef = ranef(m))
        types <- if (rtmb) "conditional" else c("conditional", "full")
        for (tp in types) {
            info <- paste("RTMB:", rtmb, "type:", tp)
            ## snapshot after the methods above, which update last.par;
            ## no objective evaluations between hatvalues() and the checks
            ## below, since they would repair last.par.best and hide damage
            state0 <- mget(state_vars, envir = m$obj$env)
            invisible(hatvalues(m, type = tp))
            invisible(rstudent(m))
            expect_identical(mget(state_vars, envir = m$obj$env), state0,
                             info = info)
            out <- list(fitted = fitted(m), resid = residuals(m, "pearson"),
                        predict = predict(m, se.fit = TRUE), vcov = vcov(m),
                        ranef = ranef(m))
            expect_equal(out, out0, info = info)
            expect_equal(as.numeric(m$obj$fn(m$fit$par)), m$fit$objective,
                         info = info)
        }
    }
})

test_that("hat values of mapped models equal those of the equivalent fits", {
    ## a fixed coefficient (cover = 0) and a tied pair (cover, DOP)
    fixed <- glmmTMB(count ~ mined + cover + (1 | site), family = poisson,
                     data = Salamanders,
                     map = list(beta = factor(c(1, 2, NA))),
                     start = list(beta = c(0, 0, 0)))
    fixed0 <- glmmTMB(count ~ mined + (1 | site), family = poisson,
                      data = Salamanders)
    tied <- glmmTMB(count ~ mined + cover + DOP + (1 | site), family = poisson,
                    data = Salamanders, map = list(beta = factor(c(1, 2, 3, 3))))
    tied0 <- glmmTMB(count ~ mined + I(cover + DOP) + (1 | site),
                     family = poisson, data = Salamanders)
    for (tp in c("full", "conditional")) {
        expect_equal(hatvalues(fixed, type = tp), hatvalues(fixed0, type = tp),
                     tolerance = 1e-6, info = tp)
        expect_equal(hatvalues(tied, type = tp), hatvalues(tied0, type = tp),
                     tolerance = 1e-6, info = tp)
    }
})

test_that("hat values of a model without random effects match lm", {
    fm0 <- glmmTMB(weight ~ Time, data = ChickWeight)
    h_lm <- unname(hatvalues(lm(weight ~ Time, data = ChickWeight)))
    for (tp in c("conditional", "full")) {
        expect_equal(hatvalues(fm0, type = tp), h_lm, tolerance = 1e-6,
                     info = tp)
    }
})

test_that("the diagonal of the hat matrix equals the diag = TRUE values", {
    data("sleepstudy", package = "lme4")
    m <- glmmTMB(Reaction ~ Days + (Days | Subject), data = sleepstudy)
    mp <- glmmTMB(count ~ mined + (1 | site), family = poisson,
                  data = Salamanders)
    for (mod in list(lmm = m, poisson = mp)) {
        for (tp in c("conditional", "full")) {
            H <- hatvalues(mod, type = tp, diag = FALSE)
            expect_equal(dim(H), rep(nobs(mod), 2))
            expect_equal(base::diag(as.matrix(H)),
                         hatvalues(mod, type = tp), tolerance = 1e-8,
                         info = tp)
        }
    }
})

## brute force: central difference of fitted(refit)[i] in y[i]; the
## conditional version refits with the covariance (and dispersion)
## parameters fixed at their estimates
brute_hat <- function(mod, data, resp, i, type, eps) {
    pl <- glmmTMB:::getParList(mod)
    fixed <- if (type == "conditional") {
        intersect(c("theta", "betadisp"),
                  names(pl)[lengths(pl) > 0 & names(pl) %in% names(mod$obj$env$par)])
    } else character(0)
    fitted_i <- function(delta) {
        d <- data
        d[[resp]][i] <- d[[resp]][i] + delta
        args <- list(start = pl[fixed],
                     map = lapply(pl[fixed], function(x) factor(rep(NA, length(x)))))
        if (length(fixed) == 0) args <- list()
        refit <- do.call(update, c(list(mod, data = d), args))
        fitted(refit)[i]
    }
    (fitted_i(eps) - fitted_i(-eps)) / (2 * eps)
}

test_that("hat values match brute-force refits", {
    skip_on_cran()
    data("sleepstudy", package = "lme4")
    m <- glmmTMB(Reaction ~ Days + (Days | Subject), data = sleepstudy)
    mp <- glmmTMB(count ~ mined + (1 | site), family = poisson,
                  data = Salamanders)
    cases <- list(lmm = list(m, sleepstudy, "Reaction"),
                  poisson = list(mp, Salamanders, "count"))
    for (nm in names(cases)) {
        cc <- cases[[nm]]
        y <- cc[[2]][[cc[[3]]]]
        ## positive responses (y - eps stays valid), eps relative to the
        ## response scale so the change in fitted values is well above the
        ## optimizer tolerance
        obs <- which(y > 0)[c(1, 20, 60)]
        eps <- 0.01 * sd(y)
        for (tp in c("conditional", "full")) {
            h <- hatvalues(cc[[1]], type = tp)[obs]
            hb <- vapply(obs, brute_hat, numeric(1), mod = cc[[1]],
                         data = cc[[2]], resp = cc[[3]], type = tp,
                         eps = eps)
            ## the GLMM conditional version is an approximation to
            ## re-estimating beta by the Laplace marginal likelihood
            tol <- if (nm == "poisson" && tp == "conditional") 1e-3 else 1e-4
            expect_equal(h, hb, tolerance = tol, info = paste(nm, tp))
        }
    }
})

test_that("rstudent matches glm, including na.exclude and zero weights", {
    set.seed(20261129)
    n <- 40
    dd <- data.frame(x = rnorm(n), size = sample(5:15, n, TRUE))
    dd$yg <- 1 + dd$x + rnorm(n)
    dd$yp <- rpois(n, exp(1 + 0.3 * dd$x))
    dd$yb <- rbinom(n, dd$size, plogis(0.2 + 0.5 * dd$x))
    cases <- list(gaussian = list(yg ~ x, gaussian()),
                  poisson = list(yp ~ x, poisson()),
                  binomial = list(cbind(yb, size - yb) ~ x, binomial()))
    for (nm in names(cases)) {
        cc <- cases[[nm]]
        expect_equal(rstudent(glmmTMB(cc[[1]], family = cc[[2]], data = dd)),
                     rstudent(glm(cc[[1]], family = cc[[2]], data = dd)),
                     tolerance = 1e-4, info = nm)
    }
    dd$yg[3] <- NA
    w <- rep(1, n); w[5] <- 0
    m <- glmmTMB(yg ~ x, data = dd, weights = w, na.action = na.exclude)
    g <- glm(yg ~ x, data = dd, weights = w, na.action = na.exclude)
    r <- rstudent(m)
    expect_length(r, n)
    expect_length(hatvalues(m), n)
    expect_true(is.na(r[3]) && is.na(hatvalues(m)[3]))
    expect_true(is.na(r[5]))
    ## glm drops zero-weight observations from rstudent()
    expect_equal(r[-c(3, 5)], rstudent(g)[names(r)[-c(3, 5)]],
                 tolerance = 1e-4)
})
