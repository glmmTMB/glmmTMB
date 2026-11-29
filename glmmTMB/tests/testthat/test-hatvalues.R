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
    skip_if_not_installed("lme4")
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

test_that("hatvalues() leaves the fitted object usable", {
    old <- glmmTMB::useRTMB()  ## (useRTMB(flag) returns the new setting)
    on.exit(glmmTMB::useRTMB(old))
    for (rtmb in c(FALSE, TRUE)) {
        glmmTMB::useRTMB(rtmb)
        m <- glmmTMB(count ~ mined + (1 | site), family = poisson,
                     data = Salamanders)
        nll0 <- m$obj$fn(m$fit$par)
        pred0 <- predict(m)
        invisible(hatvalues(m, type = "conditional"))
        expect_equal(m$obj$fn(m$fit$par), nll0, info = paste("RTMB:", rtmb))
        expect_equal(predict(m), pred0, info = paste("RTMB:", rtmb))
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
