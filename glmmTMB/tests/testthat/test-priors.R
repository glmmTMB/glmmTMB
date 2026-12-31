stopifnot(require("testthat"),
          require("glmmTMB"))
## source("tests/testthat/setup_makeex.R")
cprior1 <- data.frame(prior = "normal(0, 3)",
                     class = "beta",
                     coef = "")

cprior2 <- data.frame(prior = "normal(0, 3)",
                     class = "beta",
                     coef = "period2")

cprior3 <- data.frame(prior = "normal(0, 3)",
                     class = "beta",
                     coef = 2)

cprior4 <- data.frame(prior = "gamma(1e8, 2)",
                     class = "ranef",
                     coef = "1|herd")

cprior5 <- data.frame(prior = "gamma(1e8, 2)",
                     class = "ranef_sd",
                     coef = "1|herd")

cprior6 <- data.frame(prior = "lkj(1)",
                     class = "ranef_cor",
                     coef = "1|herd")

gm0p1 <- update(gm0, priors = cprior1)
gm1p2 <- update(gm1, priors = cprior2)
gm1p3 <- update(gm1, priors = cprior3)

## try(update(gm1, priors = cprior4))

update(gm1, priors = cprior4)
update(gm1, priors = cprior5)

test_that("cor prior with no cor", {
    expect_warning(gm1p6 <- update(gm1, priors = cprior6))
    expect_equal(logLik(gm1p6), logLik(gm1))
})

get_prior_info <- function(fit) {
    pp <- fit$obj$env$data
    pvars <- grep("^prior", ls(pp), value = TRUE)
    mget(pvars, list2env(pp))
}

test_that("basic prior info", {
    expect_equal(get_prior_info(gm0p1),
                 list(prior_distrib = 0, prior_elend = 0, prior_elstart = 1,
                      prior_npar = 2,
                      prior_params = c(0, 3), prior_whichpar = 0))
})

test_that("prior printing", {
    cc <- capture.output(print(gm0p1))
    expect_equal(tail(cc[nzchar(cc)], 1), "Priors: fixef ~ normal(0, 3) ")
})

test_that("summary prior printing", {
    cc <- capture.output(print(summary(gm0p1)))
    expect_equal(trimws(tail(cc, 2)), c("Priors:", "fixef ~ normal(0, 3)"))
})

test_that("regularization example", {
    ## example from GH849
    set.seed(101)
    dd <- data.frame(d = ordered(rep(1:5, each = 10)))
    dd$resp <- ifelse(dd$d=="1", 0, rbinom(50, size = 1, prob = 0.5))
    m1 <- glmmTMB(resp ~ d, data = dd, family = binomial, prior = data.frame(prior = "normal(0,3)", class = "beta"))
    expect_equal(fixef(m1)$cond,
                 c(`(Intercept)` = -0.810093355244853, d.L = 1.42455679456297, 
                   d.Q = -2.48401389043977, d.C = 1.32524038308365, `d^4` = -0.231093396093939),
                 tolerance = 1e-5)
})

test_that("check for correct number of prior parameters", {
    priors3 <- data.frame(
        prior = "t(1,1)",
        class = "fixef"
    )
    expect_error(m3 <- glmmTMB(count ~ mined + (1 | site),
                  zi = ~mined,
                  family = poisson, data = Salamanders,
                  priors = priors3),
                 "was expecting")
})

test_that("print specific coefs for priors", {
    priors4 <- data.frame(
        prior = c("normal(0,2)", "t(1,1,10)"),
        class = c("fixef", "fixef"),
        coef = c("minedno", "DOP")
    )
    m4 <- glmmTMB(count ~ mined + DOP + (1 | site),
                  zi = ~mined,
                  family = poisson,
                  priors = priors4,
                  data = Salamanders
                  )
    cc <- capture.output(summary(m4))
    expect_true(any(grepl("fixef(minedno)", cc, fixed = TRUE)))
    expect_true(any(grepl("fixef(DOP)", cc, fixed = TRUE)))
})

test_that("print.priors_glmmTMB works without coef column #1014", {
  gdat <- readRDS(system.file("vignette_data", "gophertortoise.rds", package = "glmmTMB"))
  gmod_glmmTMB <- glmmTMB(
    shells ~ prev + offset(log(Area)) + factor(year) + (1 | Site),
    family = poisson,
    data = gdat
  )
  gprior <- data.frame(
    prior = "gamma(1e8, 2.5)",
    class = "ranef"
  )
  gmod_glmmTMB_p <- update(gmod_glmmTMB, priors = gprior)
  x <- summary(gmod_glmmTMB_p)
  out <- capture.output(print(x$priors))
  expect_identical(trimws(out), "ranef ~ gamma(1e+08, 2.5)")
  expect_no_error(capture.output(print(x)))
})

test_that("prior specs", {
    skip_on_cran()
    m2 <- glmmTMB(count ~ spp + mined + (1 | site),
                  zi = ~ spp + mined,
                  family = nbinom2, data = Salamanders
                  )
    prior6 <- data.frame(
        prior = c("normal(250,3)", "t(0,3,3)", "t(0,3,3)", "gamma(10,1)"),
        class = c("fixef", "fixef", "fixef_zi", "ranef_sd"),
        coef = c(1, 2, 1, 1)
    )
    g6p <- suppressWarnings(update(m2, prior = prior6)) ## NPD
    expect_equal(fixef(g6p)$cond[[1]], 248.6945, tolerance = 1e-5)
    
    prior7 <- data.frame(
        prior = c("normal(250,3)", "t(0,3,3)", "t(0,3,3)", "gamma(10,1)"),
        class = c("fixef", "fixef", "fixef_zi", "ranef_sd"),
        coef = c("(Intercept)", "minedno", "minedno", "(Intercept)")
    )
    expect_error(update(m2, prior = prior7), "can't match")

    prior8 <- prior7
    prior8$coef[4] <- "site"
    suppressWarnings(g8p <- update(m2, prior = prior8))

    prior8$coef[4] <- "1|site"
    suppressWarnings(g9p <- update(m2, prior = prior8))

    expect_equal(getME(g8p, "theta"), getME(g9p, "theta"))
})

## from GH#1146

rankdeficientdata <- data.frame(
  group = rep(c('g1', 'g2', 'g3'), c(10, 20, 10)),
  year = rep(c('y1', 'y2'), each = 20)
)
rankdeficientdata$y <- simulate_new(~group*year,
                  seed = 101,
                  newdata = rankdeficientdata,
                  newparams = list(beta=c(10,2,4,1), betadisp = log(3)))[[1]]

test_that("dropping priors for rank-def X matrix", {
  expect_message(m <- glmmTMB(y ~ group * year, data = rankdeficientdata,
                              priors = data.frame(prior = c('normal(0, 0.01)'), class = c('fixef'))),
                 "dropping columns")
  expect_true(all(fixef(m)$cond[2:4] < 0.01))
})

test_that("prior on ranef for multiple components works (GH #1263)", {
  prior <- data.frame(prior = "gamma(1, 2.5)", class = "ranef")
  m1 <- glmmTMB(count ~ mined + (1|site),
                zi=~(1|site),
                family=poisson, data=Salamanders,
                prior = prior)
  sprior <- data.frame(prior = "gamma(1, 2.5)", class = "ranef")
  class(sprior) <- c("glmmTMB_prior", "data.frame")
  expect_equal(summary(m1)$priors, sprior)
})


test_that("blanket ranef_sd/ranef_cor priors select only SD/correlation elements", {
    ss2 <- transform(sleepstudy, g2 = factor(rep(1:10, length.out = nrow(sleepstudy))))
    ## theta: Subject (log-SD x 2, cor x 1), then g2 (log-SD x 1)
    prior_els <- function(pr, form = Reaction ~ Days + (Days | Subject) + (1 | g2)) {
        dd <- glmmTMB(form, data = ss2, priors = pr, doFit = FALSE)$data.tmb
        cbind(start = dd$prior_elstart, end = dd$prior_elend)
    }
    ## C++ (0-based) element indices
    expect_equal(prior_els(data.frame(prior = "gamma(1e8, 2)", class = "ranef_sd")),
                 cbind(start = c(0, 3), end = c(1, 3)))
    expect_equal(prior_els(data.frame(prior = "lkj(1)", class = "ranef_cor", coef = "")),
                 cbind(start = 2, end = 2))
    ## named priors on a later term start at that term's first element
    expect_equal(prior_els(data.frame(prior = "normal(0, 5)", class = "ranef", coef = "g2")),
                 cbind(start = 3, end = 3))
    expect_equal(prior_els(data.frame(prior = "gamma(1e8, 2)", class = "ranef_sd", coef = "g2")),
                 cbind(start = 3, end = 3))
    ## without a suffix, a blanket prior still covers all of theta
    expect_equal(prior_els(data.frame(prior = "normal(0, 5)", class = "ranef")),
                 cbind(start = 0, end = 3))
    ## a correlation prior with no correlation parameters anywhere is an error
    expect_error(prior_els(data.frame(prior = "lkj(1)", class = "ranef_cor"),
                           form = Reaction ~ Days + (1 | Subject)),
                 "no random-effects terms.*correlation")
})

test_that("ranef_zi_sd/ranef_zi_cor priors apply to the zi component (GH #1386)", {
    ## thetazi: site (log-SD x 2, cor x 1), spp (log-SD x 1),
    ##          spp (log-SD x 2, cor x 1)
    zform <- ~ (DOY | site) + (1 | spp) + (DOP | spp)
    get_obj <- function(pr, form = count ~ mined + (1 | site), zi = zform) {
        fitTMB(glmmTMB(form, ziformula = zi, family = poisson,
                       data = Salamanders, priors = pr, doFit = FALSE),
               doOptim = FALSE)
    }
    thetazi <- c(-0.4, 0.2, 0.7, 0.5, -0.1, 0.3, -1.1)
    theta <- -0.3
    obj0 <- get_obj(NULL)
    par <- obj0$par
    par[names(par) == "theta"] <- theta
    par[names(par) == "thetazi"] <- thetazi
    nll0 <- obj0$fn(par)

    ## priors don't depend on the random effects, so the log-prior is exactly
    ## the difference between the objective functions at the same parameters
    logprior <- function(pr) c(nll0 - get_obj(pr)$fn(par))
    ## reference values: gamma(mean, shape) is on the SD scale;
    ## for a 2x2 correlation matrix, lkj(eta) is (1-rho^2)^(eta-1) (unnormalized)
    lgam <- function(logsd, mean, shape) {
        sum(dgamma(exp(logsd), shape = shape, scale = mean/shape, log = TRUE))
    }
    llkj <- function(th, eta) {
        rho <- th/sqrt(1 + th^2)
        sum((eta - 1)*log(1 - rho^2))
    }
    pri <- function(prior, class, coef = "") data.frame(prior, class, coef)

    sd_els <- c(1, 2, 4, 5, 6)
    cor_els <- c(3, 7)

    ## blank coef: all zi terms
    expect_equal(logprior(pri("gamma(2, 2.5)", "ranef_zi_sd")),
                 lgam(thetazi[sd_els], 2, 2.5))
    expect_equal(logprior(pri("lkj(3)", "ranef_zi_cor")),
                 llkj(thetazi[cor_els], 3))

    ## named coef: a single zi term
    expect_equal(logprior(pri("gamma(2, 2.5)", "ranef_zi_sd", "DOP | spp")),
                 lgam(thetazi[5:6], 2, 2.5))
    expect_equal(logprior(pri("lkj(3)", "ranef_zi_cor", "DOP | spp")),
                 llkj(thetazi[7], 3))

    ## different priors on both components, with expanded rows in between
    expect_equal(logprior(pri(c("gamma(2, 2.5)", "lkj(3)", "gamma(1, 4)"),
                              c("ranef_zi_sd", "ranef_zi_cor", "ranef_sd"))),
                 lgam(thetazi[sd_els], 2, 2.5) + llkj(thetazi[cor_els], 3) +
                 lgam(theta, 1, 4))

    ## correlation parameters in the conditional model only
    expect_error(get_obj(pri("lkj(3)", "ranef_zi_cor"),
                         form = count ~ mined + (DOY | site), zi = ~ (1 | site)),
                 "no random-effects terms in the zi model.*correlation")
})

test_that("fixef_disp priors with named and blank coef (GH #1372)", {
  data("sleepstudy", package = "lme4")
  f0 <- glmmTMB(Reaction ~ Days + (1 | Subject), data = sleepstudy)
  pri <- function(coef) {
    data.frame(prior = "normal(0,0.01)", class = "fixef_disp", coef = coef)
  }

  f_named <- update(f0, priors = pri("(Intercept)"))
  f_index <- update(f0, priors = pri("1"))
  expect_equal(fixef(f_named)$disp, fixef(f_index)$disp, tolerance = 1e-6)
  expect_equal(
    f_named$obj$env$data[c("prior_whichpar", "prior_elstart", "prior_elend")],
    list(prior_whichpar = 2L, prior_elstart = 0L, prior_elend = 0L)
  )

  f_disp <- glmmTMB(
    Reaction ~ Days + (1 | Subject),
    dispformula = ~Days,
    data = sleepstudy
  )
  f_disp_blank <- update(f_disp, priors = pri(""))
  f_disp_days <- update(f_disp, priors = pri("Days"))
  expect_equal(fixef(f_disp_blank)$disp, fixef(f_disp_days)$disp, tolerance = 1e-6)
  expect_lt(abs(fixef(f_disp_blank)$disp[["Days"]]), abs(fixef(f_disp)$disp[["Days"]]))
  expect_equal(
    f_disp_blank$obj$env$data[c("prior_whichpar", "prior_elstart", "prior_elend")],
    list(prior_whichpar = 2L, prior_elstart = 1L, prior_elend = 1L)
  )

  ## blank coef on a component with no fixed effects should error, not drop silently
  expect_error(
    update(f0, priors = data.frame(prior = "normal(0,1)", class = "fixef_zi", coef = "")),
    "no fixed-effect parameters"
  )

  ## sparseX conditional model matrix preserves fixed-effect names for priors
  f_sparse <- glmmTMB(
    Reaction ~ Days + (1 | Subject),
    data = sleepstudy,
    sparseX = c(cond = TRUE),
    priors = data.frame(prior = "normal(0,0.01)", class = "fixef", coef = "Days")
  )
  f_dense <- glmmTMB(
    Reaction ~ Days + (1 | Subject),
    data = sleepstudy,
    priors = data.frame(prior = "normal(0,0.01)", class = "fixef", coef = "Days")
  )
  expect_equal(fixef(f_sparse)$cond, fixef(f_dense)$cond, tolerance = 1e-5)
})


