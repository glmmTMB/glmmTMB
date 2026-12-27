stopifnot(require("testthat"),
          require("glmmTMB"))

data(sleepstudy, cbpp, Pastes,
     package = "lme4")

## handy for interactive use
if (FALSE) {
    source("tests/testthat/setup_makeex.R")
}

if (getRversion() < "3.3.0") {
    sigma.default <- function (object, use.fallback = TRUE, ...)
        sqrt(deviance(object, ...)/(nobs(object, use.fallback = use.fallback) -
                                    length(coef(object))))
}

test_that("Fitted and residuals", {
    expect_equal(length(fitted(fm2)), nrow(sleepstudy))
    expect_equal(mean(fitted(fm2)), 298.507891, tolerance = 1e-6)
    expect_equal(mean(residuals(fm2)), 0, tolerance = 1e-4)
    ## Pearson and response are the same for a Gaussian model
    ## FIXME: still true after var -> sd shift?  why? scale by SD?
    expect_equal(residuals(fm2,type="response"),
                 residuals(fm2,type="pearson"))
    ## ... but not for Poisson or NB ...
    expect_false(mean(residuals(fm2P,type="response"))==
                 mean(residuals(fm2P,type="pearson")))
    expect_false(mean(residuals(fm2NB,type="response"))==
                 mean(residuals(fm2NB,type="pearson")))
    rr2 <- function(x) sum(residuals(x,type="pearson")^2)
    ## test Pearson resids for gaussian, Gamma vs. base-R versions
    ss <- as.data.frame(state.x77)
    expect_equal(rr2(glm(Murder~Population,ss,family=gaussian)),
          rr2(glmmTMB(Murder~Population,ss,family=gaussian)))
    expect_equal(rr2(glm(Murder~Population,ss,family=Gamma(link="log"))),
                 rr2(glmmTMB(Murder~scale(Population),ss,
                             family=Gamma(link="log"))),tol=1e-5)
    ## weights are incorporated in Pearson residuals
    ## GH 307
    tmbm4 <- glm(incidence/size ~ period,
             data = cbpp, family = binomial, weights = size)
    tmbm5 <- glmmTMB(incidence/size ~ period,
                     data = cbpp, family = binomial, weights = size)
    expect_equal(residuals(tmbm4,type="pearson"),
                 residuals(tmbm5,type="pearson"),tolerance=1e-6)
    ## two-column responses give vector of residuals GH 307
    tmbm6 <- glmmTMB(cbind(incidence,size-incidence) ~ period,
                     data = cbpp, family = binomial)
    glm6 <- glm(cbind(incidence,size-incidence) ~ period,
                     data = cbpp, family = binomial)
    expect_equal(residuals(tmbm4,type="pearson"),
                 residuals(tmbm6,type="pearson"), tolerance=1e-6)
    ## working residuals; compare with glm (GH #776)
    expect_equal(residuals(tmbm6, type  = "working"),
                 residuals(glm6, type = "working"), tolerance = 1e-6)

    ## predict handles na.exclude correctly
    ## GH 568
    b <- rnorm(332)
    mu <- exp(1.5 + .26*b)
    y <- sapply(mu, function(mu){rpois(1, lambda = mu)})
    napos <- 51
    b[napos] <- NA
    y.na <- y
    y.na[napos] <- NA
    mod.ex <- glmmTMB(y ~ b, family = "poisson", na.action = "na.exclude",
                      data = NULL)
    ## Get predictions/resids
    pr.ex <- predict(mod.ex, type = "response") # SEEMS to work fine
    expect_equal(which(is.na(pr.ex)),napos)
    rs.ex <- residuals(mod.ex, type = "response")
    expect_equal(unname(which(is.na(rs.ex))),napos)
    pr.rs.ex <- pr.ex + rs.ex
    expect_equal(unname(pr.rs.ex), y.na)

    ##
    m1 <- glmmTMB(count ~ cover, family = gaussian, dispformula = ~cover, data = Salamanders)
    expect_equal(mean(residuals(m1, type = "pearson")),
                 -5.14833310763953e-05, tolerance = 1e-6)
    expect_equal(residuals(m1, type = "pearson"),
                 residuals(m1)/predict(m1, type = "disp"))
})

test_that("Pop-level residuals", {
    r1 <- residuals(fm2, re.form  = NA)
    r2 <- model.response(model.frame(fm2)) - predict(fm2, re.form = NA)
    expect_equal(r1, r2)
})

test_that("Predict", {
    expect_equal(predict(fm2),predict(fm2,newdata=sleepstudy))
    pr2se <- predict(fm2, se.fit=TRUE)
    i <- sample(nrow(sleepstudy), 20)
    newdata <- sleepstudy[i, ]
    pr2sub <- predict(fm2, newdata=newdata, se.fit=TRUE)
    expect_equivalent(pr2se$fit, predict(fm2))
    expect_equivalent(pr2se$fit[i], pr2sub$fit)
    expect_equivalent(pr2se$se.fit[i], pr2sub$se.fit)
    expect_equal(unname( pr2se$   fit[1] ), 254.2208, tol=1e-4)
    expect_equal(unname( pr2se$se.fit[1] ), 12.94514, tol=1e-4)
    expect_equal(unname( pr2se$   fit[100] ), 457.9684, tol=1e-4)
    expect_equal(unname( pr2se$se.fit[100] ), 14.13943, tol=1e-4)

    ## predict without response in newdata
    expect_equal(predict(fm2),
                 predict(fm2,newdata=sleepstudy[,c("Days","Subject")]))

})


test_that("VarCorr", {
   vv <- VarCorr(fm2)
   vv2 <- vv$cond$Subject
   expect_equal(dim(vv2),c(2,2))
   expect_equal(unclass(outer(attr(vv2,"stddev"),
                      attr(vv2,"stddev"))*attr(vv2,"correlation")),
                unclass(vv2),check.attributes=FALSE)
   vvd <- VarCorr(fm2diag)
   expect_equal(vvd$cond$Subject[1,2],0) ## off-diagonal==0
})

test_that("drop1", {
      dd <- drop1(fm2,test="Chisq")
      expect_equal(dd$AIC,c(1763.94,1785.48),tol=1e-4)
})

test_that("anova", {
      aa <- anova(fm0,fm2)
      expect_equal(aa$AIC,c(1785.48,1763.94),tol=1e-4)
})

test_that("anova() names the models when 'ddf' is given, without a warning", {
    r0 <- glmmTMB(Reaction ~ 1 + (1 | Subject), sleepstudy, REML = TRUE)
    r1 <- glmmTMB(Reaction ~ Days + (1 | Subject), sleepstudy, REML = TRUE)
    r2 <- glmmTMB(Reaction ~ Days + I(Days^2) + (1 | Subject), sleepstudy, REML = TRUE)
    expect_no_warning(a <- anova(r0, r1, ddf = "kenward-roger"))
    expect_identical(rownames(a), c("r0", "r1"))
    ## 'ddf' before the models, and three models
    expect_no_warning(a <- anova(ddf = "satterthwaite", r0, r1, r2))
    expect_identical(rownames(a), c("r0", "r1", "r2"))
})


test_that("anova ML/REML checks", {
    skip_on_cran()
    ## FIXME: too slow?
    ## speed up/save so we don't need to skip on CRAN
    fmA1 <- glmmTMB(Reaction ~ Days + (Days | Subject), sleepstudy, REML = TRUE)
    suppressWarnings(fmA2 <- glmmTMB(Reaction ~ Days + diag(Days | Subject), sleepstudy, REML = TRUE))
    fmA3 <- glmmTMB(Reaction ~ 1 + (1 | Subject), sleepstudy, REML = TRUE)
    fmA4 <- glmmTMB(Reaction ~ Days + (1 | Subject), sleepstudy, REML = FALSE)
    fmA5 <- glmmTMB(Reaction ~ 1 + (1 | Subject), sleepstudy, REML = FALSE)

    dd <- data.frame(y=rnorm(100),a=rnorm(100), b=rnorm(100))
    fmA6 <- glmmTMB(y~a*b, data=dd, REML=TRUE)
    fmA7 <- glmmTMB(y~b*a, data=dd, REML=TRUE)

    ## ML, differing fixed effects
    expect_equal(class(anova(fmA4,fmA5)), c("anova", "data.frame"))
    ## REML, differing RE
    expect_equal(class(anova(fmA1,fmA2)), c("anova", "data.frame"))
    ## REML, FE in different order
    expect_equal(class(anova(fmA6,fmA7)), c("anova", "data.frame"))
    expect_false(identical(attr(terms(fmA6),"term.labels"),
                           attr(terms(fmA7),"term.labels")))
    ## REML, differing fixed
    expect_error(anova(fmA1,fmA3), "Can't compare REML fits with different")
    ## REML vs ML
    expect_error(anova(fmA1,fmA4), "Can't compare REML and ML")
})

test_that("terms", {
    ## test whether terms() are returned with predvars for doing
    ## model prediction etc. with complex bases
    dd <<- data.frame(x=1:10,y=1:10)
    require("splines")
    ## suppress convergence warnings(we know this is a trivial example)
    suppressWarnings(m <- glmmTMB(y~ns(x,3),dd))
    ## if predvars is not properly attached to term, this will
    ## fail as it tries to construct a 3-knot spline from a single point
    expect_equal(model.matrix(delete.response(terms(m)),data=data.frame(x=1)),
      structure(c(1, 0, 0, 0), dim = c(1L, 4L), dimnames = list("1",
    c("(Intercept)", "ns(x, 3)1", "ns(x, 3)2", "ns(x, 3)3")),
    assign = c(0L, 1L, 1L, 1L)))
})

test_that("terms back-compatibility", {
    f0 <- up2date(readRDS(system.file("test_data", "oldfit.rds",
                              package="glmmTMB",
                              mustWork=TRUE)))
    expect_true(!is.null(terms(f0)))
})

test_that("summary_print", {
    getVal <- function(x,tag="Dispersion") {
        cc <- capture.output(print(summary(x)))
        if (length(gg <- grep(tag,cc,value=TRUE))==0) return(NULL)
        cval <- sub("^.*: ","",gg) ## get value after colon ...
        return(as.numeric(cval))
    }
    ## no dispersion printed for Gaussian or disp==1 families
    expect_equal(getVal(fm2),654.9,tolerance=1e-2)
    expect_equal(getVal(fm2P),NULL)
    expect_equal(getVal(fm2G),0.00654,tolerance=1e-2)
    expect_equal(getVal(fm2NB,"Dispersion"),286,tolerance=1e-2)
})

test_that("sigma", {
    s1 <<- sigma(lm(Reaction~Days,sleepstudy))
    s2 <<- sigma(glm(Reaction~Days,sleepstudy,family=Gamma(link="log")))
    s3 <<- MASS::glm.nb(round(Reaction)~Days,sleepstudy)
    ## remove bias-correction
    expect_equal(sigma(fm3),s1*(1-1/nobs(fm3)),tolerance=1e-3)
    expect_equal(sigma(fm3G),s2,tolerance=5e-3)
    expect_equal(s3$theta,sigma(fm3NB),tolerance=1e-4)
})

test_that("confint", {
    ci <- confint(fm2, 1:2, estimate=FALSE)
    expect_equal(ci,
        structure(c(238.406083254105, 7.52295734348693,
                    264.404107485727, 13.4116167530013),
                  dim = c(2L, 2L),
                  dimnames = list(c("(Intercept)", "Days"),
                                   c("2.5 %", "97.5 %"))),
        ## answers changed with var -> SD shift, increased tolerance
        ##  rather than substituting new values
        tolerance=1e-3)
    ciw <- confint(fm2, 1:2, method="Wald", estimate=FALSE)
    expect_warning(confint(fm2,type="junk"),
                   "extra arguments ignored")
    ## Gamma test Std.Dev and sigma
    ci.2G <- confint(fm2G, full=TRUE, estimate=FALSE)
    ci.2G.expect <-
structure(c(5.48101734463302, 0.0247781469514953, 0.0720456818212051, 
0.0676097041346203, 0.011594983924248, -0.518916569196735, 5.58401849103819, 
0.0429217639953163, 0.0907365112688002, 0.150456372085535, 0.0264376535893084, 
0.481694558546289), dim = c(6L, 2L), dimnames = list(c("cond.(Intercept)", 
"cond.Days", "sigma", "cond.Std.Dev.(Intercept)|Subject", "cond.Std.Dev.Days|Subject", 
"cond.Cor.Days.(Intercept)|Subject"), c("2.5 %", "97.5 %")))
    
    expect_equal(ci.2G, ci.2G.expect, tolerance=1e-6)
    ## nbinom2 test Std.Dev and sigma
    ci.2NB <- confint(fm2NB, full=TRUE, estimate=FALSE)
    ci.2NB.expect <-
structure(c(5.48098713179567, 0.0248163864044954, 183.810584890723, 
0.0661772532477245, 0.0113436358430644, -0.520883898564637, 5.58422550744882, 
0.0428993234541745, 444.735666513929, 0.150917865012838, 0.0263549887724962, 
0.502211643318002), dim = c(6L, 2L), dimnames = list(c("cond.(Intercept)", 
"cond.Days", "sigma", "cond.Std.Dev.(Intercept)|Subject", "cond.Std.Dev.Days|Subject", 
"cond.Cor.Days.(Intercept)|Subject"), c("2.5 %", "97.5 %")))
    expect_equal(ci.2NB, ci.2NB.expect, tolerance=1e-6)
    ## profile CI
    ## ... no RE
    ci.prof0 <- confint(fm_noRE, full=TRUE, method="profile", npts=3)
    expect_equal(ci.prof0,
                 structure(c(238.216039176535, 7.99674863649355, 3.758897,
                             264.368471102549, 12.8955469713508, 3.966739),
                           dim = 3:2, dimnames = list(c("(Intercept)", "Days", "disp~(Intercept)"),
                                                        c("2.5 %", "97.5 %"))),
                 tolerance=1e-4)

    ci.prof <- confint(fm2,parm=1,method="profile", npts=3)
    expect_equal(ci.prof,
                 structure(c(237.27249, 265.13383),
                           dim = 1:2, dimnames = list(
                                "(Intercept)", c("2.5 %", "97.5 %"))),
                 tolerance=1e-6)
    ## uniroot CI
    ci.uni <- confint(fm2,parm=1,method="uniroot")
    expect_equal(ci.uni,
                 structure(c(237.68071,265.12949,251.4050979),
                        dim = c(1L, 3L),
                        dimnames = list("(Intercept)", c("2.5 %", "97.5 %", "Estimate"))),
                 ## values changed slightly with var -> SD param shift for Gaussian; loosened tolerance
                 tolerance=1e-3)
    ## check against 'raw' tmbroot
    tmbr <- TMB::tmbroot(fm2$obj,name=1)
    expect_equal(ci.uni[1:2],unname(c(tmbr)))

    ## GH #438
    cc <- confint(fm4)
    expect_equal(dim(cc),c(5,3))
    expect_equal(rownames(cc),
                 c("(Intercept)", "Illiteracy", "Population", "Area", "`HS Grad`"))

})

test_that("confint with theta/beta", {
    set.seed(101)
    n <- 1e2
    bd <- data.frame(
        year=factor(sample(2002:2018, size=n, replace=TRUE)),
        class=factor(sample(1:20, size=n, replace=TRUE)),
        x1 = rnorm(n),
        x2 = rnorm(n),
        x3 = factor(sample(c("low","reg","high"), size=n, replace=TRUE),
                    levels=c("low","reg","high")),
        count = rnbinom(n, mu = 3, size=1))

    m1 <- glmmTMB(count~x1+x2+x3+(1|year/class),
                  data = bd, zi = ~x2+x3+(1|year/class), family = truncated_nbinom2,
                  )
    expect_equal(rownames(confint(m1, "beta_")),
                 c("cond.(Intercept)", "cond.x1", "cond.x2", "cond.x3reg", "cond.x3high",
                   "zi.(Intercept)", "zi.x2", "zi.x3reg", "zi.x3high"))

    expect_equal(rownames(confint(m1, "theta_")),
                 c("cond.Std.Dev.(Intercept)|class:year", "cond.Std.Dev.(Intercept)|year", 
                   "zi.Std.Dev.(Intercept)|class:year", "zi.Std.Dev.(Intercept)|year"))


})

test_that("confint with multiple REs", {
    if (requireNamespace("lme4")) {
        dd <- expand.grid(r = 1:10, a = factor(1:2), b = factor(1:3),
                          f = factor(1:5), g = factor(1:6))
        dd$y <- simulate(
            seed = 101,
            ~ 1 + (a|f) + (b|g),
            newdata = dd,
            newparams = list(beta = 1,
                             theta = rep(1,9),
                             sigma = 1),
            family = gaussian)[[1]]
        res <- glmmTMB(y~ 1 + (a+0|f) + (b+0|g), data = dd)
        cc <- confint(res)
        expect_identical(rownames(cc),
                         c("(Intercept)", "Std.Dev.a1|f", "Std.Dev.a2|f", "Cor.a2.a1|f", 
                           "Std.Dev.b1|g", "Std.Dev.b2|g", "Std.Dev.b3|g", "Cor.b2.b1|g", 
                           "Cor.b3.b1|g", "Cor.b3.b2|g"))
    }
})

test_that("confint with mapped parameters", {
    data(randu)
    randu$A <- factor(rep(c(1,2), 200))
    randu$B <- factor(rep(c(1,2,3,4), 100))

    test0 <- glmmTMB(y ~ x + z + (0 +x|A) + (1|B), family="gaussian", data=randu)
    test1 <- update(test0,
                    start = list(theta = c(0,log(1e3))),
                    map = list(theta = factor(c(1,NA))))
    test2 <- update(test0,
                    start = list(beta = c(1,0,0)),
                    map = list(beta = factor(c(1,NA,2))))
    ## getParms() not exported ...
    ## expect_equal(getParms("beta_", test2), 1:2)
    ## expect_equal(getParms("beta_", test2, include_mapped = TRUE), 1:3)
    v1 <- vcov(test2, include_nonest = TRUE)
    expect_equal(dim(v1$cond), c(3,3))
    expect_true(all(is.na(v1$cond["x",] )))
    c1 <- confint(test2, parm = "beta_", include_nonest = TRUE)
    expect_equal(nrow(c1), 3)
    expect_equal(unname(unlist(c1["x",])), c(NA_real_, NA_real_, 0))


    ## getParms("theta_", test2) ## 4:5
    ## getParms("theta_", test2, include_mapped = TRUE) ## 5:6

    ## uniroot rows are the estimated parameters: labels must skip the
    ## mapped one rather than shift (the x row used to carry z's interval)
    cu <- confint(test2, parm = "beta_", method = "uniroot")
    expect_equal(rownames(cu), c("(Intercept)", "z"))
    expect_equal(cu[, "Estimate"], fixef(test2)$cond[c("(Intercept)", "z")])

    c3 <- confint(test2)
    expect_equal(nrow(c3), 4)
    expect_equal(rownames(c3),
                 c("(Intercept)", "z", "Std.Dev.x|A", "Std.Dev.(Intercept)|B"))
    c4 <- confint(test2, include_nonest = TRUE)
    expect_equal(confint(test2, include_nonest = TRUE, parm = "theta_"),
                 confint(test2, parm = "theta_"))
    c5 <- confint(test2, parm = "sigma")

    ## expect_equal(getParms("theta_", test1), 5L)
    ## expect_equal(getParms("theta_", test1, include_mapped = TRUE), 5:6)
    v2 <- vcov(test1, include_nonest = TRUE, full = TRUE)
    expect_equal(dim(v2), c(6,6))
    expect_true(all(is.na(v2["theta_1|B.1",])))

    c6 <- confint(test1, include_nonest = TRUE)
    expect_equal(rownames(c6),
                 c("(Intercept)", "x", "z", "Std.Dev.x|A", "Std.Dev.(Intercept)|B"))
    c7 <- confint(test1, parm = "theta_")
    expect_equal(rownames(c7), "Std.Dev.x|A")
    c8 <- confint(test1, parm = "theta_", include_nonest = TRUE)
    expect_equal(rownames(c8), c("Std.Dev.x|A", "Std.Dev.(Intercept)|B"))
    expect_equal(unname(c8["Std.Dev.(Intercept)|B", 1:2]), rep(NA_real_, 2))
})


test_that("profile", {
    p1_th <- profile(fm1, parm="theta_", npts=4)
    expect_true(all(p1_th$.par=="theta_1|Subject.1"))
    p1_b <- profile(fm1,parm="beta_",npts=4)
    expect_equal(unique(as.character(p1_b$.par)),
                 c("(Intercept)","Days"))
})

test_that("profile (no RE)", {
    p0_th <- profile(fm_noRE,npts=4)
    ## graphical check, looks fine
    ## library(ggplot2)
    ## ggplot(p0_th, aes(.focal, value)) + geom_point() + geom_line() +
    ## facet_wrap(~.par, scale = "free")
    expect_equal(dim(p0_th),c(43, 3))
})

test_that("vcov", {
    expect_equal(dim(vcov(fm2)[[1]]),c(2,2))
    expect_equal(dim(vcov(fm2,full=TRUE)),c(6,6))
    expect_equal(rownames(vcov(fm2,full=TRUE)),
           structure(c("(Intercept)", "Days", "disp~(Intercept)",
                       "theta_Days|Subject.1", "theta_Days|Subject.2",
                       "theta_Days|Subject.3"),
          names = c("cond1", "cond2", "disp", "theta1", "theta2", "theta3")))
    ## vcov doesn't include dispersion for non-dispersion families ...
    expect_equal(dim(vcov(fm2P,full=TRUE)),c(5,5))
    ## oops, dot_check() disabled in vcov.glmmTMB ...
    ## expect_error(vcov(fm2,x="junk"),"unknown arguments")
})


test_that("simulate with re.form = NA", {
    s1 <- simulate(fm_diag2, seed = 101)
    ## s1_pop <- simulate(fm_diag2, seed = 101, re.form = NA)
    s1_lmer <- simulate(fm_diag2_lmer, seed = 101)
    ## s1_lmer_pop <- simulate(fm_diag2_lmer, seed = 101, re.form = NA)
})

test_that("formula", {
    expect_equal(formula(fm2),Reaction ~ Days + (Days | Subject))
    expect_equal(formula(fm2, fixed.only=TRUE),Reaction ~ Days)
    expect_equal(formula(fm2, component="disp"), ~1)
    expect_equal(formula(fm2, component="disp", fixed.only=TRUE), ~1)
    expect_equal(formula(fm2, component="zi"), ~0)
    expect_equal(formula(fm2, component="zi", fixed.only=TRUE), ~0)
})

test_that("residuals from binomial factor responses", {
    expect_equal(residuals(fm2Bf),residuals(fm2Bn))
})

mkstr <- function(dd) {
    ff <- which(vapply(dd,is.factor,logical(1)))
    for (i in ff) {
        dd[[i]] <- as.character(dd[[i]])
    }
    return(dd)
}
rr <- function(txt) {
    read.table(header=TRUE,stringsAsFactors=FALSE,text=txt,
               colClasses=rep(c("character","numeric"),c(5,2)))
}

test_that("as.data.frame(ranef(.)) works",
  {
      expect_equal(
          mkstr(as.data.frame(ranef(fm3ZIP))[c("cond.1","cond.19","zi.1"),]),
          rr(
"        component  grpvar        term grp       condval      condsd
cond.1       cond Subject (Intercept) 308  1.066599e-02 0.040430751
cond.19      cond Subject        Days 308  2.752424e-02 0.007036958
zi.1           zi Subject (Intercept) 308 -2.850238e-07 0.127106817
"),
tolerance=1e-5)
      expect_equal(
          mkstr(as.data.frame(ranef(fm2diag2))[c("cond.1","cond.19"),]),
          rr(
"        component  grpvar        term grp  condval    condsd
cond.1       cond Subject (Intercept) 308 1.854597 13.294388
cond.19      cond Subject        Days 308 9.236420  2.699692
"),
tolerance=1e-5)
  })

test_that("ranef(.) works with more than one grouping factor",
{
    expect_equal(sort(names(ranef(fmP)[["cond"]])), c("batch","sample"))
    expect_equal(dim(as.data.frame(ranef(fmP))), c(40,6))
})

test_that("coef(.) works", {
          cc <- coef(fm3ZIP)
          expect_equal(cc[["cond"]][[1]][1,],
                       structure(list(`(Intercept)` = 5.54291514202372,
                                      Days = 0.0613847280572168),
                                 row.names = "308", class = "data.frame"),
                       tolerance=1e-5)
          expect_equal(cc[["zi"]][[1]][1,,drop=FALSE],
                       structure(list(`(Intercept)` = -13.2478200379555), row.names = "308", class = "data.frame"),
                       tolerance=1e-5)
})

test_that("simplified coef(.) printing", {
    op <- options(digits=2)
    cc <- capture.output(print(coef(fm0)))
    expect_equal(cc[1:3],c("$Subject", "    Days (Intercept)", "308 20.6         249"))
    options(op)
})

## weird stuff here with environments, testing ...
test_that("various binomial response types work", {
  skip_on_cran()
    ## FIXME: test for factors, explicit cbind(.,.)
    ## do we need to define this within this scope?
    ddb <- data.frame(y=I(yb))
    ddb <- within(ddb, {
        w <- rowSums(yb)
        prop <- y[,1]/w
    })
    s1 <- simulate(f1b, 1, seed=1)
    f1 <- fixef(refit(f1b,s1[[1]]))
    s3 <- simulate(f3b, 1, seed=1)
    f3 <- fixef(refit(f3b,s3[[1]]))
    expect_equal(f1,f3)
    expect_error(refit(f4b,s3[[1]]),
                  "can't find response in data")
})

test_that("binomial response types work with data in external scope", {
    s1 <- simulate(f1b, 1, seed=1)
    f1 <- fixef(refit(f1b,s1[[1]]))
    s3 <- simulate(f3b, 1, seed=1)
    f3 <- fixef(refit(f3b,s3[[1]]))
    expect_equal(f1,f3)
})

test_that("refit works with missing values in the response", {
    set.seed(101)
    dNA <- data.frame(f = factor(rep(1:20, each = 5)), y = rnorm(100))
    dNA$y[c(3, 17, 50)] <- NA
    ## na.action is re-evaluated by refit(), so it can't be a loop variable
    mlist <- list(glmmTMB(y ~ 1 + (1|f), data = dNA, na.action = na.omit),
                  glmmTMB(y ~ 1 + (1|f), data = dNA, na.action = na.exclude))
    for (m in mlist) {
        s <- simulate(m, seed = 1)
        ## full-length response (NAs in the same rows) is the reference
        yfull <- rep(NA_real_, nrow(dNA))
        yfull[!is.na(dNA$y)] <- s[[1]]
        ref <- fixef(refit(m, yfull))$cond
        expect_equal(fixef(refit(m, s[[1]]))$cond, ref)
        expect_equal(fixef(refit(m, s))$cond, ref)
        expect_equal(nobs(refit(m, s[[1]])), nobs(m))
    }
    ## matrix (binomial) response
    dNAb <- transform(cbpp, nfail = size - incidence)
    dNAb$incidence[c(2, 9)] <- NA
    mb <- glmmTMB(cbind(incidence, nfail) ~ period + (1|herd),
                  family = binomial, data = dNAb)
    sb <- simulate(mb, seed = 1)
    expect_equal(nobs(refit(mb, sb[[1]])), nobs(mb))
    expect_equal(nobs(refit(mb, sb)), nobs(mb))
    ## subset can't be handled: informative error
    ms <- glmmTMB(y ~ 1 + (1|f), data = dNA, subset = f != "1")
    expect_error(refit(ms, simulate(ms)[[1]]), "fitted with 'subset'")
})

test_that("confint works for models with dispformula", {
    ## FIXME: should make this an example
    sim1 <- function(nfac=40, nt=100, facsd=0.1, tsd=0.15, mu=0, residsd=1) {
        dat <- expand.grid(fac=factor(letters[1:nfac]), t=1:nt)
        n <- nrow(dat)
        dat$REfac <- rnorm(nfac, sd=facsd)[dat$fac]
        dat$REt <- rnorm(nt, sd=tsd)[dat$t]
        dat$x <- rnorm(n, mean=mu, sd=residsd) + dat$REfac + dat$REt
        dat
    }
    set.seed(101)
    d1 <- sim1(mu=100, residsd=10)
    d2 <- sim1(mu=200, residsd=5)
    d1$sd <- "ten"
    d2$sd <- "five"
    dat <- rbind(d1, d2)
    m1 <- glmmTMB(x ~ sd + (1|t), dispformula=~sd, data=dat)
    ref_val <-
        structure(c(1.57425515082352, 0.654799732331337, 1.62861475468597, 
                    0.731675819905297, 1.60143495275475, 0.693237776118317), dim = 2:3,
                  dimnames = list(c("disp.(Intercept)", "disp.sdten"), c("2.5 %", "97.5 %", 
                                                                         "Estimate")))
    cc <- confint(m1)
    expect_equal(cc[grep("^disp",rownames(cc)),], ref_val, tolerance = 1e-6)
})

test_that("confint with theta_ for models with RE in dispformula", {
    m <- glmmTMB(mpg ~ hp,
                 dispformula = ~1 + (1|cyl), data = mtcars, family = gaussian)
    expect_equal(rownames(confint(m, parm = "theta_")), "disp.Std.Dev.(Intercept)|cyl")
})
         
simfun <- function(formula, family, data, beta=c(0,1)) {
    ss <- list(beta=beta)
    if (grepl("nbinom",family)) ss$betadisp <- 0
    suppressWarnings(m1 <- glmmTMB(formula,
                                   family=family,
                                   data=data,
                                   start=ss,
                                   control=glmmTMBControl(optCtrl=list(eval.max=0,iter.max=0))))
    return(m1)
}

ntab <- function(formula=y~x, family, data, seed=101) {
    set.seed(seed)
    m1 <- simfun(formula, family, data)
    return(table(exp(data$x),unlist(simulate(m1))))
}

pfun <- function(i,tab, dist="nbinom2", data, plot=TRUE) {
    n <- as.numeric(names(tab[i,]))
    s_tab <- tab[i,]/sum(tab[i,])
    if (plot) plot(n,s_tab)
    m <- exp(data$x)[i]
    argList <- switch(dist,
                      nbinom1=list(n, phi=1, mu=m),
                      nbinom2=list(n, size=1, mu=m),
                      poisson=list(n, lambda=m))
    expected <- do.call(paste0("dtruncated_",dist), argList)
    if (plot) lines(n,expected)
    return(list(n = n, obs = s_tab, exp = expected))
}

test_that("trunc nbinom simulation", {
    ## GH 572
    dd <- data.frame(f=factor(1:2),
                     y=rep(1,2))
    ## results for second element of sim, depending on family:
    simres <- c(truncated_nbinom2=1,truncated_nbinom1=2)
    for (f in paste0("truncated_nbinom",1:2)) {
        ## generate a model with two groups, one with a ridiculously low (log mean).
        ## don't allow the optimizer to actually do anything, so coefs will remain
        ## at their starting values
        m1 <- simfun(y~f, family=f, data=dd, beta=c(-40,39))
        expect_equal(fixef(m1)$cond, c(`(Intercept)` = -40, f2 = 39))
        res <- list("truncated_nbinom1" = c(1.44269504088896, 1.6344435754591),
                    "truncated_nbinom2" = c(1, 1 + exp(-1)))
        ## values were previously 0, exp(-1) regardless of nbinom1 vs nbinom2 (dispersion param == 1, start value)
        ## now that response predicts mean of *truncated* distribution, they differ
        expect_equal(fitted(m1), res[[f]], tolerance = 1e-5)
        ## should NOT get NaN (or zero) for the first group if hack/fix is working
        expect_equal(unname(unlist(simulate(m1,seed=101))),c(1,1))
    }

})

test_that("trunc nbinom sim 2", {
    set.seed(101)
    dd <- expand.grid(x=log(1:5),
                      rep=1:10000,
                      y=1)
    t1 <- ntab(family="truncated_nbinom1", data=dd)
    t2 <- ntab(family="truncated_nbinom2", data=dd)
    p1 <- pfun(1,tab=t1,dist="nbinom1",data=dd, plot=FALSE)
    p2 <- pfun(1,tab=t2,dist="nbinom2",data=dd, plot=FALSE)
    expect_equal(unname(p1$obs), p1$exp, tolerance = 0.01)
    expect_equal(unname(p2$obs), p2$exp, tolerance = 0.01)
    if (FALSE) {
        op <- par(ask=TRUE)
        for (i in 1:nrow(t1)) pfun(i,tab=t1,dist="nbinom1",data=dd)
        for (i in 1:nrow(t2)) pfun(i,tab=t2,dist="nbinom2",data=dd)
        par(op)
    }

})

test_that("trunc poisson simulation", {
    dd <- expand.grid(x=log(1:5),
                      rep=1:10000,
                      y=1)
    t3 <- ntab(family="truncated_poisson", data=dd)
    expect_equal(unname(t3[1,1:6]),
                 c(5829L, 2905L, 963L, 242L, 56L, 5L))
    ## explore
    if (FALSE) {
        op <- par(ask=TRUE)
        for (i in 1:nrow(t3)) pfun(i,tab=t3,dist="poisson",data=dd)
        par(op)
    }
})

test_that("de novo simulation", {
    dd <- data.frame(x = 1:10)
    expect_error(simulate_new(y ~ x), "should take a one-sided")
    ss <- simulate_new(~ x,
                 seed = 101,
                 family = gaussian,
                 newdata = dd,
                 newparams = list(beta = 1:2, betadisp = 0))
    expect_equal(head(ss[[1]], 2),
                      c(2.67396350948461, 5.55246185541914))
})

test_that("de novo simulation with binomial N>1", {
    dd <- data.frame(x = 1:10)
    ss <- simulate_new(~ x,
                 seed = 101,
                 family = binomial,
                 weights = rep(10, 10),
                 newdata = dd,
                 newparams = list(beta = c(-0.5, 0.1))
          )
    expect_equal(head(ss[[1]], 2),
                      c(3, 2))
})

test_that("de novo simulation error checking", {
    dd <- data.frame(x = 1:10)
    expect_warning(simulate_new(~ x,
                 seed = 101,
                 family = gaussian,
                 newdata = dd,
                 newparams = list(beta = 0)),
                 "length mismatch in component beta")
    expect_warning(simulate_new(~ x,
                 seed = 101,
                 family = gaussian,
                 newdata = dd,
                 newparams = list(beta = rep(0,2),
                                  junk = 1:3)),
                 "unmatched parameter names: junk")
})

test_that("good simulate_new response values for beta", {
    data("sleepstudy", package = "lme4")
    ss <- simulate_new(
        ~ Days + (Days | Subject),
        newdata = sleepstudy,
        newparams = list(beta = c(-1, 0.1),
                         theta = c(-1, -1, 0),
                         betadisp = 10),
        family = "beta_family",
        seed = 101)
    expect_equal(head(ss[[1]], 3),
                 c(0.246573218210702, 0.309824346705961, 0.367484246522732))
})

test_that("weighted residuals", {
    set.seed(101)
    data("cbpp", package = "lme4")
    wts <- sample(1:2, size = nrow(cbpp), replace = TRUE)
    ## Pearson tested above ...
    tmbm4 <- glm(incidence ~ period,
                 data = cbpp, family = poisson, weights = wts)
    tmbm5 <- glmmTMB(incidence ~ period,
                     data = cbpp, family = poisson, weights = wts)
    resid_types <- c("response", "pearson", "working", "deviance")
    for  (type in resid_types) {
        expect_equal(residuals(tmbm4, type = type),
                     residuals(tmbm5, type = type),
                     tolerance = 1e-6)
    }
})

test_that("ranef for rr() models", {
    set.seed(101)
    m1 <- glmmTMB(abund ~ Species + rr(Species + 0|id, d = 1),
                  data = spider_long)
    expect_equal(tolerance = 1e-6,
                 head(as.data.frame(ranef(m1)), 2),
                 structure(list(component = c("cond", "cond"), grpvar = c("id", "id"),
                                term = structure(c(1L, 1L),
      levels = c("SpeciesAlopacce",  "SpeciesAlopcune", "SpeciesAlopfabr", "SpeciesArctlute", "SpeciesArctperi", 
"SpeciesAuloalbi", "SpeciesPardlugu", "SpeciesPardmont", "SpeciesPardnigr", 
"SpeciesPardpull", "SpeciesTrocterr", "SpeciesZoraspin"), class = "factor"), 
    grp = structure(c(9L, 7L), levels = c("7", "5", "13", "4", 
    "14", "3", "2", "6", "1", "8", "16", "12", "15", "18", "17", 
    "19", "20", "25", "21", "11", "9", "10", "28", "26", "22", 
    "23", "24", "27"), class = "factor"), condval = c(-0.893053872609456, 
    -1.00956536260405), condsd = c(1.13999978200572, 1.29609467840739
                                   )), row.names = c("cond.1", "cond.2"), class = "data.frame"))
})

test_that("dunn-smyth residuals", {
    set.seed(101)
    expect_equal(head(residuals(fm2NB, type = "dunn-smyth")),
                 c(-0.359359541418763, -0.650271471641143,
                   -1.65874788276259,
                   0.534218575163113,
                   1.13173385534682, 2.37431279792035),
                 tolerance = 1e-6)
})

test_that("dunn-smyth residuals: genpois", {
    skip_on_cran()
    gendat <- data.frame(y = c(3, 4, 4, 4, 4, 3, 8, 3, 6, 6, 3, 4, 3, 5, 3, 5, 3, 4, 6, 4))
    ## suppress 'NA/NaN function evaluation' warning
    gen1 <- suppressWarnings(glmmTMB(y ~ 1, family = genpois(), data = gendat))
    set.seed(101)
    r <- residuals(gen1, type = "dunn-smyth")
    expval <- c(-0.906009006108806, -0.479848399593528, -0.0154146235395489, 
                -0.0503110241900817, -0.329732058354796, -0.960084498585361, 
                2.5598194451992, -0.9347004041502, 1.23329493149144, 1.18038569638241, 
                -0.580817982814981, -0.0172992567679372, -0.667961846344346, 
                0.813012253777083, -0.846954189255436, 0.556790605728778, -0.615246557122922, 
                -0.348016330406253, 1.09449326715913, -0.483776438180655)
    expect_equal(r, expval, tolerance = 1e-6)
})

test_that("dunn-smyth residuals: genpois for out-of-range dispersion", {

    gendat <- data.frame(y = c(11,10,9,10,9,8,11,7,9,9,9,8,11,10,11,9,10,7,13,9))
    gen1 <- glmmTMB(y ~ 1, family = genpois(), data = gendat)
    set.seed(101)
    expect_warning(r <- residuals(gen1, type = "dunn-smyth"),
                   "some genpois parameters out of range")
    expect_true(all(is.na(r)))
})

test_that("dunn-smyth residuals: genpois approximate normality", {
    ## approximate normality check on a larger simulated dataset
    set.seed(101)
    n <- 1000
    gp_dat <- data.frame(x = rnorm(n))
    gp_dat$y <- simulate_new(~ x, newdata = gp_dat,
                             newparams = list(beta = c(1, 1), betadisp = 1),
                             family = "genpois")[[1]]
    gp_mod <- glmmTMB(y ~ x, data = gp_dat, family = genpois())
    set.seed(7)
    r <- residuals(gp_mod, type = "dunn-smyth")
    expect_true(abs(mean(r)) < 0.1)
    expect_true(abs(sd(r) - 1) < 0.1)
})

test_that("dunn-smyth residuals: bell", {
    skip_on_cran()
    set.seed(42)
    n <- 1000
    bell_dat <- data.frame(x = rnorm(n))
    bell_dat$y <- simulate_new(~ x, newdata = bell_dat,
                               newparams = list(beta = c(1, 1)),
                               family = "bell")[[1]]
    bell_mod <- glmmTMB(y ~ x, data = bell_dat, family = bell())
    set.seed(7)
    r <- residuals(bell_mod, type = "dunn-smyth")
    expect_true(abs(mean(r)) < 0.1)
    expect_true(abs(sd(r) - 1) < 0.1)
})

test_that("dunn-smyth residuals: combinomial", {
    skip_on_cran()
    set.seed(42)
    n <- 1000; size <- 15
    cmb_dat <- data.frame(x = rnorm(n))
    p <- plogis(-0.2 + 0.4 * cmb_dat$x)
    ## sample from the CMB kernel (nu = 0.5, over-dispersed)
    cmb_dat$k <- vapply(p, function(pp) {
        logw <- 0.5 * lchoose(size, 0:size) + (0:size) * log(pp) +
            (size - 0:size) * log1p(-pp)
        sample(0:size, 1, prob = exp(logw - max(logw)))
    }, numeric(1))
    cmb_dat$nfail <- size - cmb_dat$k
    cmb_mod <- glmmTMB(cbind(k, nfail) ~ x, family = combinomial(),
                       data = cmb_dat)
    set.seed(7)
    r <- residuals(cmb_mod, type = "dunn-smyth")
    expect_true(all(is.finite(r)))
    expect_true(abs(mean(r)) < 0.1)
    expect_true(abs(sd(r) - 1) < 0.1)
    ## identity-link dispersion (allow_negative_nu) gives the same residuals,
    ## and predict(type = "disp") agrees with sigma() under both links
    cmb_mod2 <- glmmTMB(cbind(k, nfail) ~ x,
                        family = combinomial(allow_negative_nu = TRUE),
                        data = cmb_dat)
    expect_equal(predict(cmb_mod, type = "disp")[1], sigma(cmb_mod),
                 tolerance = 1e-8)
    expect_equal(predict(cmb_mod2, type = "disp")[1], sigma(cmb_mod2),
                 tolerance = 1e-8)
    set.seed(7)
    r2 <- residuals(cmb_mod2, type = "dunn-smyth")
    expect_equal(r, r2, tolerance = 1e-3)
})

test_that("pearson residuals: combinomial", {
    skip_on_cran()
    set.seed(101)
    n <- 500; size <- 12
    pdat <- data.frame(x = rnorm(n))
    pdat$k <- rbinom(n, size = size, prob = plogis(0.3 * pdat$x))
    pdat$nfail <- size - pdat$k
    cmb <- glmmTMB(cbind(k, nfail) ~ x, family = combinomial(), data = pdat)
    r_cmb <- unname(residuals(cmb, type = "pearson"))
    expect_true(all(is.finite(r_cmb)))
    expect_true(abs(sd(r_cmb) - 1) < 0.1)
    ## exact check against the PMF-derived variance at the fitted parameters
    mu_hat <- predict(cmb, type = "response")
    nu_hat <- sigma(cmb)
    v_pmf <- vapply(seq_len(n), function(i) {
        d <- dcombinom(0:size, size = size, mu = size * mu_hat[i], nu = nu_hat)
        sum((0:size)^2 * d) - sum((0:size) * d)^2
    }, numeric(1))
    r_manual <- (pdat$k/size - mu_hat)/sqrt(v_pmf/size) * sqrt(size)
    expect_equal(r_cmb, unname(r_manual), tolerance = 1e-6)
    ## data are binomial (nu-hat ~ 1), so combinomial and binomial Pearson
    ## residuals should agree closely
    bin <- glmmTMB(cbind(k, nfail) ~ x, family = binomial, data = pdat)
    r_bin <- unname(residuals(bin, type = "pearson"))
    expect_true(max(abs(r_cmb - r_bin)) < 0.2)
})

test_that("dunn-smyth residuals: binomial with n > 1 trials", {
    skip_on_cran()
    ## regression test: the number of trials from a two-column response
    ## must reach the binomial CDF (GH: size was fixed at 1)
    set.seed(42)
    n <- 1000
    bin_dat <- data.frame(x = rnorm(n))
    bin_dat$k <- rbinom(n, size = 15, prob = plogis(-0.2 + 0.4 * bin_dat$x))
    bin_dat$nfail <- 15 - bin_dat$k
    bin_mod <- glmmTMB(cbind(k, nfail) ~ x, family = binomial, data = bin_dat)
    set.seed(7)
    r <- residuals(bin_mod, type = "dunn-smyth")
    expect_true(abs(mean(r)) < 0.1)
    expect_true(abs(sd(r) - 1) < 0.1)
})

test_that("dunn-smyth residuals: zero-inflation", {
    skip_on_cran()
    ## GH #1390: the CDF of the zero-inflated distribution is needed
    set.seed(101)
    n <- 1000
    zi_dat <- data.frame(x = rnorm(n))
    not_zi <- rbinom(n, size = 1, prob = 0.6)
    mu <- exp(1 + 0.3 * zi_dat$x)
    zi_dat$y_pois <- not_zi * rpois(n, mu)
    zi_dat$y_nb <- not_zi * rnbinom(n, mu = mu, size = 2)
    zi_dat$k <- not_zi * rbinom(n, size = 10, prob = plogis(0.4 * zi_dat$x))

    m_pois <- glmmTMB(y_pois ~ x, ziformula = ~1, family = poisson, data = zi_dat)
    m_nb <- glmmTMB(y_nb ~ x, ziformula = ~1, family = nbinom2, data = zi_dat)
    m_bin <- glmmTMB(cbind(k, 10 - k) ~ x, ziformula = ~1, family = binomial,
                     data = zi_dat)

    ## P(Y <= y) computed by hand
    p <- predict(m_pois, type = "zprob")
    lambda <- predict(m_pois, type = "conditional")
    cdf <- function(y) ifelse(y < 0, 0, p + (1 - p) * ppois(y, lambda))
    set.seed(7)
    u <- runif(n, cdf(zi_dat$y_pois - 1), cdf(zi_dat$y_pois))
    set.seed(7)
    expect_equal(residuals(m_pois, type = "dunn-smyth"), qnorm(u))

    for (m in list(m_pois, m_nb, m_bin)) {
        set.seed(7)
        r <- residuals(m, type = "dunn-smyth")
        expect_true(abs(mean(r)) < 0.1)
        expect_true(abs(sd(r) - 1) < 0.1)
    }
})

test_that("profiling with mapped parameters", {
    data("sleepstudy", package = "lme4")
    m1 <- glmmTMB(Reaction ~ Days,
                  data = sleepstudy,
                  family = gaussian,
                  map = list(beta = factor(c(NA, 1))),
                  start = list(beta = c(250, 0)))

    pp <- profile(m1)                         
    expect_equal(dim(pp), c(50, 3))
})

test_that("vcov(full=TRUE) with non-NA mapped parameters", {
    ## GH 1120
    M0 <- suppressWarnings(
        glmmTMB(
            Reaction ~ Days + cs(0 + factor(Days) | Subject), dispformula = ~ 0, 
            data = sleepstudy, REML = TRUE)
    )
    M0_map <- suppressWarnings(
        update(M0,
               map = list(theta = factor(c(rep(1, 10), 2))))
    )
    v0 <- vcov(M0, full = TRUE)
    v1 <- vcov(M0_map, full = TRUE)
    expect_identical(dim(v0), dim(v1))
    expect_true(!any(is.na(v0)))
    ## the ten SDs tied via 'map' get identical rows, not NA
    expect_false(anyNA(v1))
    th <- grep("^theta", rownames(v1))[1:10]
    for (i in th[-1]) expect_equal(v1[i, ], v1[th[1], ])
})

# This test started also giving a warning on os "mac".
# test_that("bad inversion in vcov", {
#     skip_on_os(c("windows", "linux"))
#     d <- readRDS(system.file("test_data", "strengejacke_nasummary.rds",
#                              package = "glmmTMB"))
#     m <- glmmTMB(
#         QoL ~ time + age + x_tv_dm + x_tv_gm + z1_ti + z2_ti + (1 + time | ID) + (1 + x_tv_dm | ID),
#         data = d,
#         REML = TRUE
#     )
#     ## only fails on some platforms ... this is sufficient for now ... FIXME
#     if (getRversion() >= "4.3.0") {
#         expect_true(all(is.na(vcov(m)$cond)))
#     }
# })

test_that("handle empty betadisp in vcov", {
    m <- glmmTMB(count ~ DOP, dispformula = ~ DOP,
                 data = Salamanders,
                 family = poisson)
    expect_equal(lengths(fixef(m)),
                 c(cond = 2L, zi = 0L, disp = 0L))
    expect_equal(vcov(m)$disp,
                 matrix(NA_real_, dimnames = list("disp~", "disp~")))
    ## no 'disp' block to name when only estimated parameters are kept
    expect_equal(vcov(m, include_nonest = FALSE)$cond, vcov(m)$cond)
})

test_that("getGroups works as expected with a single group", {
    m <- glmmTMB(count ~ DOP + (1|sample), data = Salamanders, family = poisson)
    result <- getGroups(m)
    expected <- structure(
        factor(Salamanders$sample),
        group = "sample"
    )
    expect_identical(result, expected)
})

test_that("getGroups works with multiple groups", {
    m <- glmmTMB(count ~ DOP + (1|sample) + (1|mined), data = Salamanders, family = poisson)

    result1 <- getGroups(m)
    result2 <- getGroups(m, level = 2)
    
    expected1 <- structure(
        factor(Salamanders$sample),
        group = "sample"
    )
    expected2 <- structure(
        factor(Salamanders$mined),
        group = "mined"
    )

    expect_identical(result1, expected1)
    expect_identical(result2, expected2)
})

test_that("getGroups throws an error for a too large level", {
    m <- glmmTMB(count ~ DOP + (1|sample) + (1|mined), data = Salamanders, family = poisson)
    expect_error(getGroups(m, level = 3), "level cannot be greater")
})

test_that("bread works as expected", {
    m <- glmmTMB(count ~ DOP + (1|sample) + (1|mined), data = Salamanders, family = poisson)
    
    result <- bread(m)
    expected <- vcov(m)$cond
    expect_identical(result, expected)

    result_full <- bread(m, full = TRUE)
    expected_full <- vcov(m, full = TRUE)
    expect_equal(result_full, expected_full, check.attributes = FALSE)

    result_raw <- bread(m, rawnames = TRUE)
    expect_identical(rownames(result_raw), c("beta", "beta"))

    result_full_raw <- bread(m, full = TRUE, rawnames = TRUE)
    expect_identical(rownames(result_full_raw), c("beta", "beta", "theta", "theta"))
})

test_that("estfun works as expected", {
    m <- glmmTMB(count ~ DOP + (1|sample), data = Salamanders, family = poisson)

    result <- expect_silent(estfun(m))
    expected <- matrix(
        c(-1.785, -9.514, -3.778, 15.077, 22.661, 37.064, 21.783, -81.507),
        nrow = 4, ncol = 2,
        dimnames = list(
            c("1", "2", "3", "4"), 
            c("(Intercept)", "DOP")
        )
    )
    expect_equal(result, expected, tolerance = 1e-3)

    result_raw <- expect_silent(estfun(m, rawnames = TRUE))
    expect_equal(result, result_raw, check.attributes = FALSE)
    expect_identical(colnames(result_raw), c("beta", "beta"))

    result_full <- expect_silent(estfun(m, full = TRUE))
    expected_extra_col <- c(-0.579, 0.065, -0.496, 1.011)
    expected_full <- cbind(expected, expected_extra_col)
    colnames(expected_full)[3] <- "theta_1|sample.1"
    expect_equal(result_full, expected_full, tolerance = 1e-3)
})

test_that("estfun gives a warning for non-nested random effects", {
    m <- glmmTMB(count ~ DOP + (1|sample) + (1|mined), data = Salamanders, family = poisson)
    expect_warning(estfun(m), "please check whether the random effects are indeed nested")

    # With supplying a custom cluster vector it still gives the warning.
    cluster <- with(Salamanders, interaction(sample, mined))
    expect_warning(estfun(m, cluster = cluster), "please check whether the random effects are indeed nested")
})

test_that("estfun works for nested random effects", {
    set.seed(101)
    spcount <- rpois(
        n = 210, 
        lambda = rnorm(210, mean = rep(c(1.8, 2, 2.3), each = 70), sd = 0.4)
    )
    spdat <- data.frame(
        species = factor(rep(1:3, each = 70)),
        pop = factor(rep(c(1, 2, 11, 13, 21, 24), each = 35)),
        count = spcount
    )
    m <- glmmTMB(
        count ~ (1 |species/pop), 
        family = poisson,
        data=spdat
    ) 
    result <- expect_silent(estfun(m))
    expected <- matrix(
        c(6.342, -10.933, -5.121, -2.235, 9.88, 2.068), 
        nrow = 6, ncol = 1, 
        dimnames = list(c("1:1", "2:1", "11:2", "13:2", "21:3", "24:3"), "(Intercept)")
    )
    expect_equal(result, expected, tolerance = 1e-3)

    result_level2 <- expect_silent(estfun(m, cluster = getGroups(m, level = 2)))
    expected_level2 <- matrix(
        c(-4.592, -7.357, 11.948),
        nrow = 3, ncol = 1,
        dimnames = list(c("1", "2", "3"), "(Intercept)")
    )
    expect_equal(result_level2, expected_level2, tolerance = 1e-3)
})

test_that("meatHC works as expected (based on estfun)", {
    m <- glmmTMB(count ~ DOP + (1|sample), data = Salamanders, family = poisson)  
    result <- expect_silent(meatHC(m))
    expected <- matrix(
        c(335.28, -1704.23, -1704.23, 9005.2),
        nrow = 2, ncol = 2,
        dimnames = list(
            c("(Intercept)", "DOP"), 
            c("(Intercept)", "DOP")
        )
    )
    expect_equal(result, expected, tolerance = 1e-3)

    result2 <- expect_silent(meatHC(m, full = TRUE))
    expect_is(result2, "matrix")
    expect_identical(dim(result2), c(3L, 3L))
})

test_that("sandwich works as expected", {
    m <- glmmTMB(count ~ DOP + (1|site), data = Salamanders, family = poisson)
    
    result <- expect_silent(sandwich(m))
    expect_is(result, "matrix")
    expect_identical(dim(result), c(2L, 2L))
    expect_identical(rownames(result), c("(Intercept)", "DOP"))
    expect_identical(colnames(result), c("(Intercept)", "DOP"))

    result_raw <- expect_silent(sandwich(m, rawnames = TRUE))
    expect_equal(result_raw, result, check.attributes = FALSE)
    expect_identical(colnames(result_raw), c("beta", "beta"))
    
    result_full <- expect_silent(sandwich(m, full = TRUE))
    expect_is(result_full, "matrix")
    expect_identical(dim(result_full), c(3L, 3L))
    expect_identical(rownames(result_full), c("(Intercept)", "DOP", "theta_1|site.1"))
    expect_identical(colnames(result_full), c("(Intercept)", "DOP", "theta_1|site.1"))

    result_full_raw <- expect_silent(sandwich(m, full = TRUE, rawnames = TRUE))
    expect_equal(result_full_raw, result_full, check.attributes = FALSE)
    expect_identical(colnames(result_full_raw), c("beta", "beta", "theta"))
})

test_that("vcovHC works as expected", {
    m <- glmmTMB(count ~ DOP + (1|sample), data = Salamanders, family = poisson)
    
    result <- expect_silent(vcovHC(m))
    expected <- matrix(
        c(0.004208, -0.006926, -0.006926, 0.01176), 
        nrow = 2, ncol = 2,
        dimnames = list(
            c("(Intercept)", "DOP"), 
            c("(Intercept)", "DOP")
        )
    )
    expect_equal(result, expected, tolerance = 1e-3)

    result_full <- expect_silent(vcovHC(m, full = TRUE))
    expected_full <- matrix(
        c(0.004208, -0.006926, 0.018482, -0.006926, 0.01176, 
-0.03534, 0.018482, -0.03534, 0.153068),
        nrow = 3, ncol = 3,
        dimnames = list(
            c("(Intercept)", "DOP", "theta_1|sample.1"),
            c("(Intercept)", "DOP", "theta_1|sample.1")
        )
    )
    expect_equal(result_full, expected_full, tolerance = 1e-3)
})

test_that("vcovHC gives the same result as clubSandwich::vcovCR with CR0 for Gaussian model", {
    data(Orthodont, package = "nlme")
    m <- glmmTMB(distance ~ age + (1 | Subject), data = Orthodont)
    result <- expect_silent(vcovHC(m))
    # m_nlme <- nlme::lme(distance ~ age, random = ~ 1 | Subject, data = Orthodont, method = "ML")
    # clubSandwich::vcovCR(m_nlme, type = "CR0")
    expected <- matrix(
        c(0.578747142203931, -0.0451156454808717, -0.0451156454808717, 0.00488899049941574),
        nrow = 2, ncol = 2,
        dimnames = list(
            c("(Intercept)", "age"), 
            c("(Intercept)", "age")
        )
    )
    expect_equal(result, expected, tolerance = 1e-5)
})

test_that("vcovHC gives the same result as GLMMadaptive for a binomial model", {
    data("cbpp", package = "lme4")
    m <- glmmTMB(incidence/size ~ period + (1 | herd), weights = size, family=binomial, data = cbpp)
    result <- expect_silent(vcovHC(m, full = TRUE))
    # m_glmmadapt <- GLMMadaptive::mixed_model(
    #     fixed = cbind(incidence, size - incidence) ~ period,
    #     random = ~ 1 | herd,
    #     data = cbpp,
    #     family = binomial(link = "logit")
    # )
    # vcov(m_glmmadapt, sandwich = TRUE)
    expected <- matrix(
        c(0.0819566301253873, -0.0959871872360134, -0.0705793434980425, -0.0574313147519239, 0.00171777726409861, 
        -0.0959871872360134, 0.206662334096555, 0.173759701425569, 0.0563436296455722, 0.0100668788284029,
        -0.0705793434980425, 0.173759701425569, 0.263707940623115, 0.00823895476900997, 0.0169440575924404, 
        -0.0574313147519239, 0.0563436296455722, 0.00823895476900998, 0.131068427322698, -0.0162614031219817,
        0.00171777726409861, 0.0100668788284029, 0.0169440575924404, -0.0162614031219817, 0.028816056733942),
        nrow = 5, ncol = 5,
        dimnames = list(
            c("(Intercept)", "period2", "period3", "period4", "theta_1|herd.1"),
            c("(Intercept)", "period2", "period3", "period4", "theta_1|herd.1")
        )
    )
    expect_equal(result, expected, tolerance = 1e-3)
})

test_that("vcov can return sandwich estimator based results as expected", {
    m <- glmmTMB(count ~ DOP + (1|sample), data = Salamanders, family = poisson)
    
    result <- expect_silent(vcov(m, sandwich = TRUE))$cond
    expected <- sandwich(m)
    expect_equal(result, expected)  ## ? should be identical, but not on some platforms ...

    result_full <- expect_silent(vcov(m, full = TRUE, sandwich = TRUE))
    expected_full <- sandwich(m, full = TRUE)
    expect_equal(result_full, expected_full, check.attributes = FALSE)
})

test_that("summary can return sandwich estimator based results as expected", {
    m <- glmmTMB(count ~ DOP + (1|sample), data = Salamanders, family = poisson)
    
    result <- expect_silent(summary(m, sandwich = TRUE))
    expect_is(result, "summary.glmmTMB")
    expected_ses <- sqrt(diag(sandwich(m))) 
    result_ses <- result$coefficients$cond[, "Std. Error"]   
    expect_equal(result_ses, expected_ses, check.attributes = FALSE)
})

test_that("cl gets passed to confint/profile", {
  skip_on_cran()
  ## limit to 2 cores even though we're 'skipping on CRAN'
  ## could do more cores with chk <- Sys.getenv("_R_CHECK_LIMIT_CORES_", "")
  ##  https://stackoverflow.com/a/50571533/190277
  cl <- parallel::makeCluster(2)
  tt <- system.time(cc <- confint(fm_nest, method="profile", parallel="snow", cl=cl))
  expect_is(cc, "matrix")
  ## will fail if cluster was already closed
  expect_no_error(parallel::stopCluster(cl))
})

test_that("estfun doesn't change internal values inappropriately", {
    p1 <- head(predict(fm1))
    expect_no_error(estfun(fm1))
    expect_no_error(vcovHC(fm1))
    expect_identical(head(predict(fm1)), p1)
})

test_that("isGLMM", {
  expect_true(isGLMM(gm1))
  expect_false(isGLMM(fm1))
  fm0 <- update(fm_noRE, family = gaussian(link = "log"))
  expect_true(isGLMM(fm0))
})

test_that("residuals align weights with na.exclude (GH #1384)", {
    dd <- transform(cbpp, prop = incidence/size)
    dd$prop[c(3, 20)] <- NA
    f_ex <- glmmTMB(prop ~ period, family = binomial, weights = size,
                    data = dd, na.action = na.exclude)
    f_om <- update(f_ex, na.action = na.omit)
    for (type in c("pearson", "deviance")) {
        r_ex <- expect_silent(residuals(f_ex, type = type))
        expect_equal(length(r_ex), nrow(dd))
        expect_true(all(is.na(r_ex[c(3, 20)])))
        expect_equal(unname(r_ex[-c(3, 20)]),
                     unname(residuals(f_om, type = type)),
                     tolerance = 1e-6)
    }
})
