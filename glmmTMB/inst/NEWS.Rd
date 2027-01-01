\newcommand{\PR}{\Sexpr[results=rd]{tools:::Rd_expr_PR(#1)}}

\name{NEWS}
\title{glmmTMB News}
\encoding{UTF-8}

\section{CHANGES IN VERSION 1.1.15.9000}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item new covariance structure \code{cor} (unstructured correlation
      matrix with all variances fixed at 1), e.g. for repeated binary
      outcomes where only the correlations are identifiable
      (GH #1356, Staffan Betner)
      \item \code{ordinal()} now accepts the \code{"loglog"} and
      \code{"cauchit"} links, in addition to \code{"logit"},
      \code{"probit"} and \code{"cloglog"}; \code{ordinal::clm} offers
      all five. Fits agree with \code{ordinal::clm}, and for
      \code{"loglog"} also with \code{MASS::polr(method = "loglog")}.
      The probability modes of \code{emmeans()} work with both links
      \item \code{beta_family()} now accepts \code{link = "loglog"},
      where \eqn{\mu = \exp(-\exp(-\eta))}, also on the RTMB back end;
      \code{emmeans(., type = "response")} back-transforms through it.
      Base R's \code{binomial()} does not accept
      \code{link = "loglog"} (GH #1331)
    } % itemize
  } % new features
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Population-level prediction (\code{re.form = NA} or
      \code{~0}) now omits random effects by zeroing the corresponding
      rows of the random-effects design matrices, rather than by fixing
      the random effects at zero. This changes two sets of results: for
      models fitted with \code{REML = TRUE}, predictions and (especially)
      standard errors were previously wrong; and random effects in
      \code{ziformula} and \code{dispformula} are now omitted as well
      as those in the conditional model. This also affects functions that
      rely on such predictions, e.g. \code{residuals(., re.form = NA)}
      and \code{emmeans()} (GH #983; suggested by Pascal Kueng).
      Population-level prediction can now be slower, substantially so
      (about 5-fold in a benchmark) for models with smooth terms when
      \code{se.fit = TRUE}
      \item Population-level predictions now include smooth terms.
      Previously the penalized (wiggly) part of smooths in the
      conditional model was omitted. Values for smooths in
      \code{ziformula} and \code{dispformula} may also differ from
      earlier versions, which estimated them with the conditional-model
      random effects fixed at zero. Group-effect smooths
      (\code{bs = "re"} or \code{"fs"}) are included as well, with a
      warning
      \item With \code{re.form = NA} or \code{~0}, \code{predict()} now
      throws an error if \code{newdata} lacks a fixed-effect variable of
      the conditional model; previously it returned \code{NA}.
      The error message for variables missing from \code{newdata} now
      names them
      \item \code{predict(., type = "latent")} with \code{re.form = NA}
      or \code{~0} is now an error; previously it returned zeros
      \item When the covariance matrix of the fixed-effect parameters
      contains \code{NA}/\code{NaN} values (e.g. because a random-effects
      variance is estimated as nearly zero), \code{vcov()} and the
      methods that use it (\code{summary()}, Wald \code{confint()}, ...)
      now fall back to the covariance matrix conditional on the
      estimated covariance parameters, with a warning; previously the
      standard errors were \code{NaN}. The new argument
      \code{fixef_vcov_fallback} of \code{glmmTMBControl()} and
      \code{vcov()} turns off the warning (\code{"auto"}) or the
      fallback (\code{"none"}). Sandwich estimators, finite-sample
      degrees of freedom and standard errors of predictions are unchanged
      \item For \code{ordbeta}, simulation now matches the fitted endpoint
      probabilities in TMB and RTMB. \code{type="response"} returns the full
      mean and its standard error includes cutoff uncertainty;
      \code{type="conditional"} retains the interior beta mean.
      The variance function requires precision \code{phi} and link-scale
      \code{cutpoints}, with optional \code{eta}; Pearson and working residuals
      use the full moments and mean derivative, including zero inflation.
      Both cutoffs are labelled in printed fits and included in summaries
      with model-based standard errors. Simulated values for a given seed
      change (GH #1359, item 1).
      The \code{ordbeta()} family now warns for links other than \code{logit},
      \code{probit}, and \code{cloglog}, explaining that their inverse links
      can return values outside (0, 1).
      Formula references: Kubinec (2023, \doi{10.1017/pan.2022.20});
      Ospina and Ferrari (2010, \doi{10.1007/s00362-008-0125-4});
      Oehlert (1992, \doi{10.1080/00031305.1992.10475842}).
      \item Starting values for the amount of smoothing in the main
      (conditional) model now take account of the response and smooth terms.
      This applies to Gaussian, Poisson, negative-binomial, binomial, beta,
      Gamma, and Tweedie models with supported links and settings
      (see \code{\link{glmmTMB}}). All other parameter starts are unchanged.
      Supplying \code{map = list(theta = ...)} skips this choice for all
      conditional smooths. Values supplied through \code{start} take precedence.
      \item Tweedie simulation is faster, especially when the power
      parameter is close to 2. Simulated values for a given seed differ
      from previous versions (GH #1341, Pascal Küng)
      \item an \code{ordinal} formula without an intercept
      (\code{~ 0 + x}, \code{~ x - 1}) now warns that an intercept is
      needed and assumed, and is fitted with the intercept added (the
      intercept is fixed to zero and absorbed into the thresholds),
      giving the same fit as \code{ordinal::clm} and \code{MASS::polr},
      which give the same warning; previously the model was fitted with
      the intercept-free parameterization. Supplying \code{beta} in
      \code{map} or \code{start} together with an intercept-free formula
      is an error, because the added intercept column shifts the
      coefficient positions
      \item for the \code{ordinal} family, \code{profile()},
      \code{confint(method = "profile")}, \code{confint(method =
      "uniroot")} and \code{vcov(., full = TRUE)} label the internal
      threshold parameters \code{psi1}, \code{psi2}, ... instead of
      reusing the threshold labels (\code{Low|Medium}), since those rows
      are on the internal (softmax) scale. The thresholds themselves have
      Wald intervals only, from \code{confint()}; \code{confint()} and
      \code{summary()} report the thresholds on the threshold scale. The
      threshold labels are still accepted in \code{parm}: Wald
      \code{confint()} returns the threshold, and the profile methods the
      \code{psi} element it is derived from
      \item \code{residuals(type = "working")} is now an error for the
      \code{ordinal} family (the response residual is on the
      category-index scale, so the GLM working residual is not defined)
      \item \code{ordinal()} now gives an error for links other than
      \code{"logit"}, \code{"probit"}, \code{"cloglog"}, \code{"loglog"}
      and \code{"cauchit"}
      \item an \code{ordinal} response with an empty category (integer
      codes) or an unused factor level now gives a warning that names it;
      a character or logical response now gives an error that names the
      accepted types
      \item \code{simulate_new()} now supports the \code{ordinal} family;
      the number of categories comes from \code{newparams$psi}, and each
      simulation is an ordered factor
      \item \code{vcov()} no longer warns about combining \code{map} with
      rank deficiency, since that combination now gives the matrix of the
      equivalent fit without \code{map}; the warning also came for any
      rank-deficient \code{zi} or \code{disp} model without a \code{map}
      (GH #1377, Paul Schmidt)
      \item \code{bread()} now returns the covariance matrix of the
      estimated parameters (\code{vcov(., include_nonest = FALSE)}), in the
      order \code{estfun()} uses (by the levels of a \code{map} factor),
      with each row named after the first coefficient (with
      \code{full = TRUE}, parameter) that its estimated parameter belongs
      to; it no longer has rows for coefficients (with \code{full = TRUE},
      parameters) fixed via \code{map}, or for coefficients dropped for
      rank deficiency, also without a \code{map}. \code{estfun()} names its
      columns the same way; before, it named them in the order of the
      coefficients and parameters and failed whenever a parameter was tied
      or fixed via \code{map} (also through the internal \code{map} of
      \code{propto()}), coefficients were dropped, or the dispersion model
      had no fixed effects. \code{sandwich()}, \code{vcovHC()} and
      \code{vcov(., sandwich = TRUE)} now work for such models (GH #1377, Paul Schmidt)
    } % itemize
  } % user-visible changes
  \subsection{BUG FIXES}{
    \itemize{
      \item \code{residuals(., type = "dunn-smyth")} now uses the CDF of
      the zero-inflated distribution for models with zero-inflation;
      previously it used the distribution without zero-inflation,
      evaluated at the overall mean. Residuals of zero-inflated models
      change (GH #1390)
      \item \code{model.frame()} no longer contains a duplicate
      \code{(offset)} column when the \code{offset} argument is used,
      so \code{model.offset(model.frame(fit))} no longer returns twice
      the offset (GH #1388)
      \item \code{skewnormal} fits starting with a free shape parameter at
      zero now compare negative and positive perturbations of the symmetric
      fit and optimize once from the better starting value. This avoids
      stopping at the stationary zero-shape solution for skewed data
      (GH #1375), adding one optimizer run. Nonzero shape starts and fixed
      shape parameters are unchanged.
      \item \code{VarCorr()} prints the estimated correlation for
      \code{cs()} and \code{homcs()} random effects when
      \code{full_cor = FALSE} (GH #1297).
      \item Pearson and deviance residuals of models with \code{weights}
      and \code{na.action = na.exclude} were misaligned with the weights
      after the first omitted observation (with a recycling warning)
      (GH #1384)
      \item \code{anova()} with \code{ddf} specified no longer gives the
      spurious warning "object length is not a multiple of subscript
      length" when it names the models
      \item Priors on random-effect standard deviations (\code{ranef_sd})
      for homogeneous-variance structures other than \code{homdiag}
      (e.g. \code{ar1}, \code{homcs}, \code{homtoep}) were applied to
      the wrong elements of \code{theta}
      \item \code{ranef_sd} and \code{ranef_cor} priors with a blank or
      missing \code{coef} now apply only to the standard-deviation (or
      correlation) parameters of each random-effects term; previously
      they applied to all elements of \code{theta}
      \item Priors whose \code{coef} names a random-effects term other
      than the first were shifted one element to the left in
      \code{theta}
      \item \code{binomial(link = "cauchit")} and
      \code{beta_family(link = "cauchit")} models stopped with
      \dQuote{negative log-likelihood is NaN at starting parameter
      values}; they now fit, on both the TMB and RTMB back ends
      \item \code{fixef_disp} priors with named or blank \code{coef} now match
      dispersion fixed-effect parameters (previously \code{compsyn} mapped
      \code{disp} to \code{"d"} rather than \code{"disp"}, causing named
      coefficients to error and blank \code{coef} to be silently dropped);
      blank \code{coef} priors on an empty component now error instead of
      dropping silently, and \code{sparseX = c(cond = TRUE)} preserves
      fixed-effect names for priors (GH #1372).
      \item With the RTMB back end, \code{simulate()} now applies the
      factor loadings to \code{rr()} random effects (they were
      previously simulated as independent N(0,1) values), and works for
      models fitted with \code{REML = TRUE}. Simulations now match the
      TMB back end. (GH #1357, #1358; Pascal Küng)
      \item Pearson residuals of beta-binomial models are now scaled by
      the dispersion factor \eqn{(\phi+n)/(\phi+1)}, i.e. divided by the
      full beta-binomial standard deviation; previously they were
      divided by the binomial standard deviation only
      \item Pearson residuals of zero-inflated Gaussian and Gamma models
      with a constant dispersion now use the complete variance divided by
      \code{sigma()^2}, as for models without zero-inflation; previously only the
      conditional part of the variance was scaled, so the residuals
      were neither raw nor scaled Pearson residuals
      \item For \code{nbinom12}, \code{family_params()} returns the natural-scale
      quadratic dispersion parameter, also shown by \code{print()}. Pearson
      residuals now pass this parameter to the variance function
      (GH #1359, item 2). The help file for the family also corrects the correspondence
      with Lindén and Mäntyniemi (2011) to \eqn{\omega=1+\phi}.
      \item Smooth random-effect coefficient indices now count coefficients,
      rather than observations, and respect interleaved grouping terms.
      (Gavin Simpson)
      \item \code{refit()} now works when incomplete cases in the
      original data were excluded by \code{na.action} (e.g.
      \code{refit(m, simulate(m)[[1]])} previously failed in this case).
      \code{refit()} also accepts the data frame returned by
      \code{simulate()} directly, and gives an informative error for
      models fitted with \code{subset}.
      \item For \code{skewnormal}, the variance helper now returns the
      squared response standard deviation, matching the fitted parameterization
      and correcting Pearson residual scaling (GH #1359, item 3).
      \item \code{dof_KR}, \code{dof_satt} and the \code{ddf} options of
      \code{summary}, \code{anova}, \code{car::Anova} and \code{emmeans}
      now work for conditional coefficients tied or fixed via \code{map},
      and (Kenward-Roger) for rank-deficient models; previously
      "non-conformable arguments", an \code{eigen()} error, or rejected by
      \code{car::Anova}. Tied coefficients share one ddf; fixed coefficients,
      and hypotheses involving only fixed coefficients, get \code{NA} (GH #1340)
      \item relatedly, \code{emmeans()} no longer fails ("logical subscript
      too long") for models with coefficients tied via \code{map} (GH #1340)
      \item \code{vcov(., include_nonest = FALSE)} no longer fails ("length
      of 'dimnames'") when the dispersion model has no fixed-effect
      parameters, e.g. \code{dispformula = ~0 + offset(log(se))} or
      \code{~0 + (1|g)}, or for a \code{dispformula} given to a family
      without dispersion; \code{dof_satt()},
      \code{summary(., ddf = "satterthwaite")}, \code{emmeans()} and
      \code{confint()} now work for such models (GH #1344)
      \item \code{vcov()} returned the covariance matrix of the estimated
      parameters in the order of the levels of a \code{map} factor on
      \code{beta}, \code{betazi} or \code{betadisp}, but labelled it in the
      order of the coefficients. When the levels were not in coefficient
      order and no coefficients were tied, \code{summary()} showed
      standard errors at the wrong coefficients, \code{sandwich()} and
      \code{vcovHC()} put their values at the wrong coefficients, and
      \code{car::Anova()} could be wrong when the map also fixed a
      coefficient or the model was rank deficient (GH #1377, Paul Schmidt)
      \item an \code{ordinal} fit with a user \code{map} on another
      parameter vector (e.g. \code{map = list(betazi = factor())}) no
      longer leaves the fixed-effect intercept free: partial matching of
      the map's \code{beta} element skipped the internal intercept map,
      so the intercept and the thresholds were not jointly identifiable
      (GH #1348)
      \item \code{simulate_new(..., return_val = "object")} now stores the
      simulated random effects correctly: \code{getME(., "b")} previously
      returned values shifted by the number of fixed parameters, and a
      \code{map} on \code{beta} was partially matched as a map on
      \code{b}, truncating \code{b} (GH #1360). \code{return_val = "pars"}
      now returns the parameters in their canonical order.
      \item The \code{t_family} variance helper now requires the degrees
      of freedom as \code{shape}, returns scale squared times the Student-t
      variance factor, and preserves the observation-vector length. Pearson
      residuals use the fitted degrees of freedom (GH #1359, item 4).
      \item \code{vcov(., full = TRUE)} now handles a family-specific
      parameter (\code{psi}) fixed via \code{map}: the mapped entry gets
      \code{NA} rows and columns like other mapped parameters (previously
      the mapped row was dropped and the remaining rows lost their
      labels, or for the \code{ordinal} family the expansion failed with
      "number of items to replace is not a multiple of replacement
      length"). A random effect in the dispersion model fixed via
      \code{map = list(thetadisp = )} no longer makes \code{vcov()} and
      \code{summary()} fail with
      "missing value where TRUE/FALSE needed". For the \code{ordinal} family,
      \code{summary()}, Wald \code{confint()} and \code{emmeans} treat
      user-fixed \code{psi} elements as known constants in the threshold
      standard errors (with every element fixed, the standard errors are 0)
      \item Variance helpers are implemented for \code{truncated_nbinom1},
      \code{truncated_genpois}, and \code{truncated_compois}. The generalized Poisson helper supports dispersion at least one. Pearson residuals for all five zero-truncated count families
      evaluate variance at the untruncated mean while retaining the
      truncated response mean in the residual (GH #1359, item 5). The help file for these families
      gives the conditional-moment identity and its relation to
      Shonkwiler (2016; \doi{10.1016/j.jeconom.2016.09.002}), Scollnik
      (1998; \doi{10.2143/AST.28.1.519083}), and Huang
      (2017; \doi{10.1177/1471082X17697749}).
      \item \code{confint(method = "uniroot")} labelled its rows from
      the full parameter list while computing them for the estimated
      parameters, so when a parameter was fixed via \code{map} (including
      the intercept the \code{ordinal} family fixes internally), the rows
      after it carried the wrong labels
      \item Prediction covariance output retains matrix dimensions for
      single observations, uses the prediction-vector length for no-ZI output,
      and restores both covariance axes under \code{na.exclude}
      (GH #1359, item 6).
      \item for the \code{ordinal} family with random effects, Wald
      \code{confint()} with \code{parm} given by name (e.g.
      \code{"theta_"}) returned the wrong rows, because its table lists
      the thresholds before the random-effect standard deviations. For
      other families with a family parameter (\code{psi}) and random
      effects, a \code{parm} that names that parameter now gives an error
      instead of a random-effect row
      \item for the \code{ordinal} family, a \code{psi} map that ties
      elements to each other (e.g. \code{map = list(psi = factor(c(1,
      1)))}) gave \code{NA} threshold standard errors in \code{summary()},
      Wald \code{confint()} and \code{emmeans()}, and a \code{beta} map
      that ties coefficients gave \code{NA} standard errors in
      \code{emmeans()}. When the levels of a
      \code{psi} map were out of first-appearance order,
      \code{vcov(., full = TRUE)} also put the variances on the wrong
      \code{psi} rows, and \code{confint(method = "uniroot")} profiled the
      wrong element for a threshold label (GH #1363, GH #1360)
      \item when the levels of a \code{map} were out of first-appearance
      order (e.g. \code{map = list(beta = factor(c(2, 1, 3)))}),
      \code{vcov(., full = TRUE)} put the variances of the mapped
      parameters on the wrong rows, and \code{confint()} gave
      coefficients the wrong intervals. Both are fixed. The rows of
      \code{vcov(., include_nonest = FALSE)} (with or without
      \code{full = TRUE}) now follow the levels of the \code{map}, the
      order in which TMB estimates the parameters, as \code{bread()}
      does; the rows of \code{confint()} stay in coefficient order, as in
      \code{summary()} (GH #1363)
      \item \code{vcov(., full = TRUE)} gave \code{NA} rows and columns to
      all but the first of a set of parameters tied to each other via
      \code{map} (e.g. \code{map = list(theta = factor(c(1, 1, 2)))}); they
      now get identical, perfectly correlated rows and columns, as
      \code{vcov()} already gives tied fixed-effect coefficients.
      Parameters fixed via \code{map}, and coefficients dropped for rank
      deficiency, still get \code{NA} (GH #1371)
    } % itemize
  } % bug fixes
} % 1.1.15.9000

\section{CHANGES IN VERSION 1.1.15.2 (2026-09-29)}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item new \code{ordinal} family implementing cumulative-link
      (proportional odds) models for ordered categorical responses with
      logit, probit, or cloglog links, supporting the full range of
      \code{glmmTMB} random-effects structures (GH #514). The response
      should be an ordered factor; thresholds are reported by
      \code{family_params()}, per-category probabilities by
      \code{predict(., type = "probs")}, and Dunn-Smyth residuals and
      \code{simulate()} are supported. Nominal (category-specific) and
      scale effects are not (yet) implemented; \code{REML=TRUE} warns,
      since it integrates out the fixed effects but not the thresholds
      \item \code{summary()} for the \code{ordinal} family reports the
      thresholds with delta-method standard errors in a
      \dQuote{Threshold coefficients} block (also available as the
      \code{thresholds} element of the summary object); the threshold
      rows of \code{vcov(., full = TRUE)} remain on the internal
      (softmax) scale (GH #1323)
      \item \code{emmeans()} on \code{ordinal} fits gains the \code{mode}
      and \code{rescale} arguments of its \code{MASS::polr} method
      (\code{"latent"} [the default], \code{"linear.predictor"},
      \code{"cum.prob"}, \code{"exc.prob"}, \code{"prob"},
      \code{"mean.class"}), with standard errors that include the
      delta-method covariance of the thresholds. The default now reports
      the latent-scale mean centered on the average threshold, on the
      latent scale only, so \code{type = "response"} no longer
      back-transforms it (the previous default reported the linear
      predictor without the thresholds, on the link scale)
      \item Dunn-Smyth residuals (\code{type = "dunn-smyth"} in
      \code{residuals()}) are now available for the \code{bell} and
      \code{genpois} families; the Bell distribution uses internal C-level
      implementations of the PMF and Lambert W function
      \item density and cumulative distribution functions for the Bell
      (\code{dbell}, \code{pbell}) and generalized Poisson
      (\code{dgenpois}, \code{pgenpois}) distributions are now exported
      \item \code{anova.glmmTMB} gains a \code{ddf} argument, matching
      \code{summary.glmmTMB}: the default \code{"asymptotic"} gives the
      usual likelihood ratio test, while \code{"kenward-roger"} or
      \code{"satterthwaite"} instead give an F-ratio test between each pair
      of nested models
      \item \code{car::Anova} (Type II/III) also gains a \code{ddf}
      argument: \code{"kenward-roger"} or \code{"satterthwaite"} give an
      F-ratio table instead of the default Wald chi-squared table, with
      each term's denominator df computed via the same machinery as
      \code{anova.glmmTMB}/\code{summary.glmmTMB}
      \item new family \code{combinomial} implementing the
      (mean-parameterized) Conway-Maxwell-Binomial distribution for
      under- and over-dispersed binomial-type responses;
      \code{combinomial(allow_negative_nu = TRUE)} uses an identity link
      for the dispersion model, allowing the dispersion parameter to go
      negative (super-dispersion). Dunn-Smyth and Pearson residuals,
      simulation (hence \pkg{DHARMa} and
      \code{performance::check_model()}) and \pkg{emmeans} (conditional
      and dispersion components) are supported. \strong{Requires TMB
      newer than 1.9.21.} The density and cumulative distribution
      functions (\code{dcombinom}, \code{pcombinom}) are exported
      \item \code{getME()} now works to extract \code{"cnms"} (effect
      names) and \code{"flist"} (factor list) for random effects
      (conditional model components only)
      \item the package now includes an experimental (for now)
      \pkg{RTMB} back-end, disabled by default,
      which can be turned on for a specific model fit
      by \code{control = glmmTMBControl(use_rtmb = TRUE)}, or
      persistently via \code{useRTMB(TRUE)}. Runs using the RTMB
      back-end should match TMB back-end results up to floating point
      error, and should be as fast as old-style TMB fits.
      Going forward we expect to switch development to the RTMB
      back-end, which allows more flexibility without a performance
      cost; the TMB back-end will be maintained for at least the
      next few releases, although new features may be RTMB-only.
    } % itemize
  } % new features
 \subsection{BUG FIXES}{
    \itemize{
      \item \code{getME(., "Gp")} now works to return a vector of group
      pointers for random effects
      \item \code{vcov} (and hence \code{summary}, \code{confint},
      \code{car::Anova}) no longer fails with "attempt to set an attribute
      on NULL" for a \code{REML=TRUE} fit that has no free fixed effects to
      integrate out (e.g. \code{y ~ 0}, or a model whose entire \code{beta}
      vector is fixed via \code{map}); such fits are numerically identical
      to the corresponding ML fit
      \item \code{profile.glmmTMB} with a custom parallel cluster produced
      error on "object 'new_cl' not found" (GH #1265; Henrik Bengtsson)
      \item Fix mapping for models with rr structures (GH #1276)
      \item \code{diagnose} now prints the intended threshold value (rather
      than the flagged standard deviations themselves) in its "unusually
      large or small standard deviations" report; the \code{check_zstats}
      argument documentation was corrected to describe the Z-statistic as
      estimate/std.error (GH #1292; Paul Schmidt)
      \item the \code{estfun.glmmTMB} correctly restores the parameter
      values in the environment of a \code{glmmTMB} object, so that
      (e.g.) subsequent calls to \code{predict} are not modified by
      \code{estfun} (or upstream functions such as \code{vcovHC})
      (GH #1294; Vincent Arel-Bundock)
      \item \code{emmeans()} with \code{ddf = "satterthwaite"} failed with
      'could not find function "dof_satt"' because \pkg{emmeans} strips
      the enclosing environment of the degrees-of-freedom function before
      calling it (GH #1304, Ariel Muldoon)
      \item relatedly, \code{emmeans()} with \code{ddf = "satterthwaite"}
      would have failed for any request involving more than one contrast
      (e.g. pairwise comparisons) once the issue above was fixed, because
      the Satterthwaite degrees-of-freedom function was being called with
      a single contrast vector rather than the one-row matrix it expected
      (GH #1304)
      \item Dunn-Smyth residuals for binomial models with two-column
      (\code{cbind(successes, failures)}) responses and more than one
      trial per observation were computed with the number of trials
      fixed at 1; the number of trials is now passed through to the
      binomial CDF
      \item \code{emmeans} and \code{car::Anova} now work for models with
      fixed-effect coefficients fixed via \code{map} (previously a
      dimension mismatch in \code{emmeans}, and a singular-matrix error or
      \code{NA} test statistic in \code{Anova}); such coefficients are
      treated as known constants with zero variance
      \item \code{weights()} now returns the total number of trials for
      binomial-type models fitted with a two-column matrix
      (\code{cbind(successes, failures)}) response, matching \code{glm} and
      \code{glmer} (GH #1319)
      \item \code{glmmTMB} no longer leaks a copy of \code{stats::weights}
      (or, in principle, the fitted \code{weights}/\code{offset} values) into
      the calling environment (GH #1296)
      \item \code{emmeans} now respects an explicitly specified \code{ddf}
      for Gaussian models without random effects; the request was previously
      replaced by residual df without warning, and
      \code{"kenward-roger"}/\code{"satterthwaite"} errored for a model with
      a non-trivial \code{dispformula} on their way into \code{dof_satt},
      which requires random effects (Paul Schmidt)
      \item \code{glmmTMBControl(profile = TRUE)} now stops early with an
      informative error for a model with no free fixed-effect parameters
      (e.g. \code{y ~ 0}, or a model whose entire \code{beta} vector is
      fixed via \code{map}), instead of failing with "attempt to set an
      attribute on NULL" (GH #1317)
      \item \code{glmmTMBControl(profile = TRUE)} now works with
      \code{REML = TRUE} (previously every such fit failed with a
      dimension mismatch in \code{solve()})
      \item \code{ddf = "satterthwaite"} (in \code{summary}, or via
      \code{emmeans}) no longer fails with "non-conformable arguments" for
      a rank-deficient conditional model (i.e. one with a dropped/aliased
      fixed-effect column); the aliased coefficient now gets \code{NA} ddf,
      like its \code{NA} estimate and standard error, rather than erroring
      (GH #1326, @qdread)
    }
  } % bug fixes
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Satterthwaite ddf approximation now uses a faster, slightly
      less accurate approximation method; results may change slightly
      \item fixed garbled warning from Kenward-Roger correction (GH #1310)
      \item \code{ddf = "kenward-roger"} on a non-REML fit now throws an
      error consistently across \code{summary}, \code{anova}, \code{Anova},
      and \code{emmeans} (previously \code{emmeans} silently substituted
      \code{"satterthwaite"} with a warning instead); \code{"kenward-roger"}
      and \code{"satterthwaite"} on a non-Gaussian family now consistently
      emit a warning (rather than a message, or nothing) across all four
      \item \code{emmeans} no longer reports residual degrees of freedom for
      a Gaussian model without random effects whose dispersion parameter is
      held fixed via \code{map}: with no variance parameter estimated the
      residual variance is known, so \code{"asymptotic"} (infinite df) is
      used instead (Paul Schmidt)
      \item an unrecognized \code{ddf} string passed to \code{emmeans} is now
      an error, as it already was in \code{summary}/\code{anova}/\code{Anova};
      for a Gaussian model without random effects it was previously treated as
      residual df without warning, and for the \code{zi}/\code{disp}
      components it gave a warning and asymptotic df. Partial matches such as
      \code{ddf = "satt"} are now accepted, as they already were in
      \code{summary} (Paul Schmidt)
    } % itemize
  } % user-visible changes
 } % 1.1.15

\section{CHANGES IN VERSION 1.1.14 (2026-01-15)}{
  \subsection{BUG FIXES}{
    \itemize{
      \item Fix theta initialization for propto/equalto and enable them in
      disp/zi components (GH #1255)
      \item more informative error message when \code{family=ziGamma} is
      specified, with zeros in the data, without setting \code{ziformula}
      (GH #1213)
      \item \code{simulate_new} with \code{return_val="pars"} no longer
      requires \code{newparams} to be specified (GH #1242)
      \item Non-estimated parameters (via \code{map}) no longer cause an error
      message in \code{vcov.glmmTMB} with the default arguments (GH #1269)
    } % itemize
  } % bug fixes
  \subsection{NEW FEATURES}{
    \itemize{
      \item new covariance structure \code{equalto}
      (GH #1253, Coralie Williams), see \code{vignette("covstruct")}
    }
  } % new features
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item more compact printing of covariance structures, see
      \code{vignette("covstruct")}
      \item functions and methods for formatting/printing covariance matrices have
      moved to the \code{reformulas} package
    } % itemize
  } % user-visible changes
} % 1.1.14

\section{CHANGES IN VERSION 1.1.13 (2025-10-09)}{
  \subsection{BUG FIXES}{
    \itemize{
      \item Pearson residual calculation corrected for Beta models (GH
      #1229, @amdavenport).
    }
  } % bug fixes
  \subsection{NEW FEATURES}{
    \itemize{
      \item new covariance structure \code{homtoep} (homogeneous Toeplitz) has been
      added (GH #1095, Daniel Sabanés Bové)
      \item EXPERIMENTAL implementation of Kenward-Roger and
      Satterthwaite denominator-degree-of-freedom approximations; see
      \code{ddf} argument for \code{summary.glmmTMB}, \code{?dof_KR}
    }
  } % new features
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Log-normal and skew-normal variance models
      (\code{family(model)$variance})
      have been changed to return scaled Pearson residuals;
      beta-binomial returns unscaled Pearson residuals, with
      a message (see \code{?residuals.merMod})
    }
  } % user-visible changes
} % 1.1.13

\section{CHANGES IN VERSION 1.1.12 (2025-08-18)}{
  \subsection{BUG FIXES}{
    \itemize{
      \item default value for \code{allow.new.levels} in
      \code{predict.glmmTMB} is now NULL, meaning that
      new levels in grouping variables are allowed when
      predicting at the population level (i.e., \code{re.form}
      is \code{NA} or \code{~0}) - unless \code{allow.new.levels} is explicitly set to
      TRUE (GH#1189, @fisher-j)
      \item implementation of \code{hetar1} covstruct was wrong, fixed now
      (GH #1204, Daniel Sabanés Bové and Nik Krieger)
      \item prediction on rank-deficient X matrices could throw a false
      positive error (Erin McCallum,
      \url{https://stackoverflow.com/q/77517125/190277})
      \item \code{predict} method no longer fails on subsets of data
      involving ordered factors (resolving an issue comparing contrasts
      associated with factors in original data and \code{newdata}) (GH
      #1197, @fisher-j); we no longer check contrasts of factors that
      appear only as grouping variables
    }
  } % bug fixes
  \subsection{NEW FEATURES}{
    \itemize{
      \item robust sandwich covariance matrix \code{vcovHC} has been added for
      \code{glmmTMB} objects, please see the Model evaluation vignette for details
      (GH #443, Daniel Sabanés Bové)
      \item new argument \code{full_corr} for \code{glmmTMBControl} to
      enable/disable computation and storage of full correlation
matrices for random effect terms (helps with GH#995)
    }
  } % new features
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item improved formatting of random effects standard
      deviations/variances/correlation matrices
      \item mismatches in contrasts between original data and prediction
      data now throw a warning rather than an error (related to GH #1197)
    }
  } % user-visible changes
} % 1.1.12

\section{CHANGES IN VERSION 1.1.11 (2025-04-02)}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item \code{glmmTMB} gains a \code{subset} argument (GH #1128,
      @strengejacke)
      \item added a heterogeneous-variance AR1 (\code{hetar1})
      covariance structure (GH #1095) (experimental, still prints badly)
      \item added the Bell distribution (\code{bell()}) as in
      Castellares et al. 2018 \doi{10.1016/j.apm.2017.12.014} (Hatice
      Tül Kübra Akdur)
      \item added aggregated predictions with bias correction as in Kindt-Larsen, Glemerec, et al. 2023 \doi{10.1098/rspb.2022.2570} and Thorson & Kristensen 2016 \doi{10.1016/j.fishres.2015.11.016}
    } % itemize
  } % new features
  \subsection{BUG FIXES}{
    \itemize{
      \item likelihood profiling now works for models with mapped parameters
      \item \code{glmmTMB} no longer changes the order of terms in
      fixed-effect model matrices (GH #1122, @dongwenluo). Note that
      this bug fix will change the order of results (parameter vectors)
      in some cases.
      \item \code{vcov()} behaviour improved for models with mapped
      parameters, especially the case where parameters are set equal rather
      than fixed to starting values (e.g. \code{map = list(beta =
	factor(c(1,1)))}) (GH #1120, @DrJerryTAO)
      \item fixed newly introduced bug in Pearson residuals for
      zero-inflated models (GH #1101, @strengejacke)
      \item fix bug in 'exotic' families (those such as truncated
      distributions using the internal \code{make_family} helper
      function) that caused errors when calling \code{effects::Effect()}
      (GH #1133, @strengejacke)
      \item fixed bug blocking reduced-rank models with binomial response
      (GH #1151, @toddvogel1628)
      \item fixed minor bug with \code{confint} applied to models with
      random effects in the dispersion model
    } % itemize
  } % bug fixes
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item headline of \code{print} and \code{summary} output
      now labels the minimum of the objective function
      (correctly) as "-2*log(L)" rather than "deviance" (GH #1156, @ladin100)
    } % itemize
  } % user-visible changes

} % 1.1.11

\section{CHANGES IN VERSION 1.1.10  (2024-09-26)}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item added random effect structure propto to fit multivariate random effects proportional to a known variance-covariance matrix. This feature is
      EXPERIMENTAL; please post any problems at \url{https://github.com/glmmTMB/glmmTMB/pull/1068}. See \code{vignette("covstruct")}
      \item added "nbinom12" family after Lindén and Mäntyniemi (2011)
      \item random effects, including smooth terms with \code{s()}, can
      now be included in the dispersion model. This feature is
      EXPERIMENTAL; please post any problems to the issues list
      \item added "skewnormal" family (@psmorris) (EXPERIMENTAL:
      some manual adjustment of starting values may be required)
      \item \code{predict()} now offers \code{type = "latent"}, which
      returns the values of the latent variables (with conditional
      standard deviations if \code{se.fit = TRUE})
      \item now works with automatic parallelization based on the
      underlying TMBad autodiff library (specify
      \code{parallel=list(..., autopar=TRUE)} in \code{glmmTMBControl}
      or set \code{options(glmmTMB.autopar = TRUE)})
    } % itemize
  } % new features
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item the name of the
      vector of fixed-effect parameters for the dispersion
      model has changed from \code{betad} to \code{betadisp};
      code that specifies parameter values (e.g. as part
      of a \code{start} argument or in \code{newparams} for
      \code{simulate_new}) may need to be adjusted. (For
      developers: There are similar name changes to other internal
      model components, e.g. \code{Xd} becomes \code{Xdisp}.)
    } % itemize
  } % user-visible changes
  \subsection{BUG FIXES}{
    \itemize{
      \item fixed bug in \code{simulate_new} for \code{family = "beta_family"}
      \item simulation now works for models fitted with the (scaled) t
	distribution (GH #1024)
      \item \code{vcov} works better for cases where \code{map} is used
      to fix sets of parameters equal to each other
      \item fix printing bug for zero-inflation covariance matrices (SO
      78393784)
      \item \code{up2date} now works for models with mapped parameters
      (GH #874)
      \item \code{ranef()} now works properly for reduced-rank models
      \item Pearson residuals now work for models with non-trivial
      dispersion components (GH #1053)
      \item bug fixes to \code{get_cor()}, \code{put_cor()} utility functions
      \item \code{mgcv} smooths with no unpenalized components
      (e.g. \code{s(..., bs  = "sos")}) now work
      \item better calculation of \code{df.residual} when
      \code{REML=TRUE} (#1039)=
    } % itemize
  } % bug fixes
  \subsection{OTHER CHANGES}{
    \itemize{
      \item now imports random effect machinery from the
      \code{reformulas} package rather than from \code{lme4}
    } % itemize
  } % other changes
} % 1.1.10

\section{CHANGES IN VERSION 1.1.9 (2024-03-20)}{
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item the underlying parameterization of the dispersion for
      Gaussian models has changed from the variance to the standard deviation scale,
      with the following user-visible consequences:
      \itemize{
	\item results of fitting Gaussian models may change slightly,
	especially for unstable fits
	\item stored model objects need to have their \code{betadisp}
	parameters halved for consistency: use \code{up2date(..., adjust_gauss_disp = TRUE)}
	\item parameter estimates for dispersion components will change,
	e.g. from \code{fixef(.)$disp} or \code{confint()} for models
	with dispersion components
	\item any operations that directly handle dispersion parameters
	(e.g. \code{offset} terms for dispersion models) should be
	specified on the SD rather than the variance scale
      }
      \item interpretation of the \emph{weights} variable for
      binomial-type GL(M)Ms has changed. Previously, the \emph{weights}
      argument was \emph{ignored} for a vector- (rather than
      matrix-valued) numeric response, if all observations were either 0 or 1.
      Now the \emph{weights} variable is multiplied by the resonse
      variable to compute the number of successes (consistently with
      \code{stats::glm(., family = "binomial")}). (This change makes
      it easier to use \emph{weights} to specify the number of trials
      per observation for \code{simulate_new()}.)
      \item \code{simulate_new} gives useful warning and error
      messages about unrecognized parameter names and length mismatches
      (length mismatches previously gave only a warning)
    } % itemize
  } % user-visible changes
  \subsection{NEW FEATURES}{
    \itemize{
      \item lognormal-hurdle models now work (i.e., zero values
      can occur in the response if \code{ziformula} is specified)
      \item better checking for illegal (negative or non-integer) values
      in response variables
      \item experimental support for priors: see \code{?priors} and
      \code{vignette("priors", package = "glmmTMB")}
    }
  } % new features
  \subsection{BUG FIXES}{
    \itemize{
      \item predictions now work when \code{weights} variables have
      attributes (GH #977)
    } % itemize
  } % bug fixes
} % 1.1.9

\section{CHANGES IN VERSION 1.1.8 (2023-10-07)}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item "lognormal" family available (log-Normal, parameterized
      by the mean and standard deviation on the \emph{data scale})
      \item an experimental implementation of penalized splines
      (and related smooth terms) is available,
      based on \code{mgcv}. See the example using \code{s} in \code{?glmmTMB}.
      Constructive feedback welcome at
      \url{https://github.com/glmmTMB/glmmTMB/issues/928}
      \item population-level prediction with new data no longer requires
      that the variables involved in the random effects be explicitly
      specified as \code{NA} (GH #923, Russ Lenth)
      \item the \code{simulate} method now works for models fitted with
      \code{family=ordbetareg} (GH #942, Daniel Lüdecke)
      \item deviance residuals are now available for some families
      (built-in families from base R (see \code{?family})
      plus \code{nbinom1}, \code{nbinom2}); deviance
      residuals for other families may be implemented on request.
      \item setting \code{option(glmmTMB_openmp_debug=TRUE)} will
      produce debugging output about the number of OpenMP threads used
      \item \code{getME(., "b")} returns the vector of conditional modes
      (BLUPs, in the case of linear mixed models)
    } % itemize
  } % new features
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item changes related to handling rank-deficient fits:
      \itemize{
	\item default value of \code{rank_check} in
	\code{glmmTMBControl} changed to "adjust" (i.e., rank-deficient
	columns of fixed-effect model matrices are automatically dropped, with
	a message, by default)
	\item the \code{include_mapped} argument of \code{vcov} and
	\code{confint} is changed to \code{include_nonest},
	controlling both mapped parameters and those
	dropped due to rank-deficiency, and is now \code{TRUE} by default for
	\code{vcov}
	\item \code{model.matrix} now returns the fixed-effect model matrix
	actually used in fitting (including dropping columns for
	rank-deficiency)
      } %inner itemize
      \item \code{glmmTMB} now accepts single-column matrices (e.g. as
	produced by \code{scale} as response variables (GH #937, @santoshbs)
    } % itemize
  } % user-visible changes
} % version 1.1.7.9000

\section{CHANGES IN VERSION 1.1.7 (2023-04-05)}{
  \itemize{
    \item \code{up2date()} adds a dispersion component to family
    objects where required, for compatibility when checking
    stored fits across R versions
  }
}

\section{CHANGES IN VERSION 1.1.6 (2023-03-19)}{
  \subsection{BUG FIXES}{
    \itemize{
      \item fix bug in diagnose for Tweedie, other models with 'psi'
      parameter (@nalimilan, GH #135)
    }
  }  % bug fixes
  \subsection{NEW FEATURES}{
    \itemize{
      \item added a \code{doOptim} argument to \code{fitTMB}, to return
      the constructed TMB object without fitting the parameters
      \item new (experimental) function \code{simulate_new}, to simulate
      from a formula, list of parameters, and covariate data (rather
      than from a fitted object)
      \item \code{emmeans.glmmTMB} method adds two options
      for the \code{component} argument: "response" and "cmean",
      corresponding  to \code{type = "response"} and \code{type = "conditional"}
      in \code{predict.glmmTMB} (Russ Lenth)
      \item new covariance structure \code{homdiag} (homogeneous diagonal;
      the existing diagonal covariance structure, \code{diag}, assumes heterogeneous
      variances)
    }
  } % new features
 \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item The \code{emmeans} method for glmmTMB fits now returns infinite
      "df" (i.e., normal- rather than t-based CIs and tests) for non-Gaussian
      families, consistent with \code{glm} and other packages (GH #893)
    }
  } % user-visible changes
}

\section{CHANGES IN VERSION 1.1.5 (2022-11-16)}{
    \subsection{BUG FIXES}{
      \itemize{
	\item improve predict-handling of complex bases (GH #632, #845,
	#853)
	\item all standard deviations are now printed in output for
	models using \code{cs()} (GH #851)
	\item corrected conditional and response predictions for
	truncated distributions (GH #634, #860, #873)
	\item \code{ranef()} now works correctly for families
	with extra parameters (Tweedie etc.) (GH #870)
      } % itemize
    } % bug fixes
    \subsection{USER-VISIBLE CHANGES}{
      \itemize{
	\item glmmTMB has switched to using a different (newer, under
	active development) autodifferentiation library under the hood
	(from \code{CppAD} to \code{TMBad}). This is likely to lead to
	small changes in estimates, including tipping marginally stable
	computations to instability or vice versa (e.g. presence or
	absence of convergence warnings, positive-definite Hessian
	warnings, \code{NaN} values of standard errors, etc.) You can revert
	to using the older autodiff engine by commenting out the line
	\code{PKG_CPPFLAGS = -DTMBAD_FRAMEWORK} in \code{src/Makevars}
	and reinstalling the package (make sure to delete .o/.so files
	from the \code{src} directory first if installing from the package
	directory, as the Makefile doesn't recognize know that this
	change requires recompilation).
	\item glmmTMB now warns if fixed-effect model matrices are
	rank deficient (i.e., perfectly collinear predictors); this
	warning can be suppressed by setting
	\code{glmmTMBControl(rank_check="skip")}
	(\code{rank_check = "stop"} will throw an error).
	If \code{rank_check="adjust"}, glmmTMB
	will automatically drop appropriate columns from the model
	matrix  (Daniel B. Stouffer)
	\item the vector of "extra" family parameters
	(Tweedie power, Student-t df,
	etc.) has been renamed from "thetaf" to "psi"; \code{start}
	and \code{map} arguments that set this parameter will need to
	be changed. Users will need to run \code{up2date()}
	when loading stored model objects from previous versions of the
	package.
	\item \code{predict} now warns if extra (ignored) arguments are
	provided in \code{...}
      } % itemize
    } % user-visible changes
    \subsection{NEW FEATURES}{
      \itemize{
	\item Student-t response distribution is now implemented (see
	\code{\link{t_family}})
	\item ordered beta regression as in Kubinec (2022), for
	proportion data containing exact 0 and 1 values, is now
	implemented (\code{\link{ordbeta}})
	\item \code{glmmTMBControl} now has a \code{conv_check} argument
	that allows suppressing convergence warnings
	(the intended use is when these warnings are irrelevant,
	e.g. when running small examples for testing purposes)
    } % itemize
  } % new features
} % version 1.1.5

\section{CHANGES IN VERSION 1.1.4 (2022-07-12)}{
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item row names of \code{confint} output for random effects
      parameters have changed (new format is
      \code{Std.Dev} . (term) | (grouping variable) for standard
      deviations, \code{Cor} . (term1) . (term2) | (grouping variable)
      for correlations)
    } % itemize
  } % user-visible changes
  \subsection{BUG FIXES}{
    \itemize{
      \item \code{predict(., "zprob")} now returns 0 and
      \code{predict(., "zlink")} returns \code{-Inf} for all observations
      for models without zero-inflation (GH #798, Brenton Wiernik) [was
      previously supposed to throw an error, but incorrectly returned
      conditional values]
      \item bug fixes and other improvements for \code{diagnose} (inverted Z-score; now handles
      models without random effects)
      \item \code{confint} now works for models with more than one
      random effect
      \item \code{confint} works better (although not completely) for
  models with mapped parameters
    } % itemize
  } % bug fixes
  \subsection{NEW FEATURES}{
    \itemize{
      \item now provides Pearson residuals for zero-inflated and
      variable-dispersion models (Brenton Wiernik)
    } % itemize
  } % new features
} % version 1.1.4

\section{CHANGES IN VERSION 1.1.3 (2022-03-13)}{
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item minor improvements in \code{diagnose()}
      }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item offset variables with attributes now work properly
      (previously threw an error; now stripped before being passed to
      TMB)
      \item \code{emmeans} methods now work when \code{component}
      is non-default (GH #780, @rvlenth/@marosteg)
      \item \code{vcov(., full = TRUE)} is now named for models with
      multiple variance components
    }
  }
  \subsection{NEW FEATURES}{
    \itemize{
      \item implemented working residuals (\code{residuals(., type =
	"working")}; GH #776, @lionel68)
      \item new option \code{print_trivial} for the \code{print} method
      for fixed effects (\code{fixef} objects); contributed by @d-morrison
    }
  }
}
\section{CHANGES IN VERSION 1.1.2.3 (2021-09-20)}{
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Double-bar notation (\code{(x+y||g)}) is now translated to a
  diagonal-covariance term (\code{diag(x+y|g)}) rather than being split
  into separate random effects terms as in  \code{lme4}. This should not
  change modeling results, but may change their
  presentation/ordering/etc.. (This is also a bug fix, as double-bar
  notation was not working in several previous versions.)
  \item \code{glmmTMB} now issues a warning when (1) \code{$} is used
  within formulas or (2) the \code{data} argument is not specified (the
  latter warning can be suppressed by specifying
  \code{data=NULL}).
}
 }
  \subsection{NEW FEATURES}{
    \itemize{
      \item New (experimental) function \code{up2date} for updating
      stored \code{glmmTMB} fits that were created with an earlier
      version of \code{TMB} than the one used when \code{glmmTMB} was
      compiled to binary/installed from source
      \item Utility functions \code{dtruncnbinom1},
      \code{dtruncnbinom2}, \code{dtruncpoisson} for k-truncated
      count distributions
    }
  }
}

\section{CHANGES IN VERSION 1.1.2.2 (2021-09-01)}{
  \itemize{
    \item This is an administrative release (minor revisions for CRAN).
  }
}

\section{CHANGES IN VERSION 1.1.2 (2021-07-20)}{
  \subsection{BUG FIXES}{
    \itemize{
      \item resolved OpenMP thread-safety issues on Windows
      \item resolved bug that caused Tweedie models to crash on Solaris
      \item resolved problems with vignettes on Solaris (GH #721)
    }
  } % bug fixes
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item improved control of OpenMP threading for prediction,
      profiling etc.
    }
  } % user-visible changes
} % version 1.1.2

\section{CHANGES IN VERSION 1.1.0 (2021-06-24)}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item reduced rank covariance for GLVMs implemented by M.McGillycuddy
      (see covstruct vignette for details)
      \item \code{diagnose} function to investigate potential causes of convergence problems
      \item improved parallel processing (GH #620 #652)
      \item truncated nbinom2 family now includes a \code{variance}
      component
    }
  } % new features
  \subsection{BUG FIXES}{
    \itemize{
      \item \code{Anova} with \code{type="III"} now handles
      \code{component} argument correctly, more robust to trivial models
      \item fixed a typo/omission in the type-3 Anova method that made
      zi Anova break in some conditions (GH #674)
      \item fixed bugs/inconsistencies in handling of mapped parameters
      (GH #678)
      \item \code{confint} with \code{parm="beta_"} or
      \code{parm="theta_"} now work correctly with more complex models
      (e.g. including both zero inflation and random effects)
      (reported by @MKie45 on Stack Overflow)
      \item \code{confint} works for single-parameter models and those
      with a \code{dispformula} (GH #622)
      \item mapped (fixed) variables could give incorrect predictions (GH #644)
      \item \code{simulate} is more robust for truncated_nbinom1 and
      truncated_nbinom2 (GH #572)
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item "mapped" parameters (i.e., fixed by user rather than
      optimized) are now given variances/standard deviations of NA rather
      than 0 in \code{vcov(., include_mapped=TRUE)} and by extension in
      \code{summary}; hence Z-statistics and P-values will also be NA for
      these parameters
      \item row ordering has changed in \code{confint} output data
      frames (random effects parameters come \emph{last}, matching the
      row/column order in \code{vcov(., full=TRUE)})
      \item new \code{fast} flag for predictions decreases memory use
      and computational time (only if \code{newdata}, \code{newparams}
      not specified); default in \code{fitted()} method
      \item improved robustness of beta-binomial fits
      (results of fitting such models may change slightly from previous
      versions)
      \item consistent predictions between link and inverse-link (GH #696)
      \item improved vignette titles
      \item The \code{emm_basis} method for \code{glmmTMB} objects now accepts a user-specified covariance matrix (\code{vcov.} argument)
    }
  }
}

\section{CHANGES IN VERSION 1.0.2.1 (2020-07-02)}{
  \itemize{
    \item fix documentation links for CRAN checks
  }
}
\section{CHANGES IN VERSION 1.0.2 (unreleased)}{
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item the \code{refit()} function is now re-exported (i.e., you no
      longer need to load \code{lme4} to use it)
      \item a \code{modelparm.glmmTMB} method is now provided (so that
      \code{multcomp::glht} should work out of the box with
      \code{glmmTMB} objects)
    }
  }
  \subsection{NEW FEATURES}{
    \itemize{
      \item new \code{sparseX} argument to specify sparse fixed-effect
      model matrices for one or more components
    }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item \code{summary} and model printing now work if
      \code{control=glmmTMBControl(optimizer=optim)} is used (GH #589)
      \item structured covariance models now work in zero-inflation components (GH #579)
      \item documentation of formula for variance in beta family (GH #595)
    }
  } % bug fixes
}
\section{CHANGES IN VERSION 1.0.1 (2020-03-15)}{
  \itemize{
    \item updated for R-devel changes (R 4.0.0 will set stringsAsFactors=FALSE by default)
  }
}
\section{CHANGES IN VERSION 1.0.0 (2020-02-03)}{

The 1.0.0 release does not introduce any major changes or incompatibilities,
but signifies that glmmTMB is considered stable and reliable for general use.

  \subsection{NEW FEATURES}{
    \itemize{
      \item new \code{map} argument to \code{glmmTMB} allows for some
      parameter values to be fixed
      (see \code{?TMB::MakeADFun} for details)
      \item new \code{optimizer} and
      \code{optArgs} arguments to \code{glmmTMBControl} allow use of
      optimizers other than \code{nlminb}
      \item \code{predict} can make population-level predictions
       (i.e., setting all random effects to zero).
       See \code{?predict.glmmTMB} for details.
       \item \code{beta_family} now allows zero-inflation;
       new \code{ziGamma} family (minor modification of
       \code{stats::Gamma}) allows zero-inflation
       (i.e., Gamma-hurdle models)
    }
  } % new features
  \subsection{BUG FIXES}{
  \itemize{
      \item \code{vcov(., full=TRUE)} (and hence profiling) now work for models with \code{dispformula=~0}
      \item Documentation fix: when \code{family=genpois}, the
      index of dispersion is known as phi^2.
      \item \code{Anova} now respects the \code{component} argument (GH
      #494, from @eds-slim)
      \item \code{predict} now works when contrasts are set on factors
      in original data (GH #439, from @cvoeten)
      \item \code{bootMer} now works with models with Bernoulli
      responses (even though \code{simulate()} returns a two-column
      matrix in this case) (GH #529, @frousseu)
      \item better support for \code{emmeans} applied to zero-inflation
      or dispersion models (correct link functions) (Russ Lenth)
   }
  } % bug fixes
  \subsection{USER-VISIBLE CHANGES}{
  \itemize{
      \item \code{sigma(.)} now returns \code{NA} for models with
      non-trivial dispersion models (i.e. models with more than one
      dispersion parameter) (raised by GH #533, from @marek-tph)
      \item \code{VarCorr} no longer prints residual variances for
      models with \code{dispformula=~0}
      \item the \code{model.matrix()} and \code{terms()} methods
      for \code{glmmTMB} objects have been slightly modified
    }
  } % user-visible changes
} % version 1.0.0

\section{CHANGES IN VERSION 0.2.3 (2019-01-11)}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item \code{ranef} now returns information about conditional variances (as
      attributes of the individual random effects terms) by default;
      this information can easily be retrieved by
      \code{as.data.frame(ranef(.))}.
      \item \code{coef} method now available: as in \code{lme4}, returns
      sum of fixed + random effects for each random-effects
      level. (Conditional variances for \code{coef} \emph{not} yet available.)
      \item simulate works for models with genpois family
      \item parametric bootstrapping should work, using
      \code{\link[lme4]{bootMer}} from the \code{lme4} package as a front end.
    } % itemize
  } % new features
  \subsection{BUG FIXES}{
    \itemize{
      \item models with multiple types of RE (e.g. ar1 and us)
      may have failed previously (GH #329)
      \item \code{predict} was not handling data-dependent predictors (e.g. \code{poly}, \code{spline}, \code{scale}) correctly
      \item \code{profile} now works for models without random effects
    }
  } % bug fixes
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item The value returned from \code{simulate} for binomial models
      is now a non-standard data frame where each element contains a
      two-column matrix (as in the base-R \code{\link{simulate}} method for
      binomial GLMS).
    } % itemize
  } % user-visible
} % version 0.2.3
\section{CHANGES IN VERSION 0.2.2 (2018-07-03)}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item REML is now an option (GH #352). It is typically only for
      Gaussian response variables, but can also be useful
      for some non-Gaussian response variables if used with caution
      (i.e. simulate a test case first).
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Because family functions are now available for all
      families that have been implemented in the underlying TMB
      code, specifying the \code{family} argument as a raw list (rather than as a family
      function, the name of a family function, or the output of such a
      function) is now deprecated.
    }
  }
}

\section{CHANGES IN VERSION 0.2.1 (2018-05-11)}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item likelihood profiles (via \code{profile}) and likelihood
      profile confidence intervals (via \code{confint(profile(.))})
      can now be computed;
      \code{confint(fitted,method="profile")} and
      \code{confint(fitted,method="uniroot")} (find CIs by using
      a root-finding algorithm on the likelihood profile)
      \item offsets are now allowed in the zero-inflation and dispersion
      formulas as well as in the main (conditional-mean) formula
      (if \code{offset} is specified as a separate argument, it applies
      only to the conditional mean)
      \item zero-truncated generalized Poisson \code{family=truncated_genpois}
      \item zero-truncated Conway-Maxwell-Poisson
      \code{family=truncated_compois}
      \item \code{predict} now allows \code{type} ("link", "response",
      "conditional", "zprob", "zlink")
    }
   }
   \subsection{BUG FIXES}{
     \itemize{
       \item built-in \code{betar()} family for Beta regression fixed
       (and name changed to \code{beta_family()}) (GH #278)
       \item fixed segfault in predict method when response is specified
       as two columns (GH #289)
       \item fixed summary-printing bug when some random effects have
       covariance terms and others don't (GH #291)
       \item fix bugs in binomial residuals and prediction (GH #307)
     }
   }
   \subsection{USER-VISIBLE CHANGES}{
     \itemize{
       \item in \code{predict.glmmTMB},
       the \code{zitype} argument has been rolled into the new
       \code{type} argument: \strong{default prediction type is now
	 "link" instead of "response", in order to match \code{glm()} default}
     }
   }
 }

