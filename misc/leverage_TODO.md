# Leverage / hatvalues (PR #1065): status and to-do

## Where things stand (2026-11-29)

- `hatvalues(model, type = "full")` is Kasper's three-path calculation. Checked against brute-force refits for rr nbinom2, Poisson GLMM and LMM.
- `hatvalues(model, type = "conditional")` holds covariance/dispersion parameters fixed and treats `beta`/`betazi` jointly with the random effects (the `lme4` definition). It needs no `newton()` and no third derivatives.
  - Matches `lme4::hatvalues()` for LMMs to about 1e-6.
  - For GLMMs it is within about 1e-4 of the exact "re-estimate beta only, via the Laplace marginal likelihood" leverage.
  - Memory for an rr nbinom2 model with nobs = 8000: 556 MB and 1.7 s.
  - Works for fits with the RTMB back end (`useRTMB(TRUE)`) as well as TMB. The RTMB objective closes over its data, so `obj$retape()` can't move `yobs` into the parameters; instead `lev_tapes_rtmb()` builds two new RTMB objects from modified copies of that data. With `yobs` as a parameter the template takes its numeric values from `data$yobs_value`. The two back ends agree to ~1e-8 (LMM) and ~1e-15 (Poisson, ZI Poisson, nbinom2, mapped `beta`).
  - On the TMB back end, retaping now keeps a `map` (TMB stores mapped parameters in `env$parameters` as reduced vectors with `map`/`shape` attributes, which `parList()` drops). Both versions now set the fitted values in place (`set_par_values()`); with fixed or tied `beta` they give the leverages of the equivalent unmapped fit.

## Diagnosis of the memory blow-up for rr models

- All of the cost is in `F$laplace(r)$newton(p)` (path 1, y -> theta_hat). `F$laplace(r)` alone costs almost nothing.
- Memory grows as about 68 KB x nobs x ntheta for rr nbinom2, and about 30 KB x nobs x ntheta for a `diag()` control with the same number of random effects.
  - For rr, ntheta is about ntax*d, so memory grows roughly quadratically in the number of taxa: about 200 GB for ntax = 200, nsubj = 40, d = 2.
- The rr Hessian of the random effects (Hbb) is not dense: it is block-diagonal with d x d blocks per subject. The non-spherical rr reparameterization therefore wouldn't help.
- `TMB::config(tmbad.atomic_sparse_log_determinant = 1)` fails in `newton()` with "Inverse subset: order 2 not yet implemented".
- Retaping with `ADreport = TRUE` also builds `ADGrad` for the nobs-output prediction function unless `env$type` is restricted to `"ADFun"`. That costs several GB on large models. The conditional code restricts it; the full code does not yet.

## To do

### Testing
- [ ] Check thoroughly that `hatvalues()` and `rstudent()` do *not* corrupt the original fit, for both types, both back ends, and a range of models (RE/no RE, ZI, dispformula, `map`, rr, binomial with size > 1, `na.exclude`, weights). Compare a full snapshot of `obj$env` (`par`, `last.par*`, `value.best`, `parameters`, `data`, `type`, `ADreport`, `random`, ...) and the output of the downstream methods (`fitted`, `residuals`, `predict` with and without `se.fit`, `vcov`, `summary`, `ranef`, `confint`, `simulate` with a seed, `profile`, `logLik`, `update`), without evaluating `obj$fn()` in between, since that repairs `last.par.best` and hides damage. Also check after an error inside `hatvalues()`.
  - Found so far (fixed): on the TMB back end the final `obj$retape()` reset `last.par.best`, `last.par` and `value.best` to the starting values, so `fitted()`/`residuals()` (and therefore `rstudent()`) used all-zero parameters afterwards. The old "object usable" test missed it because it called `obj$fn(fit$par)` before `predict()`. `tmb_restorer()` now restores them; `test-hatvalues.R` checks the state and several methods for one Poisson GLMM.
- [x] `tests/testthat/test-hatvalues.R` covers: the default `type`; vs `lme4::hatvalues` for an LMM on both back ends; vs `lme4`'s formula with working weights for binomial and Poisson GLMMs (`lme4::hatvalues()` itself is wrong for GLMMs, lme4/lme4#1034); vs `glm()` for binomial with size > 1; vs `lm()` for a no-RE model (both types); `diag = FALSE` diagonal vs `diag = TRUE` (both types, LMM and Poisson GLMM); brute-force refits (both types, LMM and Poisson GLMM; `skip_on_cran()`); TMB vs RTMB for Poisson, ZI and mapped-`beta` GLMMs; mapped vs equivalent unmapped fits; `rstudent()` vs `glm()` (Gaussian, Poisson, binomial, `na.exclude`, zero weights); and that the object is left unchanged.
- [ ] Brute-force step size: eps must be large relative to the optimizer tolerance *on the response scale*. With eps = 1e-4 the refit stops at its starting optimum (identical leverages for different observations in an LMM), and eps = 1e-2 on `sleepstudy` (y ~ 300) still gave the full version 2.5% errors. The test uses eps = 0.01 * sd(y) and positive responses (Poisson y - eps must be >= 0). `leverage_brute()` (misc/leverage_funs.R) defaults to 1e-3, so check earlier comparisons made with it.
- [ ] More families and model types:
  - Beta, Gamma, Tweedie, truncated families;
  - `dispformula` with random effects;
  - zero-inflation with random effects (works; negative hat values for y = 0 appear in both versions and look genuine, but need a sanity check);
  - `weights`, offsets, NA handling (`na.exclude`).
- [ ] Discrete responses: decide whether d mu / d y is the right definition. The derivative is taken as though y were continuous.
- Non-canonical links: the derivatives use the observed Hessian, so for no-RE models they differ slightly from `glm()`'s hat values, which use Fisher weights (Gamma/log: max difference 4e-3, sum 1.977 vs 2). Observed is probably the more accurate; documented in `?hatvalues.glmmTMB`.
- [ ] Scaling of the conditional version beyond nobs = 8000 (e.g. ntax = 400). Also models with many fixed effects (e.g. `0 + taxon` intercepts), where the `beta` row of Hxx is dense.

### Code
- [x] Binomial responses gave all-zero hat values: TMB's `dbinom_robust()` atomic (and `RTMB::dbinom_robust()`) is bound with derivative mask `001`, so d loglik / d k is zero. `glmmtmb::dbinom_robust()` (glmmTMB.cpp) and `dbinom_robust_rtmb()` use the same formula through `logspace_add()` when k is an AD variable (TMB's `dnbinom_logit()` pattern), so ordinary fits are unchanged. Hat values for binomial-type families are scaled by `size` (d fitted proportion / d observed proportion); they now match `glm()`.
- [ ] Report the zero k-derivative of `dbinom_robust()` upstream (TMB and RTMB; Kasper). Suggest the `CppAD::Variable(k)` branch, which costs nothing for constant k, rather than changing the mask to `101`, which would add an active variable to every binomial fit. Check whether TMB's Gaussian-approximation OSA residuals (`oneStepPredict(method = "fullGaussian"/"oneStepGaussian")`) for binomial models are affected. glmmTMB keeps its own copy until a TMB release has the fix.
- [x] Restrict `env$type` to `"ADFun"` in the full version too. Values unchanged; no memory difference on a 4000-obs Poisson GLMM (there `newton()` dominates); not yet measured on a large rr model.
- [ ] Full version for rr models: restrict path 1's `newton()` to a subset of parameters, or compute J by the implicit function theorem from the fitted Hessian of the fixed effects.
- [x] Removed the `requireNamespace()`/`dyn.load()` preamble (RTMB is in Imports; `RTMB::` calls load its DLL). What remains is the binary-compatibility requirement below.
- [ ] `TMB:::solveSubset` is private: export it from TMB or copy it.
- [ ] `src/Makevars`: `RTMB::GetTape()` on a TMB-back-end fit hands glmmTMB's tape pointer to RTMB's DLL, so glmmTMB must be built like RTMB (TMBad, no OpenMP, `-DTMBAD_INDEX_TYPE=uint64_t`); `-DTMB_MAX_ORDER=4` is needed for `newton()`. These changes must be resolved before merging. Option: compute on an RTMB-back-end version of the model (whose tapes live in RTMB's DLL), which the conditional version now supports, and leave `Makevars` alone. Still to check: the RTMB back end's coverage of families/covariance structures, and whether RTMB's own build allows `newton()` to the order the full version needs.
- [ ] rr terms allocate ntax x nsubj spherical u's, but only d x nsubj enter the linear predictor. Map the rest off, or allocate rank x blockReps (separate PR: touches startVals, ranef, simulate, fix_simcode).
- [x] `rstudent.glmmTMB` follows `stats:::rstudent.glm` in current R: Pearson residuals / sqrt(1 - h), and also / sigma(-i) (leave-one-out, from Pearson residuals, df = n - sum(h) - 1) when the Pearson residuals leave out an estimated dispersion (`pearson_unscaled()` and `estDisp()`: Gaussian, Gamma). `NA` for zero weights; `na.exclude` pads (and `hatvalues()` pads too); names from `residuals()`. Takes `type`. Matches `glm()` to ~1e-5. For RE models sigma(-i) is a no-refit approximation. Note `lme4::rstudent.merMod` still uses the older deviance-based formula / `sigma(model)`.
- [x] Pre-existing bug found on the way (also on master): `residuals.glmmTMB()` didn't pad the weights with `na.exclude`, so weighted Pearson/deviance residuals were misaligned (GH #1384; fixed here with `napredict()`).
- [x] Default `type` is now "conditional" (much cheaper, matches `lme4`); "full" is available on request.
