# TODO

Development notes. Kept in git, excluded from the built package via
`.Rbuildignore`. Moved from msadatsafavi/bayespred_dev on 2026-12-18 and
updated for 0.2.0.

## Conventions

- Exported names must not clash with common packages. Hence `bayes_ridge()`:
  `ridge()` clashes with survival, and `bridge()` reads as bridge sampling.
  For future priors avoid `normal()` (rstanarm) and `gaussian()` (stats).
- The same holds for the family constructors below: brms exports `cox()`,
  `weibull()` and `lognormal()`, rstanarm exports `exponential()`, and mgcv
  has `cox.ph()`.

## Planned for 0.3.0

- [ ] varcomp methods, as a single validation function. After the Stat Med
  revision, and at least one to two months after CRAN acceptance.

## Families and priors

- [ ] **`family` takes a string or a constructor**, as `prior` does. Strings
  stay valid, so this is non-breaking. Proposed constructors (2026-12-18):
  `cox_ph(ties = )`, `aft(dist = )` for "weibull", "exponential", "lognormal"
  and "loglogistic", `fine_gray(cause = )`, and `cause_specific(<family>)`.
  - Model options move from `bpmfit()`'s `...` into the constructor. Today
    `ties` (default "breslow", unlike `coxph()`'s "efron") passes silently
    through `...` to `coxph()`. `...` can then reject stray arguments, as
    `posterior()` and `likelihood()` do.
  - Roles: `family` says which model, `prior` how much shrinkage, and `time`
    (and `cause`) where to package it.
  - Do this together with the Cox priors, not before CRAN.
- [ ] **More families via mgcv's REML ridge (`bayes_ridge()`):** linear
  (`gaussian`); Cox (`cox.ph`, wired into the existing baseline-hazard and
  horizon code); lognormal and log-logistic AFT (`cnorm`, `clog`). Weibull and
  exponential AFT need a custom penalised fit.
- [ ] **Cox + Jeffreys** via `coxphf` (Firth for Cox).
- [ ] **Cox + log-F** via data augmentation. Agreed design:
  - Per coded column j (design-matrix scale, so each factor dummy), two
    pseudo-strata, every record weighted m/2:
    - A_j: record with x_j = 1 (other x = 0) fails at t = 1; record with all
      x = 0 censored at t = 2. Contributes expit(b_j)^(m/2).
    - B_j: roles swapped. Contributes (1 - expit(b_j))^(m/2).
  - Times staggered (1, 2) so each stratum has exactly one event and the ties
    method is irrelevant.
  - Weight both records in a stratum, not only the failing one; the common
    weight then cancels up to a constant.
  - Fit with the design matrix plus `strata()`, not the user formula.
    Pseudo-strata must not collide with any user `strata()`.
  - Breslow quantities (H0, sigma^2_H, d_vec) from the real records only, with
    b_hat and V from the augmented fit.
  - Document: the Tsiatis delta method is derived for the MLE; using the
    posterior V is the same pragmatic Laplace step used elsewhere.
- [ ] The prior errors in `.bpmfit_cox()` / `.bpmfit_survreg()` call log-F and
  Jeffreys "logistic-specific"; not true for Cox. Fix when the above lands.
  Until then `family = "cox"` needs `prior = flat()` explicitly, since the
  default prior is `bayes_ridge()`.

## Competing risks

The outcome is `Surv(time, event)` with `event` a factor whose first level is
censoring, as in survival. `family = "cox"` already rejects such an outcome.

- [ ] **Fine–Gray first.** `bpmfit(Surv(time, event) ~ ..., family =
  fine_gray())` fits one Fine–Gray model per cause; `fine_gray(cause = )`
  fits just one. `posterior(fit, time = 5, cause = "relapse")` returns an
  ordinary `bpm`, (log H0k(t), b_k) with a cloglog link, so `predict()`,
  `bpmcheck()`, `bpmproject()` and deployment are unchanged. Work needed:
  - `survival::finegray()` returns weighted (start, stop] data;
    `.breslow_parts()` and the Tsiatis covariance assume unweighted
    right-censored risk sets and must be generalised.
  - The censoring weights are estimated; ignore that in the variance (standard
    practice) and document it.
  - log-F augmentation carries over (still a weighted Cox partial likelihood).
  - Document that separately fitted Fine–Gray CIFs can sum to more than 1.
- [ ] **Cause-specific hazards later, same call pattern.**
  `family = cause_specific(aft("weibull"))` or `cause_specific(cox_ph())`.
  - `posterior(fit, time = )` returns a sibling class `bpm_cr` holding all
    causes. `predict(post, newdata, cause = )` gives the PM of CIF_k(t | x) by
    a K-dimensional integral (Gauss–Hermite grid for K <= 3, Monte Carlo
    beyond); without `cause`, one column per cause plus event-free.
  - Prefer parametric models per cause: Cox baselines over [0, t] would leak
    event times.
  - Per-cause priors (`prior = list(relapse = ..., death = ...)`) later.
- [ ] Design `posterior(fit, time = , cause = )` with Fine–Gray, so
  cause-specific hazards slot in without changing how anyone calls it.
- [ ] Validation needs observed CIFs from the Aalen–Johansen estimator, not
  Kaplan–Meier; extend `bpmcheck()`.

## Missing predictors: multiple imputation at fit time

- [ ] **`bpmfit()` on multiply imputed data.** Resolve the imputation at fit
  time into one ordinary `bpm`, so `predict()`, `posterior()`,
  `bpmproject()`, `bpmcheck()` and deployment are unchanged. Agreed design
  (2026-12-17):
  - `data` accepts a `mids` object (`mice` in `Suggests` only; convert with
    `mice::complete(data, "all")`) or a list of completed data frames, so any
    imputation tool works.
  - No `impute =` argument: the imputation model is the analyst's choice.
  - Pool with full matrices. Mean: b_bar. Covariance: `pool = "rubin"`
    (default) gives T = W_bar + (1 + 1/m) B; `pool = "mixture"` gives
    W_bar + ((m - 1)/m) B, the moment-matched mixture of the m posteriors
    (Zhou & Reiter 2010).
  - Pool in bayespred, not via `mice::pool()`, which (to verify) works term
    by term and does not return the full covariance the PM integral needs.
  - Store m, the pooling rule, B and W_bar (fraction of missing information),
    optionally the per-imputation fits; `print()` shows m and the FMI.
  - `bpmproject()`: the stacked imputed data with weights 1/m.
    `likelihood()`: pooled the same way. `bayes_ridge()`: each imputation
    picks its own REML penalty; that variation goes into B.
  - Docs: include the outcome in the imputation model; impute raw variables
    and let `bpmfit()` build spline and interaction columns; recommend m >= 20
    or m at least the percentage of incomplete cases.
  - Open: in-sample `predict(fit)` for an imputed fit. Either average the PM
    across imputations for each row, or require `newdata` (leaning: require).

## Projection

- [ ] `bpmproject()` for survival fits at a horizon. Currently an error; the
  projection machinery is logit-specific.
- [ ] `type = "full"` (reserved; currently an error).

## Maybe later: tidymodels

Little benefit for now (2026-12-17): the API already follows `predict.glm()`,
and cross-validation is a short loop over `bpmfit()`. If ever done, only in
`Suggests`, with methods registered when the other package is loaded.

- broom-style `tidy()` (coefficients with intervals), `glance()` (n, events,
  prior, fit method) and `augment()` (PM predictions and SEs), via the small
  `generics` package.
- A parsnip engine, e.g. `logistic_reg() |> set_engine("bayespred")`, with
  `prior`, `m` and `method` as engine arguments; survival through
  `censored`, where `eval_time` corresponds to `posterior(fit, time = )`.

## Housekeeping

- [ ] Cox formulas with `strata()` / `cluster()`: check how these specials
  behave in the prediction terms (unverified).
- [ ] Add `vignettes/*.html` build artefacts to `.gitignore`.
