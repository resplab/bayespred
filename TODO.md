# TODO

Development notes. Kept in git, excluded from the built package via
`.Rbuildignore`. Moved from msadatsafavi/bayespred_dev on 2026-12-18 and
updated for 0.2.0.

## Conventions

- Naming (decided 2026-12-18, before the first CRAN release): snake_case
  everywhere. The package's own functions take the `bpm_` prefix
  (`bpm_fit()`, `bpm_check()`, `bpm_project()`, `bpm_plan()`, `bpm_spec()`);
  `bpm()` itself is a single token. Generic building blocks have plain
  snake_case names without the prefix (`log_f()`, `bayes_ridge()`, `iecv()`,
  `nb()`). Classes match their constructors (`bpm_fit`). Not `bp_`, which the
  CRAN package bp (blood pressure) uses and clinicians read as blood pressure.
  The package keeps the name bayespred.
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
  - Model options move from `bpm_fit()`'s `...` into the constructor. Today
    `ties` (default "breslow", unlike `coxph()`'s "efron") passes silently
    through `...` to `coxph()`. `...` can then reject stray arguments, as
    `bpm_posterior()` and `bpm_likelihood()` do.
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
- [ ] The prior errors in `.bpm_fit_cox()` / `.bpm_fit_survreg()` call log-F and
  Jeffreys "logistic-specific"; not true for Cox. Fix when the above lands.
  Until then `family = "cox"` needs `prior = flat()` explicitly, since the
  default prior is `bayes_ridge()`.

## Competing risks

The outcome is `Surv(time, event)` with `event` a factor whose first level is
censoring, as in survival. `family = "cox"` already rejects such an outcome.

- [ ] **Fine–Gray first.** `bpm_fit(Surv(time, event) ~ ..., family =
  fine_gray())` fits one Fine–Gray model per cause; `fine_gray(cause = )`
  fits just one. `bpm_posterior(fit, time = 5, cause = "relapse")` returns an
  ordinary `bpm`, (log H0k(t), b_k) with a cloglog link, so `predict()`,
  `bpm_check()`, `bpm_project()` and deployment are unchanged. Work needed:
  - `survival::finegray()` returns weighted (start, stop] data;
    `.breslow_parts()` and the Tsiatis covariance assume unweighted
    right-censored risk sets and must be generalised.
  - The censoring weights are estimated; ignore that in the variance (standard
    practice) and document it.
  - log-F augmentation carries over (still a weighted Cox partial likelihood).
  - Document that separately fitted Fine–Gray CIFs can sum to more than 1.
- [ ] **Cause-specific hazards later, same call pattern.**
  `family = cause_specific(aft("weibull"))` or `cause_specific(cox_ph())`.
  - `bpm_posterior(fit, time = )` returns a sibling class `bpm_cr` holding all
    causes. `predict(post, newdata, cause = )` gives the PM of CIF_k(t | x) by
    a K-dimensional integral (Gauss–Hermite grid for K <= 3, Monte Carlo
    beyond); without `cause`, one column per cause plus event-free.
  - Prefer parametric models per cause: Cox baselines over [0, t] would leak
    event times.
  - Per-cause priors (`prior = list(relapse = ..., death = ...)`) later.
- [ ] Design `bpm_posterior(fit, time = , cause = )` with Fine–Gray, so
  cause-specific hazards slot in without changing how anyone calls it.
- [ ] Validation needs observed CIFs from the Aalen–Johansen estimator, not
  Kaplan–Meier; extend `bpm_check()`.

## Missing predictors: multiple imputation at fit time

- [ ] **`bpm_fit()` on multiply imputed data.** Resolve the imputation at fit
  time into one ordinary `bpm`, so `predict()`, `bpm_posterior()`,
  `bpm_project()`, `bpm_check()` and deployment are unchanged. Agreed design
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
  - `bpm_project()`: the stacked imputed data with weights 1/m.
    `bpm_likelihood()`: pooled the same way. `bayes_ridge()`: each imputation
    picks its own REML penalty; that variation goes into B.
  - Docs: include the outcome in the imputation model; impute raw variables
    and let `bpm_fit()` build spline and interaction columns; recommend m >= 20
    or m at least the percentage of incomplete cases.
  - Open: in-sample `predict(fit)` for an imputed fit. Either average the PM
    across imputations for each row, or require `newdata` (leaning: require).
  - Prior art and test references (2026-12-18):
    - `rms::fit.mult.impute()` (after `Hmisc::aregImpute()`): one call fits
      every imputation and returns an ordinary model with the Rubin-pooled
      full covariance. The interface to emulate.
    - `mitools::MIcombine()` pools a list of fits from `coef()` and `vcov()`
      with full matrices: check our pooled mean and covariance against it.
- [ ] **Later: missing predictors at prediction time.** Prior art:
  tidymodels' `recipes` (`step_impute_bag()`, `step_impute_knn()`, ...)
  estimates a single-imputation model inside each resample and stores it in
  the fitted workflow, so new rows are imputed automatically at `predict()`.
  Our alternative: integrate the missing predictors out of the PM using a
  stored predictor mean and covariance (Hoogland et al. 2020); not yet
  agreed.

## Validation plans: imputation + internal-external cross-validation

- [ ] **A plan object that is built, then run.** Agreed design (2026-12-18):
  - Core: one constructor with named arguments, since the components have no
    order:
    `plan <- bpm_plan(model = bpm_spec(Y ~ x1 + x2, family = "cox", prior =
    "bayes_ridge"), impute = \(d) mice(d, m = 20), scheme = iecv(~ region),
    metrics = c("auc", "cal_slope", "oe", nb(z = 0.1)), horizon = 1)`;
    `update(plan, scheme = loo_cv())` changes one component.
  - Optional `+` layer on top, ggplot-style, implemented as a thin call to
    `update()`: `bpm_spec(...) + impute(...) + iecv(~ region) +
    metrics(...) + horizon(1)`. A repeated `metrics()` adds; a repeated
    scheme or horizon replaces, with a message. Not a pipe: `|>` implies an
    order the components do not have.
  - Running is always explicit: `res <- run(plan, data)`, never on print.
    Document only `run(plan, data)`: `|>` binds tighter than `+`, so
    `plan + iecv(~ region) |> run(df)` would run `iecv()` alone.
  - `bpm_spec()` is lazy (no fitting), because IECV refits once per held-out
    cluster. The horizon belongs to the evaluation, not the fit.
  - Data comes last, so a plan is reusable, printable and citable in a
    methods section.
- [ ] **What `run()` does for each held-out cluster:** impute within the fold
  (mice's `ignore =` imputes the held-out rows without letting them inform
  the imputation model), or reuse a precomputed `mids` if the user chooses to
  impute once; fit on each imputed development set; predict the held-out
  cluster's PM risk at `horizon`; compute each metric and its SE per
  imputation; Rubin-pool on the transformed scale (logit AUC, log O/E;
  Debray et al.); then random-effects meta-analysis across clusters.
- [ ] **Result:** one meta-analysis per metric (pooled estimate, tau, CI,
  prediction interval); `res$by_cluster` with the per-cluster Rubin-pooled
  estimates; `plot(res)` forest plots.
- [ ] **Final model separately:** `fit(plan, data)` fits on all clusters and
  pooled imputations, giving the deployable `bpm`. IECV estimates the
  performance of the procedure, not of this model (as in TRIPOD-Cluster).
- [ ] Dependencies: `mice` in `Suggests`; meta-analysis implemented in the
  package (REML + prediction interval), `metafor` optional for tests.
- [ ] Depends on the imputation pooling above. A 0.3.x item; overlaps with
  the planned varcomp validation function, whose metrics could live here.

## Projection

- [ ] `bpm_project()` for survival fits at a horizon. Currently an error; the
  projection machinery is logit-specific.
- [ ] `type = "full"` (reserved; currently an error).

## Maybe later: tidymodels

Little benefit for now (2026-12-17): the API already follows `predict.glm()`,
and cross-validation is a short loop over `bpm_fit()`. If ever done, only in
`Suggests`, with methods registered when the other package is loaded.

- broom-style `tidy()` (coefficients with intervals), `glance()` (n, events,
  prior, fit method) and `augment()` (PM predictions and SEs), via the small
  `generics` package.
- A parsnip engine, e.g. `logistic_reg() |> set_engine("bayespred")`, with
  `prior`, `m` and `method` as engine arguments; survival through
  `censored`, where `eval_time` corresponds to `bpm_posterior(fit, time = )`.

## Housekeeping

- [ ] Cox formulas with `strata()` / `cluster()`: check how these specials
  behave in the prediction terms (unverified).
- [ ] Add `vignettes/*.html` build artefacts to `.gitignore`.
