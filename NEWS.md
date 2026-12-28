# EvalEmulateSurv 0.3.0

## New functions

* `comparestats()` compares summary statistics between the two data sets: the
  median survival time, the survival probability at given times, the
  restricted mean survival time, and, when `arm_var` is given, the hazard ratio
  between treatment arms. It reports the difference and the relative absolute
  error of each statistic, and the maximum relative absolute error over the
  strata, arms, and confidence limits, as in Equations (1) and (2) of Zhao et
  al. (2025).
* `bootref()` gives a reference for the size of the metrics: the distribution
  of NAUC, K-S distance, and RMSE between the original data and random draws of
  patients from the original data, and the percentile of the observed values in
  that distribution.
* `summarymulti()` evaluates several emulated data sets against one original
  data set and reports the mean, SD, minimum, and maximum of the metrics and of
  the statistics of `comparestats()`.
* The results of the new functions have `print()` methods for plain text and
  `kable` output.

## Other changes

* `survival` has moved from Suggests to Imports. It is used only for the Cox
  model in `comparestats()`.

# EvalEmulateSurv 0.2.0

## Changes in results

* `nauc()` computes the exact integral of the absolute difference between the
  two KM step functions by default. Version 0.1.0 used the right-endpoint sum
  printed in Zhao et al. (2025), which can be several times the integral when
  the two curves are close and the sample size is small. The new argument
  `method_int = "right"` (`nauc_method_int` in `summarytable()` and `kmplot()`)
  reproduces the earlier values.
* `km_est()`: the median survival time and its confidence limits use the
  conventions of `quantile()` for `survival::survfit` objects. When the curve
  is exactly 0.5 over an interval, the midpoint is returned, and the upper
  limit is `NA` when the upper band does not reach 0.5 before S(t) = 0. The
  confidence band is `NA` where S(t) = 0.
* Weighted aggregates of `nauc()`, `ksdist()`, and `rmse()` leave out strata
  that are empty in one group from the denominator as well as the numerator.
* Rows with a missing subgroup value are no longer counted in the sample size
  of every stratum.
* `kmplot()` with `tau = NULL` uses the maximum observed time of the whole data
  for all panels, as `nauc()`, `ksdist()`, and `summarytable()` do.
* `ksdist()` returns `t_max_gap = NA` when the two curves are identical, and
  takes events at time 0 into account.

## Bug fixes

* `summarytable()` no longer stops with an error when a stratum is empty in one
  group; the stratum is skipped with a warning.
* The event column is checked: factors and characters are converted by their
  labels, and any coding other than 0/1 (or logical) raises an error instead of
  giving wrong event counts.
* Rows with a missing time or event are removed with a warning, and `n` is the
  same in all functions.
* `kmplot()` draws each curve up to the last observed time of the group, shows
  `tau` without rounding it to an integer, extends the x-axis when `tau`
  exceeds the observed range, and no longer gives a warning about
  `inherit.aes`.
* `nauc()` and `ksdist()` warn about a large `tau` once for the whole data
  instead of once per stratum.
* `print()` for `EvalMetrics` objects shows confidence levels such as 97.5%
  correctly, escapes special characters in LaTeX and HTML tables, and prints a
  subset of the columns as a plain `data.frame`.

## Other changes

* The license is now GPL (>= 2).
* Internal helpers shared by the metric functions are kept in one place, and
  the tests are organised by function, with expected values computed
  independently of the package.
* References, benchmark values, and the description of the KM step function in
  the documentation were corrected.

# EvalEmulateSurv 0.1.0

## Initial release

### New functions

* `gen_dummy_data()` -- generates dummy individual patient data (IPD) for
  examples and testing, with survival times drawn from exponential
  distributions and covariates SEX and REGION.

* `load_ipd()` -- loads IPD from a `data.frame`, tibble, `.csv` file, or
  single-object `.RData` / `.rda` file into a plain `data.frame`.

* `km_est()` -- computes Kaplan-Meier step functions for two groups without
  relying on the `survival` package. Returns KM survival estimates with
  Greenwood variance and pointwise confidence bands (`surv_lo`, `surv_hi`),
  plus descriptive statistics per group (`desc1`, `desc2`): sample size,
  event count, censored count, event rate, median survival time, and
  its confidence interval (Greenwood + log transformation, equivalent to
  `survival::survfit` with `conf.type = "log"`).

* `nauc()` -- computes the Normalised Area Under the Curve (NAUC) between
  two KM estimates, with support for subgroup variables and N-way interaction
  terms.

* `ksdist()` -- computes the Kolmogorov-Smirnov (K-S) distance between two
  KM estimates, with support for subgroup variables and N-way interaction
  terms.

* `rmse()` -- computes the Root Mean Square Error (RMSE) between two KM
  estimates evaluated at evenly spaced time points, with support for subgroup
  variables and N-way interaction terms.

* `kmplot()` -- draws Kaplan-Meier plots with NAUC, K-S distance, and RMSE
  annotations using `facet_wrap()`, supporting subgroup variables and N-way
  interaction terms.

* `summarytable()` -- computes all three metrics together with descriptive
  survival statistics (sample size, event count, median survival time with
  confidence interval) for the overall population and subgroup variables in a
  single call. Returns an `EvalMetrics` S3 object with a formatted `print()`
  method supporting plain text, `kable`, and HTML output via `kableExtra`.
