# Changelog

## misclassCRC 0.1.0

- Initial version of the package.
- [`crc_fit()`](https://ojalab.ue.poznan.pl/misclassCRC/reference/crc_fit.md)
  fits log-linear capture-recapture models to two or more linked data
  sources, with optional:
  - latent classes,
  - correction for misclassification of categorical covariates using
    known confusion matrices,
  - a zero-truncated Poisson or negative binomial outcome that may be
    missing, right-censored, or interval-censored.
- Parameters are estimated with an EM algorithm, which can be tuned with
  `control` and monitored with `verbose`.
- [`predict()`](https://rdrr.io/r/stats/predict.html) estimates the
  population size and the outcome total, either for the whole population
  or for subpopulations defined by categorical variables and latent
  classes.
- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods for fitted
  models and predictions.
- Example datasets `crc_example` and `crc_confusion`.
