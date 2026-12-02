# Unspecified fit settings: sensitivity and conditional compatibility

Fresh calculations on 28 November 2026. The original Python Hyperphonon program and the physical lattice model were left unchanged.

A tested set of assumptions about the unpublished moment-error profile and interval construction reproduces the article's four displayed fit numbers at their printed precision. This is a **target-conditioned compatibility result**. It does not independently recover the authors' actual settings, demonstrate that the resulting interval is calibrated, or show that these weights predict unused data better.

## What stayed fixed

We retained {3,7}, central springs only, unit stiffness and mass, free boundaries, E0 = 9.1984, the ratios n = 8,…,15, and a degree-two expansion in 1/n. The data are bulk local moments; we did not substitute the finite-patch DOS or the unrelated energy cutoff 0.0836.

The final article reports Δ/E0 = 0.0687 ± 0.0007 and ω = 0.795 ± 0.004 at 99% confidence. Its numerical error array and final fitting weights were not available. The [arXiv v1 appended supplement](https://arxiv.org/html/2511.16328v1#S1.SS3) describes propagating independent raw-moment errors to diagonal ratio weights, but does not provide the error array used for the displayed fit. We use that fitting recipe as the primary comparison and label correlated-ratio fits separately. The final journal supplement was not inspected.

## A simple rounded assumption set that matches

Write μ_m for the raw local stiffness moment of order m. We tested the error family

```text
sigma_m = A E0^m (mu_m / E0^m)^beta m^alpha,  m >= 1
sigma_0 = 0
```

One compatible rounded setting is

```text
beta = 0.55
alpha = -2
A = 2.65e-7
```

For these supplied absolute standard deviations, we propagate errors to the ratios, use the inverse diagonal variances as fit weights, and form a Gaussian 99% interval from the absolute-error coefficient covariance. The covariance is not rescaled by the fitted residual variance in this convention.

| Quantity | Article | Calculated with the rounded settings |
| --- | ---: | ---: |
| Δ/E0 | 0.0687 | 0.0686949632 |
| 99% half-width for Δ/E0 | 0.0007 | 0.0006859607 |
| Frequency gap ω | 0.795 | 0.7949111583 |
| 99% half-width for ω | 0.004 | 0.0039688337 |

Both calculated expressions round to the article's displayed expressions. The error profile was explored using those displayed values. Its normalization was inferred from the reported interval, then rounded to the setting above; it was not independently measured from the numerical calculation. The resulting reduced chi-squared is about 1.44 under this assumed diagonal error model.

A continuous refinement gives beta = 0.5420706857 and A = 2.6502910311e-7 with alpha fixed at −2. That produces Δ/E0 = 0.0687000000 ± 0.0007000000 and ω = 0.7949402996 ± 0.0040499142. The extra digits merely describe the calibration, not improved physical accuracy.

The frequency and its interval are algebraically linked to the energy ratio and its interval. Thus the four printed numbers supply approximately **two independent constraints**, not four independent confirmations of the error model.

## How broad was the search?

We evaluated 5,978 raw-error profiles: 61 beta values from 0 to 1.5, 49 alpha values from −3 to 3, and two exact-moment masks. One mask sets only μ0's error to zero; the other also treats the analytically known μ1 = 3.5 and μ2 = 15.75 as exact. We evaluated residual-scaled Student-t and residual-scaled Gaussian intervals for each profile, giving **11,956 fit-and-interval combinations**.

None of those residual-scaled combinations matched all four printed values within half a final displayed decimal unit. Their Student-t central gap estimates spanned approximately 0.79160–0.80118. Equal ratio weighting, tested as a separate baseline, gives 0.789923 ± 0.004113.

A one-dimensional root search then selected an error-profile exponent that matches the central energy ratio, and the unspecified absolute error normalization was calibrated to the reported interval. This is the source of the compatible setting above. It is a different interval convention from the primary residual-scaled scan; no rows were silently dropped or replaced.

Several distinct profiles are compatible after calibrating their error scale. For example, (beta, alpha) approximately (0.23767, −2.5), (0.54207, −2), (0.84389, −1.5), and (1.14271, −1) all reproduce the central ratio and reported interval with different positive normalizations. Consequently the publication's printed numbers do not uniquely identify the missing error profile.

![Weight-profile sensitivity and conditional intervals](fit-sensitivity/fit-sensitivity.png)

## Numerical precision and other choices

We reconstructed bond coefficients in local frames aligned with an incident bond. The q directions are qth roots of unity, evaluated in Decimal arithmetic; integer direction labels were checked against the regular generated graph. Gram-matrix actions and inner products give moments through order sixteen using eight sparse actions. The eight-layer patch is deep enough for these moment orders.

The 50- and 80-digit computations agree to about 47 digits in their raw moments. Their float64 counterparts agree to approximately machine precision. Higher arithmetic precision does not move the equal-weight fit toward 0.795.

For the calibrated refined profile, holding its error scale fixed:

| Variation | Effect on the fitted frequency |
| --- | --- |
| E0 = 9.19835 to 9.19845 | About 0.79493957 to 0.79494103 |
| Previous benchmark cutoff 9.198475220331002 | About 0.79494140 |
| Raw moments rounded to 8 significant digits | About 0.79457597 |
| Raw moments rounded to 10 significant digits | About 0.79494949 |
| Raw moments rounded to 12 significant digits | About 0.79494029 |
| Raw moments rounded to 50 or 80 significant digits | Identical at the displayed precision |

Hence E0's last printed digits and ordinary high-precision arithmetic do not explain the original fit difference. Coarse rounding of raw moments can have a visible effect because the shifted-moment transformation involves cancellations.

Changing beta by ±0.05 and alpha by ±0.25 around the refined profile, while holding its absolute error scale fixed, gives ω approximately 0.79418–0.79565 and interval half-widths approximately 0.00273–0.00628. The central value is comparatively stable locally, while the interval remains sensitive to the assumed errors.

With the exact same calibrated weights but a residual-scaled Student-t interval with five residual degrees of freedom, the refined result is **0.794940 ± 0.007472**, rather than ±0.004050. This establishes that the interval convention matters independently of the best-fit central value.

We also varied nonlinear starting values and stopping tolerances while keeping the objective fixed. Converged nonlinear fits approach the exact linear-polynomial solution. Loose tolerances can leave frequencies around 0.759–0.796 in the tested starts, but with worse objective values. Such prematurely stopped solutions are not accepted as improved fits.

Finally, shared raw moments imply correlations among the ratios. Correlated-ratio sensitivity fits were recorded separately. The fully correlated matrix becomes ill-conditioned and requires an explicit numerical eigenvalue floor in this calculation. Those runs change the diagonal fitting convention, are sensitive to regularization, and are not evidence of the authors' intended procedure.

## Does closer numerical agreement improve prediction?

Not in the checks performed here. The target-conditioned refined weights have a leave-one-out raw-ratio RMSE of about 7.52e-5, compared with 4.70e-5 for equal weights. For the unused, safe ratio F16 = 1.1433351222066852, the refined matching fit errs by about 1.32e-4; the equal-weight fit errs by about 9.80e-6.

These checks do not prove which infinite-volume spectral-edge estimate is most accurate. They show that matching the article's rounded gap and interval is not, by itself, evidence of a better predictive fit. The assumed error scale is also about 1.2 billion machine-epsilon units in the chosen normalization, far larger than the numerical errors observed in the high-precision moment calculation. It should not be attributed to float64 roundoff without further evidence.

No physical parameter was adjusted to reconcile the separate 5–6% versus approximately 14.8% finite mode-fraction discrepancy. A fitted frequency near 0.795 still corresponds to an energy near 0.632, not 0.0836.

## Reproducibility and data

Run from `hyperphonon-site/` after preparing the eight-layer patch JSON using the earlier benchmark. Python 3.9+, NumPy, and SciPy are required; the high-precision implementation uses Python's standard Decimal module.

```sh
python3 validation/exact_bulk_moments.py /tmp/hyperphonon-2026-patches.json --out validation/fit-sensitivity
python3 validation/fit_sensitivity.py validation/fit-sensitivity/exact-moments.json --out validation/fit-sensitivity
python3 validation/fit_compatibility.py validation/fit-sensitivity/exact-moments.json --out validation/fit-sensitivity
python3 validation/test_fit_sensitivity.py
python3 validation/plot_fit_sensitivity.py
```

Nine additional automated checks pass: high-precision trigonometry, known first moments, independent recurrence agreement, propagated-error gradients, the previous equal-weight baseline, interval scaling, the exact conditional match, the residual-interval distinction, and the rounded compatible settings. These optional checks are separate from the 47 browser-application checks. The original Python application was not modified.

Data and settings:

- [Compatibility settings and qualifications](fit-sensitivity/compatibility.json)
- [Rounded compatible settings](fit-sensitivity/rounded-compatible-settings.json)
- [Primary scan summary](fit-sensitivity/summary.json)
- [All 11,956 primary combinations](fit-sensitivity/weight-scan.csv)
- [High-precision raw moments](fit-sensitivity/exact-moments.csv)
- [Calibrated raw-moment error array](fit-sensitivity/calibrated-raw-errors.csv)
- [Calibrated ratios and weights](fit-sensitivity/calibrated-ratios-and-weights.csv)
- [Alternative compatible profiles](fit-sensitivity/nonunique-compatible-profiles.csv)
- [Nearby error profiles at fixed error scale](fit-sensitivity/absolute-error-nearby.csv)
- [Precision and cutoff sensitivity](fit-sensitivity/absolute-error-sensitivity.csv)
- [Nonlinear optimizer sensitivity](fit-sensitivity/nonlinear-solver-sensitivity.csv)
- [Unused-moment predictive check](fit-sensitivity/held-out-moment.csv)
