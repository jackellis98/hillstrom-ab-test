# Milestone 5: variance reduction (secondary)

Whether adjusting for pre-treatment covariates makes the milestone 4 estimates more precise.

- **Plan:** [preregistration.md](preregistration.md) §8, with the clarifications in deviation D-2
  (K1–K9), committed before any milestone 5 code.
- **Code:** [`scripts/05_variance_reduction.py`](../scripts/05_variance_reduction.py) at commit `1ca53da`,
  run **once**. Its output was committed untouched in `7a79083`: [`results/m5/`](../results/m5/).
- **Data check:** the data hash and arm counts matched the pre-registered values, and the
  unadjusted fits reproduced the milestone 4 estimates and standard errors
  ([`m4_reproduction.md`](../results/m5/m4_reproduction.md)).

## What we did

For each metric (visit, conversion, spend) and each comparison (C1 mens − control,
C2 womens − control, C3 mens − womens), we fitted a regression of the outcome on the arm and
the §8 covariates: recency, log(history), past mens and womens purchases, newbie, zip_code
and channel. Following Lin (2013), the covariates are centered and interacted with the arm.
Standard errors are HC2 robust standard errors. Intervals are 98.33%, with Holm across C1–C3
within each metric, as in milestone 4. These estimates are secondary: the unadjusted
milestone 4 results decide every conclusion (D-2/K7).

## Predicted vs observed narrowing

The prediction is 1 − √(1 − R²), using the control-arm R² from milestone 2.

| Metric | Predicted | Observed (C1 / C2 / C3) |
|---|---|---|
| Visit | 1.48% (§8: "about 1.5%") | 1.48% / 1.41% / 1.42% |
| Conversion | 0.12% (derived from milestone 2) | 0.11% / 0.07% / 0.06% |
| Spend | 0.07% (derived from milestone 2) | 0.11% / −0.07% / 0.11% |

The visit prediction held almost exactly. For conversion and spend the covariates explain
almost nothing, so the change in interval width is effectively zero. Spend C2 came out
slightly wider than the unadjusted interval: with a covariate this weak, the cost of
estimating about 18 extra coefficients outweighs the small gain. Full table:
[`narrowing.md`](../results/m5/narrowing.md).

## No meaningful shifts in the estimates

Every adjusted estimate is within 0.21 standard errors of its unadjusted value. The largest
shift is visit C3, from +3.14 pp to +3.06 pp. Spend estimates moved by at most about half a cent ($0.005).
This is what randomization predicts: the arms were balanced on these covariates
(milestone 2, max |SMD| 0.016), so adjusting for them changes little.

## Milestone 4 conclusions unchanged

No Holm decision, visit category or "interval excludes 0" result differs from milestone 4.

- **Visit:** all three comparisons are still meaningful positive. The adjusted 98.33%
  intervals are C1 [6.82, 8.42] pp, C2 [3.78, 5.31] pp and C3 [2.21, 3.91] pp.
- **Conversion:** C1–C3 are still significant increases.
- **Spend:** C1 and C2 are still significant increases. C3 is still significant by Holm while
  its 98.33% interval includes 0 (adjusted: −$0.04 to +$0.72). Adjustment does not resolve this,
  and under D-2/K7 it could not have.

Per-metric tables: [visit](../results/m5/visit_summary.md),
[conversion](../results/m5/conversion_summary.md), [spend](../results/m5/spend_summary.md).
Figure: [`forest_adjusted_vs_unadjusted.png`](../results/m5/forest_adjusted_vs_unadjusted.png).

**Takeaway.** The pre-treatment covariates in this dataset predict too little of the outcomes
for regression adjustment to help. The milestone 4 estimates stand as reported. Milestone 7
uses the unadjusted spend estimates, as §10 specifies.
