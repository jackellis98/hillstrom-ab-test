# Milestone 2: validity checks

Before estimating any treatment effect, we check that the experiment did what it claims:
customers were split in the intended 1/3 : 1/3 : 1/3 ratio, and the three arms look alike
before treatment. We also measure, on the control arm only, how much outcome variance the
covariates explain, which tells us how much variance reduction to expect in milestone 5.

Script: [`scripts/02_validity.py`](../scripts/02_validity.py). Tables and figures: [`results/m2/`](../results/m2/).

**Verdict: both checks pass. There is no evidence of a broken assignment, and the
simple difference in means is a valid estimator for milestone 4.**

## 1. Sample ratio mismatch (SRM)

| Arm | Observed | Expected |
|---|---:|---:|
| control | 21,306 | 21,333.3 |
| mens | 21,307 | 21,333.3 |
| womens | 21,387 | 21,333.3 |

Chi-square goodness-of-fit: χ² = Σ (O − E)² / E = 0.20 on 2 degrees of freedom, p = 0.90.
The threshold is α = 0.001, so **no SRM is detected**.

As a diagnostic, the same test was run within each of the 19 levels of history_segment,
zip_code, channel, mens, womens and newbie, with a Bonferroni-corrected threshold of
0.001 / 19 ≈ 5.3 × 10⁻⁵. No level is flagged; the smallest p-value is 0.24
(history_segment = $1,000+). So there is no sign of an assignment problem confined to one subgroup.

## 2. Covariate balance

**Primary criterion: |SMD| < 0.1 for every covariate in each comparison (each email arm vs control).**

- Continuous: SMD = (x̄_T − x̄_C) / √((s²_T + s²_C) / 2)
- Binary, and each level of a categorical: SMD = (p_T − p_C) / √((p_T(1−p_T) + p_C(1−p_C)) / 2)

All 38 SMDs (19 covariate rows × 2 comparisons) are inside ±0.1. The largest is 0.016,
about six times smaller than the threshold. See [the Love plot](../results/m2/love_plot.png)
and [the full table](../results/m2/balance.md).

Because history is heavily skewed, we also checked its log and its variance ratio
(s²_T / s²_C, which should be close to 1):

| Comparison | SMD history | SMD log(history) | Variance ratio, history |
|---|---:|---:|---:|
| mens vs control | 0.008 | −0.001 | 1.06 |
| womens vs control | 0.007 | 0.006 | 1.02 |

**Secondary: joint likelihood-ratio test.** A logistic regression of "treated vs control"
on all covariates (recency, log history, mens, womens, newbie, zip_code, channel;
9 degrees of freedom) is compared with an intercept-only model. If randomization worked,
the covariates should not predict the arm.

| Comparison | LR statistic | df | p |
|---|---:|---:|---:|
| mens vs control | 5.15 | 9 | 0.82 |
| womens vs control | 3.83 | 9 | 0.92 |

The covariates do not jointly predict assignment.

### Statistical vs practical significance

Why SMDs are the primary criterion, and p-values only secondary:

**A p-value answers "could this difference be chance?". An SMD answers "is this
difference big enough to matter?".** These are different questions, and with large
samples their answers come apart.

The standard error of an SMD is roughly √(1/n_T + 1/n_C). With about 21,300 per arm
that is √(2 / 21,300) ≈ 0.0097. A two-sided test at α = 0.05 therefore flags any
|SMD| above about 1.96 × 0.0097 ≈ **0.019**. That is a difference of under 2% of a standard
deviation, far too small to bias an effect estimate in any meaningful way. With a sample
ten times larger, even an SMD of 0.006 would be "significant". The p-value depends on n;
the size of the imbalance does not.

Two more reasons not to rely on per-covariate significance tests:

1. **Under randomization the null hypothesis is true by construction.** Any difference
   between arms *is* chance. A balance test only asks whether we were unlucky, and 5% of
   tests will say yes even when assignment was perfect. With 38 tests we would expect
   about 2 "significant" imbalances purely by chance.
2. **What threatens validity is the size of the imbalance, not whether it is detectable.**
   A covariate difference biases the naive estimate roughly in proportion to
   (imbalance) × (how strongly that covariate predicts the outcome). An SMD measures the
   first term in units that are comparable across covariates; a p-value doesn't measure
   either term.

The joint likelihood-ratio test is still useful as one overall check that the
assignment mechanism ignores the covariates. It asks a single question instead of 38,
so the multiple-testing problem disappears. Its role is to catch a *broken* mechanism,
not to judge whether a particular imbalance matters.

## 3. What we would have done if a check had failed

| Failure | Interpretation | Action |
|---|---|---|
| Overall SRM (p < 0.001) | Customers were lost or added differently by arm: an assignment bug, lost logging, filtering that depends on treatment | Stop. Don't reweight, because the missing customers are not missing at random. Find the cause. For a public dataset we can't investigate, report the failure and present every later result with that caveat |
| SRM within one level only | Assignment or logging problem confined to a subgroup | Investigate that subgroup; consider excluding it, and say so explicitly |
| A few |SMD| slightly ≥ 0.1, SRM fine | Chance imbalance, which is expected sometimes | Randomization is still valid. Include those covariates in the regression adjustment named in the pre-registration (M5); don't add them only after seeing results |
| Many large SMDs, or the joint test rejects strongly | Randomization probably broken | Treat like SRM: investigate, and limit the claims we make |

## 4. Covariate–outcome R² (control arm only)

To choose covariates for milestone 5 without looking at treatment effects, each outcome was
regressed on covariates **in the control arm only** (n = 21,306). Outcomes were never
split by arm, and the same quantity was not computed on the pooled data.

Variance reduction from regression adjustment or CUPED is roughly Var(adjusted) ≈ Var(raw) × (1 − R²),
so confidence intervals shrink by a factor of about 1 − √(1 − R²).

| Covariate set | R² visit | R² conversion | R² spend |
|---|---:|---:|---:|
| recency | 0.0069 | 0.0009 | 0.0003 |
| history | 0.0042 | 0.0005 | 0.0002 |
| log(history) | 0.0047 | 0.0005 | 0.0002 |
| history_segment | 0.0066 | 0.0011 | 0.0007 |
| newbie | 0.0079 | 0.0007 | 0.0006 |
| zip_code | 0.0041 | 0.0002 | 0.0000 |
| channel | 0.0031 | 0.0000 | 0.0000 |
| mens / womens | ≤ 0.0009 | ≤ 0.0001 | ≤ 0.0002 |
| **all (log history)** | **0.029** | **0.0024** | **0.0013** |
| all (history) | 0.030 | 0.0025 | 0.0015 |
| all (history_segment) | 0.030 | 0.0028 | 0.0018 |

Full table, with the implied CI shrinkage: [`results/m2/r2_control.md`](../results/m2/r2_control.md).

**What this means for milestone 5:** the covariates explain very little. Using all of
them, confidence intervals would shrink by about **1.5% for visit** and only **about 0.1% for
conversion and spend**. CUPED works best when the covariate is the same metric measured
before the experiment over a comparable window. Here, `history` is a year of spend
summarised as one number, and most customers spend nothing in any given two weeks, so
past spend barely predicts this fortnight's spend. Milestone 5 is still worth doing, but
we should expect it to show a small gain and to explain why the gain is small.

**Input to the pre-registration (M3):** the three ways of entering past spend give
almost the same R², so we choose by simplicity rather than by fit. The proposal is to
pre-specify **all covariates with log(history)**: one continuous term instead of six
bucket dummies, and its R² is within 0.001 of the best version.
