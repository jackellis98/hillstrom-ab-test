# Pre-registration: Hillstrom email experiment

**Written:** 2026-12-18, before any outcome was computed separately for each arm.
**Status:** fixed. Any change after this point is recorded under [Deviations](#13-deviations) with a reason.

> **On blinding.** The Hillstrom dataset is public and its results have been published.
> No outcome split by arm was computed in this project before this document was written
> (milestone 1 reported outcomes pooled across arms only; milestone 2 computed
> covariate–outcome relationships on the control arm only, and no control-arm outcome rate).
> But the author cannot be truly blind to the published results. This pre-registration is
> followed as a discipline, not as a guarantee of blindness.

## 1. Design

- **Units:** 64,000 customers who purchased in the previous 12 months.
- **Assignment:** randomized to three arms with intended shares 1/3 : 1/3 : 1/3.
  Observed: control 21,306, mens 21,307, womens 21,387.
- **Treatment:** being *sent* an email: men's merchandise (mens) or women's merchandise (womens).
  Control receives no email. All estimates are intent-to-treat, meaning the effect of
  sending the email, whether or not it was opened.
- **Outcome window:** two weeks after the email.
- **Validity checks (milestone 2):** no sample ratio mismatch (p = 0.90) and all covariates
  balanced (max |SMD| = 0.016). See [m2-validity.md](m2-validity.md).

## 2. Hypotheses (confirmatory, primary metric = visit)

For each comparison A vs B, with p the visit rate:

  H₀: p_A = p_B  H₁: p_A ≠ p_B (two-sided)

| # | Comparison | Business question |
|---|---|---|
| C1 | mens vs control | Does the men's email change visits? |
| C2 | womens vs control | Does the women's email change visits? |
| C3 | mens vs womens | Which email drives more visits? |

All three are confirmatory and are corrected together (section 4).

## 3. Metrics

| Role | Metric | Definition | Why |
|---|---|---|---|
| **Primary** | Visit | Share of customers who visited the site within 2 weeks | A direct behavioral response to the email, and the metric we have power to detect (section 5). A leading indicator, not revenue |
| **Secondary (decision metric)** | Spend per customer | Mean 2-week spend over **all** customers in the arm, zeros included | Revenue per email sent: the input to the business decision (section 10) |
| Secondary | Conversion | Share of customers who purchased within 2 weeks | Between visit and spend: closer to revenue, weaker power |
| **Guardrail** | Spend per customer | As above | The email must not significantly *reduce* spend. The real email guardrails (unsubscribes, complaints) are not in the data; see limitations |

**Excluded metrics.** These look natural but compare groups formed *after* treatment:

- *Conversion among visitors* and *average order value among spenders* are excluded.
  The email changes who visits and who buys. Visitors in an email arm are not comparable
  to visitors in control, so a difference between them mixes the email's effect with a
  change in who is in the group. Randomization only protects comparisons of the full arms.

## 4. Error rates, sidedness and multiplicity

- **Family-wise α = 0.05, two-sided** for the confirmatory family C1–C3 on visit.
  Two-sided because an email can harm (fatigue, an irrelevant offer), and mens vs womens
  has no natural direction.
- **Correction: Holm (step-down).** Sort the three p-values in ascending order, p(1) ≤ p(2) ≤ p(3).
  Reject H(1) if p(1) < 0.05/3, then H(2) if p(2) < 0.05/2, then H(3) if p(3) < 0.05.
  Stop at the first failure. Holm controls the family-wise error rate, just as Bonferroni does,
  and rejects at least as often.
- **Confidence intervals for C1–C3:** Bonferroni-adjusted **98.33%** intervals (1 − 0.05/3).
  Holm does not produce simple matching intervals; Bonferroni intervals are slightly
  conservative and are valid for all three together.
- **Secondary metrics (conversion, spend):** Holm across C1–C3 within each metric,
  with 98.33% intervals. Reported and used for the decision, but labelled *secondary*
  and not claimed as confirmed findings.

## 5. Power and minimum detectable effect

The baselines are **pooled across all arms** (milestone 1). Control-arm rates were not
used: combined with the pooled rate, they would reveal the average treatment effect. Pooled
rates are slightly above control rates, which makes the MDEs slightly conservative.

  MDE = (z₁₋α/₂ + z₁₋β) · σ · √(2 / n),  σ = √(p(1−p)) for a proportion

Settings: n = 21,306 per arm (the smallest arm), power 1 − β = 80%, two-sided.

| Metric | Pooled baseline | σ | MDE, α = 0.05 | MDE, α = 0.05/3 (confirmatory) |
|---|---:|---:|---:|---:|
| Visit | 14.68% | 0.354 | 0.96 pp (6.5% relative) | **1.11 pp (7.6% relative)** |
| Conversion | 0.90% | 0.095 | 0.26 pp (28%) | 0.30 pp (33%) |
| Spend per customer | $1.05 | $15.04 | $0.41 (39%) | $0.47 (45%) |

Source: [`results/m3/mde.md`](../results/m3/mde.md), produced by [`scripts/03_power.py`](../scripts/03_power.py).

The visit test is well powered for realistic email effects. Conversion and spend are
powered only for large effects (about a third and almost half of the baseline). A
non-significant result for them will usually mean "too noisy to tell", which is why
section 6 commits to interpreting such results through their confidence intervals.

## 6. Practical significance

### Smallest effect of interest for visit: 1.0 percentage point

We pre-specify **1.0 pp** (6.8% relative to the pooled 14.68%) as the smallest visit lift
we would consider meaningful. Two reasons:

1. **Operational:** 1 pp is one extra visit per 100 emails sent. Below that, a campaign
   would be hard to tell apart from week-to-week variation in traffic, and hard to justify
   as a dedicated email.
2. **Rough economics:** pooled across all customers, revenue per visit is
   $67,258 / 9,394 visits ≈ **$7.16**. *If* extra visits caused by the email were worth as
   much as an average visit, a 1 pp lift would be worth about **$0.07 per email sent**.
   Email costs (sending, creative, list fatigue) are not in the data, but an effect worth
   a few cents per email is about the smallest that could plausibly matter.
   This is a calibration, not an estimate: visits caused by an email may be worth less than average visits.

The same 1.0 pp applies to the mens vs womens comparison: a smaller difference
would not justify choosing one email over the other on visits alone.

### Comparison with the MDE

| | Value |
|---|---:|
| Smallest meaningful lift | 1.00 pp |
| MDE at 80% power, α = 0.05/3 | 1.11 pp |
| **Power to detect a 1.00 pp lift at α = 0.05/3** | **70%** |
| Power to detect a 1.00 pp lift at α = 0.05 (one test) | 83% |

**The experiment is slightly underpowered for the smallest effect we care about**: if
the true lift were exactly 1 pp, the Holm-corrected test would miss it about 30% of the
time. This is a property of the sample size we were given, and we state it in advance
rather than discovering it after a null result. See
[`results/m3/visit_power_curve.png`](../results/m3/visit_power_curve.png).

### Interpreting results with the confidence interval

We commit to **never concluding "no effect" from a non-significant result.** Every
comparison is interpreted by which effect sizes its 98.33% confidence interval
includes and excludes. For visit, with smallest meaningful effect δ = 1.0 pp:

| CI for the lift | Significant? | Conclusion |
|---|---|---|
| Entirely above +δ | Yes | A meaningful positive effect |
| Excludes 0, but includes values below +δ | Yes | A real positive effect, possibly too small to matter |
| Includes 0, entirely within (−δ, +δ) | No | **No meaningful effect.** The data rule out lifts of δ or more in either direction |
| Includes 0 and extends beyond ±δ | No | **Inconclusive.** We say which effect sizes are still compatible with the data |
| Entirely below 0 | Yes | The email reduces visits (harm) |

For conversion and spend there is no separate threshold: the bar is set by
the break-even cost in section 10. We report which per-email values the interval rules
out, for example "the data rule out an incremental spend above $X per email".

## 7. Primary analysis methods (milestone 4)

**Visit and conversion.**

- Estimate: difference in proportions, p̂_A − p̂_B.
- Interval: Wald interval with an unpooled standard error, √(p̂_A(1−p̂_A)/n_A + p̂_B(1−p̂_B)/n_B).
- Test: two-proportion z-test.
- If any arm has fewer than 10 events, we use Newcombe's interval instead.
  Pooled conversion implies about 190 events per arm, so we do not expect this.

**Spend per customer (zeros included).**

- **Primary:** Welch's t-test and interval for the difference in means. It does not assume
  equal variances. With n ≈ 21k per arm we rely on the central limit theorem for the
  difference in means despite the 99% zeros.
- **Robustness check:** bootstrap percentile interval for the difference in means.
  10,000 resamples, resampling customers within each arm, fixed seed.
- If Welch and bootstrap disagree on the sign of the effect or on whether it is
  significant, both are reported and spend is called inconclusive.
- **Not used:**
  - Mann–Whitney: it tests whether one distribution tends to produce larger values, not
    whether the means differ, and the mean is what revenue depends on.
  - log(1 + spend): it changes the quantity being estimated to something that is no
    longer dollars.
- Spend is analyzed as recorded. The apparent $499 cap is noted as a limitation.

**Reporting.** Absolute differences (pp, $) are primary. Relative lift is shown for context only.

## 8. Variance reduction (milestone 5): secondary

- **Covariates, fixed now:** recency, log(history), mens, womens, newbie, zip_code, channel.
  These are all pre-treatment. log(history) was chosen in milestone 2 for simplicity, as
  its R² is within 0.001 of the alternatives.
- **Method:** regression adjustment with treatment × centered-covariate interactions
  (Lin, 2013), with HC2 robust standard errors.
- **Role:** secondary. The unadjusted estimates in section 7 remain primary. In milestone 2
  the covariates explained about 3% of visit variance in the control arm, so we expect
  intervals only about 1.5% narrower. Milestone 5 reports the observed reduction against that prediction.

## 9. Heterogeneous effects (milestone 6)

**Segments, fixed now.** All are pre-treatment.

| Segment | Levels |
|---|---|
| newbie | 0, 1 |
| channel | Phone, Web, Multichannel |
| purchase gender | mens only (28,818), womens only (28,734), both (6,448) |

**Test:** for each comparison C1–C3 on visit, a treatment × segment interaction test
(likelihood-ratio test of the model with the interaction against the model without it).
Holm across the 3 segment variables within each comparison. The question is *whether the
effect differs between segments*, not whether it is significant within each segment.
Being significant in one segment and not another does not show that the effects differ.

**Power warning.** An interaction is estimated far less precisely than an overall effect:
for a balanced two-level segment, its variance is about four times larger. Interaction
tests are therefore weak. A non-significant interaction is weak evidence that the effect
is the same everywhere, and section 6's interval-based reading applies.

**Exploratory, within milestone 6:** effect estimates within each segment, and an
uplift model evaluated on held-out data with a Qini curve.

## 10. Decision rule (milestone 7)

The cost per email is not in the data, so the rule is stated as a **break-even cost**:

- For each email, the incremental spend per email sent equals the spend difference
  vs control (section 7). We report its point estimate and its 98.33% interval.
- **Break-even cost per email** = incremental spend per email × gross margin.
  Margin is unknown, so we report it on a revenue basis (margin = 100%) and as a
  formula the business can apply.
- The recommendation takes the form: *"Send email X if your all-in cost per email is
  below $Z (point estimate), and that is clearly justified only if it is below $Z_low
  (lower end of the interval)."*
- **Targeting different emails to different segments** is recommended only if a
  milestone 6 interaction is significant after Holm. Otherwise we recommend one email for
  everyone, and per-segment estimates are presented as exploratory.

## 11. Exploratory analyses

Anything not listed above is exploratory, including:

- segments other than those in section 9, and other ways of cutting history or recency
- other metrics or metric definitions
- alternative covariate sets for milestone 5
- results suggested by looking at the data

Exploratory results are labelled as such, are not multiplicity-corrected, and do not
drive the recommendation.

## 12. Limitations known in advance

- **Not truly blind:** the dataset and its results are public (see the top of this document).
- **No guardrails for email harm:** there are no unsubscribe, complaint or long-term
  retention outcomes in the data.
- **Two-week window:** effects on later purchases are not observed.
- **Spend appears capped at $499.00:** 12 customers sit exactly at that value. A cap
  can understate effects driven by large orders.
- **Revenue, not profit:** margins and email costs are unknown (section 10).
- **Underpowered for the smallest meaningful effect at the corrected α:** 70% power (section 6).

## 13. Deviations

Any departure from this plan is logged here with its date and reason. The original plan is
tagged `prereg-v1` in git.

### D-1. Clarifications before unblinding (2026-12-22)

Logged before any milestone 4 analysis code was written and before any outcome was compared
between arms. Items are **clarifications** (they fill a gap without changing the plan)
unless marked **change** (they alter what was written above).

**J1. Standard error for the visit and conversion test (clarification, §7).** The z-test uses
the same unpooled standard error as the interval,
√(p̂_A(1−p̂_A)/n_A + p̂_B(1−p̂_B)/n_B). The test therefore rejects at the Bonferroni level
exactly when the 98.33% interval excludes 0. A pooled standard error, which assumes H₀ is true,
is not used.

**J2. Holm and the intervals can disagree (clarification, §4, §6).** Holm alone decides
significance; the 98.33% interval describes the size of the effect. Holm tests the second and
third p-values at 0.05/2 and 0.05, so a comparison can be significant by Holm while its
98.33% interval includes 0. Any such conflict is reported as "significant (Holm); the 98.33%
interval includes 0 because Bonferroni intervals are conservative", and §6 is applied using the interval.

**J3. Interpretation categories (change, §6).** The table in §6 leaves some intervals without
a category. It is replaced by the eight symmetric categories below, implemented as
`classify_effect` in `src/hillstrom/inference.py` and tested case by case. L and U are the
interval's ends, and δ = 1.0 pp is the smallest meaningful effect.

| # | Category | Condition |
|---|---|---|
| 1 | Meaningful positive | L ≥ δ |
| 2 | Positive, possibly smaller than meaningful | 0 < L < δ ≤ U |
| 3 | Positive, ruled out as meaningful | 0 < L and U < δ |
| 4 | No meaningful effect | −δ < L ≤ 0 ≤ U < δ |
| 5 | Inconclusive | L ≤ 0 ≤ U, and L ≤ −δ or U ≥ δ |
| 6 | Negative, ruled out as meaningful | −δ < L and U < 0 |
| 7 | Negative, possibly smaller than meaningful | L ≤ −δ < U < 0 |
| 8 | Meaningful negative | U ≤ −δ |

Boundary rules: intervals are closed, so an end exactly at 0 *includes* 0. An end exactly at
±δ *reaches* δ, because δ is itself the smallest meaningful effect. For C1 and C2, "negative"
means the email reduced visits (harm). For C3 (mens − womens), "negative" means the womens
email did better, and it is read in exactly the same way as "positive".

**J4. Bootstrap details (clarification and change, §7).** The bootstrap percentile interval
uses the 98.33% level, matching §4. Each arm is resampled with replacement on its own, at its
own size; 10,000 resamples with seed **20261222**, run once. *Change:* §7's rule "if Welch and
bootstrap disagree on the sign" cannot happen, because both share the observed difference
in means as their point estimate. It is replaced by: **spend is inconclusive for a comparison
if exactly one of the Welch and bootstrap 98.33% intervals excludes 0.**

**J5. Guardrail test (clarification, §3).** The guardrail reuses the secondary spend family:
Welch with Holm across C1–C3. It is breached if C1 or C2 shows spend significantly *below*
control. A non-inferiority guardrail ("the interval rules out a loss larger than $X") would need
a margin that was not pre-specified, so any such analysis is exploratory.

**J10. Guardrail when the bootstrap disagrees; bootstrap seeds per comparison (added 2026-12-22,
before any milestone 4 code was committed).**

- *Guardrail (clarification, J4 and J5).* Welch with Holm alone decides the guardrail. If C1 or
  C2 spend is significantly negative by Welch with Holm, the guardrail is flagged as breached
  even when the bootstrap interval includes 0. In that case the note reads **"guardrail
  breached (Welch); bootstrap interval disagrees"**, so the disagreement J4 describes is visible
  without unflagging the guardrail.
- *Seeds (change, J4).* Comparison i (C1 = 0, C2 = 1, C3 = 2) uses seed **20261222 + i**, instead
  of the same seed for all three. With one shared seed, comparisons that share an arm would reuse
  the same resampling sequence for it. Separate seeds keep the three bootstrap intervals'
  Monte Carlo error independent. Still 10,000 resamples per comparison, run once.

**J6. Relative lift (clarification, §7).** The denominator is the second arm of the comparison:
control for C1 and C2, womens for C3. Reported as a point estimate only, with no interval and no test.

**J7. Newcombe fallback (clarification, §7).** The analysis checks whether any arm has fewer
than 10 events (visits or conversions) and stops with an error if so, rather than switching
method silently. Newcombe's interval is implemented only if that condition is ever triggered.

**J8. Sign convention and units (clarification, §2).** Every effect is A − B: mens − control,
womens − control, mens − womens. Units are percentage points for visit and conversion and
dollars per customer for spend. Rounding is applied only for display.

**J9. No effect-size categories for conversion and spend in milestone 4 (clarification, §6, §10).**
Their bar is set by the break-even cost in §10, which belongs to milestone 7. Milestone 4
reports which values their intervals rule out, without placing them in the §6 categories.

**Additions to reporting (clarification).**

- Results tables report **Holm-adjusted p-values** for every comparison and metric, alongside
  raw p-values and the reject / do-not-reject decision.
- **The run is tied to the exact data the plan was written for.** The data file is
  `~/scikit-uplift-data/hillstorm_no_indices.csv.gz` as downloaded by scikit-uplift (its own spelling).
  Its SHA-256 on 2026-12-22, computed without reading any outcome, is
  `bab6578f60db5d792f1c2372c502f029152a5249cf5ea84390f3b7f885d7234f`.
  The analysis script recomputes the hash, stops if it differs, and writes it to the results
  alongside the arm counts, which it asserts equal 21,306 / 21,307 / 21,387.

### D-2. Milestone 5 clarifications before running (2026-12-28)

Logged after milestone 4 was merged and before any milestone 5 code was written or run.
Milestone 4 has already compared outcomes between arms, so these are not blind. They are
fixed before any *adjusted* estimate is computed, so the adjusted analysis cannot be tuned to
its results. All items are **clarifications** of §8.

**K1. Pairwise fits.** Each comparison (C1, C2, C3) is fitted on its two arms only, with the
covariates centered at the pooled mean of those two arms. With no covariates, each fit
reproduces the milestone 4 point estimate exactly. A single three-arm model is not used.

**K2. Encoding.** The covariates of §8 are built with `design_matrix` from milestone 2:
recency, log(history) (natural log), and mens, womens and newbie as 0/1. zip_code and channel
become dummy variables with the first level dropped. Every column, dummies included, is centered
before forming the treatment × covariate interactions. The reference level does not change the
estimate. The covariates mens and womens are past-purchase flags, not arms, and tables label
them as such.

**K3. Outcome models.** OLS for all three metrics: visit and conversion as 0/1 outcomes
(a linear probability model), and spend in dollars with zeros included, untransformed and
uncapped, as in §7.

**K4. Standard errors and intervals.** HC2 robust standard errors, as computed by statsmodels.
Intervals and p-values use the normal distribution, with 98.33% intervals.

**K5. No bootstrap for adjusted spend.** §8 does not ask for one; any bootstrap of the adjusted
estimate would be exploratory.

**K6. Measuring the narrowing.**

- Observed narrowing = 1 − SE_adjusted / SE_unadjusted, where both come from the same HC2
  regression code (the unadjusted fit has no covariates).
- Predicted narrowing = 1 − √(1 − R²), using the control-arm R² for all covariates from
  milestone 2 (`results/m2/r2_control.csv`, row "all (log_history)"). For visit this is 1.48%,
  the "about 1.5%" in §8. For conversion (0.12%) and spend (0.07%) the predictions are derived
  from the same milestone 2 table and labelled as such.
- The shift in each point estimate is reported in its own units and in standard-error units.
  No decision depends on it.

**K7. Disagreement between adjusted and unadjusted results.** The milestone 4 (unadjusted)
results stand for every decision: Holm significance, the J3 categories, the guardrail, and the
break-even inputs of §10. If an adjusted result differs (a Holm decision, a visit category, or
whether an interval excludes 0), it is reported as "adjusted analysis differs" with both
numbers, and no conclusion changes. In particular, the adjusted spend C3 interval cannot
resolve the J2 conflict reported in milestone 4.

**K8. Multiplicity and categories.** As in §4: Holm across C1–C3 within each metric, applied to
the adjusted p-values, with 98.33% intervals. No further correction for reporting both analyses,
because only the unadjusted analysis decides (K7). The adjusted visit intervals are placed in the
J3 categories for comparison only. J9 carries over: no categories for conversion or spend.

**K9. Run discipline.** The milestone 5 script checks the data hash and arm counts of D-1, is
run once, and its results are committed untouched.
