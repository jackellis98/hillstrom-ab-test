# Milestone 4: primary analysis

The pre-registered comparisons of each email against control, and of the two emails against
each other, on visit, conversion and spend.

- **Plan:** [preregistration.md](preregistration.md) (tag `prereg-v1`), with the clarifications
  in deviation D-1 (J1–J10), committed before any analysis code.
- **Code:** [`scripts/04_primary_analysis.py`](../scripts/04_primary_analysis.py) at commit `f64b170`,
  run **once**. Its output was committed untouched in `5741e70`: [`results/m4/`](../results/m4/).
- **Data check:** the SHA-256 of the data file matched the pre-registered value
  (`bab6578f…7234f`), and the arm counts matched (control 21,306, mens 21,307, womens 21,387).
  See [`results/m4/data_check.md`](../results/m4/data_check.md).

**Conventions.** Effects are A − B (D-1/J8): C1 = mens − control, C2 = womens − control,
C3 = mens − womens. All intervals are 98.33% Bonferroni intervals (1 − 0.05/3). Significance is
decided by Holm across C1–C3 within each metric, at family-wise α = 0.05, two-sided (D-1/J2).
Relative lifts use the second arm as the denominator and are context only, with no interval or test (D-1/J6).

![Forest plot of all nine effects](../results/m4/forest_plot.png)

## 1. Visit (primary, confirmatory)

| Comparison | Visit rate A vs B | Effect | 98.33% CI | Holm-adjusted p | Holm | D-1 category |
|---|---|---:|---|---:|---|---|
| C1 mens − control | 18.28% vs 10.62% | +7.66 pp | [+6.85, +8.47] | 8.1 × 10⁻¹¹³ | significant | **Meaningful positive** |
| C2 womens − control | 15.14% vs 10.62% | +4.52 pp | [+3.75, +5.30] | 3.8 × 10⁻⁴⁴ | significant | **Meaningful positive** |
| C3 mens − womens | 18.28% vs 15.14% | +3.14 pp | [+2.27, +4.00] | 3.6 × 10⁻¹⁸ | significant | **Meaningful positive** |

All three confirmatory hypotheses are rejected by Holm. Every interval's lower end is above
δ = 1.0 pp, the smallest meaningful effect, so all three fall in D-1/J3 category 1,
**meaningful positive** (L ≥ δ):

- **C1:** sending the men's email increased visits by a meaningful amount.
- **C2:** sending the women's email increased visits by a meaningful amount.
- **C3:** the men's email drove meaningfully more visits than the women's email. The data rule
  out a gap smaller than 2.27 pp.

For context, relative lifts are +72% (C1), +43% (C2) and +21% (C3).

No comparison has a conflict between Holm and its interval.

## 2. Conversion (secondary)

Following D-1/J9, conversion is not placed in the effect categories. Its bar is set by the
break-even analysis in milestone 7. We report which effects each interval rules out.

| Comparison | Conversion A vs B | Effect | 98.33% CI | Holm-adjusted p | Holm |
|---|---|---:|---|---:|---|
| C1 mens − control | 1.25% vs 0.57% | +0.68 pp | [+0.46, +0.90] | 4.4 × 10⁻¹³ | significant |
| C2 womens − control | 0.88% vs 0.57% | +0.31 pp | [+0.11, +0.51] | 3.1 × 10⁻⁴ | significant |
| C3 mens − womens | 1.25% vs 0.88% | +0.37 pp | [+0.13, +0.61] | 3.1 × 10⁻⁴ | significant |

- **C1:** the men's email increased conversion. The data rule out effects below +0.46 pp and above +0.90 pp.
- **C2:** the women's email increased conversion. The data rule out effects below +0.11 pp and above +0.51 pp.
- **C3:** the men's email converted more customers than the women's email. The data rule out
  a gap below +0.13 pp or above +0.61 pp.

Relative lifts (context only): +119% (C1), +54% (C2), +42% (C3).

## 3. Spend per customer (secondary and guardrail)

Spend is the mean over **all** customers in the arm, zeros included (§3). Primary method:
Welch's t-test and interval. Robustness check: a percentile bootstrap, 10,000 resamples,
seed 20261222 + i for comparison i (D-1/J4, J10). Following D-1/J9, spend is not placed in
the effect categories.

| Comparison | Mean spend A vs B | Effect | Welch 98.33% CI | Bootstrap 98.33% CI | Holm-adjusted p | Holm |
|---|---|---:|---|---|---:|---|
| C1 mens − control | $1.42 vs $0.65 | +$0.77 | [+$0.42, +$1.12] | [+$0.43, +$1.12] | 3.5 × 10⁻⁷ | significant |
| C2 womens − control | $1.08 vs $0.65 | +$0.42 | [+$0.11, +$0.74] | [+$0.12, +$0.74] | 0.0023 | significant |
| C3 mens − womens | $1.42 vs $1.08 | +$0.35 | [−$0.04, +$0.73] | [−$0.03, +$0.73] | 0.030 | significant |

**C1 and C2.** Both emails increased spend per customer emailed. Both intervals exclude 0
under Welch and under the bootstrap, so J4's rule (inconclusive if the two disagree)
does not apply. The data rule out an incremental spend below $0.42 or above $1.12 per customer
for the men's email, and below $0.11 or above $0.74 for the women's email.

**These C1 and C2 spend effects are inputs to the break-even cost per email in milestone 7
(§10). No break-even or send / don't-send conclusions are drawn here.**

**C3: a conflict between Holm and the interval (D-1/J2).** C3 has the largest raw p-value
(0.030), so Holm compares it with the full α = 0.05 and rejects. Its 98.33% Bonferroni interval,
however, includes 0. In the pre-registered wording: *significant (Holm); the 98.33% interval
includes 0 because Bonferroni intervals are conservative.*

We read this as **evidence that the men's email outperforms the women's email on spend per
customer, with an uncertain magnitude.** The 98.33% interval runs from −$0.04 (women's email slightly ahead)
to +$0.73 (men's email ahead), and the bootstrap interval agrees. Holm supports the
direction; the interval does not support a confident dollar figure for the gap. Milestone 7
should not rely on a specific spend gap between the two emails.

**Guardrail (D-1/J5).** Not breached. Spend for C1 and C2 is significantly *above* control,
not below.

Relative lifts (context only): +118% (C1), +65% (C2), +32% (C3).

## 4. Checks and context

- **Spend means against the pooled mean.** Weighted by arm size, the three arm means
  reproduce the pooled mean from milestone 1 exactly ($1.050908). Their simple average,
  ($1.423 + $1.077 + $0.653) / 3 = $1.050869, matches only approximately: the arm sizes are
  nearly, but not exactly, equal.
- **Effects vs the planned MDEs (§5).** The observed effects are much larger than the
  minimum detectable effects at α = 0.05/3: visit 3.1–7.7 pp against an MDE of 1.11 pp,
  conversion 0.31–0.68 pp against 0.30 pp, spend $0.35–$0.77 against $0.47. The power
  concern stated for conversion and spend mostly did not come into play, although conversion
  C2 (+0.31 pp) sits right at its MDE. For C3 spend, the observed gap ($0.35) is below the
  MDE, which fits its interval including 0.
- **No method fallbacks were needed.** Every arm had at least 10 visits and 10 conversions,
  so the Newcombe condition (D-1/J7) was not triggered.

## 5. Summary

| | Visit (primary): D-1 category | Conversion (no category, J9) | Spend (no category, J9) |
|---|---|---|---|
| C1 mens − control | Meaningful positive | Significant increase | Significant increase |
| C2 womens − control | Meaningful positive | Significant increase | Significant increase |
| C3 mens − womens | Meaningful positive | Significant, mens ahead | Significant (Holm), mens ahead; the 98.33% interval includes 0, so the magnitude is uncertain |

Both emails increased visits, conversion and spend, and the men's email did better than the
women's on every metric. The gap is meaningful on visit and significant on conversion. On
spend, the evidence supports the direction of the gap but not its size. Whether either email is worth sending, and to whom, is decided by the
break-even analysis (milestone 7) and the pre-registered segment analysis (milestone 6), not here.

**Caveat (see the README limitations section).** This dataset and its results are public.
The analysis followed the pre-registration and its logged deviations exactly, but the author
could not be truly blind to the published results.
