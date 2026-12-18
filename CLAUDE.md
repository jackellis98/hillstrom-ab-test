# Hillstrom A/B test: working rules

A portfolio and learning project analysing the Kevin Hillstrom email experiment
(`sklift.datasets.fetch_hillstrom`) as a rigorous A/B test. The user is learning:
explain before building, and go one milestone at a time.

## Workflow
- Before writing code for a milestone: explain the goal, the statistical concepts
  (plain language, with formulas where useful), the expected inputs/outputs, and the
  decisions and trade-offs. Wait for the user's go-ahead.
- One git branch per milestone (`m1-setup`, `m2-validity`, ...). Never commit to `main`.
- Make changes but do not commit until the user has reviewed the diff and said so.
  Then make small commits with clear messages. Never push: the user pushes and opens PRs.
- After each milestone, give 3–4 check-yourself questions, each pointing to a file and line.

## Code
- Python 3.11 venv at `.venv` (built from `/opt/homebrew/bin/python3.11`);
  `pyproject.toml`, src layout (`src/hillstrom/`).
- Reusable logic goes in `src/hillstrom/` and is tested with pytest against known
  values or scipy/statsmodels. Prefer plain, readable code: the user must be able
  to explain every line in an interview.
- Analysis is done in scripts (`scripts/NN_name.py`), not notebooks. Each script
  writes its outputs to `results/mN/`: figures as PNG, tables as CSV and markdown.
- Tests that download the dataset are marked `@pytest.mark.data`
  (skip with `pytest -m "not data"`).
- Public data only; no secrets.

## Analysis discipline
- Do not compute or display outcomes (visit, conversion, spend) split by arm until the
  pre-registration (`docs/preregistration.md`, milestone 3) is written.
- Covariate–outcome relationships may be computed only pooled across arms or on the
  control arm, never split by arm.
- The pre-registration fixes the primary metric, alpha, multiple-comparison method,
  variance-reduction covariates (M5) and segments (M6). Anything else is labelled exploratory.
- From milestone 4 on, follow `docs/preregistration.md` exactly. Any departure is logged
  in its "Deviations" section with date and reason, and anything not in it is labelled exploratory.
- Hillstrom's results are published, so pre-registration here is a discipline, not
  true blinding. The README limitations section must say so.

## Milestones
1. Setup and first look (pooled outcomes only)
2. Validity checks: SRM, covariate balance (SMDs)
3. Pre-registration: hypotheses, metrics, alpha, multiplicity, power/MDE, M5 covariates, M6 segments
4. Primary analysis: effects and CIs vs control, t-test vs bootstrap for spend, multiplicity correction
5. Variance reduction: regression adjustment / CUPED
6. Heterogeneous effects: pre-specified segments, optional uplift model + Qini
7. Recommendation, README, GitHub Actions CI running pytest
