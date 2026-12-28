# Hillstrom email experiment: an A/B test analysis

Which email should we send, to whom, and how confident are we?

In 2008 Kevin Hillstrom (MineThatData) published a randomized experiment on 64,000
customers who had bought something in the previous 12 months. Each customer was randomly
assigned to one of three arms: a men's merchandise email, a women's merchandise email, or
no email. Visits, conversions and spend were tracked for the next two weeks.

*Work in progress. The recommendation will be added in milestone 7.*

## Setup

```bash
/opt/homebrew/bin/python3.11 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
pytest                    # all tests (downloads the dataset once)
pytest -m "not data"      # offline tests only
python scripts/01_first_look.py
python scripts/02_validity.py
python scripts/03_power.py
python scripts/04_primary_analysis.py
python scripts/05_variance_reduction.py
```

## Results so far

- [Milestone 1: first look](results/m1/): data structure, arm sizes, pooled outcome rates.
- [Milestone 2: validity checks](docs/m2-validity.md): no sample ratio mismatch, all
  covariates balanced (|SMD| < 0.02), and covariates explain very little outcome
  variance in the control arm.
- [Milestone 3: pre-registration](docs/preregistration.md): visit as the primary metric,
  three confirmatory comparisons with Holm correction, MDE of 1.11 pp for visit, a
  smallest meaningful lift of 1.0 pp (70% power), and the analysis plan for milestones 4–7.
- [Milestone 4: primary analysis](docs/m4-primary-analysis.md): both emails meaningfully
  raise visits (mens +7.7 pp, womens +4.5 pp, mens ahead by 3.1 pp) and raise conversion and spend
  vs control (mens' spend lead over womens is uncertain).
- [Milestone 5: variance reduction](docs/m5-variance-reduction.md): regression adjustment
  narrowed intervals by at most 1.5%, as predicted, and changed no milestone 4 conclusion.

## Data notes

- The source data spells "Suburban" as "Surburban"; the loader corrects it.
- Spend is positive only for converters. It ranges from $29.99 (136 spenders, probably a
  single product price) to $499.00 (12 spenders, which suggests the value is capped).

## Limitations

- **Pre-registration is a discipline, not true blinding.** Hillstrom is a public dataset
  whose results have been widely published. The pre-registration (milestone 3) was written
  before computing any outcome split by arm, but the author cannot be truly blind to the results.
