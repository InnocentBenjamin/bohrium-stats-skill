# Expected output (synthetic examples, verified locally 2026-12-25)

All example data are synthetic, generated for this package; they are NOT
the platform's fixed test cases. Numbers below are the actual engine
output on the shipped CSVs (re-run to reproduce; deterministic).

## grouped_long.csv (3 treatments x 30, long table)
Command: `python3 scripts/stats_analysis.py --analyze --data examples/grouped_long.csv --out-dir /tmp/out --case examples/case_example.json`
then `python3 scripts/validate_output.py --output-dir /tmp/out --case examples/case_example.json`
- status ok, validate ok=true
- Primary: One-way ANOVA F = 66.77, df = [2, 87], p = <0.001,
  eta-squared = 0.6055 (omega-squared = 0.5937, large)
- Post-hoc: 3 pairwise Student t, Holm-adjusted p-values + Hedges g CIs
- Also: Pearson correlation (dose), exploratory OLS, chi-square
  (treatment x batch)

## two_group_skewed.csv (exponential waiting times, 45 vs 45)
- status ok, validate ok=true
- Decision table routes to Mann-Whitney U (non-normal/skew):
  U = 712, p = 0.015, rank-biserial r = -0.2968,
  bootstrap 95% CI [-0.5141, -0.07062]

## concrete_like.csv (no group column; strength target)
- status ok, validate ok=true
- No grouping variable -> OLS regression promoted to primary:
  F = 259.8, df = [3, 116], p = <0.001, R-squared = 0.8705,
  coefficients with 95% CIs, standardized beta, VIF, residual
  normality + Breusch-Pagan diagnostics in report.md

Each run writes report.md + stats_table.md + stats_results.json +
result.json + stats_analysis.py + validate_output.py into --out-dir.
