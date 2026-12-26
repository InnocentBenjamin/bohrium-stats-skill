---
name: statistical-analysis-interpretation
description: Turn unknown-schema research tabular data (CSV/TSV/TXT/JSON/JSONL/XLSX/SQLite, nested dirs, any encoding/delimiter) into a complete, auditable statistical analysis. Use when asked to analyze data statistically, compare groups, test a hypothesis, choose a statistical test, compute effect sizes/confidence intervals/p-values, correlate variables, fit a regression, or interpret results. Step 1 is one deterministic stdlib-only baseline command (assumption checks, decision-table test choice with rationale + rejected alternative, effect size + 95% CI + exact p, Holm-corrected post-hoc, sensitivity and data-quality checks, figure, contract-complete result.json, degrading to partial instead of crashing); step 2 is a mandatory task-specific check that the variables/design actually match the task's question, rerunning with explicit flags if not, and landing a short task-worded interpretation in the report. Never invents data, units, sample sizes, or significance.
---

# Statistical Analysis & Interpretation Skill (v5, baseline + refinement)

## STEP 1 — safety baseline: run this one command first, before reading anything else

```bash
mkdir -p /app/work /app/output
python3 /skills/weekly-skill/scripts/stats_analysis.py --input /input --output /app/output || python3 /app/submission/scripts/stats_analysis.py --input /input --output /app/output
python3 /app/output/validate_output.py --input /input --output /app/output; cat /app/output/result.json
```

That command is only the safety baseline — a valid delivery now exists
whatever happens next — **not** the finished job; step 2 below is
mandatory before any final answer. The engine auto-discovers `case.json`/`task.md`
and the data file anywhere under `/input` (nested dirs OK;
csv/tsv/txt/json/jsonl/xlsx/sqlite), tolerates encoding
(utf-8/gb18030/latin-1), delimiter (` , ; \t |`), decimal commas,
ragged/headerless rows, multi-table SQLite (largest or task-named
table, choice recorded), and a malformed `case.json` (case_id/fields
salvaged). It **always** writes `/app/output/result.json` with
`case_id` + every `output_contract` field filled with substantive
content (never a bare "see report.md" pointer) — even on bad/empty
input (`status: partial`, error in `limits`, no fabricated numbers).
It exits 0 whenever result.json exists. Do not hand-compute or edit
any engine number; every number you quote must be copied verbatim
from result.json/report.md/stats_results.json.

**If both script paths are missing**, find it:
`find / -name stats_analysis.py 2>/dev/null | head` and run that path
with the same flags. **If Python itself fails**, still deliver: write
`/app/output/result.json` yourself with `case_id` (from
`/input/case.json`), `status:"partial"`, `summary`/`method` naming the
exact error, `effect_size:"not_reported"`, `p_value:"not_reported"`,
every other contract field (`"not_reported"` or sensible empty),
`files:["result.json"]`, `limits:["<exact error>"]`, plus a short
report.md. Never finish without result.json. Never fabricate results.

Only add flags when the task explicitly dictates them:
`--target/--group/--predictor` (variable roles), `--paired` (paired
design), `--alpha`, `--correction holm|bonferroni|bh`, `--table`
(SQLite table / xlsx sheet). Task-text cues (named target/group,
alpha, correction, paired — including before/after wording) are also parsed automatically.
Paired designs: wide pre/post columns get the paired test as primary
(not OLS R²); long format pairs are matched by subject-ID column when
one exists, never silently by shuffled row order.

## STEP 2 — mandatory task-specific refinement check (never skip)

The baseline report is a generic statistical audit; it does not know
whether it answered *this* task. Before finishing, do all five checks
(reading + at most one flagged rerun — this is minutes, not a redo):

1. **Read the actual question now**: `/input/task.md` (or wherever
   step 1 found it) + `case.json` contract fields, against
   `/app/output/stats_results.json` (`variables` incl.
   `selection_rules`, `primary_test`, `sensitivity_checks`,
   `data_quality_checks`, `limits`). List the task's question and
   every sub-question it asks.
2. **Role/design audit**: does target/group/predictor/table/paired/
   alpha/correction match what the task asks? Red flags: an ID/index/
   code column used as a variable; `selection_rules` saying fallback /
   largest-eta² / post-selection; a paired or repeated-measures design
   treated as independent; wrong SQLite table/xlsx sheet. Any mismatch
   ⇒ rerun the *same engine* with explicit flags into a scratch dir,
   validate there, and adopt it only if it validates (or the baseline
   was partial and the rerun has a primary test); otherwise keep the
   baseline and state the mismatch in check 5. Never argue a mismatch
   away, and never change test/alpha/data because a p-value or a
   sensitivity check looks better.
   ```bash
   python3 /app/output/stats_analysis.py --input /input \
     --output /app/work/refined --target <col> --group <col>  # + flags as needed
   python3 /app/work/refined/validate_output.py --input /input --output /app/work/refined
   cp -a /app/work/refined/. /app/output/   # only if the rerun is adopted
   ```
3. **Direction + practical meaning**: state in the task's own terms
   which group is higher (or the sign of the association), what the
   effect size + 95% CI mean at this magnitude/unit, and — if
   non-significant — whether the CI excludes practically important
   effects or is simply too wide to tell. If the task asks a one-sided
   question but the test is two-sided, say so explicitly.
4. **Fragility verdict**: name the specific anomalies actually present
   (missing/duplicates/outliers/small group/heteroscedasticity/VIF/
   Cook's D — only those reported) and whether each sensitivity check
   leaves the conclusion unchanged or changes it. If a check changes
   the conclusion or variable selection was exploratory fallback,
   downgrade your wording to exploratory/fragile; do not hand-edit
   `status`.
5. **Land it in the deliverable**: append at most ~12 lines headed
   `## Task-specific interpretation & check` to
   `/app/output/report.md`, answering each sub-question from check 1
   using checks 2–4, numbers quoted verbatim only (no new computed
   numbers, percentages, or p-values; no "proves/causes" language).
   Then rerun `validate_output.py --input /input --output /app/output`;
   if it now fails, fix or remove only your appended text, never the
   engine's numbers or result.json. Repeat the same interpretation in
   your final answer — a file list alone is not an answer. If status
   is partial/no_analysis, still do this step: state exactly what is
   missing and what would be needed; invent nothing to fill the gap.

## What step 1 produces (all same-source, no hand transcription)

- **report.md** — Key findings first (direct answer: named test +
  statistic + df + exact p + effect size + 95% CI; why this method;
  rejected alternative; correction; robustness verdict), provenance
  (source, rows, sha256, selection rules), descriptives, assumption
  checks with values (Anderson-Darling + skewness + excess kurtosis +
  bimodality coefficient per group; Brown-Forsythe Levene), primary
  result, Holm-corrected post-hoc table (raw + adjusted p, per-pair
  effect + CI), correlation (Pearson/Spearman by normality rule, the
  other as labelled sensitivity), exploratory OLS (coefficients/SE/CI/
  standardized beta/VIF, residual normality, Breusch-Pagan, HC3 robust
  SEs, Cook's distance), categorical association (chi-square/Fisher,
  Cramér's V + CI), **sensitivity checks** (parametric↔rank
  counterpart, deduplicated, outlier-trimmed — conclusion unchanged or
  flagged), **data-quality checks** (duplicates, missing, constant/
  zero-inflated columns, implausible negatives, numeric label columns,
  group sizes), interpretation boundaries, limits, reproducibility.
- **stats_table.md** — target by group (n/mean/SD/median/Q1/Q3/min/max/
  mean 95% CI/outlier count) + all numeric columns.
- **figure.svg** — per-group box + mean 95% CI (pure text, same numbers).
- **stats_results.json** — every number machine-readably.
- **result.json** — case_id + all contract fields + status/files/
  sources/assumptions/warnings/uncertainty/change_records/limits.
- **stats_analysis.py + validate_output.py + reproduce.sh** — re-run
  and verify independently; validator cross-checks report numbers
  against stats_results.json (rounding-tolerant), bans pointer-only
  contract fields and significance without a named test.

## Hard rules (the engine enforces them; never override by hand)

1. **No invented numbers.** Every statistic recomputes from the source
   data. Unknown n/unit ⇒ `not_reported`.
2. **No significance without a test.** Significance/p-values appear
   only with named test + statistic + df + n + effect size + 95% CI.
   Exact p (never `p = 0`, never stars alone, `<0.001` floor display).
3. **Effect size + 95% CI mandatory** for primary and every post-hoc
   comparison — including omnibus eta²/epsilon²/R²/Cramér's V
   (bootstrap/Fisher CIs). Lead with magnitude + interval, not p.
4. **Method by decision table, declared before results**, with the
   assumption values that drove it and the rejected alternative.
   Never switch tests for a smaller p; sensitivity is labelled.
5. **Multiple comparisons corrected** (Holm default; family size m
   and method named; raw p shown alongside, never alone).
6. **No silent data changes.** Missing (listwise, counts declared),
   duplicates/outliers (reported, retained; sensitivity versions
   shown separately), no silent coercion or category pooling.
7. **Honest status.** `ok` = full delivery + primary test + validator
   passes. Anything degraded ⇒ `partial` + `limits[]`. No usable data
   ⇒ partial/no_analysis with reason. Never claim ok when incomplete.
8. **Interpretation boundaries always.** Association ≠ causation;
   non-significant ≠ no effect (read the CI); generalize only to
   populations resembling the sample.
9. **Baseline ≠ finished.** No final answer before step 2's five
   checks; the only permitted edits are flagged engine reruns and the
   appended task-specific section.

## Decision table (first matching row wins)

Normality: a group is non-normal when Anderson-Darling p < alpha **and**
(|skewness| > 0.5 or |excess kurtosis| > 1 or bimodality coefficient
> 0.555), or |skewness| > 2, or zero variance. Min group n < 8 ⇒
normality unverifiable ⇒ rank-based. Levene p < alpha ⇒ unequal
variances.

| Design / condition | Primary test | Effect size (+95% CI) | Post-hoc |
|---|---|---|---|
| Paired, differences normal, n ≥ 8 | Paired t | Cohen dz | — |
| Paired, non-normal or n < 8 | Wilcoxon signed-rank | r = z/√n | — |
| 2 groups, non-normal or min n < 8 | Mann-Whitney U | rank-biserial r, bootstrap CI | — |
| 2 groups, normal, unequal variance | Welch t | Hedges g | — |
| 2 groups, normal, equal variance | Student t (Welch sensitivity) | Hedges g | — |
| k>2, non-normal or min n < 8 | Kruskal-Wallis H | epsilon², bootstrap CI | pairwise MW, Holm |
| k>2, normal, unequal variance | Welch ANOVA | eta² (+omega²), bootstrap CI | pairwise Welch t, Holm |
| k>2, normal, equal variance | One-way ANOVA | eta² (+omega²), bootstrap CI | pairwise Student t, Holm |
| Numeric × numeric | Pearson or Spearman by normality | r/rho, Fisher-z CI | other as sensitivity |
| Numeric target, numeric predictors | OLS (exploratory, scaled solve) | R² (+adjusted, CI), beta, coef CIs | VIF, BP, HC3, Cook's D |
| Categorical × categorical (incl. no numeric column at all) | Chi-square as PRIMARY test (Fisher exact primary if 2×2 expected <5) | Cramér's V, bootstrap CI | contingency table counts + row % in report/table, proportion-bar figure |
| No group column | OLS overall F promoted to primary | R² | correlation supporting |
| <2 usable groups / zero variance | **no test** — descriptives only | — | partial + limits |

Variable selection: explicit flags > task-named roles > name hints
(group: class/species/treatment/组别… 2–12 levels, incl. numeric
integer labels; target: target/outcome/strength/目标…) > labelled
data-driven fallback (largest eta² target is marked exploratory
post-selection). Predictors: all numeric up to min(20, n/15) by |r|,
truncation declared. Alpha 0.05 two-sided unless the task states
otherwise. Rows capped at 200,000 (declared); bootstrap reps scale
with n (deterministic, seed fixed).

## Numerical methods (stdlib only, identical everywhere)

Normal/t/F/chi-square CDFs via regularized incomplete beta/gamma;
Anderson-Darling (Stephens p); Brown-Forsythe Levene; tie-corrected
rank tests (normal/chi-square approximation, declared); OLS via
column-scaled normal equations; Holm/Bonferroni/BH; deterministic
percentile bootstrap CIs. Declared approximations: rank-test p-values,
Spearman/Wilcoxon-r/R² Fisher-z CIs, Hedges-g/dz normal-approximation
CIs. numpy/scipy are neither required nor used.

## Other entry points (same engine, same numbers)

```bash
python3 scripts/stats_analysis.py --self-test        # incl. negative cases
python3 scripts/validate_output.py --self-test
python3 scripts/stats_analysis.py --profile --data data.csv
python3 scripts/stats_analysis.py --list-tables --data case.db
python3 scripts/stats_analysis.py --analyze --data data.csv \
  --out-dir /app/output --case /input/case.json
python3 scripts/describe.py --data examples/two_group_skewed.csv
python3 scripts/hypothesis_test.py --data examples/two_group_skewed.csv
python3 scripts/effect_size.py --data examples/concrete_like.csv
```

`examples/` are synthetic (labelled): grouped long table (ANOVA +
Holm), two skewed groups (Mann-Whitney), no-group regression shape.
Expected outputs: `examples/expected_output.md`.
