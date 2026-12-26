#!/usr/bin/env python3
"""Deterministic statistical analysis engine (Python standard library only).

One script is the single source of every number in the delivery:
descriptive table, assumption checks, method selection, hypothesis tests,
effect sizes, confidence intervals, multiple-comparison correction,
correlation, regression, the Markdown report and result.json are all
generated from the same in-memory results dict. Nothing is hand-copied.

No numpy/scipy required. If they happen to be installed they are NOT used,
so results are bit-identical in every environment (no optional-degradation
branch to audit). Distribution functions (normal / t / F / chi-square) are
implemented here from the regularized incomplete beta/gamma functions.

Usage (v2, crash-proof):
    # ONE command for a case directory: auto-discovers case.json/task.md
    # and data (nested dirs; csv/tsv/txt/json/jsonl/xlsx/sqlite) anywhere
    # under --input, and ALWAYS writes a contract-complete
    # <output>/result.json (case_id + every output_contract field),
    # degrading to status=partial with limits instead of crashing.
    python3 stats_analysis.py --input /input --output /app/output
    python3 stats_analysis.py --profile  --data data.csv [--table T]
    python3 stats_analysis.py --extract  --data case.db --table T --out data.csv
    python3 stats_analysis.py --describe --data data.csv [--group G] [--out stats_table.md]
    python3 stats_analysis.py --test     --data data.csv --target Y --group G
    python3 stats_analysis.py --effect   --data data.csv --target Y --group G
    python3 stats_analysis.py --analyze  --data data.csv --out-dir /app/output \
        [--case /input/case.json] [--target Y] [--group G] [--predictor X] \
        [--paired] [--alpha 0.05] [--correction holm|bonferroni|bh]
    python3 stats_analysis.py --self-test

Delivery in the output dir: report.md (key findings first, assumption
checks, decision-table method + rejected alternative, primary effect +
95% CI + exact p, Holm-corrected post-hoc, sensitivity checks,
interpretation boundaries), stats_table.md, stats_results.json,
figure.svg, reproduce.sh, result.json, plus copies of stats_analysis.py
and validate_output.py so the delivery is independently re-runnable.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import random
import re
import shutil
import sqlite3
import sys
import tempfile
import zipfile
import xml.etree.ElementTree as ET

SCHEMA_VERSION = "2.0"
BOOTSTRAP_SEED = 20261225
BOOTSTRAP_REPS = 2000
MAX_ROWS = 200000
GROUP_HINTS = ("class", "species", "cultivar", "group", "category", "label",
               "treatment", "arm", "condition", "类别", "组别", "品种",
               "处理", "分组", "类型")
TARGET_HINTS = ("target", "outcome", "response", "strength", "yield",
                "目标", "因变量", "强度", "产量", "结果")
MISSING_TOKENS = {"", "na", "n/a", "nan", "null", "none", "-", "?"}


# --------------------------------------------------------------------------
# Distribution functions (stdlib only)
# --------------------------------------------------------------------------
def norm_cdf(z):
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def norm_ppf(p):
    """Acklam's rational approximation, refined by one Halley step."""
    if not 0.0 < p < 1.0:
        raise ValueError("p must be in (0,1)")
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00]
    plow, phigh = 0.02425, 1 - 0.02425
    if p < plow:
        q = math.sqrt(-2 * math.log(p))
        x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / \
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    elif p <= phigh:
        q = p - 0.5
        r = q * q
        x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / \
            (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1)
    else:
        q = math.sqrt(-2 * math.log(1 - p))
        x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / \
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    # one Halley refinement step
    e = norm_cdf(x) - p
    u = e * math.sqrt(2 * math.pi) * math.exp(x * x / 2)
    return x - u / (1 + x * u / 2)


def _betacf(a, b, x):
    MAXIT, EPS, FPMIN = 200, 3e-14, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < FPMIN:
        d = FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN:
            d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN:
            d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < EPS:
            break
    return h


def betainc_reg(a, b, x):
    """Regularized incomplete beta I_x(a,b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                  + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def gammainc_reg_lower(a, x):
    """Regularized lower incomplete gamma P(a,x)."""
    if x <= 0.0:
        return 0.0
    if x < a + 1.0:  # series
        ap, total, delta = a, 1.0 / a, 1.0 / a
        for _ in range(500):
            ap += 1.0
            delta *= x / ap
            total += delta
            if abs(delta) < abs(total) * 1e-14:
                break
        return total * math.exp(-x + a * math.log(x) - math.lgamma(a))
    # continued fraction for Q, then P = 1-Q
    FPMIN = 1e-300
    b, c, d = x + 1.0 - a, 1.0 / FPMIN, 1.0 / max(x + 1.0 - a, FPMIN)
    h = d
    for i in range(1, 500):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < FPMIN:
            d = FPMIN
        c = b + an / c
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-14:
            break
    q = math.exp(-x + a * math.log(x) - math.lgamma(a)) * h
    return 1.0 - q


def t_sf(t, df):
    x = df / (df + t * t)
    ib = betainc_reg(df / 2.0, 0.5, x)
    return 0.5 * ib if t >= 0 else 1.0 - 0.5 * ib


P_FLOOR = 1e-300  # p-values are never reported as exactly 0


def t_p_two_sided(t, df):
    return max(P_FLOOR, min(1.0, 2.0 * t_sf(abs(t), df)))


def t_ppf(p, df):
    lo, hi = -100.0, 100.0
    for _ in range(200):
        mid = (lo + hi) / 2.0
        if 1.0 - t_sf(mid, df) < p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def f_sf(f, d1, d2):
    if f <= 0:
        return 1.0
    x = d2 / (d2 + d1 * f)
    return max(P_FLOOR, betainc_reg(d2 / 2.0, d1 / 2.0, x))


def chi2_sf(x, df):
    return max(P_FLOOR, 1.0 - gammainc_reg_lower(df / 2.0, x / 2.0))


# --------------------------------------------------------------------------
# Basic descriptive statistics
# --------------------------------------------------------------------------
def clean(xs):
    return [x for x in xs if x is not None and not (isinstance(x, float)
                                                    and math.isnan(x))]


def mean(xs):
    return sum(xs) / len(xs) if xs else float("nan")


def variance(xs, ddof=1):
    n = len(xs)
    if n - ddof <= 0:
        return 0.0
    m = mean(xs)
    return sum((x - m) ** 2 for x in xs) / (n - ddof)


def sd(xs, ddof=1):
    return math.sqrt(variance(xs, ddof))


def quantile(sorted_xs, q):
    if not sorted_xs:
        return float("nan")
    if len(sorted_xs) == 1:
        return sorted_xs[0]
    pos = q * (len(sorted_xs) - 1)
    lo, hi = int(math.floor(pos)), int(math.ceil(pos))
    if lo == hi:
        return sorted_xs[lo]
    return sorted_xs[lo] + (sorted_xs[hi] - sorted_xs[lo]) * (pos - lo)


def describe_values(xs, alpha=0.05):
    xs = clean(xs)
    n = len(xs)
    if n == 0:
        return {"n": 0}
    s = sorted(xs)
    m, sdev = mean(xs), sd(xs)
    med, q1, q3 = quantile(s, .5), quantile(s, .25), quantile(s, .75)
    iqr = q3 - q1
    lo_f, hi_f = q1 - 1.5 * iqr, q3 + 1.5 * iqr
    outliers = [x for x in xs if x < lo_f or x > hi_f]
    skew = kurt = None
    if n >= 3 and sdev > 0:
        m2 = sum((x - m) ** 2 for x in xs) / n
        m3 = sum((x - m) ** 3 for x in xs) / n
        m4 = sum((x - m) ** 4 for x in xs) / n
        skew = (m3 / m2 ** 1.5) * math.sqrt(n * (n - 1)) / (n - 2) if n > 2 else None
        kurt = (m4 / m2 ** 2 - 3.0) if m2 > 0 else None
    ci = None
    if n >= 2 and sdev > 0:
        half = t_ppf(1 - alpha / 2, n - 1) * sdev / math.sqrt(n)
        ci = [m - half, m + half]
    elif n >= 2:
        ci = [m, m]
    return {"n": n, "mean": m, "sd": sdev, "se": sdev / math.sqrt(n) if n else None,
            "median": med, "q1": q1, "q3": q3, "iqr": iqr,
            "min": s[0], "max": s[-1], "skewness": skew,
            "excess_kurtosis": kurt, "mean_ci95": ci,
            "outlier_count_iqr_rule": len(outliers),
            "cv": (sdev / m) if m != 0 else None}


def ranks(xs):
    """Average ranks (1-based) + tie-group sizes."""
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    ties = []
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        if j > i:
            ties.append(j - i + 1)
        i = j + 1
    return r, ties


# --------------------------------------------------------------------------
# Assumption checks
# --------------------------------------------------------------------------
def anderson_darling_normal(xs):
    """Anderson-Darling normality test (Stephens adjusted statistic + p)."""
    xs = sorted(clean(xs))
    n = len(xs)
    if n < 8:
        return {"test": "Anderson-Darling", "n": n, "statistic": None,
                "p_value": None,
                "note": "n < 8: normality test underpowered; decision uses "
                        "skewness and sample-size rules instead"}
    m, s = mean(xs), sd(xs)
    if s == 0:
        return {"test": "Anderson-Darling", "n": n, "statistic": None,
                "p_value": None, "note": "zero variance (constant values)"}
    total = 0.0
    for i, x in enumerate(xs, start=1):
        z1 = norm_cdf((x - m) / s)
        z2 = norm_cdf((xs[n - i] - m) / s)
        z1 = min(max(z1, 1e-15), 1 - 1e-15)
        z2 = min(max(z2, 1e-15), 1 - 1e-15)
        total += (2 * i - 1) * (math.log(z1) + math.log(1 - z2))
    a2 = -n - total / n
    a2_adj = a2 * (1 + 0.75 / n + 2.25 / n ** 2)
    if a2_adj < 0.2:
        p = 1 - math.exp(-13.436 + 101.14 * a2_adj - 223.73 * a2_adj ** 2)
    elif a2_adj < 0.34:
        p = 1 - math.exp(-8.318 + 42.796 * a2_adj - 59.938 * a2_adj ** 2)
    elif a2_adj < 0.6:
        p = math.exp(0.9177 - 4.279 * a2_adj - 1.38 * a2_adj ** 2)
    else:
        p = math.exp(1.2937 - 5.709 * a2_adj + 0.0186 * a2_adj ** 2)
    return {"test": "Anderson-Darling", "n": n, "statistic": a2_adj,
            "p_value": min(max(p, 0.0), 1.0)}


def levene_brown_forsythe(groups):
    """Brown-Forsythe (median-centred Levene) homogeneity-of-variance test."""
    devs = []
    for g in groups:
        med = quantile(sorted(g), .5)
        devs.append([abs(x - med) for x in g])
    res = anova_oneway(devs, effect_ci=False)
    return {"test": "Brown-Forsythe Levene (median-centred)",
            "statistic": res["statistic"], "df": res["df"],
            "p_value": res["p_value"]}


# --------------------------------------------------------------------------
# Effect sizes
# --------------------------------------------------------------------------
def _boot_reps(n_total):
    """Bootstrap reps scaled to n so large tables cannot blow the budget."""
    if n_total <= 1000:
        return BOOTSTRAP_REPS
    if n_total <= 5000:
        return 1000
    if n_total <= 20000:
        return 300
    return 100


def _percentile_ci(boots):
    if not boots:
        return None
    boots = sorted(boots)
    lo = boots[max(0, int(0.025 * len(boots)))]
    hi = boots[min(len(boots) - 1, int(0.975 * len(boots)) - 1)]
    return [lo, hi]


def cohens_d(a, b):
    na, nb = len(a), len(b)
    sp2 = ((na - 1) * variance(a) + (nb - 1) * variance(b)) / (na + nb - 2)
    if sp2 <= 0:
        return {"cohens_d": 0.0, "hedges_g": 0.0, "ci95": [0.0, 0.0],
                "note": "zero pooled variance"}
    d = (mean(a) - mean(b)) / math.sqrt(sp2)
    df = na + nb - 2
    j = 1 - 3 / (4 * df - 1) if df > 1 else 1.0
    g = j * d
    se = math.sqrt(1 / na + 1 / nb + d ** 2 / (2 * (na + nb)))
    z = norm_ppf(0.975)
    return {"cohens_d": d, "hedges_g": g,
            "ci95": [d - z * se, d + z * se],
            "ci_method": "normal approximation on d (Hedges-Olkin SE)"}


def effect_magnitude_d(d):
    ad = abs(d)
    return ("negligible" if ad < 0.2 else "small" if ad < 0.5 else
            "medium" if ad < 0.8 else "large")


def effect_magnitude_r(r):
    ar = abs(r)
    return ("negligible" if ar < 0.1 else "small" if ar < 0.3 else
            "medium" if ar < 0.5 else "large")


# --------------------------------------------------------------------------
# Hypothesis tests
# --------------------------------------------------------------------------
def t_test_student(a, b, alpha=0.05):
    na, nb = len(a), len(b)
    ma, mb = mean(a), mean(b)
    sp2 = ((na - 1) * variance(a) + (nb - 1) * variance(b)) / (na + nb - 2)
    se = math.sqrt(sp2 * (1 / na + 1 / nb))
    df = na + nb - 2
    t = (ma - mb) / se if se > 0 else 0.0
    half = t_ppf(1 - alpha / 2, df) * se
    eff = cohens_d(a, b)
    return {"test": "Student two-sample t-test", "statistic_name": "t",
            "statistic": t, "df": df, "p_value": t_p_two_sided(t, df),
            "estimate": {"mean_difference": ma - mb,
                         "ci95": [ma - mb - half, ma - mb + half]},
            "effect_size": {"name": "Hedges g", "value": eff["hedges_g"],
                            "cohens_d": eff["cohens_d"], "ci95": eff["ci95"],
                            "magnitude": effect_magnitude_d(eff["hedges_g"])}}


def t_test_welch(a, b, alpha=0.05):
    na, nb = len(a), len(b)
    ma, mb = mean(a), mean(b)
    va, vb = variance(a), variance(b)
    se = math.sqrt(va / na + vb / nb)
    df = (va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1)
                                     + (vb / nb) ** 2 / (nb - 1)) \
        if va + vb > 0 else na + nb - 2
    t = (ma - mb) / se if se > 0 else 0.0
    half = t_ppf(1 - alpha / 2, df) * se
    eff = cohens_d(a, b)
    return {"test": "Welch two-sample t-test", "statistic_name": "t",
            "statistic": t, "df": df, "p_value": t_p_two_sided(t, df),
            "estimate": {"mean_difference": ma - mb,
                         "ci95": [ma - mb - half, ma - mb + half]},
            "effect_size": {"name": "Hedges g", "value": eff["hedges_g"],
                            "cohens_d": eff["cohens_d"], "ci95": eff["ci95"],
                            "magnitude": effect_magnitude_d(eff["hedges_g"])}}


def mann_whitney(a, b, alpha=0.05, bootstrap=True, reps=None):
    na, nb = len(a), len(b)
    r, ties = ranks(a + b)
    ra = sum(r[:na])
    u1 = ra - na * (na + 1) / 2.0
    u2 = na * nb - u1
    mu = na * nb / 2.0
    n = na + nb
    tie_term = sum(t ** 3 - t for t in ties)
    var_u = na * nb / 12.0 * ((n + 1) - tie_term / (n * (n - 1))) if n > 1 else 0
    sigma = math.sqrt(var_u) if var_u > 0 else 0.0
    if sigma > 0:
        z = (u1 - mu - 0.5 * (1 if u1 > mu else -1 if u1 < mu else 0)) / sigma
    else:
        z = 0.0
    p = max(P_FLOOR, min(1.0, 2 * (1 - norm_cdf(abs(z)))))
    r_rb = 2 * u1 / (na * nb) - 1  # +1 when every a exceeds every b
    med_a, med_b = quantile(sorted(a), .5), quantile(sorted(b), .5)
    ci_rb = ci_med = None
    reps = reps or _boot_reps(na + nb)
    if bootstrap and na >= 3 and nb >= 3:
        rng = random.Random(BOOTSTRAP_SEED)
        boots_rb, boots_med = [], []
        for _ in range(reps):
            sa = [a[rng.randrange(na)] for _ in range(na)]
            sb = [b[rng.randrange(nb)] for _ in range(nb)]
            rr, _ = ranks(sa + sb)
            uu = sum(rr[:na]) - na * (na + 1) / 2.0
            boots_rb.append(2 * uu / (na * nb) - 1)
            boots_med.append(quantile(sorted(sa), .5)
                             - quantile(sorted(sb), .5))
        ci_rb = _percentile_ci(boots_rb)
        ci_med = _percentile_ci(boots_med)
    return {"test": "Mann-Whitney U test", "statistic_name": "U",
            "statistic": u1, "u_other": u2, "z": z, "df": None,
            "p_value": p, "p_method": "normal approximation, tie + "
                                       "continuity correction",
            "estimate": {"median_difference": med_a - med_b,
                         "ci95": ci_med,
                         "ci_method": f"percentile bootstrap, {reps} reps, "
                                      f"seed {BOOTSTRAP_SEED}"
                                      if ci_med else None},
            "effect_size": {"name": "rank-biserial r", "value": r_rb,
                            "ci95": ci_rb,
                            "ci_method": f"percentile bootstrap, {reps} "
                                         f"reps, seed {BOOTSTRAP_SEED}"
                                         if ci_rb else None,
                            "magnitude": effect_magnitude_r(r_rb)}}


def paired_tests(a, b, alpha=0.05, force=None):
    """Paired design: choose paired t vs Wilcoxon by normality of diffs.
    force='wilcoxon'|'t' overrides the choice (sensitivity counterpart)."""
    diffs = [x - y for x, y in zip(a, b)]
    n = len(diffs)
    ad = anderson_darling_normal(diffs)
    d = describe_values(diffs)
    nonnormal = (ad["p_value"] is not None and ad["p_value"] < alpha) or \
        (d.get("skewness") is not None and abs(d["skewness"]) > 1.0)
    if force == "wilcoxon" or (force != "t" and (nonnormal or n < 8)):
        nz = [x for x in diffs if x != 0]
        r, ties = ranks([abs(x) for x in nz])
        w_plus = sum(ri for ri, x in zip(r, nz) if x > 0)
        nn = len(nz)
        mu = nn * (nn + 1) / 4.0
        var_w = nn * (nn + 1) * (2 * nn + 1) / 24.0 \
            - sum(t ** 3 - t for t in ties) / 48.0
        z = (w_plus - mu) / math.sqrt(var_w) if var_w > 0 else 0.0
        p = max(P_FLOOR, min(1.0, 2 * (1 - norm_cdf(abs(z)))))
        r_eff = z / math.sqrt(nn) if nn else 0.0
        ci_r = None
        if nn > 3:
            rc = max(-0.999999, min(0.999999, r_eff))
            half_z = norm_ppf(0.975) / math.sqrt(nn - 3)
            ci_r = [math.tanh(math.atanh(rc) - half_z),
                    math.tanh(math.atanh(rc) + half_z)]
        return {"test": "Wilcoxon signed-rank test", "statistic_name": "W",
                "statistic": w_plus, "z": z, "df": None, "p_value": p,
                "estimate": {"median_difference": quantile(sorted(diffs), .5),
                             "ci95": None},
                "effect_size": {"name": "r (z/sqrt(n))", "value": r_eff,
                                "ci95": ci_r,
                                "ci_method": "Fisher z approximation",
                                "magnitude": effect_magnitude_r(r_eff)},
                "assumption": {"differences_normality": ad}}
    md, sdd = mean(diffs), sd(diffs)
    se = sdd / math.sqrt(n)
    t = md / se if se > 0 else 0.0
    half = t_ppf(1 - alpha / 2, n - 1) * se
    dz = md / sdd if sdd > 0 else 0.0
    se_dz = math.sqrt(1.0 / n + dz ** 2 / (2.0 * n)) if n else 0.0
    ci_dz = [dz - norm_ppf(0.975) * se_dz, dz + norm_ppf(0.975) * se_dz]
    return {"test": "Paired t-test", "statistic_name": "t", "statistic": t,
            "df": n - 1, "p_value": t_p_two_sided(t, n - 1),
            "estimate": {"mean_difference": md,
                         "ci95": [md - half, md + half]},
            "effect_size": {"name": "Cohen dz", "value": dz, "ci95": ci_dz,
                            "ci_method": "normal approximation on dz",
                            "magnitude": effect_magnitude_d(dz)},
            "assumption": {"differences_normality": ad}}


def _eta2_of(groups):
    ns = [len(g) for g in groups]
    means = [mean(g) for g in groups]
    grand = sum(n * m for n, m in zip(ns, means)) / sum(ns)
    ssb = sum(n * (m - grand) ** 2 for n, m in zip(ns, means))
    ssw = sum(sum((x - m) ** 2 for x in g) for g, m in zip(groups, means))
    return ssb / (ssb + ssw) if ssb + ssw > 0 else 0.0


def anova_oneway(groups, effect_ci=True):
    k = len(groups)
    ns = [len(g) for g in groups]
    n_total = sum(ns)
    means = [mean(g) for g in groups]
    grand = sum(n * m for n, m in zip(ns, means)) / n_total
    ssb = sum(n * (m - grand) ** 2 for n, m in zip(ns, means))
    ssw = sum(sum((x - m) ** 2 for x in g) for g, m in zip(groups, means))
    dfb, dfw = k - 1, n_total - k
    msb = ssb / dfb if dfb else 0.0
    msw = ssw / dfw if dfw else 0.0
    f = msb / msw if msw > 0 else 0.0
    eta2 = ssb / (ssb + ssw) if ssb + ssw > 0 else 0.0
    omega2 = (ssb - dfb * msw) / (ssb + ssw + msw) if ssb + ssw + msw > 0 else 0.0
    ci_eta, ci_method = None, None
    if effect_ci and all(n >= 3 for n in ns):
        reps = _boot_reps(n_total)
        rng = random.Random(BOOTSTRAP_SEED)
        boots = [_eta2_of([[g[rng.randrange(len(g))] for _ in g]
                           for g in groups]) for _ in range(reps)]
        ci_eta = _percentile_ci(boots)
        ci_method = (f"within-group percentile bootstrap, {reps} reps, "
                     f"seed {BOOTSTRAP_SEED}")
    return {"test": "One-way ANOVA", "statistic_name": "F", "statistic": f,
            "df": [dfb, dfw], "p_value": f_sf(f, dfb, dfw) if dfw > 0 else None,
            "ss_between": ssb, "ss_within": ssw, "ms_within": msw,
            "effect_size": {"name": "eta-squared", "value": eta2,
                            "omega_squared": max(omega2, 0.0),
                            "ci95": ci_eta, "ci_method": ci_method,
                            "magnitude": ("negligible" if eta2 < 0.01 else
                                          "small" if eta2 < 0.06 else
                                          "medium" if eta2 < 0.14 else "large")}}


def welch_anova(groups):
    k = len(groups)
    ns = [len(g) for g in groups]
    means = [mean(g) for g in groups]
    vars_ = [variance(g) for g in groups]
    if any(v <= 0 for v in vars_):
        return anova_oneway(groups)
    w = [n / v for n, v in zip(ns, vars_)]
    w_sum = sum(w)
    grand = sum(wi * m for wi, m in zip(w, means)) / w_sum
    ssb_w = sum(wi * (m - grand) ** 2 for wi, m in zip(w, means))
    lam = sum((1 - wi / w_sum) ** 2 / (n - 1) for wi, n in zip(w, ns))
    f = (ssb_w / (k - 1)) / (1 + 2 * (k - 2) / (k ** 2 - 1) * lam)
    df1 = k - 1
    df2 = (k ** 2 - 1) / (3 * lam) if lam > 0 else sum(ns) - k
    base = anova_oneway(groups)
    return {"test": "Welch one-way ANOVA", "statistic_name": "F",
            "statistic": f, "df": [df1, df2], "p_value": f_sf(f, df1, df2),
            "effect_size": base["effect_size"],
            "effect_note": "eta-squared from classic SS decomposition, "
                           "reported descriptively alongside Welch F"}


def _kruskal_h(groups):
    ns = [len(g) for g in groups]
    n_total = sum(ns)
    allv = [x for g in groups for x in g]
    r, ties = ranks(allv)
    idx, rank_sums = 0, []
    for n in ns:
        rank_sums.append(sum(r[idx:idx + n]))
        idx += n
    h = 12.0 / (n_total * (n_total + 1)) * \
        sum(rs ** 2 / n for rs, n in zip(rank_sums, ns)) - 3 * (n_total + 1)
    tie_corr = 1 - sum(t ** 3 - t for t in ties) / (n_total ** 3 - n_total) \
        if n_total > 1 else 1.0
    return h / tie_corr if tie_corr > 0 else h


def kruskal_wallis(groups, effect_ci=True):
    k = len(groups)
    ns = [len(g) for g in groups]
    n_total = sum(ns)
    h = _kruskal_h(groups)
    df = k - 1
    eps2 = max(0.0, (h - k + 1) / (n_total - k)) if n_total > k else 0.0
    ci_eps, ci_method = None, None
    if effect_ci and all(n >= 3 for n in ns) and n_total > k:
        reps = min(_boot_reps(n_total), 1000)
        rng = random.Random(BOOTSTRAP_SEED)
        boots = []
        for _ in range(reps):
            bg = [[g[rng.randrange(len(g))] for _ in g] for g in groups]
            boots.append(max(0.0, (_kruskal_h(bg) - k + 1) / (n_total - k)))
        ci_eps = _percentile_ci(boots)
        ci_method = (f"within-group percentile bootstrap, {reps} reps, "
                     f"seed {BOOTSTRAP_SEED}")
    return {"test": "Kruskal-Wallis H test", "statistic_name": "H",
            "statistic": h, "df": df, "p_value": chi2_sf(h, df),
            "effect_size": {"name": "epsilon-squared", "value": eps2,
                            "ci95": ci_eps, "ci_method": ci_method,
                            "magnitude": ("negligible" if eps2 < 0.01 else
                                          "small" if eps2 < 0.06 else
                                          "medium" if eps2 < 0.14 else "large")}}


def adjust_pvalues(pvals, method="holm"):
    m = len(pvals)
    if m == 0:
        return []
    if method == "bonferroni":
        return [min(1.0, p * m) for p in pvals]
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [0.0] * m
    if method == "holm":
        running = 0.0
        for rank, i in enumerate(order):
            running = max(running, (m - rank) * pvals[i])
            adj[i] = min(1.0, running)
    elif method == "bh":
        running = 1.0
        for rank in range(m - 1, -1, -1):
            i = order[rank]
            running = min(running, pvals[i] * m / (rank + 1))
            adj[i] = min(1.0, running)
    else:
        raise ValueError(f"unknown correction {method}")
    return adj


def pearson(xs, ys):
    n = len(xs)
    mx, my = mean(xs), mean(ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    r = sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else 0.0
    r = max(-0.999999, min(0.999999, r))
    t = r * math.sqrt((n - 2) / (1 - r ** 2)) if n > 2 else 0.0
    p = t_p_two_sided(t, n - 2) if n > 2 else None
    ci = None
    if n > 3:
        z = math.atanh(r)
        se = 1 / math.sqrt(n - 3)
        half = norm_ppf(0.975) * se
        ci = [math.tanh(z - half), math.tanh(z + half)]
    return {"method": "Pearson", "r": r, "n": n, "statistic_name": "t",
            "statistic": t, "df": n - 2, "p_value": p, "ci95": ci,
            "ci_method": "Fisher z", "magnitude": effect_magnitude_r(r)}


def spearman(xs, ys):
    rx, _ = ranks(xs)
    ry, _ = ranks(ys)
    base = pearson(rx, ry)
    base["method"] = "Spearman"
    base["rho"] = base.pop("r")
    base["ci_method"] = "Fisher z approximation on rho"
    return base


def chi_square(table):
    """table: list of rows of counts. Fisher exact added for 2x2."""
    rows, cols = len(table), len(table[0])
    row_tot = [sum(r) for r in table]
    col_tot = [sum(table[i][j] for i in range(rows)) for j in range(cols)]
    n = sum(row_tot)
    expected = [[row_tot[i] * col_tot[j] / n for j in range(cols)]
                for i in range(rows)]
    chi2 = sum((table[i][j] - expected[i][j]) ** 2 / expected[i][j]
               for i in range(rows) for j in range(cols)
               if expected[i][j] > 0)
    df = (rows - 1) * (cols - 1)
    min_exp = min(min(r) for r in expected)
    cramers_v = math.sqrt(chi2 / (n * min(rows - 1, cols - 1))) \
        if n and min(rows, cols) > 1 else 0.0
    ci_v, ci_method = None, None
    if n >= 10 and min(rows, cols) > 1:
        cells = [(i, j, table[i][j]) for i in range(rows)
                 for j in range(cols) if table[i][j] > 0]
        cum, acc = [], 0
        for i, j, c in cells:
            acc += c
            cum.append((acc, i, j))
        reps = min(_boot_reps(n), 1000)
        rng = random.Random(BOOTSTRAP_SEED)
        boots = []
        for _ in range(reps):
            bt = [[0] * cols for _ in range(rows)]
            for _ in range(n):
                u = rng.randrange(n)
                for threshold, i, j in cum:
                    if u < threshold:
                        bt[i][j] += 1
                        break
            rt = [sum(r) for r in bt]
            ct = [sum(bt[i][j] for i in range(rows)) for j in range(cols)]
            bchi2 = sum((bt[i][j] - rt[i] * ct[j] / n) ** 2
                        / (rt[i] * ct[j] / n)
                        for i in range(rows) for j in range(cols)
                        if rt[i] * ct[j] > 0)
            boots.append(math.sqrt(bchi2 / (n * min(rows - 1, cols - 1))))
        ci_v = _percentile_ci(boots)
        ci_method = (f"multinomial percentile bootstrap, {reps} reps, "
                     f"seed {BOOTSTRAP_SEED}")
    out = {"test": "Chi-square test of independence",
           "statistic_name": "chi2", "statistic": chi2, "df": df,
           "p_value": chi2_sf(chi2, df), "n": n, "table": table,
           "expected_min": min_exp,
           "effect_size": {"name": "Cramer's V", "value": cramers_v,
                           "ci95": ci_v, "ci_method": ci_method,
                           "magnitude": effect_magnitude_r(cramers_v)},
           "warning": ("expected count < 5 in at least one cell; "
                       "chi-square approximation unreliable"
                       if min_exp < 5 else None)}
    if rows == 2 and cols == 2:
        out["fisher_exact_p"] = fisher_exact_2x2(table)
        if min_exp < 5:
            out["primary_p_value"] = out["fisher_exact_p"]
            out["primary_method"] = "Fisher exact (expected count < 5)"
    return out


def fisher_exact_2x2(table):
    (a, b), (c, d) = table
    n = a + b + c + d
    r1, c1 = a + b, a + c

    def hyper(x):
        return (math.comb(c1, x) * math.comb(n - c1, r1 - x)) / math.comb(n, r1)
    p_obs = hyper(a)
    lo = max(0, r1 - (n - c1))
    hi = min(r1, c1)
    return sum(hyper(x) for x in range(lo, hi + 1)
               if hyper(x) <= p_obs * (1 + 1e-9))


# --------------------------------------------------------------------------
# OLS regression (normal equations, Gauss-Jordan inverse)
# --------------------------------------------------------------------------
def _mat_inverse(mat):
    n = len(mat)
    aug = [row[:] + [1.0 if i == j else 0.0 for j in range(n)]
           for i, row in enumerate(mat)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) < 1e-12:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        div = aug[col][col]
        aug[col] = [v / div for v in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                factor = aug[r][col]
                aug[r] = [v - factor * w for v, w in zip(aug[r], aug[col])]
    return [row[n:] for row in aug]


def ols(y, x_cols, x_names, alpha=0.05, _diagnostics=True):
    """x_cols: list of predictor columns (no intercept; added here)."""
    n = len(y)
    p = len(x_cols) + 1
    if n <= p + 1:
        return None
    X = [[1.0] + [col[i] for col in x_cols] for i in range(n)]
    # Column scaling before inversion: predictors on wildly different
    # scales (e.g. proline ~1000 vs hue ~1) otherwise wreck the normal
    # equations. Invert the scaled XtX, then map the inverse back.
    scales = [1.0] + [(sd(col) or 1.0) for col in x_cols]
    Xs = [[X[i][a] / scales[a] for a in range(p)] for i in range(n)]
    xtx_s = [[sum(Xs[i][a] * Xs[i][b] for i in range(n)) for b in range(p)]
             for a in range(p)]
    inv_s = _mat_inverse(xtx_s)
    if inv_s is None:
        return {"error": "design matrix singular (perfect collinearity); "
                         "regression not fitted"}
    inv = [[inv_s[a][b] / (scales[a] * scales[b]) for b in range(p)]
           for a in range(p)]
    xty = [sum(X[i][a] * y[i] for i in range(n)) for a in range(p)]
    beta = [sum(inv[a][b] * xty[b] for b in range(p)) for a in range(p)]
    yhat = [sum(X[i][a] * beta[a] for a in range(p)) for i in range(n)]
    resid = [y[i] - yhat[i] for i in range(n)]
    ybar = mean(y)
    sst = sum((v - ybar) ** 2 for v in y)
    sse = sum(r ** 2 for r in resid)
    df_resid = n - p
    mse = sse / df_resid if df_resid else 0.0
    r2 = 1 - sse / sst if sst > 0 else 0.0
    adj_r2 = 1 - (1 - r2) * (n - 1) / df_resid if df_resid else r2
    f_stat = ((sst - sse) / (p - 1)) / mse if p > 1 and mse > 0 else 0.0
    f_p = f_sf(f_stat, p - 1, df_resid) if p > 1 else None
    names = ["intercept"] + list(x_names)
    # HC3 heteroscedasticity-robust covariance + leverage / Cook's D
    leverage = [sum(X[i][a] * inv[a][b] * X[i][b]
                    for a in range(p) for b in range(p)) for i in range(n)]
    meat = [[sum(X[i][a] * X[i][b] * resid[i] ** 2
                 / max(1.0 - leverage[i], 1e-9) ** 2 for i in range(n))
             for b in range(p)] for a in range(p)]
    cov_hc3 = [[sum(inv[a][u] * meat[u][v] * inv[v][b]
                    for u in range(p) for v in range(p))
                for b in range(p)] for a in range(p)]
    cooks = [(resid[i] ** 2 / (p * mse) * leverage[i]
              / max(1.0 - leverage[i], 1e-9) ** 2) if mse > 0 else 0.0
             for i in range(n)]
    cook_max_i = max(range(n), key=lambda i: cooks[i]) if n else None
    # standardized coefficients + VIF
    sy = sd(y)
    coefs = []
    for a in range(p):
        se = math.sqrt(max(mse * inv[a][a], 0.0))
        t = beta[a] / se if se > 0 else 0.0
        half = t_ppf(1 - alpha / 2, df_resid) * se
        se_hc3 = math.sqrt(max(cov_hc3[a][a], 0.0))
        t_hc3 = beta[a] / se_hc3 if se_hc3 > 0 else 0.0
        half_hc3 = t_ppf(1 - alpha / 2, df_resid) * se_hc3
        entry = {"term": names[a], "coefficient": beta[a], "se": se,
                 "t": t, "p_value": t_p_two_sided(t, df_resid),
                 "ci95": [beta[a] - half, beta[a] + half],
                 "se_hc3_robust": se_hc3, "t_hc3_robust": t_hc3,
                 "p_value_hc3_robust": t_p_two_sided(t_hc3, df_resid),
                 "ci95_hc3_robust": [beta[a] - half_hc3,
                                     beta[a] + half_hc3]}
        if a > 0:
            sx = sd(x_cols[a - 1])
            entry["standardized_beta"] = beta[a] * sx / sy if sy > 0 else None
            others = [x_cols[j] for j in range(len(x_cols)) if j != a - 1]
            if others:
                sub = ols(x_cols[a - 1], others,
                          [x_names[j] for j in range(len(x_cols))
                           if j != a - 1], alpha, _diagnostics=False) \
                    if _diagnostics else None
                r2_j = sub.get("r_squared", 0.0) if sub else 0.0
                entry["vif"] = 1.0 / (1.0 - r2_j) if r2_j < 1 else float("inf")
            else:
                entry["vif"] = 1.0
        coefs.append(entry)
    # residual diagnostics: normality + Breusch-Pagan heteroscedasticity
    resid_ad = anderson_darling_normal(resid)
    bp = None
    if p > 1:
        sq = [r ** 2 for r in resid]
        aux = ols(sq, x_cols, x_names, alpha, _diagnostics=False) \
            if _diagnostics else None
        if aux and "r_squared" in aux:
            lm = n * aux["r_squared"]
            bp = {"test": "Breusch-Pagan", "statistic_name": "LM",
                  "statistic": lm, "df": p - 1,
                  "p_value": chi2_sf(lm, p - 1)}
    r2_ci = None
    if n > p + 3 and 0 <= r2 < 1:
        # Fisher-z approximation on sqrt(R^2) (declared approximation)
        zr = math.atanh(min(math.sqrt(max(r2, 0.0)), 0.999999))
        half_z = norm_ppf(0.975) / math.sqrt(n - p - 2)
        r2_ci = [math.tanh(max(zr - half_z, 0.0)) ** 2,
                 math.tanh(zr + half_z) ** 2]
    return {"model": "OLS linear regression", "n": n,
            "predictors": list(x_names), "coefficients": coefs,
            "r_squared": r2, "adjusted_r_squared": adj_r2,
            "r_squared_ci95": r2_ci,
            "r_squared_ci_method": "Fisher-z approximation on sqrt(R^2)",
            "f_statistic": f_stat, "f_df": [p - 1, df_resid],
            "f_p_value": f_p, "residual_sd": math.sqrt(mse),
            "diagnostics": {"residual_normality": resid_ad,
                            "breusch_pagan": bp,
                            "max_leverage": max(leverage) if leverage else None,
                            "cooks_distance_max": cooks[cook_max_i]
                            if cook_max_i is not None else None,
                            "cooks_distance_max_row_index": cook_max_i,
                            "cooks_distance_over_4_over_n": sum(
                                1 for d in cooks if d > 4.0 / n),
                            "robust_se": "HC3 (per-coefficient "
                                         "se_hc3_robust / p_value_hc3_robust)"}}


# --------------------------------------------------------------------------
# Input reading / profiling
# --------------------------------------------------------------------------
def _is_missing(v):
    return v is None or (isinstance(v, str)
                         and v.strip().lower() in MISSING_TOKENS)


def _to_float(v):
    """Tolerant numeric parse: thousands separators, decimal comma,
    percent, accounting parentheses, inf/nan -> missing. None if not
    numeric (never silently coerces text to a number)."""
    if _is_missing(v) or isinstance(v, bool):
        return None
    if isinstance(v, (int, float)):
        return float(v) if math.isfinite(float(v)) else None
    s = str(v).strip().replace("\u00a0", "").replace(" ", "")
    if not s:
        return None
    neg = False
    if s.startswith("(") and s.endswith(")"):
        neg, s = True, s[1:-1]
    pct = s.endswith("%")
    if pct:
        s = s[:-1]
    try:
        if "," in s and "." in s:
            # 1,234.5 (thousands) or 1.234,5 (decimal comma)
            if s.rfind(",") > s.rfind("."):
                s = s.replace(".", "").replace(",", ".")
            else:
                s = s.replace(",", "")
        elif "," in s:
            parts = s.split(",")
            if len(parts) == 2 and len(parts[1]) != 3:
                s = s.replace(",", ".")          # decimal comma 1,5
            elif len(parts) == 2 and len(parts[0]) <= 2 and \
                    parts[1] != "000":
                s = s.replace(",", ".")          # 12,345 ambiguous -> decimal
            else:
                s = s.replace(",", "")           # thousands 1,234,567
        val = float(s)
    except ValueError:
        return None
    if not math.isfinite(val):
        return None
    if pct:
        val /= 100.0
    return -val if neg else val


def _decode_text(raw):
    for enc in ("utf-8-sig", "gb18030"):
        try:
            return raw.decode(enc), enc
        except UnicodeDecodeError:
            continue
    return raw.decode("latin-1"), "latin-1 (fallback)"


def _clean_headers(raw_headers, notes):
    headers, seen = [], {}
    for i, h in enumerate(raw_headers):
        name = str(h).strip() if h is not None else ""
        if not name:
            name = f"col_{i + 1}"
            notes.append(f"empty header at position {i + 1} named {name}")
        if name in seen:
            seen[name] += 1
            notes.append(f"duplicate header {name!r} renamed "
                         f"{name}_{seen[name]}")
            name = f"{name}_{seen[name]}"
        else:
            seen[name] = 1
        headers.append(name)
    return headers


def _rows_from_grid(grid, notes):
    """grid: list of lists (first row may be header). Handles headerless
    numeric first row, ragged rows, blank lines."""
    grid = [r for r in grid
            if r is not None and any(not _is_missing(c) for c in r)]
    if not grid:
        return [], []
    width = max(len(r) for r in grid)
    grid = [list(r) + [None] * (width - len(r)) for r in grid]
    first = grid[0]
    numeric_first = sum(1 for c in first if _to_float(c) is not None)
    if width and numeric_first >= max(1, int(0.8 * width)) and len(grid) > 1:
        headers = [f"col_{i + 1}" for i in range(width)]
        notes.append("no header row detected (first row numeric); "
                     "synthesized col_1..col_n names, all rows kept as data")
        data = grid
    else:
        headers = _clean_headers(first, notes)
        data = grid[1:]
    rows = [dict(zip(headers, r)) for r in data]
    return headers, rows


def _read_delimited(text, ext, notes):
    lines = [ln for ln in text.splitlines() if ln.strip()][:50]
    best_delim, best_score = ",", -1
    for delim in (",", ";", "\t", "|"):
        counts = [ln.count(delim) for ln in lines]
        if not counts or max(counts) == 0:
            continue
        # prefer delimiter present on most lines with consistent count
        score = sum(1 for c in counts if c > 0) * 10 - \
            (max(counts) - min(c for c in counts if c > 0))
        if ext == ".tsv" and delim == "\t":
            score += 5
        if score > best_score:
            best_delim, best_score = delim, score
    reader = csv.reader(io.StringIO(text, newline=""),
                        delimiter=best_delim)
    grid = list(reader)
    notes.append(f"delimiter sniffed as {best_delim!r}")
    return _rows_from_grid(grid, notes), best_delim


def _read_json_records(text, notes):
    try:
        data = json.loads(text)
    except json.JSONDecodeError:
        records = []
        bad = 0
        for line in text.splitlines():
            if not line.strip():
                continue
            try:
                records.append(json.loads(line))
            except json.JSONDecodeError:
                bad += 1
        if bad:
            notes.append(f"{bad} unparseable JSON line(s) skipped")
        if not records:
            raise
        data = records
    if isinstance(data, dict):
        for key in ("records", "data", "rows", "items", "result"):
            if isinstance(data.get(key), list):
                notes.append(f"JSON records taken from key {key!r}")
                data = data[key]
                break
        else:
            if data and all(isinstance(v, list) for v in data.values()):
                cols = list(data.keys())
                n = max(len(v) for v in data.values())
                rows = [{c: (data[c][i] if i < len(data[c]) else None)
                         for c in cols} for i in range(n)]
                notes.append("JSON column-oriented dict transposed to rows")
                return cols, rows
            data = [data]
    if isinstance(data, list) and data and \
            all(isinstance(r, (list, tuple)) for r in data):
        return _rows_from_grid([list(r) for r in data], notes)
    records = [r if isinstance(r, dict) else {"value": r} for r in data] \
        if isinstance(data, list) else []
    columns = []
    for rec in records:
        for k in rec:
            if str(k) not in columns:
                columns.append(str(k))
    rows = []
    for rec in records:
        row = {}
        for c in columns:
            v = rec.get(c)
            row[c] = json.dumps(v, ensure_ascii=False) \
                if isinstance(v, (dict, list)) else v
        rows.append(row)
    return columns, rows


def _read_xlsx(raw, table, notes):
    """Stdlib-only XLSX reader (zipfile + XML): shared strings, inline
    strings, cached formula values. Picks the named sheet or the sheet
    with the most data rows."""
    zf = zipfile.ZipFile(io.BytesIO(raw))
    names = zf.namelist()
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
          "r": "http://schemas.openxmlformats.org/officeDocument/2006/"
               "relationships"}
    shared = []
    if "xl/sharedStrings.xml" in names:
        root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
        for si in root.findall("m:si", ns):
            shared.append("".join(t.text or ""
                                  for t in si.iter(
                                      "{http://schemas.openxmlformats.org/"
                                      "spreadsheetml/2006/main}t")))
    sheets = []  # (sheet_name, path)
    try:
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = {}
        if "xl/_rels/workbook.xml.rels" in names:
            rroot = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
            for rel in rroot:
                rels[rel.get("Id")] = rel.get("Target")
        for sh in wb.iter("{http://schemas.openxmlformats.org/"
                          "spreadsheetml/2006/main}sheet"):
            target = rels.get(sh.get(
                "{http://schemas.openxmlformats.org/officeDocument/2006/"
                "relationships}id"), "")
            path = target if target.startswith("xl/") else "xl/" + \
                target.lstrip("/")
            sheets.append((sh.get("name") or path, path))
    except Exception:
        sheets = []
    if not sheets:
        sheets = [(n, n) for n in names
                  if re.match(r"xl/worksheets/sheet\d+\.xml$", n)]
    if not sheets:
        raise ValueError("xlsx contains no readable worksheet")

    def col_index(ref):
        idx = 0
        for ch in re.match(r"[A-Z]+", ref or "A").group(0):
            idx = idx * 26 + (ord(ch) - 64)
        return idx - 1

    def sheet_grid(path):
        root = ET.fromstring(zf.read(path))
        grid = []
        for row_el in root.iter("{http://schemas.openxmlformats.org/"
                                "spreadsheetml/2006/main}row"):
            cells = {}
            for c in row_el:
                if not c.tag.endswith("}c"):
                    continue
                t = c.get("t")
                v_el = c.find("m:v", ns)
                is_el = c.find("m:is", ns)
                if t == "inlineStr" and is_el is not None:
                    val = "".join(x.text or "" for x in is_el.iter(
                        "{http://schemas.openxmlformats.org/spreadsheetml/"
                        "2006/main}t"))
                elif v_el is None or v_el.text is None:
                    val = None
                elif t == "s":
                    val = shared[int(v_el.text)] \
                        if int(v_el.text) < len(shared) else None
                elif t in ("str", "e"):
                    val = v_el.text
                else:
                    val = _to_float(v_el.text)
                    if val is None:
                        val = v_el.text
                cells[col_index(c.get("r"))] = val
            if cells:
                grid.append([cells.get(i) for i in range(max(cells) + 1)])
        return grid

    chosen = None
    if table:
        for name, path in sheets:
            if name.lower() == str(table).lower():
                chosen = (name, path)
                break
    grids = {}
    for name, path in sheets:
        try:
            grids[name] = sheet_grid(path)
        except Exception as e:
            notes.append(f"sheet {name!r} unreadable: {e}")
    if chosen is None:
        if not grids:
            raise ValueError("no xlsx sheet could be parsed")
        chosen_name = max(grids, key=lambda nm: len(grids[nm]))
        chosen = (chosen_name, None)
        if len(sheets) > 1:
            notes.append(f"xlsx has sheets {[n for n, _ in sheets]}; "
                         f"chose {chosen_name!r} (most rows)")
    columns, rows = _rows_from_grid(grids[chosen[0]], notes)
    return columns, rows, chosen[0]


def _read_sqlite(path, table, task_text, notes):
    con = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    try:
        tables = [r[0] for r in con.execute(
            "SELECT name FROM sqlite_master WHERE type IN ('table','view') "
            "AND name NOT LIKE 'sqlite_%' ORDER BY name")]
        if not tables:
            raise ValueError("SQLite file contains no tables")
        counts = {}
        for t in tables:
            try:
                counts[t] = con.execute(
                    f'SELECT COUNT(*) FROM "{t.replace(chr(34), chr(34)*2)}"'
                ).fetchone()[0]
            except Exception:
                counts[t] = 0
        chosen = None
        if table:
            for t in tables:
                if t.lower() == str(table).lower():
                    chosen = t
                    break
            if chosen is None:
                notes.append(f"requested table {table!r} not in {tables}; "
                             "falling back to automatic choice")
        if chosen is None and task_text:
            named = [t for t in tables
                     if t.lower() in task_text.lower() and counts[t] > 0]
            if len(named) == 1:
                chosen = named[0]
                notes.append(f"SQLite table {chosen!r} named in task text")
        if chosen is None:
            chosen = max(tables, key=lambda t: counts[t])
            if len(tables) > 1:
                notes.append(f"SQLite has tables {tables} with row counts "
                             f"{counts}; chose {chosen!r} (largest) — "
                             "pass --table to override")
        cur = con.execute(
            f'SELECT * FROM "{chosen.replace(chr(34), chr(34)*2)}" '
            f"LIMIT {MAX_ROWS + 1}")
        columns = [d[0] for d in cur.description]
        rows = [dict(zip(columns, r)) for r in cur.fetchall()]
        return columns, rows, chosen, tables
    finally:
        con.close()


def read_table(path, table=None, task_text=""):
    """Return (columns, rows-as-dicts, meta). Tolerant reader for
    CSV/TSV/TXT (any delimiter/encoding, ragged, headerless), JSON/JSONL
    (several shapes), XLSX (stdlib), SQLite (auto table choice).
    Format is sniffed by magic bytes, not only by extension."""
    ext = os.path.splitext(path)[1].lower()
    with open(path, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    notes = []
    meta = {"source_path": path, "sha256": sha, "source_table": table,
            "notes": notes}
    is_sqlite = raw[:16].startswith(b"SQLite format 3")
    is_zip = raw[:2] == b"PK"
    if is_sqlite or ext in (".db", ".sqlite", ".sqlite3"):
        columns, rows, chosen, tables = _read_sqlite(
            path, table, task_text, notes)
        meta.update({"format": "sqlite", "source_table": chosen,
                     "tables": tables})
    elif ext in (".xlsx", ".xlsm") or (is_zip and ext not in
                                       (".json", ".csv", ".tsv", ".txt")):
        columns, rows, sheet = _read_xlsx(raw, table, notes)
        meta.update({"format": "xlsx", "source_table": sheet})
    elif ext in (".json", ".jsonl"):
        text, enc = _decode_text(raw)
        columns, rows = _read_json_records(text, notes)
        meta.update({"format": "json", "encoding": enc})
    else:
        text, enc = _decode_text(raw)
        stripped = text.lstrip()
        if stripped.startswith(("[", "{")) and ext not in (".csv", ".tsv"):
            try:
                columns, rows = _read_json_records(text, notes)
                meta.update({"format": "json (sniffed)", "encoding": enc})
            except Exception:
                (columns, rows), delim = _read_delimited(text, ext, notes)
                meta.update({"format": "delimited", "encoding": enc,
                             "delimiter": delim})
        else:
            (columns, rows), delim = _read_delimited(text, ext, notes)
            meta.update({"format": "delimited", "encoding": enc,
                         "delimiter": delim})
    # normalize: string keys, bytes decoded, cap rows
    columns = [str(c) for c in columns]
    norm_rows = []
    for r in rows:
        norm_rows.append({str(k): (v.decode("utf-8", "replace")
                                   if isinstance(v, bytes) else v)
                          for k, v in r.items()})
    truncated = len(norm_rows) > MAX_ROWS
    norm_rows = norm_rows[:MAX_ROWS]
    if truncated:
        notes.append(f"input truncated at {MAX_ROWS} rows")
    meta.update({"rows": len(norm_rows), "columns": columns,
                 "truncated_at_max_rows": truncated})
    return columns, norm_rows, meta


def profile(columns, rows):
    cols = {}
    for col in columns:
        vals = [r.get(col) for r in rows]
        missing = sum(1 for v in vals if _is_missing(v))
        numeric = [_to_float(v) for v in vals]
        n_numeric = sum(1 for v in numeric if v is not None)
        present = len(vals) - missing
        kind = "numeric" if present and n_numeric >= 0.9 * present \
            else "categorical"
        entry = {"kind": kind, "missing": missing, "n_present": present}
        if kind == "numeric":
            entry["describe"] = describe_values(numeric)
            uniq = sorted(set(v for v in numeric if v is not None))
            entry["n_unique"] = len(uniq)
            entry["integer_levels"] = len(uniq) if all(
                float(v).is_integer() for v in uniq) else None
        else:
            levels = {}
            for v in vals:
                if not _is_missing(v):
                    levels[str(v)] = levels.get(str(v), 0) + 1
            entry["levels"] = dict(sorted(levels.items(),
                                          key=lambda kv: -kv[1])[:30])
            entry["n_levels"] = len(levels)
        cols[col] = entry
    seen, dup = set(), 0
    for r in rows:
        key = tuple(str(r.get(c)) for c in columns)
        if key in seen:
            dup += 1
        seen.add(key)
    numeric_cols = [c for c in columns if cols[c]["kind"] == "numeric"]
    # precompute numeric columns once; stride-subsample huge tables for
    # the correlation ranking only (descriptives use all rows)
    num_data = {c: [_to_float(r.get(c)) for r in rows]
                for c in numeric_cols}
    stride = 1 if len(rows) <= 20000 else int(math.ceil(len(rows) / 20000))
    corrs = []
    for i, a in enumerate(numeric_cols):
        for b in numeric_cols[i + 1:]:
            pairs = [(x, y) for x, y in zip(num_data[a][::stride],
                                            num_data[b][::stride])
                     if x is not None and y is not None]
            if len(pairs) >= 4:
                pr = pearson([x for x, _ in pairs], [y for _, y in pairs])
                corrs.append({"pair": [a, b], "r": pr["r"], "n": pr["n"]})
    corrs.sort(key=lambda d: -abs(d["r"]))
    return {"columns": cols, "duplicate_rows_excess": dup,
            "numeric_columns": numeric_cols,
            "categorical_columns": [c for c in columns
                                    if cols[c]["kind"] != "numeric"],
            "correlations_ranked": corrs}


def _group_levels(rows, group_col):
    levels = {}
    for r in rows:
        v = r.get(group_col)
        if not _is_missing(v):
            levels.setdefault(str(v), []).append(r)
    return dict(sorted(levels.items()))


def _task_named_column(task_text, columns, patterns):
    """Find a column explicitly named in the task for a role, e.g.
    'target is strength', 'group by species', '因变量为强度'. A bare
    mention (data dictionary listing every column) does NOT count."""
    if not task_text:
        return None
    low = task_text.lower()
    for pat in patterns:
        for m in re.finditer(pat, low):
            tail = low[m.end():m.end() + 60]
            hits = [(tail.index(c.lower()), -len(c), c) for c in columns
                    if c.lower() in tail]
            if hits:
                return min(hits)[2]
    return None


def select_variables(columns, rows, prof, target=None, group=None,
                     predictor=None, task_text=""):
    """Deterministic variable selection; returns (target, group, predictor,
    rules_fired). Explicit arguments > task-named roles > name hints >
    data-driven fallback (labelled as such)."""
    rules = []
    numeric = prof["numeric_columns"]
    if group is None:
        named_g = _task_named_column(task_text, columns, [
            r"group(?:ing)?\s*(?:column|variable)?\s*(?:is|:|=|by)\s*",
            r"grouped by\s*", r"compare[^.\n]{0,40}?\bby\s*",
            r"分组(?:列|变量)?\s*(?:为|是|:|：|=)\s*", r"按\s*",
            r"组别(?:列)?\s*(?:为|是|:|：|=)\s*"])
        if named_g and named_g in columns:
            group = named_g
            rules.append(f"group={group}: explicitly named in task text")
    if target is None:
        named_t = _task_named_column(task_text, columns, [
            r"target\s*(?:column|variable)?\s*(?:is|:|=)\s*",
            r"outcome\s*(?:column|variable)?\s*(?:is|:|=)\s*",
            r"response\s*(?:column|variable)?\s*(?:is|:|=)\s*",
            r"dependent variable\s*(?:is|:|=)\s*",
            r"目标(?:列|变量)?\s*(?:为|是|:|：|=)\s*",
            r"因变量\s*(?:为|是|:|：|=)\s*",
            r"结果(?:列|变量)\s*(?:为|是|:|：|=)\s*"])
        if named_t and named_t in numeric and named_t != group:
            target = named_t
            rules.append(f"target={target}: explicitly named in task text")
    # group: hint-named categorical 2-12 levels > hint numeric integer levels
    #        > first categorical 2-12 levels
    if group is None:
        def hinted(c):
            return any(h in c.lower() for h in GROUP_HINTS)
        cands = [c for c in prof["categorical_columns"]
                 if 2 <= prof["columns"][c].get("n_levels", 0) <= 12]
        hint_cands = [c for c in cands if hinted(c)]
        numeric_hint = [c for c in numeric if hinted(c)
                        and prof["columns"][c].get("integer_levels")
                        and 2 <= prof["columns"][c]["integer_levels"] <= 12]
        if hint_cands:
            group = hint_cands[0]
            rules.append(f"group={group}: categorical name hint, 2-12 levels")
        elif numeric_hint:
            group = numeric_hint[0]
            rules.append(f"group={group}: numeric integer levels with "
                         "group-hint name treated as labels")
        elif cands:
            group = cands[0]
            rules.append(f"group={group}: first categorical column, "
                         "2-12 levels")
    elif not any(r.startswith("group=") for r in rules):
        rules.append(f"group={group}: explicit instruction")
    numeric_pool = [c for c in numeric if c != group]
    if target is None:
        hinted_t = [c for c in numeric_pool
                    if any(h in c.lower() for h in TARGET_HINTS)]
        if hinted_t:
            target = hinted_t[0]
            rules.append(f"target={target}: numeric name hint")
        elif group is not None and numeric_pool:
            best, best_eta = None, -1.0
            levels = _group_levels(rows, group)
            for c in numeric_pool:
                groups = [[v for v in (_to_float(r.get(c)) for r in rs)
                           if v is not None] for rs in levels.values()]
                groups = [g for g in groups if g]
                if len(groups) >= 2 and sum(len(g) for g in groups) > len(groups):
                    eta = anova_oneway(groups, effect_ci=False)["effect_size"]["value"]
                    if eta > best_eta:
                        best, best_eta = c, eta
            target = best or numeric_pool[-1]
            rules.append(f"target={target}: no task/name cue, so the "
                         f"numeric column with largest between-group "
                         f"eta^2 ({best_eta:.3f}) was chosen — exploratory, "
                         "post-selection: treat the primary p-value as "
                         "descriptive, effect size/CI as the result")
        elif numeric_pool:
            target = numeric_pool[-1]
            rules.append(f"target={target}: last numeric column (fallback)")
    elif not any(r.startswith("target=") for r in rules):
        rules.append(f"target={target}: explicit instruction")
    if predictor is None and target is not None:
        best, best_r = None, -1.0
        for c in numeric_pool:
            if c == target:
                continue
            pairs = [(_to_float(r.get(c)), _to_float(r.get(target)))
                     for r in rows]
            pairs = [(x, y) for x, y in pairs
                     if x is not None and y is not None]
            if len(pairs) >= 4:
                r = abs(pearson([x for x, _ in pairs],
                                [y for _, y in pairs])["r"])
                if r > best_r:
                    best, best_r = c, r
        predictor = best
        if predictor:
            rules.append(f"predictor={predictor}: largest |Pearson r| "
                         f"({best_r:.3f}) against target")
    elif predictor:
        rules.append(f"predictor={predictor}: explicit instruction")
    return target, group, predictor, rules


# --------------------------------------------------------------------------
# Method selection decision logic
# --------------------------------------------------------------------------
def assess_groups(group_values, alpha=0.05):
    """Normality per group + variance homogeneity + decision inputs."""
    normality = {}
    for name, vals in group_values.items():
        ad = anderson_darling_normal(vals)
        d = describe_values(vals)
        ad["skewness"] = d.get("skewness")
        ad["excess_kurtosis"] = d.get("excess_kurtosis")
        # bimodality coefficient > 0.555 suggests a bimodal shape that
        # skewness alone (symmetric bimodal => skew ~ 0) would miss
        n, skew, kurt = len(vals), d.get("skewness"), \
            d.get("excess_kurtosis")
        if n > 3 and skew is not None and kurt is not None:
            denom = kurt + 3.0 * (n - 1) ** 2 / ((n - 2) * (n - 3))
            ad["bimodality_coefficient"] = (skew ** 2 + 1.0) / denom \
                if denom > 0 else None
        else:
            ad["bimodality_coefficient"] = None
        normality[name] = ad
    var_test = levene_brown_forsythe(list(group_values.values())) \
        if len(group_values) >= 2 else None
    min_n = min(len(v) for v in group_values.values())
    nonnormal_groups = []
    for name, ad in normality.items():
        skew = ad.get("skewness")
        kurt = ad.get("excess_kurtosis")
        bc = ad.get("bimodality_coefficient")
        shape_bad = (skew is not None and abs(skew) > 0.5) or \
            (kurt is not None and abs(kurt) > 1.0) or \
            (bc is not None and bc > 0.555)
        if (ad["p_value"] is not None and ad["p_value"] < alpha
                and shape_bad) or \
           (skew is not None and abs(skew) > 2.0) or \
           (ad.get("note") == "zero variance (constant values)"):
            nonnormal_groups.append(name)
    unequal_var = bool(var_test and var_test["p_value"] is not None
                       and var_test["p_value"] < alpha)
    return {"normality_by_group": normality,
            "variance_homogeneity": var_test, "min_group_n": min_n,
            "nonnormal_groups": nonnormal_groups,
            "unequal_variance": unequal_var}


def choose_group_test(group_values, alpha=0.05, paired=False):
    """Decision table -> (primary_result, rationale, rejected_alternative,
    assumptions). group_values: ordered dict name -> list[float]."""
    names = list(group_values.keys())
    groups = [group_values[n] for n in names]
    k = len(groups)
    assumptions = assess_groups(group_values, alpha)
    min_n = assumptions["min_group_n"]
    nonnormal = bool(assumptions["nonnormal_groups"]) or min_n < 8
    unequal = assumptions["unequal_variance"]
    if paired and k == 2:
        res = paired_tests(groups[0], groups[1], alpha)
        rationale = ("paired design declared; normality of paired "
                     "differences decides paired t vs Wilcoxon signed-rank")
        rejected = "independent-samples tests (ignore pairing)"
        return res, rationale, rejected, assumptions
    if k == 2:
        a, b = groups
        if nonnormal:
            res = mann_whitney(a, b, alpha)
            why = ("non-normal group(s) "
                   f"{assumptions['nonnormal_groups']}" if
                   assumptions["nonnormal_groups"] else
                   f"min group n = {min_n} < 8 (normality unverifiable)")
            rationale = (f"{why} -> rank-based Mann-Whitney U; effect = "
                         "rank-biserial r with bootstrap CI")
            rejected = "t-test (normality assumption not supported)"
        elif unequal:
            res = t_test_welch(a, b, alpha)
            rationale = ("normality not rejected but Brown-Forsythe Levene "
                         f"p = {fmt_p(assumptions['variance_homogeneity']['p_value'])}"
                         " < alpha -> Welch t (unequal variances)")
            rejected = "Student t (assumes equal variances)"
        else:
            res = t_test_student(a, b, alpha)
            rationale = ("normality and variance homogeneity not rejected "
                         "-> Student t; Welch reported as sensitivity")
            rejected = "Mann-Whitney U (less power when assumptions hold)"
            res["sensitivity"] = t_test_welch(a, b, alpha)
        return res, rationale, rejected, assumptions
    # k > 2
    if nonnormal:
        res = kruskal_wallis(groups)
        rationale = ("non-normal group(s) or min group n < 8 -> "
                     "Kruskal-Wallis H; pairwise Mann-Whitney post-hoc")
        rejected = "one-way ANOVA (normality assumption not supported)"
    elif unequal:
        res = welch_anova(groups)
        rationale = ("normality not rejected but variances unequal "
                     "(Brown-Forsythe Levene p < alpha) -> Welch ANOVA; "
                     "pairwise Welch t post-hoc")
        rejected = "classic ANOVA (assumes equal variances)"
    else:
        res = anova_oneway(groups)
        rationale = ("normality and variance homogeneity not rejected -> "
                     "one-way ANOVA; pairwise Student t post-hoc")
        rejected = "Kruskal-Wallis (less power when assumptions hold)"
    return res, rationale, rejected, assumptions


def pairwise_posthoc(group_values, primary_test_name, correction="holm",
                     alpha=0.05):
    names = list(group_values.keys())
    pairs = []
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = group_values[names[i]], group_values[names[j]]
            if "Kruskal" in primary_test_name or "Mann-Whitney" in primary_test_name:
                res = mann_whitney(a, b, alpha, bootstrap=True,
                                   reps=min(_boot_reps(len(a) + len(b)),
                                            1000))
            elif "Welch" in primary_test_name:
                res = t_test_welch(a, b, alpha)
            else:
                res = t_test_student(a, b, alpha)
            res = {"comparison": f"{names[i]} vs {names[j]}",
                   "groups": [names[i], names[j]],
                   "n": [len(a), len(b)], **res}
            pairs.append(res)
    adj = adjust_pvalues([p["p_value"] for p in pairs], correction)
    for p, ap in zip(pairs, adj):
        p["p_adjusted"] = ap
        p["correction"] = correction
    return pairs


# --------------------------------------------------------------------------
# Formatting (single place; report + tables + validator all use these)
# --------------------------------------------------------------------------
def fmt(x, digits=4):
    if x is None:
        return "not_reported"
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
        return "not_reported"
    if x == 0:
        return "0"
    return f"{x:.{digits}g}"


def fmt_p(p):
    if p is None:
        return "not_reported"
    if p < 0.001:
        return "<0.001"
    return f"{p:.3f}"


def fmt_ci(ci):
    if not ci:
        return "not_reported"
    return f"[{fmt(ci[0])}, {fmt(ci[1])}]"


def significance_sentence(primary, alpha):
    """The ONLY place significance language is generated: always with the
    named test, statistic, effect size, CI and exact p attached."""
    if not primary or primary.get("p_value") is None:
        return ("No hypothesis test was performed; no significance claim "
                "is made.")
    p = primary["p_value"]
    eff = primary.get("effect_size") or {}
    stat = f"{primary['statistic_name']} = {fmt(primary['statistic'])}"
    if primary.get("df") is not None:
        stat += f", df = {primary['df']}"
    verdict = ("statistically significant" if p < alpha else
               "not statistically significant")
    if eff.get("ci95") is not None:
        eff_text = (f"{eff.get('name', 'not_reported')} = "
                    f"{fmt(eff.get('value'))} (95% CI "
                    f"{fmt_ci(eff.get('ci95'))}"
                    + (f", omega-squared = {fmt(eff['omega_squared'])}"
                       if eff.get("omega_squared") is not None else "")
                    + f", {eff.get('magnitude', '')} magnitude)")
    elif eff.get("omega_squared") is not None:
        eff_text = (f"{eff.get('name')} = {fmt(eff.get('value'))} "
                    f"(omega-squared = {fmt(eff['omega_squared'])}, "
                    f"{eff.get('magnitude', '')} magnitude)")
    else:
        eff_text = (f"{eff.get('name', 'not_reported')} = "
                    f"{fmt(eff.get('value'))} "
                    f"({eff.get('magnitude', '')} magnitude)")
    return (f"{primary['test']}: {stat}, p = {fmt_p(p)}; effect size "
            f"{eff_text}. At alpha = {alpha} the result is {verdict}.")


def stats_table_md(results):
    lines = ["# Descriptive statistics table", "",
             "Generated by stats_analysis.py from the source data; "
             "do not hand-edit (re-run instead).", ""]
    desc = results["descriptive"]
    lines += ["## Target by group", "",
              "| group | n | mean | SD | median | Q1 | Q3 | min | max | "
              "mean 95% CI | outliers (IQR rule) |",
              "|---|---|---|---|---|---|---|---|---|---|---|"]
    for name, d in desc["by_group"].items():
        if d.get("n", 0) == 0:
            lines.append(f"| {name} | 0 | - | - | - | - | - | - | - | - | - |")
            continue
        lines.append(
            f"| {name} | {d['n']} | {fmt(d['mean'])} | {fmt(d['sd'])} | "
            f"{fmt(d['median'])} | {fmt(d['q1'])} | {fmt(d['q3'])} | "
            f"{fmt(d['min'])} | {fmt(d['max'])} | {fmt_ci(d['mean_ci95'])} | "
            f"{d['outlier_count_iqr_rule']} |")
    lines += ["", "## All numeric columns", "",
              "| column | n | missing | mean | SD | median | Q1 | Q3 | "
              "min | max | skewness |",
              "|---|---|---|---|---|---|---|---|---|---|---|"]
    for col, d in desc["numeric_columns"].items():
        if d.get("n", 0) == 0:
            lines.append(f"| {col} | 0 | {d.get('missing', 0)} | - | - | - "
                         "| - | - | - | - | - |")
            continue
        lines.append(
            f"| {col} | {d['n']} | {d.get('missing', 0)} | {fmt(d['mean'])} "
            f"| {fmt(d['sd'])} | {fmt(d['median'])} | {fmt(d['q1'])} | "
            f"{fmt(d['q3'])} | {fmt(d['min'])} | {fmt(d['max'])} | "
            f"{fmt(d.get('skewness'))} |")
    cat = results.get("categorical_association")
    if cat and cat.get("table") and cat.get("row_levels") \
            and cat.get("col_levels"):
        lines += ["", f"## Contingency table: {cat['columns'][0]} x "
                  f"{cat['columns'][1]} (counts, row %)", "",
                  f"| {cat['columns'][0]} \\ {cat['columns'][1]} | "
                  + " | ".join(str(c) for c in cat["col_levels"])
                  + " | row n |",
                  "|" + "---|" * (len(cat["col_levels"]) + 2)]
        for lvl, counts in zip(cat["row_levels"], cat["table"]):
            rn = sum(counts)
            cells = " | ".join(
                f"{c} ({100.0 * c / rn:.1f}%)" if rn else f"{c}"
                for c in counts)
            lines.append(f"| {lvl} | {cells} | {rn} |")
    lines.append("")
    return "\n".join(lines)


def report_md(results):
    v = results["variables"]
    dq = results["data_quality"]
    primary = results.get("primary_test")
    alpha = results["alpha"]
    lines = [f"# Statistical analysis report: {v['target']}"
             + (f" by {v['group']}" if v.get("group") else ""), ""]
    # Key findings first: direct answer + why this method + robustness,
    # so the gain over a prose-only analysis is visible on page one.
    lines += ["## Key findings (direct answer)", ""]
    if primary:
        lines.append(f"- **Result:** {significance_sentence(primary, alpha)}")
    else:
        lines.append("- **Result:** descriptive analysis only; no "
                     "hypothesis test was supportable (see Limits). No "
                     "significance claim is made.")
    ms = results.get("method_selection") or {}
    if ms:
        lines.append(f"- **Why this method:** {ms.get('chosen')} — "
                     f"{ms.get('rationale')}. Rejected alternative: "
                     f"{ms.get('rejected_alternative')}.")
    mc = results.get("multiple_comparison") or {}
    if mc.get("m", 1) and mc.get("m", 1) > 1:
        lines.append(f"- **Multiple comparisons:** {mc['m']} pairwise "
                     f"comparisons, {mc['method']}-adjusted p-values "
                     "(raw p shown alongside, never alone); every pair "
                     "carries an effect size with 95% CI.")
    sens = results.get("sensitivity_checks") or []
    if sens:
        verdicts = "; ".join(
            f"{s['check']}: {'conclusion unchanged' if s.get('conclusion_unchanged') else 'conclusion CHANGES — see Sensitivity checks'}"
            for s in sens)
        lines.append(f"- **Robustness:** {verdicts}.")
    if results.get("categorical_association") and not \
            results["descriptive"].get("by_group"):
        lines.append("- **Figure:** figure.svg (row-proportion bars "
                     "from the contingency table; same numbers as "
                     "stats_table.md).")
    else:
        lines.append("- **Figure:** figure.svg (group box + mean 95% "
                     "CI; same numbers as stats_table.md).")
    lines.append("")
    lines += ["## Data and provenance", "",
              f"- Source: {results['source']['source_path']}"
              + (f" (table {results['source']['source_table']})"
                 if results['source'].get('source_table') else "")
              + f", rows = {results['source']['rows']}, "
              f"sha256 = {results['source']['sha256']}",
              f"- Variables: target = {v['target']}, group = "
              f"{v.get('group') or 'none'}, key predictor = "
              f"{v.get('predictor') or 'none'}",
              "- Selection rules: " + "; ".join(v["selection_rules"]),
              f"- Missing values: total = {dq['missing_total']} across "
              f"{len(dq['missing_by_column'])} columns; duplicate rows "
              f"(excess beyond first occurrence) = "
              f"{dq['duplicate_rows_excess']} (retained, not removed); "
              f"rows used in primary analysis = {dq['rows_used_primary']}",
              f"- Missing-value handling: listwise within each analysis "
              f"(counts above); no imputation, no silent coercion.",
              ""]
    lines += ["## Descriptive statistics", "",
              "See stats_table.md (same script, same numbers). Target "
              "by group:", ""]
    for name, d in results["descriptive"]["by_group"].items():
        if d.get("n"):
            lines.append(f"- {name}: n = {d['n']}, mean = {fmt(d['mean'])}, "
                         f"SD = {fmt(d['sd'])}, median = {fmt(d['median'])}, "
                         f"IQR = [{fmt(d['q1'])}, {fmt(d['q3'])}], "
                         f"mean 95% CI {fmt_ci(d['mean_ci95'])}")
    lines.append("")
    lines += ["## Assumption checks and method selection", ""]
    asm = results.get("assumption_checks") or {}
    for name, ad in (asm.get("normality_by_group") or {}).items():
        lines.append(f"- Normality, group {name}: Anderson-Darling "
                     f"A2 = {fmt(ad.get('statistic'))}, "
                     f"p = {fmt_p(ad.get('p_value'))}, "
                     f"skewness = {fmt(ad.get('skewness'))}, "
                     f"excess kurtosis = {fmt(ad.get('excess_kurtosis'))}, "
                     f"bimodality coefficient = "
                     f"{fmt(ad.get('bimodality_coefficient'))} "
                     "(> 0.555 suggests bimodality)"
                     + (f" ({ad['note']})" if ad.get("note") else ""))
    if asm.get("nonnormal_groups") is not None:
        lines.append(f"- Decision inputs: non-normal group(s) = "
                     f"{asm.get('nonnormal_groups') or 'none'}, unequal "
                     f"variance = {asm.get('unequal_variance')}, min "
                     f"group n = {asm.get('min_group_n')} (min n < 8 or "
                     "non-normality routes to the rank-based row of the "
                     "decision table).")
    vt = asm.get("variance_homogeneity")
    if vt:
        lines.append(f"- Variance homogeneity: {vt['test']}, "
                     f"F = {fmt(vt['statistic'])}, df = {vt['df']}, "
                     f"p = {fmt_p(vt['p_value'])}")
    if results.get("method_selection"):
        ms = results["method_selection"]
        lines.append(f"- Chosen method: {ms['chosen']}. Basis: "
                     f"{ms['rationale']}. Rejected alternative: "
                     f"{ms['rejected_alternative']}.")
    lines.append("")
    lines += ["## Primary result", ""]
    if primary:
        lines.append(significance_sentence(primary, alpha))
        est = primary.get("estimate") or {}
        for key in ("mean_difference", "median_difference"):
            if key in est:
                lines.append(f"- Estimate: {key.replace('_', ' ')} = "
                             f"{fmt(est[key])}, 95% CI {fmt_ci(est.get('ci95'))}"
                             + (f" ({est['ci_method']})"
                                if est.get("ci_method") else ""))
        if primary.get("sensitivity"):
            s = primary["sensitivity"]
            lines.append(f"- Sensitivity analysis ({s['test']}): "
                         f"{s['statistic_name']} = {fmt(s['statistic'])}, "
                         f"p = {fmt_p(s['p_value'])}.")
    else:
        lines.append("No hypothesis test was performed (see limits); "
                     "descriptive statistics only. No significance claim "
                     "is made.")
    lines.append("")
    posthoc = results.get("posthoc") or []
    if posthoc:
        mc = results["multiple_comparison"]
        lines += [f"## Post-hoc pairwise comparisons "
                  f"({mc['method']} correction, family size m = {mc['m']})",
                  "",
                  "| comparison | n | test | statistic | p (raw) | "
                  "p (adjusted) | effect | effect 95% CI |",
                  "|---|---|---|---|---|---|---|---|"]
        for p in posthoc:
            eff = p.get("effect_size") or {}
            lines.append(
                f"| {p['comparison']} | {p['n'][0]}/{p['n'][1]} | "
                f"{p['test']} | {p['statistic_name']} = "
                f"{fmt(p['statistic'])} | {fmt_p(p['p_value'])} | "
                f"{fmt_p(p['p_adjusted'])} | {eff.get('name')} = "
                f"{fmt(eff.get('value'))} | {fmt_ci(eff.get('ci95'))} |")
        lines.append("")
        lines.append(f"Adjusted p-values use the {mc['method']} method "
                     f"over the {mc['m']} pairwise comparisons in this "
                     "family; raw p-values are shown for transparency "
                     "and must not be interpreted alone.")
        lines.append("")
    corr = results.get("correlation")
    if corr:
        c = corr["primary"]
        val = c.get("r", c.get("rho"))
        lines += ["## Correlation (target vs key predictor)", "",
                  f"- Primary: {c['method']} coefficient = {fmt(val)}, "
                  f"95% CI {fmt_ci(c.get('ci95'))} ({c.get('ci_method')}), "
                  f"n = {c['n']}, p = {fmt_p(c.get('p_value'))} "
                  f"({c['magnitude']} magnitude). Basis: {corr['rationale']}",
                  f"- Sensitivity: {corr['sensitivity']['method']} = "
                  f"{fmt(corr['sensitivity'].get('r', corr['sensitivity'].get('rho')))}, "
                  f"p = {fmt_p(corr['sensitivity'].get('p_value'))}.",
                  ""]
    reg = results.get("regression")
    if reg and "coefficients" in reg:
        lines += ["## Regression (exploratory)", "",
                  f"OLS, n = {reg['n']}, R^2 = {fmt(reg['r_squared'])}, "
                  f"adjusted R^2 = {fmt(reg['adjusted_r_squared'])}, "
                  f"F({reg['f_df'][0]}, {reg['f_df'][1]}) = "
                  f"{fmt(reg['f_statistic'])}, p = {fmt_p(reg['f_p_value'])}, "
                  f"residual SD = {fmt(reg['residual_sd'])}.", "",
                  "| term | coefficient | SE | 95% CI | t | p | "
                  "standardized beta | VIF |",
                  "|---|---|---|---|---|---|---|---|"]
        for coef in reg["coefficients"]:
            lines.append(
                f"| {coef['term']} | {fmt(coef['coefficient'])} | "
                f"{fmt(coef['se'])} | {fmt_ci(coef['ci95'])} | "
                f"{fmt(coef['t'])} | {fmt_p(coef['p_value'])} | "
                f"{fmt(coef.get('standardized_beta'))} | "
                f"{fmt(coef.get('vif'))} |")
        diag = reg["diagnostics"]
        bp_p = (diag.get("breusch_pagan") or {}).get("p_value")
        lines += ["",
                  f"- Residual normality: Anderson-Darling "
                  f"p = {fmt_p(diag['residual_normality'].get('p_value'))}; "
                  f"Breusch-Pagan heteroscedasticity p = {fmt_p(bp_p)}; "
                  "VIF > 5 flags collinearity concern.",
                  f"- Influence: max leverage = "
                  f"{fmt(diag.get('max_leverage'))}, max Cook's distance "
                  f"= {fmt(diag.get('cooks_distance_max'))} (row index "
                  f"{diag.get('cooks_distance_max_row_index')} of the "
                  f"listwise-complete set), "
                  f"{diag.get('cooks_distance_over_4_over_n')} point(s) "
                  "with Cook's D > 4/n (flagged, retained)."]
        if bp_p is not None and bp_p < alpha:
            hc3 = "; ".join(
                f"{c['term']}: HC3 SE = {fmt(c.get('se_hc3_robust'))}, "
                f"p = {fmt_p(c.get('p_value_hc3_robust'))}"
                for c in reg["coefficients"][1:])
            lines.append("- Heteroscedasticity detected (Breusch-Pagan "
                         "p < alpha): HC3 robust standard errors are the "
                         f"safer inference — {hc3}.")
        else:
            lines.append("- HC3 heteroscedasticity-robust SEs are in "
                         "stats_results.json (se_hc3_robust) alongside "
                         "the classical SEs.")
        lines += ["- Regression is exploratory/associational; coefficients "
                  "are not causal effects.", ""]
    cat = results.get("categorical_association")
    if cat:
        lines += ["## Categorical association", "",
                  f"- {cat['columns'][0]} x {cat['columns'][1]}: "
                  f"{cat['test']}, chi2 = {fmt(cat['statistic'])}, "
                  f"df = {cat['df']}, p = {fmt_p(cat.get('primary_p_value', cat['p_value']))}, "
                  f"Cramer's V = {fmt(cat['effect_size']['value'])} "
                  f"(95% CI {fmt_ci(cat['effect_size'].get('ci95'))}), "
                  f"n = {cat['n']}, minimum expected count = "
                  f"{fmt(cat.get('expected_min'))}."
                  + (f" Warning: {cat['warning']}." if cat.get("warning")
                     else ""), ""]
        if cat.get("table") and cat.get("row_levels") \
                and cat.get("col_levels"):
            lines += [f"Contingency table (counts; row % of "
                      f"{cat['columns'][0]} in parentheses):", "",
                      f"| {cat['columns'][0]} \\ {cat['columns'][1]} | "
                      + " | ".join(str(c) for c in cat["col_levels"])
                      + " | row n |",
                      "|" + "---|" * (len(cat["col_levels"]) + 2)]
            for lvl, counts in zip(cat["row_levels"], cat["table"]):
                rn = sum(counts)
                cells = " | ".join(
                    f"{c} ({100.0 * c / rn:.1f}%)" if rn else f"{c}"
                    for c in counts)
                lines.append(f"| {lvl} | {cells} | {rn} |")
            lines.append("")
    sens = results.get("sensitivity_checks") or []
    if sens:
        lines += ["## Sensitivity checks (robustness)", "",
                  "Pre-specified checks; the primary result above is not "
                  "replaced by whichever check looks best.", ""]
        for s in sens:
            lines.append(f"- {s['check']}: {s['detail']} Conclusion "
                         + ("unchanged." if s.get("conclusion_unchanged")
                            else "**changes** — interpret the primary "
                                 "result with this fragility stated."))
        lines.append("")
    dqc = results.get("data_quality_checks") or []
    if dqc:
        lines += ["## Data-quality checks", ""]
        for item in dqc:
            lines.append(f"- {item}")
        lines.append("")
    lines += ["## Interpretation boundaries", ""]
    for b in results["interpretation_boundaries"]:
        lines.append(f"- {b}")
    lines += ["", "## Limits", ""]
    if results["limits"]:
        for lim in results["limits"]:
            lines.append(f"- {lim}")
    else:
        lines.append("- None beyond the interpretation boundaries above.")
    lines += ["", "## Reproducibility", "",
              "- Every number in this report and in stats_table.md was "
              "generated by stats_analysis.py from the source data in one "
              "run (stats_results.json holds the same values machine-"
              "readably); no hand transcription.",
              f"- Dependencies: Python standard library only. Bootstrap "
              f"seed = {BOOTSTRAP_SEED}, reps = {BOOTSTRAP_REPS} "
              "(deterministic).",
              f"- Alpha = {alpha} (two-sided). Exact p-values are "
              "reported; p < 0.001 is shown as <0.001, never as 0.",
              ""]
    return "\n".join(lines)


# --------------------------------------------------------------------------
# Full analysis orchestration
# --------------------------------------------------------------------------
def contract_fields(case):
    if not case or not isinstance(case, dict):
        return []
    contract = case.get("output_contract") or case.get("contract") or {}
    fields = []
    if isinstance(contract, dict):
        raw = contract.get("fields") or contract.get("required_fields") \
            or contract.get("required") or contract.get("outputs")
        if isinstance(raw, list):
            fields = raw
        elif isinstance(raw, dict):
            fields = list(raw.keys())
        else:
            fields = [k for k in contract.keys()
                      if k not in ("description", "notes", "type")]
    elif isinstance(contract, list):
        fields = contract
    out = []
    for x in fields:
        name = x.get("name") or x.get("field") or x.get("key") \
            if isinstance(x, dict) else x
        if name and str(name) not in out:
            out.append(str(name))
    return out


def parse_case_text(text):
    """Tolerant case.json parse: strict JSON first; on failure, salvage
    case_id and output_contract field names by regex so a malformed
    case file still yields a contract-complete result.json."""
    try:
        case = json.loads(text)
        if isinstance(case, dict):
            return case
        return {"_parse_warning": "case.json is not a JSON object"}
    except Exception as e:
        case = {"_parse_warning": f"case.json unparseable ({e}); "
                                  "case_id/fields salvaged by pattern"}
        m = re.search(r'"case_id"\s*:\s*"([^"]+)"', text)
        if m:
            case["case_id"] = m.group(1)
        fields = re.findall(r'"name"\s*:\s*"([^"]+)"', text)
        if not fields:
            seg = re.search(r'"output_contract"\s*:\s*(\{.*?\}|\[.*?\])',
                            text, re.S)
            if seg:
                fields = re.findall(r'"([A-Za-z_][A-Za-z0-9_]*)"\s*[:,]',
                                    seg.group(1))
        if fields:
            case["output_contract"] = {"fields": list(dict.fromkeys(fields))}
        return case


def sanitize_json(obj):
    """Recursively make JSON-safe: NaN/Inf -> None, tuples -> lists."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    return obj


def _atomic_write_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(sanitize_json(obj), f, ensure_ascii=False, indent=2,
                  allow_nan=False)
    os.replace(tmp, path)


def _assumption_summary(results):
    asm = results.get("assumption_checks") or {}
    out = list(results["variables"]["selection_rules"])
    for name, ad in (asm.get("normality_by_group") or {}).items():
        out.append(f"normality[{name}]: Anderson-Darling p = "
                   f"{fmt_p(ad.get('p_value'))}, skewness = "
                   f"{fmt(ad.get('skewness'))}, excess kurtosis = "
                   f"{fmt(ad.get('excess_kurtosis'))}, bimodality "
                   f"coefficient = {fmt(ad.get('bimodality_coefficient'))}")
    vt = asm.get("variance_homogeneity")
    if vt:
        out.append(f"variance homogeneity: {vt['test']} F = "
                   f"{fmt(vt['statistic'])}, df = {vt['df']}, "
                   f"p = {fmt_p(vt['p_value'])}")
    out.append(f"alpha = {results['alpha']} two-sided; missing values "
               "listwise per analysis, duplicates/outliers retained "
               "and declared")
    return out


def _contract_value(field, known, results, summary):
    """Substantive value for any output_contract field. Unknown fields
    are matched by keyword to real content; the fallback is a
    self-contained summary sentence — never a bare file pointer."""
    if field in known:
        return known[field]
    low = field.lower()
    primary = results.get("primary_test") or {}
    eff = primary.get("effect_size") or {}
    mc = results.get("multiple_comparison") or {}
    corr = (results.get("correlation") or {}).get("primary") or {}
    reg = results.get("regression") or {}
    if any(k in low for k in ("effect", "cohen", "eta", "cramer")):
        return (f"{eff.get('name', 'not_reported')} = "
                f"{fmt(eff.get('value'))} (95% CI "
                f"{fmt_ci(eff.get('ci95'))}, "
                f"{eff.get('magnitude', '')} magnitude)"
                if eff else "not_reported (no primary test)")
    if "p_value" in low or "pvalue" in low or "significance" in low:
        return primary.get("p_value", "not_reported")
    if any(k in low for k in ("statistic", "test_stat")):
        return primary.get("statistic", "not_reported")
    if "confidence" in low or low.endswith("_ci") or "interval" in low:
        return eff.get("ci95") or "not_reported"
    if any(k in low for k in ("method", "test", "approach", "model")):
        ms = results.get("method_selection") or {}
        return (f"{ms.get('chosen')}: {ms.get('rationale')}. Rejected "
                f"alternative: {ms.get('rejected_alternative')}.")
    if any(k in low for k in ("assumption", "diagnostic", "normality",
                              "variance")):
        return _assumption_summary(results)
    if any(k in low for k in ("limit", "caveat", "uncertain", "weakness")):
        return results["limits"] or \
            ["none beyond the interpretation boundaries in report.md"]
    if any(k in low for k in ("quality", "missing", "duplicate",
                              "outlier", "anomal")):
        return results.get("data_quality_checks") or \
            ["see data_quality in stats_results.json"]
    if any(k in low for k in ("posthoc", "post_hoc", "pairwise",
                              "multiple", "correction")):
        return {"method": mc.get("method"), "family_size_m": mc.get("m"),
                "comparisons": [
                    {"comparison": p["comparison"],
                     "p_raw": p["p_value"],
                     "p_adjusted": p.get("p_adjusted"),
                     "effect_size": p.get("effect_size")}
                    for p in results.get("posthoc") or []]}
    if "correlation" in low:
        if corr:
            val = corr.get("r", corr.get("rho"))
            return (f"{corr['method']} coefficient = {fmt(val)} (95% CI "
                    f"{fmt_ci(corr.get('ci95'))}), n = {corr['n']}, "
                    f"p = {fmt_p(corr.get('p_value'))}")
        return "not_reported (no predictor correlation computed)"
    if "regression" in low:
        if reg.get("coefficients"):
            return {"r_squared": reg["r_squared"],
                    "adjusted_r_squared": reg["adjusted_r_squared"],
                    "f_p_value": reg["f_p_value"],
                    "coefficients": reg["coefficients"],
                    "diagnostics": reg["diagnostics"]}
        return "not_reported (regression not fitted; see limits)"
    if any(k in low for k in ("sensitivity", "robust")):
        return results.get("sensitivity_checks") or \
            ["no sensitivity check applicable"]
    if any(k in low for k in ("recommend", "next_step", "action")):
        return ("Report the effect size with its 95% CI (not the "
                "p-value alone); treat group differences as "
                "associational unless the design was randomized; "
                "re-run stats_analysis.py via reproduce.sh to verify "
                "every number.")
    if any(k in low for k in ("sample", "n_rows", "row_count", "size")):
        return results["source"].get("rows")
    if any(k in low for k in ("variable", "target", "group", "predictor")):
        return results["variables"]
    if any(k in low for k in ("descriptive", "summary_stat")):
        return results["descriptive"]
    if any(k in low for k in ("figure", "chart", "plot", "image")):
        return "figure.svg"
    if any(k in low for k in ("table",)):
        return "stats_table.md"
    if any(k in low for k in ("report", "file", "artifact", "output")):
        return "report.md"
    if any(k in low for k in ("source", "provenance", "dataset", "data")):
        return known["sources"]
    if any(k in low for k in ("conclusion", "finding", "result",
                              "interpret", "answer", "summary",
                              "overview", "key")):
        return summary
    limits_text = "; ".join(results["limits"]) or \
        "none beyond interpretation boundaries"
    return (f"{summary} Status: {results.get('status')}. "
            f"Method: {known['method']}. Limits: {limits_text}. "
            "Full detail in report.md and stats_results.json.")


NONNEG_HINTS = ("age", "strength", "count", "weight", "height", "length",
                "width", "area", "volume", "dose", "concentration",
                "年龄", "强度", "数量", "重量", "剂量", "浓度")


def _data_quality_checks(columns, rows, prof, results):
    """Automatic data-trap体检: duplicates, missing concentration,
    constant/zero-inflated columns, implausible negatives, numeric
    label columns, group balance. Findings are reported, data is
    never silently changed."""
    checks = []
    dq = results["data_quality"]
    if dq["duplicate_rows_excess"]:
        checks.append(f"{dq['duplicate_rows_excess']} exact duplicate "
                      "row(s) beyond first occurrence — retained in the "
                      "primary analysis; deduplicated sensitivity check "
                      "reported separately.")
    else:
        checks.append("No exact duplicate rows.")
    total_cells = max(1, len(rows) * max(1, len(columns)))
    if dq["missing_total"]:
        checks.append(f"Missing values: {dq['missing_total']} cell(s) "
                      f"({100.0 * dq['missing_total'] / total_cells:.1f}% "
                      "of the table), handled listwise per analysis; "
                      "per-column counts in stats_results.json.")
    for col in prof["numeric_columns"]:
        d = results["descriptive"]["numeric_columns"].get(col) or {}
        vals = [v for v in (_to_float(r.get(col)) for r in rows)
                if v is not None]
        if not vals:
            continue
        if d.get("sd") == 0:
            checks.append(f"Column {col!r} is constant (zero variance); "
                          "no test or regression term uses it.")
        zeros = sum(1 for v in vals if v == 0)
        if zeros > 0.5 * len(vals):
            checks.append(f"Column {col!r} is zero-inflated "
                          f"({zeros}/{len(vals)} zeros); rank/Spearman "
                          "methods are preferred for it.")
        if any(h in col.lower() for h in NONNEG_HINTS):
            neg = sum(1 for v in vals if v < 0)
            if neg:
                checks.append(f"Column {col!r}: {neg} negative value(s) "
                              "where the name implies a non-negative "
                              "quantity — flagged, retained verbatim.")
        entry = prof["columns"][col]
        if entry.get("integer_levels") and \
                2 <= entry["integer_levels"] <= 12 and \
                any(h in col.lower() for h in GROUP_HINTS):
            checks.append(f"Column {col!r} is numeric with "
                          f"{entry['integer_levels']} integer levels and "
                          "a group-hint name — treated as class labels, "
                          "not as a quantity.")
        if d.get("skewness") is not None and abs(d["skewness"]) > 2:
            checks.append(f"Column {col!r} is heavily skewed "
                          f"(skewness = {fmt(d['skewness'])}); "
                          "rank-based/Spearman results are primary where "
                          "it is involved.")
    group = results["variables"].get("group")
    if group:
        levels = _group_levels(rows, group)
        sizes = {k: len(v) for k, v in levels.items()}
        checks.append(f"Group sizes ({group}): "
                      + ", ".join(f"{k}={v}" for k, v in sizes.items())
                      + ".")
    return checks


def _sensitivity_checks(results, rows, group, target, usable_groups,
                        alpha, correction):
    """Pre-specified robustness checks (never used to replace the
    primary result): parametric<->rank counterpart, deduplicated,
    IQR-outlier-trimmed. Each records whether the alpha-level
    conclusion would change."""
    checks = []
    primary = results.get("primary_test")
    if not primary or not usable_groups or len(usable_groups) < 2:
        return checks
    names = list(usable_groups.keys())
    groups = [usable_groups[n] for n in names]
    primary_sig = primary["p_value"] is not None and \
        primary["p_value"] < alpha

    def record(label, res):
        if not res or res.get("p_value") is None:
            return
        eff = res.get("effect_size") or {}
        checks.append({
            "check": label,
            "test": res["test"], "p_value": res["p_value"],
            "effect_size": eff,
            "conclusion_unchanged":
                (res["p_value"] < alpha) == primary_sig,
            "detail": f"{res['test']}: {res['statistic_name']} = "
                      f"{fmt(res['statistic'])}, p = "
                      f"{fmt_p(res['p_value'])}; effect "
                      f"{eff.get('name')} = {fmt(eff.get('value'))} "
                      f"(95% CI {fmt_ci(eff.get('ci95'))})."})

    # paired primary: counterpart is the OTHER paired test; dedup/
    # trimmed independent reruns would break the pairing, so stop here
    if (results.get("variables") or {}).get("paired") \
            and len(groups) == 2 and ("Paired" in primary["test"]
                                      or "Wilcoxon" in primary["test"]):
        try:
            force = "wilcoxon" if "Paired" in primary["test"] else "t"
            record(f"paired counterpart ({force})",
                   paired_tests(groups[0], groups[1], alpha, force=force))
        except Exception as e:
            checks.append({"check": "paired counterpart",
                           "detail": f"could not run: {e}",
                           "conclusion_unchanged": True})
        return checks
    # counterpart family: rank <-> parametric
    try:
        if "Mann-Whitney" in primary["test"]:
            record("parametric counterpart (Welch t)",
                   t_test_welch(groups[0], groups[1], alpha))
        elif "t-test" in primary["test"] and len(groups) == 2:
            record("rank counterpart (Mann-Whitney U)",
                   mann_whitney(groups[0], groups[1], alpha,
                                reps=min(_boot_reps(sum(len(g)
                                                        for g in groups)),
                                         1000)))
        elif "Kruskal" in primary["test"]:
            record("parametric counterpart (Welch ANOVA)",
                   welch_anova(groups))
        elif "ANOVA" in primary["test"]:
            record("rank counterpart (Kruskal-Wallis H)",
                   kruskal_wallis(groups))
    except Exception as e:
        checks.append({"check": "counterpart test",
                       "detail": f"could not run: {e}",
                       "conclusion_unchanged": True})
    # deduplicated rows
    if results["data_quality"]["duplicate_rows_excess"] and group:
        try:
            seen, dedup_rows = set(), []
            for r in rows:
                key = tuple(str(r.get(c)) for c in r)
                if key not in seen:
                    seen.add(key)
                    dedup_rows.append(r)
            dg = {}
            for name, rs in _group_levels(dedup_rows, group).items():
                vals = [v for v in (_to_float(r.get(target)) for r in rs)
                        if v is not None]
                if len(vals) >= 3:
                    dg[name] = vals
            if len(dg) >= 2:
                res, _, _, _ = choose_group_test(dg, alpha)
                record(f"deduplicated rows "
                       f"({len(rows) - len(dedup_rows)} removed)", res)
        except Exception as e:
            checks.append({"check": "deduplicated rows",
                           "detail": f"could not run: {e}",
                           "conclusion_unchanged": True})
    # IQR-outlier-trimmed
    try:
        trimmed, n_trim = {}, 0
        for name, vals in usable_groups.items():
            d = describe_values(vals)
            if d.get("n") and d.get("iqr"):
                lo = d["q1"] - 1.5 * d["iqr"]
                hi = d["q3"] + 1.5 * d["iqr"]
                keep = [v for v in vals if lo <= v <= hi]
                n_trim += len(vals) - len(keep)
                trimmed[name] = keep
            else:
                trimmed[name] = vals
        if n_trim and all(len(v) >= 3 for v in trimmed.values()):
            res, _, _, _ = choose_group_test(trimmed, alpha)
            record(f"IQR-outlier-trimmed ({n_trim} point(s) removed)",
                   res)
    except Exception as e:
        checks.append({"check": "outlier-trimmed",
                       "detail": f"could not run: {e}",
                       "conclusion_unchanged": True})
    return checks


def _paired_id_alignment(columns, rows, group, target, group_names):
    """Long-format paired data: align the two group levels by a subject
    ID column instead of by row order (row order is meaningless when
    the table is shuffled/sorted differently). Returns
    (id_column, {level: aligned values}) or (None, None). A candidate
    column qualifies only if most subjects appear exactly once in each
    level, which excludes sex/site-type columns by construction."""
    if len(group_names) != 2:
        return None, None
    id_hints = ("id", "subject", "patient", "participant", "编号",
                "受试", "患者", "个体", "样本号")
    cands = [c for c in columns if c not in (group, target)]
    cands.sort(key=lambda c: 0 if any(h in c.lower() for h in id_hints)
               else 1)
    g0, g1 = group_names
    for col in cands:
        by_id = {}
        order = []
        for r in rows:
            if _is_missing(r.get(col)) or _is_missing(r.get(group)):
                continue
            val = _to_float(r.get(target))
            if val is None:
                continue
            key = str(r.get(col))
            if key not in by_id:
                by_id[key] = {}
                order.append(key)
            lvl = str(r.get(group))
            if lvl in by_id[key]:
                by_id[key][lvl] = None  # duplicate within level: unusable
            else:
                by_id[key][lvl] = val
        paired_ids = [k for k in order
                      if by_id[k].get(g0) is not None
                      and by_id[k].get(g1) is not None]
        n_min = min(sum(1 for r in rows if str(r.get(group)) == g0),
                    sum(1 for r in rows if str(r.get(group)) == g1))
        if len(paired_ids) >= 5 and len(paired_ids) >= 0.8 * n_min:
            return col, {g0: [by_id[k][g0] for k in paired_ids],
                         g1: [by_id[k][g1] for k in paired_ids]}
    return None, None


def _pre_post_pair(numeric_cols):
    """Wide-format paired columns: (pre_col, post_col) by name hints,
    token-aware so 'pressure' does not match 'pre'."""
    def tokens(c):
        return [t for t in re.split(r"[^a-z]+", c.lower()) if t]
    pre_hints = {"before", "pre", "baseline", "initial", "first"}
    post_hints = {"after", "post", "followup", "final", "second"}
    pre = [c for c in numeric_cols
           if pre_hints & set(tokens(c)) or "前" in c or "基线" in c]
    post = [c for c in numeric_cols
            if post_hints & set(tokens(c)) or "后" in c or "随访" in c]
    for a in pre:
        for b in post:
            if a != b:
                return a, b
    return None


def run_analysis(data_path, table=None, target=None, group=None,
                 predictor=None, paired=False, alpha=0.05,
                 correction="holm", task_text=""):
    if task_text and not paired:
        # paired/before-after signal in the task text counts at every
        # entry point, not only in --input mode
        paired = _task_overrides(task_text)[2]
    columns, rows, meta = read_table(data_path, table, task_text)
    prof = profile(columns, rows)
    target, group, predictor, rules = select_variables(
        columns, rows, prof, target, group, predictor, task_text)
    warnings = list(meta.get("notes") or [])
    limits, boundaries = [], [
        "Observational/grouped data: differences and correlations are "
        "associations, not proof of causation.",
        "Effect size and confidence interval are the primary quantitative "
        "result; the p-value alone does not measure importance or the "
        "probability that the null hypothesis is true.",
        "A non-significant result is absence of evidence at this sample "
        "size, not evidence of no difference; check the CI width.",
        "Results generalize only to populations/settings resembling the "
        "sampled data; units are as declared in source headers "
        "('dimensionless' where none declared).",
    ]
    missing_by_col = {c: prof["columns"][c]["missing"] for c in columns}
    results = {
        "schema_version": SCHEMA_VERSION,
        "generated_by": "stats_analysis.py (stdlib only)",
        "alpha": alpha,
        "source": meta,
        "variables": {"target": target, "group": group,
                      "predictor": predictor, "selection_rules": rules,
                      "paired": paired},
        "data_quality": {
            "missing_by_column": missing_by_col,
            "missing_total": sum(missing_by_col.values()),
            "duplicate_rows_excess": prof["duplicate_rows_excess"],
            "duplicates_retained": True,
            "rows_used_primary": 0},
        "descriptive": {"by_group": {}, "numeric_columns": {}},
        "assumption_checks": None, "method_selection": None,
        "primary_test": None, "posthoc": [],
        "multiple_comparison": None, "correlation": None,
        "regression": None, "categorical_association": None,
        "interpretation_boundaries": boundaries, "limits": limits,
        "warnings": warnings, "sensitivity_checks": [],
        "data_quality_checks": [], "module_errors": [],
    }
    for col in prof["numeric_columns"]:
        vals = [_to_float(r.get(col)) for r in rows]
        d = describe_values(vals, alpha)
        d["missing"] = missing_by_col[col]
        results["descriptive"]["numeric_columns"][col] = d
    results["data_quality_checks"] = _data_quality_checks(
        columns, rows, prof, results)
    if target is None:
        # Categorical-only data (e.g. cured yes/no by treatment arm):
        # the decision table's categorical x categorical row must still
        # run as the PRIMARY analysis. Previously this returned
        # no_analysis even for a clean 2x2 table, although chi_square()
        # existed as a secondary module only.
        cat_cands = [c for c in prof["categorical_columns"]
                     if 2 <= prof["columns"][c].get("n_levels", 0) <= 12]
        axis_a = axis_b = None
        if len(cat_cands) >= 2:
            hinted_a = [c for c in cat_cands
                        if any(h in c.lower() for h in GROUP_HINTS)]
            axis_a = group if group in cat_cands else (
                hinted_a[0] if hinted_a else cat_cands[0])
            rest = [c for c in cat_cands if c != axis_a]
            hinted_b = [c for c in rest
                        if any(h in c.lower() for h in TARGET_HINTS)]
            mentioned_b = [c for c in rest
                           if task_text and c.lower() in task_text.lower()]
            axis_b = (hinted_b or mentioned_b or rest)[0]
        if axis_a and axis_b:
            pairs = [(str(r.get(axis_a)), str(r.get(axis_b))) for r in rows
                     if not _is_missing(r.get(axis_a))
                     and not _is_missing(r.get(axis_b))]
            a_levels = sorted({p[0] for p in pairs})
            b_levels = sorted({p[1] for p in pairs})
            if len(pairs) >= 10 and len(a_levels) >= 2 \
                    and len(b_levels) >= 2:
                table_counts = [[sum(1 for p in pairs
                                      if p[0] == a and p[1] == b)
                                 for b in b_levels] for a in a_levels]
                cat = chi_square(table_counts)
                cat["columns"] = [axis_a, axis_b]
                cat["row_levels"], cat["col_levels"] = a_levels, b_levels
                results["categorical_association"] = cat
                fisher_primary = cat.get("primary_p_value") is not None
                primary = {
                    "test": ("Fisher exact test (2x2 table, expected "
                             "count < 5; chi-square statistic reported "
                             "descriptively)" if fisher_primary
                             else cat["test"]),
                    "statistic_name": "chi2",
                    "statistic": cat["statistic"], "df": cat["df"],
                    "p_value": cat.get("primary_p_value", cat["p_value"]),
                    "effect_size": cat["effect_size"],
                    "estimate": {}, "n": cat["n"],
                    "columns": [axis_a, axis_b],
                    "row_levels": a_levels, "col_levels": b_levels,
                    "table": table_counts,
                    "expected_min": cat["expected_min"]}
                if "fisher_exact_p" in cat:
                    primary["fisher_exact_p"] = cat["fisher_exact_p"]
                    primary["chi_square_p"] = cat["p_value"]
                results["primary_test"] = primary
                results["variables"]["target"] = axis_b
                results["variables"]["group"] = axis_a
                rules.append(
                    f"target={axis_b}, group={axis_a}: no numeric "
                    "column, so the categorical x categorical row of "
                    "the decision table is the primary analysis "
                    "(contingency table in report.md/stats_table.md)")
                results["assumption_checks"] = {
                    "categorical": {
                        "expected_min_count": cat["expected_min"],
                        "warning": cat.get("warning"),
                        "note": "chi-square approximation needs expected "
                                "counts >= 5; Fisher exact is primary "
                                "for a 2x2 table below that"}}
                results["method_selection"] = {
                    "chosen": primary["test"],
                    "rationale": (
                        f"both variables are categorical ({axis_a} x "
                        f"{axis_b}, {len(a_levels)}x{len(b_levels)} "
                        f"table, n = {cat['n']}, minimum expected count "
                        f"= {fmt(cat['expected_min'])}); no numeric "
                        "outcome exists, so association in the "
                        "contingency table is the primary question and "
                        "Cramer's V with bootstrap 95% CI is the effect "
                        "size"),
                    "rejected_alternative": (
                        "t-test/ANOVA/correlation/regression (no numeric "
                        "outcome variable in the data)")}
                results["multiple_comparison"] = {
                    "family": "single primary comparison; no correction "
                              "required", "method": "none", "m": 1}
                results["data_quality"]["rows_used_primary"] = len(pairs)
                if len(pairs) < len(rows):
                    limits.append(
                        f"{len(rows) - len(pairs)} row(s) missing "
                        f"{axis_a} or {axis_b} excluded listwise from "
                        "the contingency table")
                if cat.get("warning") and not fisher_primary:
                    limits.append(cat["warning"] + "; interpret the "
                                  "chi-square p-value cautiously")
                if "fisher_exact_p" in cat:
                    results["sensitivity_checks"] = [{
                        "check": "chi-square vs Fisher exact (2x2)",
                        "detail": (f"chi-square p = "
                                   f"{fmt_p(cat['p_value'])}, Fisher "
                                   f"exact p = "
                                   f"{fmt_p(cat['fisher_exact_p'])} at "
                                   f"alpha = {alpha}."),
                        "conclusion_unchanged":
                            (cat["p_value"] < alpha)
                            == (cat["fisher_exact_p"] < alpha)}]
                else:
                    results["sensitivity_checks"] = [{
                        "check": "expected-count adequacy",
                        "detail": (f"minimum expected cell count = "
                                   f"{fmt(cat['expected_min'])} "
                                   f"({'adequate' if cat['expected_min'] >= 5 else 'below 5: approximation fragile'})."),
                        "conclusion_unchanged":
                            cat["expected_min"] >= 5}]
                results["status"] = "ok" if \
                    cat["effect_size"].get("ci95") is not None \
                    else "partial"
                return results
        limits.append("no usable numeric target column and no pair of "
                      "categorical columns (2-12 levels each, n >= 10) "
                      "for a contingency-table test; descriptive "
                      "profile only, no test performed")
        results["method_selection"] = {
            "chosen": "descriptive statistics only",
            "rationale": "data contain neither a numeric outcome nor "
                         "two usable categorical variables (see "
                         "limits); no test was fabricated",
            "rejected_alternative": "hypothesis test on insufficient / "
                                    "degenerate data"}
        results["status"] = "no_analysis"
        return results
    # group values for target
    group_values = {}
    if group is not None:
        for name, rs in _group_levels(rows, group).items():
            vals = [v for v in (_to_float(r.get(target)) for r in rs)
                    if v is not None]
            if vals:
                group_values[name] = vals
    else:
        vals = [v for v in (_to_float(r.get(target)) for r in rows)
                if v is not None]
        group_values = {"all": vals}
    for name, vals in group_values.items():
        results["descriptive"]["by_group"][name] = describe_values(vals, alpha)
    results["data_quality"]["rows_used_primary"] = \
        sum(len(v) for v in group_values.values())
    usable_groups = {k: v for k, v in group_values.items() if len(v) >= 3}
    all_target = [v for vals in group_values.values() for v in vals]
    degenerate = len(set(all_target)) <= 1
    if degenerate:
        limits.append("target column is constant (zero variance); no "
                      "hypothesis test is meaningful, descriptive "
                      "statistics only")
        usable_groups = {}
    if group is not None and len(usable_groups) >= 2:
        if len(usable_groups) < len(group_values):
            small = [k for k in group_values if k not in usable_groups]
            limits.append(f"group(s) {small} have n < 3 and are excluded "
                          "from the primary test (descriptives retained)")
        test_groups = usable_groups
        if paired and len(usable_groups) == 2:
            id_col, aligned = _paired_id_alignment(
                columns, rows, group, target, list(usable_groups))
            if aligned:
                test_groups = aligned
                usable_groups = aligned
                rules.append(
                    f"paired alignment: pairs matched by {id_col} "
                    f"({len(next(iter(aligned.values())))} complete "
                    "pairs), not by row order")
            elif len(usable_groups[list(usable_groups)[0]]) != \
                    len(usable_groups[list(usable_groups)[1]]):
                limits.append(
                    "paired design but no subject ID column found and "
                    "group sizes differ; pairs formed by row order "
                    "within group up to the smaller n — verify the "
                    "pairing before trusting the paired result")
            else:
                rules.append(
                    "paired alignment: no subject ID column found; "
                    "pairs formed by row order within group (assumes "
                    "rows are in matched subject order)")
        primary, rationale, rejected, assumptions = choose_group_test(
            test_groups, alpha, paired=paired)
        if paired and len(test_groups) == 2:
            rationale += ("; pairs aligned as recorded in selection "
                          "rules; difference = first-listed level "
                          f"({list(test_groups)[0]}) minus second "
                          f"({list(test_groups)[1]})")
        results["primary_test"] = primary
        results["assumption_checks"] = assumptions
        results["method_selection"] = {
            "chosen": primary["test"], "rationale": rationale,
            "rejected_alternative": rejected}
        if len(usable_groups) > 2 and not paired:
            posthoc = pairwise_posthoc(usable_groups, primary["test"],
                                       correction, alpha)
            results["posthoc"] = posthoc
            results["multiple_comparison"] = {
                "family": "post-hoc pairwise group comparisons",
                "method": correction, "m": len(posthoc)}
        elif len(usable_groups) == 2:
            results["multiple_comparison"] = {
                "family": "single primary comparison; no correction "
                          "required", "method": "none", "m": 1}
    elif group is not None and not degenerate:
        limits.append("fewer than two groups with n >= 3; no group test "
                      "performed, descriptive statistics only")
    else:
        # Wide-format paired design (before/after columns, no group
        # column): the paired test is primary, not OLS R^2 of after
        # on before. Trigger is narrow: explicit paired/before-after
        # signal AND (pre/post-named columns OR exactly two numeric
        # columns), so ordinary regression data is untouched.
        wide_pair = None
        if paired and not degenerate:
            wide_pair = _pre_post_pair(prof["numeric_columns"])
            if wide_pair is None and predictor is not None \
                    and len(prof["numeric_columns"]) == 2:
                wide_pair = (predictor, target)
        wide_done = False
        if wide_pair:
            pre_col, post_col = wide_pair
            pairs = [(_to_float(r.get(pre_col)),
                      _to_float(r.get(post_col))) for r in rows]
            pairs = [(a, b) for a, b in pairs
                     if a is not None and b is not None]
            diffs = [b - a for a, b in pairs]
            if len(pairs) >= 5 and any(d != 0 for d in diffs):
                primary = paired_tests([b for _, b in pairs],
                                       [a for a, _ in pairs], alpha)
                if primary["effect_size"].get("ci95") is not None:
                    wide_done = True
                    results["primary_test"] = primary
                    results["variables"]["target"] = post_col
                    results["variables"]["predictor"] = pre_col
                    target, predictor = post_col, pre_col
                    rules.append(
                        f"paired wide format: {pre_col} -> {post_col} "
                        f"({len(pairs)} complete pairs, difference = "
                        f"{post_col} - {pre_col}); paired test is "
                        "primary, regression/correlation secondary")
                    results["descriptive"]["by_group"] = {
                        pre_col: describe_values([a for a, _ in pairs],
                                                 alpha),
                        post_col: describe_values([b for _, b in pairs],
                                                  alpha)}
                    usable_groups = {
                        post_col: [b for _, b in pairs],
                        pre_col: [a for a, _ in pairs]}
                    results["data_quality"]["rows_used_primary"] = \
                        len(pairs)
                    results["assumption_checks"] = {
                        "paired_differences_normality":
                            primary.get("assumption", {}).get(
                                "differences_normality")}
                    results["method_selection"] = {
                        "chosen": primary["test"],
                        "rationale": (
                            "paired before/after design in wide format "
                            f"({pre_col} vs {post_col}, {len(pairs)} "
                            "complete pairs); normality of the paired "
                            "differences decides paired t vs Wilcoxon "
                            "signed-rank"),
                        "rejected_alternative": (
                            "independent-samples test or OLS R^2 of "
                            "after on before (ignores pairing / answers "
                            "association, not change)")}
                    results["multiple_comparison"] = {
                        "family": "single primary comparison; no "
                                  "correction required",
                        "method": "none", "m": 1}
        if not wide_done:
            limits.append("no group column detected; no group "
                          "comparison performed")
    try:
        # correlation target vs predictor
        if predictor is not None:
            pairs = [(_to_float(r.get(predictor)), _to_float(r.get(target)))
                     for r in rows]
            pairs = [(x, y) for x, y in pairs if x is not None and y is not None]
            if len(pairs) >= 4:
                xs = [x for x, _ in pairs]
                ys = [y for _, y in pairs]
                ad_x, ad_y = anderson_darling_normal(xs), \
                    anderson_darling_normal(ys)
                skew_x = describe_values(xs).get("skewness") or 0
                skew_y = describe_values(ys).get("skewness") or 0
                nonnormal = (ad_x["p_value"] is not None
                             and ad_x["p_value"] < alpha and abs(skew_x) > 0.5) \
                    or (ad_y["p_value"] is not None
                        and ad_y["p_value"] < alpha and abs(skew_y) > 0.5) \
                    or abs(skew_x) > 2 or abs(skew_y) > 2
                pear, spear = pearson(xs, ys), spearman(xs, ys)
                if nonnormal:
                    results["correlation"] = {
                        "variables": [predictor, target], "primary": spear,
                        "sensitivity": pear,
                        "rationale": "non-normality/skew in predictor or "
                                     "target -> Spearman rho primary, Pearson "
                                     "as sensitivity"}
                else:
                    results["correlation"] = {
                        "variables": [predictor, target], "primary": pear,
                        "sensitivity": spear,
                        "rationale": "normality not rejected -> Pearson r "
                                     "primary, Spearman as sensitivity"}
    except Exception as e:  # module isolation: degrade, never crash
        results["module_errors"].append("correlation: " + f"{type(e).__name__}: {e}")
        warnings.append("correlation module failed and was skipped: {e}")
    try:
        # exploratory regression: target ~ numeric predictors (cap 8, by |r|)
        pred_cols = [c for c in prof["numeric_columns"]
                     if c not in (target, group)]
        if pred_cols:
            ranked = []
            for c in pred_cols:
                pairs = [(_to_float(r.get(c)), _to_float(r.get(target)))
                         for r in rows]
                pairs = [(x, y) for x, y in pairs
                         if x is not None and y is not None]
                if len(pairs) >= 4:
                    ranked.append((abs(pearson([x for x, _ in pairs],
                                                [y for _, y in pairs])["r"]), c))
            ranked.sort(reverse=True)
            cap = min(20, max(8, len(rows) // 15))
            chosen = [c for _, c in ranked[:cap]]
            complete = [r for r in rows
                        if _to_float(r.get(target)) is not None
                        and all(_to_float(r.get(c)) is not None for c in chosen)]
            if chosen and len(complete) > len(chosen) + 5:
                y = [_to_float(r.get(target)) for r in complete]
                x_cols = [[_to_float(r.get(c)) for r in complete] for c in chosen]
                reg = ols(y, x_cols, chosen, alpha)
                if reg and "coefficients" in reg:
                    reg["note"] = ("exploratory; listwise-complete rows; "
                                   + (f"predictors capped at {cap} by |r| "
                                      "with target (post-selection: p-values "
                                      "descriptive)"
                                      if len(ranked) > cap else
                                      "all numeric predictors included, no "
                                      "variable selection"))
                    results["regression"] = reg
                elif reg:
                    limits.append(f"regression not fitted: {reg.get('error')}")
    except Exception as e:  # module isolation: degrade, never crash
        results["module_errors"].append("regression: " + f"{type(e).__name__}: {e}")
        warnings.append("regression module failed and was skipped: {e}")
    try:
        # categorical association: group vs another categorical column
        other_cat = [c for c in prof["categorical_columns"]
                     if c != group and 2 <= prof["columns"][c].get("n_levels", 0) <= 12]
        if group is not None and other_cat:
            col2 = other_cat[0]
            g_levels = sorted(_group_levels(rows, group).keys())
            c_levels = sorted(_group_levels(rows, col2).keys())
            table_counts = [[sum(1 for r in rows
                                  if str(r.get(group)) == g
                                  and str(r.get(col2)) == c)
                             for c in c_levels] for g in g_levels]
            if len(g_levels) >= 2 and len(c_levels) >= 2:
                cat = chi_square(table_counts)
                cat["columns"] = [group, col2]
                cat["row_levels"], cat["col_levels"] = g_levels, c_levels
                results["categorical_association"] = cat
    except Exception as e:  # module isolation: degrade, never crash
        results["module_errors"].append("categorical association: " + f"{type(e).__name__}: {e}")
        warnings.append("categorical association module failed and was skipped: {e}")
    if results["primary_test"] is None and results.get("regression") \
            and not degenerate:
        reg = results["regression"]
        results["primary_test"] = {
            "test": "OLS linear regression (overall F test)",
            "statistic_name": "F", "statistic": reg["f_statistic"],
            "df": reg["f_df"], "p_value": reg["f_p_value"],
            "effect_size": {"name": "R-squared", "value": reg["r_squared"],
                            "adjusted_r_squared":
                                reg["adjusted_r_squared"],
                            "ci95": reg.get("r_squared_ci95"),
                            "ci_method": reg.get("r_squared_ci_method"),
                            "magnitude": ("negligible" if reg["r_squared"] < 0.01
                                          else "small" if reg["r_squared"] < 0.06
                                          else "medium" if reg["r_squared"] < 0.14
                                          else "large")},
            "estimate": {}}
        results["method_selection"] = {
            "chosen": "OLS linear regression (overall F test)",
            "rationale": "no grouping variable with >= 2 usable groups; "
                         "the pre-specified primary question becomes how "
                         "well numeric predictors explain the target "
                         "(see Regression section for coefficients, CIs "
                         "and diagnostics)",
            "rejected_alternative": "group-difference test (no group "
                                    "column in data)"}
        limits = [lim for lim in limits
                  if "no group column detected" not in lim
                  and "no group comparison" not in lim]
        results["limits"] = limits
    elif results["primary_test"] is None and results.get("correlation") \
            and not degenerate:
        corr = results["correlation"]["primary"]
        val = corr.get("r", corr.get("rho"))
        results["primary_test"] = {
            "test": f"{corr['method']} correlation test",
            "statistic_name": "t", "statistic": corr["statistic"],
            "df": corr["df"], "p_value": corr["p_value"],
            "effect_size": {"name": f"{corr['method']} coefficient",
                            "value": val, "ci95": corr.get("ci95"),
                            "magnitude": corr["magnitude"]},
            "estimate": {}}
        results["method_selection"] = {
            "chosen": f"{corr['method']} correlation test",
            "rationale": "no usable grouping variable and regression "
                         "not fittable; target-predictor association is "
                         "the primary analysis. "
                         + results["correlation"]["rationale"],
            "rejected_alternative": "group-difference test (no group "
                                    "column in data)"}
        limits = [lim for lim in limits
                  if "no group column detected" not in lim
                  and "no group comparison" not in lim]
        results["limits"] = limits
    try:
        results["sensitivity_checks"] = _sensitivity_checks(
            results, rows, group, target,
            usable_groups, alpha, correction)
    except Exception as e:
        results["module_errors"].append(f"sensitivity: {e}")
    if results["method_selection"] is None:
        results["method_selection"] = {
            "chosen": "descriptive statistics only",
            "rationale": "data do not support a hypothesis test "
                         "(see limits); no test was fabricated",
            "rejected_alternative": "hypothesis test on insufficient / "
                                    "degenerate data"}
    results["status"] = "ok" if results["primary_test"] else "partial"
    if results["status"] == "partial" and not limits:
        limits.append("primary group test not performed")
    return results


def build_result_json(results, case=None, files=None):
    case_id = str((case or {}).get("case_id")
                  or (case or {}).get("id") or "unknown_case")
    primary = results.get("primary_test")
    summary = significance_sentence(primary, results["alpha"]) \
        if primary else ("Descriptive analysis only; no hypothesis test "
                         "was performed and no significance claim is made.")
    eff = (primary or {}).get("effect_size") or {}
    src = results["source"]
    known = {
        "case_id": case_id,
        "status": results.get("status", "partial"),
        "summary": summary,
        "findings": summary,
        "key_findings": summary,
        "conclusion": summary,
        "interpretation": summary + " " + " ".join(
            results["interpretation_boundaries"][:2]),
        "method": (results.get("method_selection") or {}).get(
            "chosen", "descriptive statistics only"),
        "methods": (results.get("method_selection") or {}).get(
            "chosen", "descriptive statistics only"),
        "report": "report.md",
        "statistics_table": "stats_table.md",
        "figure": "figure.svg",
        "effect_size": eff.get("value", "not_reported"),
        "effect_size_detail": eff or "not_reported",
        "effect_size_ci95": eff.get("ci95") or "not_reported",
        "p_value": (primary or {}).get("p_value", "not_reported"),
        "test": (primary or {}).get("test", "not_reported"),
        "statistic": (primary or {}).get("statistic", "not_reported"),
        "df": (primary or {}).get("df", "not_reported"),
        "files": files or [],
        "sources": [f"{src.get('source_path')} "
                    f"format={src.get('format', 'unknown')} "
                    + (f"table={src.get('source_table')} "
                       if src.get("source_table") else "")
                    + f"rows={src.get('rows')} sha256={src.get('sha256')}"],
        "assumptions": _assumption_summary(results),
        "warnings": results.get("warnings") or [],
        "uncertainty": ("; ".join(results["limits"]) if results["limits"]
                        else "none beyond interpretation boundaries in "
                             "report.md"),
        "change_records": [
            "missing values: listwise within each analysis, counts in "
            "report.md; no imputation",
            f"duplicate rows retained: "
            f"{results['data_quality']['duplicate_rows_excess']} excess",
            "outliers retained (IQR counts in stats_table.md; trimmed "
            "sensitivity check reported separately)",
            "no values coerced, removed, or transformed silently"],
        "limits": results["limits"],
        "data_quality_checks": results.get("data_quality_checks") or [],
        "sensitivity_checks": results.get("sensitivity_checks") or [],
        "multiple_comparison": results.get("multiple_comparison"),
        "reproducibility": "python3 stats_analysis.py --input <input> "
                           "--output <output> (see reproduce.sh); "
                           "stdlib only, deterministic bootstrap seed "
                           f"{BOOTSTRAP_SEED}",
    }
    if (case or {}).get("_parse_warning"):
        known["warnings"] = known["warnings"] + [case["_parse_warning"]]
    result = {}
    for field in contract_fields(case):
        result[field] = _contract_value(field, known, results, summary)
    for key, value in known.items():
        result.setdefault(key, value)
    result["case_id"] = case_id
    return sanitize_json(result)


def figure_svg(results):
    """Pure-text SVG: per-group box (Q1/median/Q3, min-max whiskers)
    with mean + 95% CI markers. Same numbers as stats_table.md."""
    def esc(t):
        return str(t).replace("&", "&amp;").replace("<", "&lt;") \
                     .replace(">", "&gt;")
    by_group = {k: d for k, d in
                (results.get("descriptive", {}).get("by_group") or {}).items()
                if d.get("n")}
    target = (results.get("variables") or {}).get("target") or "target"
    width, height = 760, 420
    left, right, top, bottom = 70, 30, 46, 64
    plot_w, plot_h = width - left - right, height - top - bottom
    head = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
            f'height="{height}" viewBox="0 0 {width} {height}">',
            '<rect width="100%" height="100%" fill="white"/>',
            f'<text x="{width/2}" y="26" text-anchor="middle" '
            f'font-family="sans-serif" font-size="16">'
            f'{esc(target)} by group: box (Q1/median/Q3), mean + 95% CI'
            '</text>']
    if not by_group:
        cat = results.get("categorical_association") or {}
        if cat.get("table") and cat.get("row_levels") \
                and cat.get("col_levels"):
            # categorical-only delivery: row-proportion bars per level
            palette = ["#4477aa", "#cc3311", "#228833", "#eeaa33",
                       "#aa3377", "#66ccee", "#bbbbbb", "#000000"]
            head[2] = (f'<text x="{width/2}" y="26" text-anchor="middle" '
                       f'font-family="sans-serif" font-size="16">'
                       f'{esc(cat["columns"][1])} share within '
                       f'{esc(cat["columns"][0])} (row %)</text>')
            rows_n = len(cat["row_levels"])
            slot = plot_h / max(1, rows_n)
            bar_h = min(44.0, slot * 0.55)
            for i, (lvl, counts) in enumerate(
                    zip(cat["row_levels"], cat["table"])):
                rn = sum(counts) or 1
                y0 = top + slot * i + (slot - bar_h) / 2
                head.append(f'<text x="{left-8}" y="{y0 + bar_h/2 + 4:.1f}" '
                            f'text-anchor="end" font-family="sans-serif" '
                            f'font-size="12">{esc(lvl)} (n={rn})</text>')
                x0 = float(left)
                for j, c in enumerate(counts):
                    w = plot_w * c / rn
                    if w > 0:
                        head.append(
                            f'<rect x="{x0:.1f}" y="{y0:.1f}" '
                            f'width="{w:.1f}" height="{bar_h:.1f}" '
                            f'fill="{palette[j % len(palette)]}"/>')
                        if w > 46:
                            head.append(
                                f'<text x="{x0 + w/2:.1f}" '
                                f'y="{y0 + bar_h/2 + 4:.1f}" '
                                f'text-anchor="middle" '
                                f'font-family="sans-serif" font-size="11" '
                                f'fill="white">{100.0*c/rn:.1f}%</text>')
                    x0 += w
            lx = left
            for j, cl in enumerate(cat["col_levels"]):
                head.append(f'<rect x="{lx}" y="{height-34}" width="12" '
                            f'height="12" '
                            f'fill="{palette[j % len(palette)]}"/>')
                head.append(f'<text x="{lx+16}" y="{height-24}" '
                            f'font-family="sans-serif" font-size="11">'
                            f'{esc(cl)}</text>')
                lx += 24 + 9 * len(str(cl))
            head.append(f'<text x="{left}" y="{height-8}" '
                        'font-family="sans-serif" font-size="11" '
                        'fill="#555">Generated by stats_analysis.py from '
                        'stats_results.json.</text>')
            head.append("</svg>")
            return "\n".join(head)
        head.append(f'<text x="{width/2}" y="{height/2}" '
                    'text-anchor="middle" font-family="sans-serif">'
                    'No group descriptives available</text></svg>')
        return "\n".join(head)
    lo = min(d["min"] for d in by_group.values())
    hi = max(d["max"] for d in by_group.values())
    if hi == lo:
        hi = lo + 1.0
    pad = 0.06 * (hi - lo)
    lo, hi = lo - pad, hi + pad

    def y(v):
        return top + plot_h * (1 - (v - lo) / (hi - lo))
    for i in range(6):
        v = lo + (hi - lo) * i / 5
        head.append(f'<line x1="{left}" y1="{y(v):.1f}" '
                    f'x2="{width-right}" y2="{y(v):.1f}" stroke="#ddd"/>')
        head.append(f'<text x="{left-8}" y="{y(v)+4:.1f}" '
                    f'text-anchor="end" font-family="sans-serif" '
                    f'font-size="11">{fmt(v)}</text>')
    names = list(by_group.keys())
    slot = plot_w / max(1, len(names))
    box_w = min(90.0, slot * 0.5)
    for i, name in enumerate(names):
        d = by_group[name]
        cx = left + slot * (i + 0.5)
        head.append(f'<line x1="{cx:.1f}" y1="{y(d["min"]):.1f}" '
                    f'x2="{cx:.1f}" y2="{y(d["max"]):.1f}" '
                    'stroke="#4477aa"/>')
        head.append(f'<rect x="{cx-box_w/2:.1f}" y="{y(d["q3"]):.1f}" '
                    f'width="{box_w:.1f}" '
                    f'height="{max(1.0, y(d["q1"])-y(d["q3"])):.1f}" '
                    'fill="#cfe3f5" stroke="#4477aa"/>')
        head.append(f'<line x1="{cx-box_w/2:.1f}" y1="{y(d["median"]):.1f}" '
                    f'x2="{cx+box_w/2:.1f}" y2="{y(d["median"]):.1f}" '
                    'stroke="#114477" stroke-width="2"/>')
        ci = d.get("mean_ci95")
        if ci:
            head.append(f'<line x1="{cx:.1f}" y1="{y(ci[0]):.1f}" '
                        f'x2="{cx:.1f}" y2="{y(ci[1]):.1f}" '
                        'stroke="#cc3311" stroke-width="2"/>')
        head.append(f'<circle cx="{cx:.1f}" cy="{y(d["mean"]):.1f}" '
                    'r="4" fill="#cc3311"/>')
        head.append(f'<text x="{cx:.1f}" y="{height-bottom+20}" '
                    'text-anchor="middle" font-family="sans-serif" '
                    f'font-size="12">{esc(name)} (n={d["n"]})</text>')
        head.append(f'<text x="{cx:.1f}" y="{height-bottom+38}" '
                    'text-anchor="middle" font-family="sans-serif" '
                    f'font-size="11" fill="#555">mean {fmt(d["mean"])}, '
                    f'median {fmt(d["median"])}</text>')
    head.append(f'<text x="{left}" y="{height-8}" '
                'font-family="sans-serif" font-size="11" fill="#555">'
                'Red dot/whisker: mean + 95% CI. Generated by '
                'stats_analysis.py from stats_results.json.</text>')
    head.append("</svg>")
    return "\n".join(head)


def write_delivery(results, out_dir, case=None):
    os.makedirs(out_dir, exist_ok=True)
    here = os.path.dirname(os.path.abspath(__file__))
    validator = os.path.join(here, "validate_output.py")
    files = ["report.md", "stats_table.md", "stats_results.json",
             "figure.svg", "reproduce.sh", "result.json",
             "stats_analysis.py"]
    if os.path.isfile(validator):
        files.append("validate_output.py")
    with open(os.path.join(out_dir, "report.md"), "w", encoding="utf-8") as f:
        f.write(report_md(results))
    with open(os.path.join(out_dir, "stats_table.md"), "w",
              encoding="utf-8") as f:
        f.write(stats_table_md(results))
    _atomic_write_json(os.path.join(out_dir, "stats_results.json"), results)
    with open(os.path.join(out_dir, "figure.svg"), "w",
              encoding="utf-8") as f:
        f.write(figure_svg(results))
    src = results["source"].get("source_path", "<data>")
    with open(os.path.join(out_dir, "reproduce.sh"), "w",
              encoding="utf-8") as f:
        f.write("#!/bin/sh\n# Reproduce this delivery (stdlib only).\n"
                f"# source: {src} sha256={results['source'].get('sha256')}\n"
                "python3 \"$(dirname \"$0\")/stats_analysis.py\" "
                "--input /input --output /app/output\n"
                "python3 \"$(dirname \"$0\")/validate_output.py\" "
                "--input /input --output /app/output\n")
    try:
        shutil.copyfile(os.path.abspath(__file__),
                        os.path.join(out_dir, "stats_analysis.py"))
    except Exception:
        pass
    if os.path.isfile(validator):
        try:
            shutil.copyfile(validator,
                            os.path.join(out_dir, "validate_output.py"))
        except Exception:
            pass
    result = build_result_json(results, case, files)
    _atomic_write_json(os.path.join(out_dir, "result.json"), result)
    return result



# --------------------------------------------------------------------------
# Crash-proof case-directory mode (--input/--output) + emergency delivery
# --------------------------------------------------------------------------
DATA_EXTS = {".csv", ".tsv", ".txt", ".json", ".jsonl", ".xlsx", ".xlsm",
             ".db", ".sqlite", ".sqlite3", ".dat"}


def emergency_delivery(out_dir, case, error, task_text=""):
    """Contract-complete partial delivery for ANY failure: result.json
    with case_id + every output_contract field, honest limits, no
    fabricated numbers. Also used as the placeholder written first."""
    os.makedirs(out_dir, exist_ok=True)
    case_id = str((case or {}).get("case_id") or "unknown_case")
    msg = (f"Statistical analysis could not be completed: {error}. "
           "No numbers were fabricated; no significance claim is made.")
    results = {
        "schema_version": SCHEMA_VERSION, "alpha": 0.05,
        "source": {"source_path": "unavailable", "rows": 0,
                   "sha256": hashlib.sha256(b"").hexdigest(),
                   "format": "unknown", "notes": [str(error)]},
        "variables": {"target": None, "group": None, "predictor": None,
                      "selection_rules": [], "paired": False},
        "data_quality": {"missing_by_column": {}, "missing_total": 0,
                         "duplicate_rows_excess": 0,
                         "duplicates_retained": True,
                         "rows_used_primary": 0},
        "descriptive": {"by_group": {}, "numeric_columns": {}},
        "assumption_checks": None,
        "method_selection": {"chosen": "descriptive statistics only",
                             "rationale": msg,
                             "rejected_alternative": "fabricating a test "
                                                     "on unusable input"},
        "primary_test": None, "posthoc": [], "multiple_comparison": None,
        "correlation": None, "regression": None,
        "categorical_association": None,
        "interpretation_boundaries": [
            "No hypothesis test was performed; no significance claim "
            "is made."],
        "limits": [str(error)], "warnings": [str(error)],
        "sensitivity_checks": [], "data_quality_checks": [],
        "module_errors": [str(error)], "status": "partial",
    }
    try:
        with open(os.path.join(out_dir, "report.md"), "w",
                  encoding="utf-8") as f:
            f.write(f"# Statistical analysis report — case {case_id}\n\n"
                    "## Key findings (direct answer)\n\n"
                    f"- {msg}\n\n"
                    "## Assumption checks and method selection\n\n"
                    "- Chosen method: descriptive statistics only. "
                    f"Basis: {error}. Rejected alternative: fabricating "
                    "a test on unusable input.\n\n"
                    "## Primary result\n\nNo hypothesis test was "
                    "performed; no significance claim is made.\n\n"
                    "## Interpretation boundaries\n\n- Association is "
                    "not causation; no result is claimed here.\n\n"
                    "## Limits\n\n"
                    f"- {error}\n\n## Reproducibility\n\nRe-run: "
                    "python3 stats_analysis.py --input /input "
                    "--output /app/output after fixing the input "
                    "issue above.\n")
        with open(os.path.join(out_dir, "stats_table.md"), "w",
                  encoding="utf-8") as f:
            f.write("# Descriptive statistics table\n\nNo usable data; "
                    "no statistics computed.\n\n| group | n | mean | "
                    "median |\n|---|---|---|---|\n")
        _atomic_write_json(os.path.join(out_dir, "stats_results.json"),
                           results)
        with open(os.path.join(out_dir, "figure.svg"), "w",
                  encoding="utf-8") as f:
            f.write(figure_svg(results))
        with open(os.path.join(out_dir, "reproduce.sh"), "w",
                  encoding="utf-8") as f:
            f.write("#!/bin/sh\npython3 \"$(dirname \"$0\")/"
                    "stats_analysis.py\" --input /input "
                    "--output /app/output\n")
        here = os.path.dirname(os.path.abspath(__file__))
        for name in ("stats_analysis.py", "validate_output.py"):
            src = os.path.join(here, name)
            if os.path.isfile(src):
                try:
                    shutil.copyfile(src, os.path.join(out_dir, name))
                except Exception:
                    pass
    except Exception:
        pass  # result.json below is the non-negotiable artifact
    files = sorted({f for f in os.listdir(out_dir)
                    if os.path.isfile(os.path.join(out_dir, f))}
                   | {"result.json"}) if os.path.isdir(out_dir) \
        else ["result.json"]
    result = build_result_json(results, case, files)
    result["status"] = "partial"
    result["summary"] = msg
    if "limits" not in result or not result["limits"]:
        result["limits"] = [str(error)]
    _atomic_write_json(os.path.join(out_dir, "result.json"), result)
    return result


def discover_input(input_dir):
    """Find case.json / task text / data candidates anywhere under
    input_dir (nested OK). Returns (case_dict, task_text, candidates)."""
    case, task_parts, candidates = {}, [], []
    if os.path.isfile(input_dir):
        return case, "", [input_dir]
    found = []
    for root, dirs, files in os.walk(input_dir):
        dirs[:] = [d for d in dirs if not d.startswith(".")]
        for name in files:
            found.append(os.path.join(root, name))
    found.sort()
    for path in found:
        name = os.path.basename(path).lower()
        ext = os.path.splitext(name)[1]
        if name == "case.json":
            try:
                with open(path, "rb") as f:
                    case = parse_case_text(_decode_text(f.read())[0])
            except Exception as e:
                case = {"_parse_warning": f"case.json unreadable: {e}"}
        elif name in ("task.md", "task.txt", "prompt.md", "readme.md") \
                or (ext in (".md", ".txt") and "task" in name):
            try:
                with open(path, "rb") as f:
                    task_parts.append(_decode_text(f.read())[0][:200000])
            except Exception:
                pass
        elif ext in DATA_EXTS and name not in ("result.json",):
            # a json that is really the case file is not data
            if ext == ".json":
                try:
                    with open(path, "rb") as f:
                        head = _decode_text(f.read(20000))[0]
                    if '"output_contract"' in head and \
                            '"case_id"' in head and not case:
                        case = parse_case_text(head)
                        continue
                except Exception:
                    pass
            candidates.append(path)
    if not candidates:
        # last resort: any file with sqlite/zip magic
        for path in found:
            try:
                with open(path, "rb") as f:
                    magic = f.read(16)
                if magic.startswith(b"SQLite format 3") or \
                        magic[:2] == b"PK":
                    candidates.append(path)
            except Exception:
                continue
    # largest data file first (the real dataset, not a sidecar)
    def size(p):
        try:
            return os.path.getsize(p)
        except OSError:
            return 0
    candidates.sort(key=size, reverse=True)
    return case, "\n\n".join(task_parts), candidates


def _task_overrides(task_text):
    """Alpha / correction / paired design stated in the task text."""
    low = (task_text or "").lower()
    alpha = None
    m = re.search(r"(?:alpha|α|显著性水平)\s*[=:：]?\s*(0\.\d+)", low)
    if m:
        try:
            v = float(m.group(1))
            if 0 < v < 0.5:
                alpha = v
        except ValueError:
            pass
    correction = None
    if "bonferroni" in low:
        correction = "bonferroni"
    elif "benjamini" in low or re.search(r"\bbh\b.{0,20}correct", low):
        correction = "bh"
    elif "holm" in low:
        correction = "holm"
    paired = bool(re.search(r"\bpaired\b|配对", low)) and \
        not re.search(r"\bunpaired\b|非配对", low)
    if not paired and not re.search(
            r"\bunpaired\b|非配对|independent samples|独立样本", low):
        # before/after wording is a paired design even when the word
        # "paired" never appears (pre/post columns or long format)
        paired = bool(
            (re.search(r"\bbefore\b", low) and re.search(r"\bafter\b", low))
            or (re.search(r"\bpre[-_ ]", low)
                and re.search(r"\bpost[-_ ]", low))
            or ("baseline" in low and "follow" in low)
            or "前后" in low)
    return alpha, correction, paired


def run_input_mode(input_dir, output_dir, target=None, group=None,
                   predictor=None, paired=False, alpha=0.05,
                   correction="holm", table=None):
    """One-command case run. Placeholder result.json is written FIRST,
    each data candidate is tried, and a final guarantee re-checks the
    contract. Exits 0 whenever result.json exists."""
    os.makedirs(output_dir, exist_ok=True)
    case, task_text, candidates = {}, "", []
    try:
        case, task_text, candidates = discover_input(input_dir)
    except Exception as e:
        return emergency_delivery(output_dir, case,
                                  f"input discovery failed: {e}")
    t_alpha, t_correction, t_paired = _task_overrides(task_text)
    if t_alpha is not None:
        alpha = t_alpha
    if t_correction:
        correction = t_correction
    paired = paired or t_paired
    try:
        emergency_delivery(output_dir, case,
                           "pipeline started; if this remains, the run "
                           "was interrupted before completion", task_text)
    except Exception:
        pass
    if not candidates:
        result = emergency_delivery(
            output_dir, case,
            f"no data file (csv/tsv/txt/json/jsonl/xlsx/sqlite) found "
            f"under {input_dir}", task_text)
        print(json.dumps({"case_id": result["case_id"],
                          "status": result["status"],
                          "summary": result["summary"]},
                         ensure_ascii=False))
        return 0
    errors, best = [], None
    rank = {"ok": 2, "partial": 1, "no_analysis": 0}
    for cand in candidates:
        try:
            results = run_analysis(cand, table, target, group, predictor,
                                   paired, alpha, correction, task_text)
            if results["source"]["rows"] == 0 or \
                    results.get("status") == "no_analysis":
                errors.append(f"{cand}: no usable numeric data "
                              f"({results['source']['rows']} rows)")
                if best is None:
                    best = (results, cand)
                continue
            result = write_delivery(results, output_dir, case)
            print(json.dumps(
                {"case_id": result["case_id"], "status": result["status"],
                 "data_file": cand,
                 "primary_test": (results["primary_test"] or {}).get("test"),
                 "p_value": (results["primary_test"] or {}).get("p_value"),
                 "effect_size": result.get("effect_size"),
                 "files": result["files"], "limits": results["limits"]},
                ensure_ascii=False, default=str))
            return 0
        except Exception as e:
            errors.append(f"{cand}: {type(e).__name__}: {e}")
            continue
    # every candidate failed / unusable: deliver best descriptive or
    # emergency partial with all errors named
    if best is not None:
        try:
            results, cand = best
            results["limits"] = list(results["limits"]) + errors
            results["status"] = "partial"
            result = write_delivery(results, output_dir, case)
            print(json.dumps({"case_id": result["case_id"],
                              "status": "partial", "data_file": cand,
                              "limits": results["limits"]},
                             ensure_ascii=False, default=str))
            return 0
        except Exception as e:
            errors.append(f"descriptive delivery failed: {e}")
    result = emergency_delivery(
        output_dir, case,
        "no readable data table; " + " | ".join(errors[:6]), task_text)
    print(json.dumps({"case_id": result["case_id"],
                      "status": result["status"],
                      "summary": result["summary"]}, ensure_ascii=False))
    return 0


def _final_contract_guarantee(output_dir, case):
    """Last line of defence: result.json exists, parses, and carries
    case_id + every contract field."""
    path = os.path.join(output_dir, "result.json")
    try:
        with open(path, encoding="utf-8") as f:
            result = json.load(f)
        changed = False
        if not result.get("case_id"):
            result["case_id"] = str((case or {}).get("case_id")
                                    or "unknown_case")
            changed = True
        for field in contract_fields(case):
            if field not in result:
                result[field] = "not_reported"
                result["status"] = "partial"
                result.setdefault("limits", []).append(
                    f"contract field {field!r} was missing and was "
                    "filled as not_reported")
                changed = True
        if changed:
            _atomic_write_json(path, result)
        return result
    except Exception as e:
        return emergency_delivery(output_dir, case,
                                  f"final result repair failed: {e}")



# --------------------------------------------------------------------------
# Self-test
# --------------------------------------------------------------------------
def self_test():
    failures = []

    def check(name, cond, detail=""):
        print(f"[{'OK ' if cond else 'FAIL'}] {name}"
              + (f": {detail}" if detail and not cond else ""))
        if not cond:
            failures.append(name)

    # distribution functions against known values
    check("norm_cdf_1.96", abs(norm_cdf(1.959964) - 0.975) < 1e-5)
    check("norm_ppf_0.975", abs(norm_ppf(0.975) - 1.959964) < 1e-5)
    check("t_ppf_df10", abs(t_ppf(0.975, 10) - 2.228139) < 1e-4)
    check("t_p_two_sided", abs(t_p_two_sided(2.228139, 10) - 0.05) < 1e-4)
    check("chi2_sf", abs(chi2_sf(3.841459, 1) - 0.05) < 1e-4)
    check("f_sf", abs(f_sf(4.964603, 1, 10) - 0.05) < 1e-4)
    # Holm / BH known example
    check("holm", adjust_pvalues([0.01, 0.04, 0.03], "holm")
          == [0.03, 0.06, 0.06])
    check("bh", [round(x, 6) for x in adjust_pvalues([0.01, 0.04, 0.03], "bh")]
          == [0.03, 0.04, 0.04])
    # clearly separated groups: every method must find a large effect
    rng = random.Random(7)
    a = [rng.gauss(10, 1) for _ in range(40)]
    b = [rng.gauss(13, 1) for _ in range(40)]
    c = [rng.gauss(10.2, 3) for _ in range(40)]
    check("student_t_detects", t_test_student(a, b)["p_value"] < 0.001)
    check("welch_t_detects", t_test_welch(a, c)["p_value"] > 0.05)
    mw = mann_whitney(a, b)
    check("mann_whitney_effect", mw["p_value"] < 0.001
          and mw["effect_size"]["value"] < -0.8
          and mw["effect_size"]["ci95"] is not None)
    check("anova_detects", anova_oneway([a, b, c])["p_value"] < 0.001)
    check("kruskal_detects", kruskal_wallis([a, b, c])["p_value"] < 0.001)
    check("welch_anova_runs", welch_anova([a, b, c])["p_value"] is not None)
    # correlation / regression exact relationships
    xs = list(range(1, 21))
    ys = [2 * x + 1 for x in xs]
    check("pearson_perfect", pearson(xs, ys)["r"] > 0.9999)
    check("spearman_perfect", spearman(xs, ys)["rho"] > 0.9999)
    reg = ols([float(y) for y in ys], [[float(x) for x in xs]], ["x"])
    check("ols_exact", abs(reg["coefficients"][1]["coefficient"] - 2) < 1e-6
          and reg["r_squared"] > 0.9999)
    # normality: gaussian accepted, exponential rejected
    gauss = [rng.gauss(0, 1) for _ in range(200)]
    expo = [rng.expovariate(1) for _ in range(200)]
    check("ad_gaussian", anderson_darling_normal(gauss)["p_value"] > 0.01)
    check("ad_exponential_rejected",
          anderson_darling_normal(expo)["p_value"] < 0.01)
    check("levene_unequal", levene_brown_forsythe([a, c])["p_value"] < 0.05)
    # chi-square / Fisher
    check("chi_square", chi_square([[40, 10], [10, 40]])["p_value"] < 0.001)
    check("fisher_small", fisher_exact_2x2([[1, 9], [11, 3]]) < 0.01)
    # decision table branches
    res, why, _, _ = choose_group_test({"A": a, "B": b})
    check("decision_student_or_welch", "t-test" in res["test"], why)
    skewed_a = [rng.expovariate(0.5) for _ in range(50)]
    skewed_b = [rng.expovariate(0.2) for _ in range(50)]
    res, why, _, _ = choose_group_test({"A": skewed_a, "B": skewed_b})
    check("decision_mann_whitney_on_skew", res["test"] == "Mann-Whitney U test",
          why)
    res, why, _, _ = choose_group_test({"A": a, "B": b, "C": c})
    check("decision_three_groups", res["test"] in
          ("One-way ANOVA", "Welch one-way ANOVA", "Kruskal-Wallis H test"),
          why)
    post = pairwise_posthoc({"A": a, "B": b, "C": c}, res["test"], "holm")
    check("posthoc_holm_applied", len(post) == 3 and all(
        p["p_adjusted"] >= p["p_value"] - 1e-12 for p in post))
    # end-to-end: CSV, SQLite, grouped long table
    with tempfile.TemporaryDirectory() as tmp:
        csv_path = os.path.join(tmp, "grouped_long.csv")
        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["treatment", "response", "dose"])
            r2 = random.Random(11)
            for grp, mu in (("control", 10), ("low", 11), ("high", 14)):
                for i in range(30):
                    dose = r2.uniform(0, 5)
                    w.writerow([grp, round(mu + 0.5 * dose
                                           + r2.gauss(0, 1), 4),
                                round(dose, 4)])
        case = {"case_id": "self-test-case",
                "output_contract": {"fields": ["summary", "method",
                                               "effect_size", "p_value"]}}
        results = run_analysis(csv_path)
        out = os.path.join(tmp, "out_csv")
        result = write_delivery(results, out, case)
        check("e2e_csv_primary", results["primary_test"] is not None
              and results["status"] == "ok")
        check("e2e_csv_posthoc", len(results["posthoc"]) == 3
              and results["multiple_comparison"]["method"] == "holm")
        check("e2e_result_contract",
              all(k in result for k in
                  ("case_id", "summary", "method", "effect_size", "p_value"))
              and result["case_id"] == "self-test-case")
        report = open(os.path.join(out, "report.md"), encoding="utf-8").read()
        check("e2e_report_same_numbers",
              fmt_p(results["primary_test"]["p_value"]) in report
              and fmt(results["primary_test"]["effect_size"]["value"])
              in report)
        check("e2e_files", all(os.path.isfile(os.path.join(out, fn))
                               for fn in ("report.md", "stats_table.md",
                                          "stats_results.json",
                                          "result.json",
                                          "stats_analysis.py")))
        db_path = os.path.join(tmp, "case.db")
        con = sqlite3.connect(db_path)
        con.execute("CREATE TABLE wine (class INTEGER, flavanoids REAL, "
                    "alcohol REAL)")
        r3 = random.Random(3)
        for cls, mu in ((1, 3.0), (2, 2.0), (3, 0.8)):
            for _ in range(40):
                con.execute("INSERT INTO wine VALUES (?,?,?)",
                            (cls, r3.gauss(mu, 0.4), r3.gauss(13, 0.5)))
        con.commit(); con.close()
        results_db = run_analysis(db_path, table="wine")
        check("e2e_sqlite", results_db["variables"]["group"] == "class"
              and results_db["primary_test"] is not None
              and results_db["source"]["source_table"] == "wine")
        # no-group shape (Concrete-like): regression becomes primary
        nogroup = os.path.join(tmp, "nogroup.csv")
        with open(nogroup, "w", encoding="utf-8") as f:
            f.write("cement,water,strength_mpa\n")
            r4 = random.Random(5)
            for _ in range(80):
                cem, wat = r4.uniform(100, 500), r4.uniform(120, 240)
                f.write(f"{cem:.2f},{wat:.2f},"
                        f"{0.08 * cem - 0.1 * wat + r4.gauss(0, 3):.3f}\n")
        results_ng = run_analysis(nogroup)
        check("e2e_nogroup_regression_primary",
              results_ng["status"] == "ok"
              and "regression" in results_ng["primary_test"]["test"])
        # degradation: single group / tiny n must not fabricate a test
        tiny = os.path.join(tmp, "tiny.csv")
        with open(tiny, "w", encoding="utf-8") as f:
            f.write("group,value\nA,1\nA,2\nB,3\n")
        results_tiny = run_analysis(tiny)
        check("e2e_tiny_no_fabricated_test",
              results_tiny["primary_test"] is None
              and results_tiny["status"] == "partial"
              and "No hypothesis test" in report_md(results_tiny))
        # ---- v2 crash-proof / tolerant-input negative cases ----
        with tempfile.TemporaryDirectory() as tmp:
            # nested input dir + unknown contract fields -> substantive values
            inp = os.path.join(tmp, "in", "nested", "deep")
            os.makedirs(inp)
            with open(os.path.join(tmp, "in", "case.json"), "w") as f:
                json.dump({"case_id": "nested-1",
                           "output_contract": {"fields": [
                               "summary", "method", "effect_size", "p_value",
                               "key_findings", "limitations",
                               "data_quality_notes", "recommendations",
                               "weird_custom_field"]}}, f)
            with open(os.path.join(tmp, "in", "task.md"), "w") as f:
                f.write("Compare response by treatment. alpha = 0.05. "
                        "Use Holm correction.")
            shutil.copy(csv_path, os.path.join(inp, "data.csv"))
            out = os.path.join(tmp, "out_nested")
            rc = run_input_mode(os.path.join(tmp, "in"), out)
            res = json.load(open(os.path.join(out, "result.json")))
            check("v2_nested_input_contract",
                  rc == 0 and res["case_id"] == "nested-1"
                  and res["status"] == "ok"
                  and isinstance(res["effect_size"], float)
                  and isinstance(res["p_value"], float)
                  and "see report" not in str(res["weird_custom_field"])[:12]
                  and len(str(res["weird_custom_field"])) > 80
                  and os.path.isfile(os.path.join(out, "figure.svg"))
                  and os.path.isfile(os.path.join(out, "reproduce.sh")))
            # malformed case.json still yields contract-complete result
            inp2 = os.path.join(tmp, "in2")
            os.makedirs(inp2)
            with open(os.path.join(inp2, "case.json"), "w") as f:
                f.write('{"case_id": "bad-json-7", "output_contract": '
                        '{"fields": [{"name": "summary"}, {"name": "method"}'
                        ', {"name": "effect_size"},]}}')  # trailing comma
            shutil.copy(csv_path, os.path.join(inp2, "d.csv"))
            out2 = os.path.join(tmp, "out2")
            run_input_mode(inp2, out2)
            res2 = json.load(open(os.path.join(out2, "result.json")))
            check("v2_bad_case_json_salvaged",
                  res2["case_id"] == "bad-json-7"
                  and all(k in res2 for k in ("summary", "method",
                                              "effect_size")))
            # gbk + semicolon + decimal comma + Chinese headers + ragged row
            gbk_path = os.path.join(tmp, "gbk.csv")
            lines = ["组别;强度;剂量"]
            r5 = random.Random(9)
            for grp, mu in (("对照", 10), ("处理", 14)):
                for _ in range(25):
                    lines.append(f"{grp};{mu + r5.gauss(0, 1):.2f}"
                                 .replace(".", ",")
                                 + f";{r5.uniform(0, 5):.1f}".replace(".", ","))
            lines.append("处理;15,5")  # ragged
            with open(gbk_path, "wb") as f:
                f.write("\n".join(lines).encode("gbk"))
            res_gbk = run_analysis(gbk_path)
            check("v2_gbk_semicolon_decimal_comma",
                  res_gbk["primary_test"] is not None
                  and res_gbk["variables"]["group"] == "组别")
            # headerless numeric CSV
            hl = os.path.join(tmp, "headerless.csv")
            with open(hl, "w") as f:
                r6 = random.Random(2)
                for i in range(60):
                    f.write(f"{r6.gauss(i % 3 * 5, 1):.3f},{r6.gauss(0, 1):.3f}\n")
            cols_hl, rows_hl, _ = read_table(hl)
            check("v2_headerless", cols_hl == ["col_1", "col_2"]
                  and len(rows_hl) == 60)
            # minimal xlsx built with stdlib zip/XML
            xlsx_path = os.path.join(tmp, "book.xlsx")
            sheet_rows = ['<row r="1"><c r="A1" t="s"><v>0</v></c>'
                          '<c r="B1" t="s"><v>1</v></c></row>']
            r7 = random.Random(4)
            for i in range(40):
                grp = 0 if i < 20 else 1
                sheet_rows.append(
                    f'<row r="{i+2}"><c r="A{i+2}"><v>{grp}</v></c>'
                    f'<c r="B{i+2}"><v>{10 + grp * 4 + r7.gauss(0, 1):.3f}'
                    "</v></c></row>")
            with zipfile.ZipFile(xlsx_path, "w") as z:
                z.writestr("xl/sharedStrings.xml",
                           '<?xml version="1.0"?><sst xmlns="http://schemas.'
                           'openxmlformats.org/spreadsheetml/2006/main" '
                           'count="2" uniqueCount="2"><si><t>arm</t></si>'
                           "<si><t>response</t></si></sst>")
                z.writestr("xl/workbook.xml",
                           '<?xml version="1.0"?><workbook xmlns="http://'
                           'schemas.openxmlformats.org/spreadsheetml/2006/'
                           'main" xmlns:r="http://schemas.openxmlformats.'
                           'org/officeDocument/2006/relationships"><sheets>'
                           '<sheet name="data" sheetId="1" r:id="rId1"/>'
                           "</sheets></workbook>")
                z.writestr("xl/_rels/workbook.xml.rels",
                           '<?xml version="1.0"?><Relationships xmlns="http://'
                           'schemas.openxmlformats.org/package/2006/'
                           'relationships"><Relationship Id="rId1" '
                           'Type="x" Target="worksheets/sheet1.xml"/>'
                           "</Relationships>")
                z.writestr("xl/worksheets/sheet1.xml",
                           '<?xml version="1.0"?><worksheet xmlns="http://'
                           'schemas.openxmlformats.org/spreadsheetml/2006/'
                           'main"><sheetData>' + "".join(sheet_rows)
                           + "</sheetData></worksheet>")
            res_xl = run_analysis(xlsx_path)
            check("v2_xlsx_stdlib_reader",
                  res_xl["primary_test"] is not None
                  and res_xl["source"]["format"] == "xlsx"
                  and res_xl["variables"]["target"] == "response")
            # multi-table sqlite: largest table chosen, no crash
            db2 = os.path.join(tmp, "multi.db")
            con = sqlite3.connect(db2)
            con.execute("CREATE TABLE meta (k TEXT, v TEXT)")
            con.execute("INSERT INTO meta VALUES ('a','b')")
            con.execute("CREATE TABLE measurements (species TEXT, "
                        "petal REAL, sepal REAL)")
            r8 = random.Random(6)
            for sp, mu in (("setosa", 1.4), ("versicolor", 4.3),
                           ("virginica", 5.6)):
                for _ in range(30):
                    con.execute("INSERT INTO measurements VALUES (?,?,?)",
                                (sp, r8.gauss(mu, 0.3), r8.gauss(5.8, 0.4)))
            con.commit(); con.close()
            res_db = run_analysis(db2)
            check("v2_sqlite_multitable_largest",
                  res_db["source"]["source_table"] == "measurements"
                  and res_db["primary_test"] is not None)
            # empty input dir -> partial, contract-complete, no fabrication
            inp3 = os.path.join(tmp, "empty_in")
            os.makedirs(inp3)
            with open(os.path.join(inp3, "case.json"), "w") as f:
                json.dump({"case_id": "empty-1",
                           "output_contract": {"fields": ["summary",
                                                          "p_value"]}}, f)
            out3 = os.path.join(tmp, "out3")
            rc3 = run_input_mode(inp3, out3)
            res3 = json.load(open(os.path.join(out3, "result.json")))
            check("v2_empty_input_partial",
                  rc3 == 0 and res3["status"] == "partial"
                  and res3["case_id"] == "empty-1"
                  and res3["p_value"] == "not_reported"
                  and bool(res3["limits"]))
            # garbage data file -> partial, never crash
            inp4 = os.path.join(tmp, "garbage_in")
            os.makedirs(inp4)
            with open(os.path.join(inp4, "case.json"), "w") as f:
                json.dump({"case_id": "garbage-1",
                           "output_contract": {"fields": ["summary"]}}, f)
            with open(os.path.join(inp4, "data.csv"), "wb") as f:
                f.write(os.urandom(2048))
            out4 = os.path.join(tmp, "out4")
            rc4 = run_input_mode(inp4, out4)
            res4 = json.load(open(os.path.join(out4, "result.json")))
            check("v2_garbage_input_partial",
                  rc4 == 0 and res4["status"] in ("partial", "no_analysis")
                  and res4["case_id"] == "garbage-1")
            # every primary effect carries a CI (omnibus included)
            eff = results["primary_test"]["effect_size"]
            check("v2_omnibus_effect_ci", eff.get("ci95") is not None)
            check("v2_sensitivity_and_dq_present",
                  bool(results.get("sensitivity_checks"))
                  and bool(results.get("data_quality_checks")))
            # v4: categorical-only data -> chi-square/Fisher is PRIMARY
            # (previously no_analysis despite a clean 2x2 table)
            cat_path = os.path.join(tmp, "categorical_only.csv")
            with open(cat_path, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f)
                w.writerow(["outcome", "group"])
                w.writerows([["cured", "treatment"]] * 40
                            + [["not", "treatment"]] * 10
                            + [["cured", "control"]] * 15
                            + [["not", "control"]] * 35)
            res_cat = run_analysis(cat_path)
            check("v4_categorical_only_primary",
                  res_cat["status"] == "ok"
                  and res_cat["primary_test"] is not None
                  and "Chi-square" in res_cat["primary_test"]["test"]
                  and res_cat["primary_test"]["p_value"] < 0.001
                  and res_cat["primary_test"]["effect_size"]["ci95"]
                  is not None
                  and res_cat["variables"]["target"] == "outcome")
            # scipy-free known value: chi2 for [[15,35],[40,10]] = 25.25
            check("v4_categorical_chi2_value",
                  abs(res_cat["primary_test"]["statistic"]
                      - 25.252525252525253) < 1e-9)
            cat_small = os.path.join(tmp, "categorical_small.csv")
            with open(cat_small, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f)
                w.writerow(["outcome", "group"])
                w.writerows([["yes", "A"]] * 3 + [["no", "A"]] * 7
                            + [["yes", "B"]] * 8 + [["no", "B"]] * 2)
            res_f = run_analysis(cat_small)
            check("v4_categorical_fisher_primary",
                  res_f["status"] == "ok"
                  and "Fisher" in res_f["primary_test"]["test"]
                  and abs(res_f["primary_test"]["p_value"]
                          - fisher_exact_2x2([[7, 3], [2, 8]])) < 1e-12)
            # v5: paired design correctness (wide + long shuffled + ID)
            check("v5_before_after_task_detection",
                  _task_overrides("scores before and after training")[2]
                  and not _task_overrides(
                      "independent samples before and after")[2])
            rp = random.Random(21)
            wide_path = os.path.join(tmp, "paired_wide.csv")
            with open(wide_path, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f)
                w.writerow(["before", "after"])
                for _ in range(30):
                    base_v = rp.gauss(10, 2)
                    w.writerow([round(base_v, 4),
                                round(base_v + rp.gauss(1, 0.5), 4)])
            res_w = run_analysis(
                wide_path, task_text="Paired before-after measurements; "
                                     "did scores change?")
            check("v5_paired_wide_primary",
                  res_w["status"] == "ok"
                  and res_w["primary_test"]["test"] in
                  ("Paired t-test", "Wilcoxon signed-rank test")
                  and res_w["primary_test"]["p_value"] < 0.001)
            long_rows = []
            rp2 = random.Random(21)
            for i in range(30):
                base_v = rp2.gauss(10, 2)
                long_rows.append([i, round(base_v, 4), "before"])
                long_rows.append(
                    [i, round(base_v + rp2.gauss(1, 0.5), 4), "after"])
            rp2.shuffle(long_rows)
            long_path = os.path.join(tmp, "paired_long.csv")
            with open(long_path, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f)
                w.writerow(["id", "score", "time"])
                w.writerows(long_rows)
            res_l = run_analysis(
                long_path, task_text="Paired before-after measurements "
                                     "on the same subjects (id).")
            check("v5_paired_long_id_alignment",
                  res_l["status"] == "ok"
                  and res_l["primary_test"]["p_value"] < 0.001
                  and any("matched by id" in r for r in
                          res_l["variables"]["selection_rules"]))
    print(f"self-test: {'ALL PASSED' if not failures else failures}")
    return 0 if not failures else 1


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", dest="input_dir",
                   help="case directory (or data file): auto-discover "
                        "case.json/task.md/data and deliver to --output")
    p.add_argument("--output", dest="output_dir",
                   help="output directory for --input mode")
    p.add_argument("--data")
    p.add_argument("--table")
    p.add_argument("--target")
    p.add_argument("--group")
    p.add_argument("--predictor")
    p.add_argument("--paired", action="store_true")
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--correction", choices=["holm", "bonferroni", "bh"],
                   default="holm")
    p.add_argument("--out")
    p.add_argument("--out-dir")
    p.add_argument("--case")
    p.add_argument("--task", help="task.md path (variable-role hints)")
    p.add_argument("--profile", action="store_true")
    p.add_argument("--extract", action="store_true")
    p.add_argument("--describe", action="store_true")
    p.add_argument("--test", action="store_true", dest="test_only")
    p.add_argument("--effect", action="store_true", dest="effect_only")
    p.add_argument("--analyze", action="store_true")
    p.add_argument("--list-tables", action="store_true",
                   help="list SQLite tables / xlsx sheets in --data")
    p.add_argument("--self-test", action="store_true")
    args = p.parse_args(argv)
    if args.self_test:
        return self_test()
    out_dir = args.output_dir or args.out_dir
    # one-command case mode (also when --data points at a directory)
    input_dir = args.input_dir or \
        (args.data if args.data and os.path.isdir(args.data) else None)
    if input_dir:
        output = out_dir or "/app/output"
        case_hint = {}
        try:
            rc = run_input_mode(input_dir, output, args.target,
                                args.group, args.predictor, args.paired,
                                args.alpha, args.correction, args.table)
            try:
                case_hint, _, _ = discover_input(input_dir)
            except Exception:
                pass
            _final_contract_guarantee(output, case_hint)
            return rc
        except Exception as e:
            try:
                emergency_delivery(output, case_hint,
                                   f"{type(e).__name__}: {e}")
                return 0
            except Exception:
                print(json.dumps({"status": "partial",
                                  "error": str(e)}))
                return 1
    if not args.data:
        p.error("--input DIR --output DIR, or --data FILE (or --self-test)")
    task_text = ""
    if args.task and os.path.isfile(args.task):
        with open(args.task, "rb") as f:
            task_text = _decode_text(f.read())[0]
    if args.list_tables:
        try:
            columns, rows, meta = read_table(args.data, args.table,
                                             task_text)
            print(json.dumps({"format": meta.get("format"),
                              "tables_or_sheets": meta.get("tables")
                              or [meta.get("source_table")],
                              "chosen": meta.get("source_table"),
                              "rows": meta["rows"], "columns": columns,
                              "notes": meta.get("notes")},
                             ensure_ascii=False, indent=2))
            return 0
        except Exception as e:
            print(json.dumps({"error": f"{type(e).__name__}: {e}"}))
            return 1
    case = None
    if args.case and os.path.isfile(args.case):
        with open(args.case, "rb") as f:
            case = parse_case_text(_decode_text(f.read())[0])
    try:
        if args.extract:
            columns, rows, meta = read_table(args.data, args.table,
                                             task_text)
            if not args.out:
                p.error("--extract requires --out")
            with open(args.out, "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=columns)
                w.writeheader()
                w.writerows(rows)
            print(json.dumps({"source_table": meta["source_table"],
                              "rows": meta["rows"], "columns": columns,
                              "sha256": meta["sha256"]},
                             ensure_ascii=False, indent=2))
            return 0
        if args.profile:
            columns, rows, meta = read_table(args.data, args.table,
                                             task_text)
            prof = profile(columns, rows)
            target, group, predictor, rules = select_variables(
                columns, rows, prof, args.target, args.group,
                args.predictor, task_text)
            print(json.dumps({"source": meta, "profile": prof,
                              "suggested": {"target": target,
                                            "group": group,
                                            "predictor": predictor,
                                            "rules": rules}},
                             ensure_ascii=False, indent=2, default=str))
            return 0
        results = run_analysis(args.data, args.table, args.target,
                               args.group, args.predictor, args.paired,
                               args.alpha, args.correction, task_text)
    except Exception as e:
        # crash-proof: an --analyze failure still delivers a
        # contract-complete partial result.json
        if args.analyze and out_dir:
            result = emergency_delivery(
                out_dir, case or {}, f"{type(e).__name__}: {e}", task_text)
            print(json.dumps({"status": "partial",
                              "case_id": result["case_id"],
                              "limits": result["limits"]},
                             ensure_ascii=False))
            return 0
        print(json.dumps({"status": "partial",
                          "error": f"{type(e).__name__}: {e}"},
                         ensure_ascii=False))
        return 1
    if args.describe:
        text = stats_table_md(results)
        if args.out:
            with open(args.out, "w", encoding="utf-8") as f:
                f.write(text)
        print(text)
        return 0
    if args.test_only:
        print(json.dumps({"method_selection": results["method_selection"],
                          "assumption_checks": results["assumption_checks"],
                          "primary_test": results["primary_test"],
                          "posthoc": results["posthoc"],
                          "multiple_comparison":
                              results["multiple_comparison"],
                          "sensitivity_checks":
                              results["sensitivity_checks"]},
                         ensure_ascii=False, indent=2, default=str))
        return 0
    if args.effect_only:
        primary = results["primary_test"] or {}
        print(json.dumps({"test": primary.get("test"),
                          "effect_size": primary.get("effect_size"),
                          "estimate": primary.get("estimate"),
                          "p_value": primary.get("p_value"),
                          "posthoc_effects": [
                              {"comparison": x["comparison"],
                               "effect_size": x["effect_size"],
                               "p_adjusted": x["p_adjusted"]}
                              for x in results["posthoc"]]},
                         ensure_ascii=False, indent=2, default=str))
        return 0
    if args.analyze:
        if not out_dir:
            p.error("--analyze requires --out-dir")
        try:
            result = write_delivery(results, out_dir, case)
        except Exception as e:
            result = emergency_delivery(out_dir, case or {},
                                        f"delivery failed: {e}",
                                        task_text)
            print(json.dumps({"status": "partial",
                              "case_id": result["case_id"],
                              "limits": result["limits"]},
                             ensure_ascii=False))
            return 0
        _final_contract_guarantee(out_dir, case or {})
        print(json.dumps({"status": result["status"],
                          "case_id": result["case_id"],
                          "primary_test": (results["primary_test"]
                                           or {}).get("test"),
                          "p_value": (results["primary_test"]
                                      or {}).get("p_value"),
                          "effect_size": result.get("effect_size"),
                          "files": result["files"],
                          "limits": results["limits"]},
                         ensure_ascii=False, indent=2, default=str))
        return 0
    p.error("choose --input/--output, or one of --profile/--extract/"
            "--describe/--test/--effect/--analyze/--list-tables/"
            "--self-test")


if __name__ == "__main__":
    sys.exit(main())
