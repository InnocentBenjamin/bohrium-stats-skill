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

Usage:
    python3 stats_analysis.py --profile  --data data.csv [--table T]
    python3 stats_analysis.py --extract  --data case.db --table T --out data.csv
    python3 stats_analysis.py --describe --data data.csv [--group G] [--out stats_table.md]
    python3 stats_analysis.py --test     --data data.csv --target Y --group G
    python3 stats_analysis.py --effect   --data data.csv --target Y --group G
    python3 stats_analysis.py --analyze  --data data.csv --out-dir /app/output \
        [--case /input/case.json] [--target Y] [--group G] [--predictor X] \
        [--paired] [--alpha 0.05] [--correction holm|bonferroni|bh]
    python3 stats_analysis.py --self-test

--analyze writes into --out-dir: report.md, stats_table.md,
stats_results.json, result.json, plus copies of stats_analysis.py and
validate_output.py (when present beside this file) so the delivery is
independently re-runnable. Then run validate_output.py on that directory.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import random
import shutil
import sqlite3
import sys
import tempfile

SCHEMA_VERSION = "1.0"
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


def t_p_two_sided(t, df):
    return min(1.0, 2.0 * t_sf(abs(t), df))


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
    return betainc_reg(d2 / 2.0, d1 / 2.0, x)


def chi2_sf(x, df):
    return 1.0 - gammainc_reg_lower(df / 2.0, x / 2.0)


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
    res = anova_oneway(devs)
    return {"test": "Brown-Forsythe Levene (median-centred)",
            "statistic": res["statistic"], "df": res["df"],
            "p_value": res["p_value"]}


# --------------------------------------------------------------------------
# Effect sizes
# --------------------------------------------------------------------------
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


def mann_whitney(a, b, alpha=0.05, bootstrap=True):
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
    p = min(1.0, 2 * (1 - norm_cdf(abs(z))))
    r_rb = 2 * u1 / (na * nb) - 1  # +1 when every a exceeds every b
    med_a, med_b = quantile(sorted(a), .5), quantile(sorted(b), .5)
    ci_rb = ci_med = None
    if bootstrap and na >= 3 and nb >= 3:
        rng = random.Random(BOOTSTRAP_SEED)
        boots_rb, boots_med = [], []
        for _ in range(BOOTSTRAP_REPS):
            sa = [a[rng.randrange(na)] for _ in range(na)]
            sb = [b[rng.randrange(nb)] for _ in range(nb)]
            rr, _ = ranks(sa + sb)
            uu = sum(rr[:na]) - na * (na + 1) / 2.0
            boots_rb.append(2 * uu / (na * nb) - 1)
            boots_med.append(quantile(sorted(sa), .5)
                             - quantile(sorted(sb), .5))
        boots_rb.sort(); boots_med.sort()
        lo, hi = int(0.025 * BOOTSTRAP_REPS), int(0.975 * BOOTSTRAP_REPS) - 1
        ci_rb = [boots_rb[lo], boots_rb[hi]]
        ci_med = [boots_med[lo], boots_med[hi]]
    return {"test": "Mann-Whitney U test", "statistic_name": "U",
            "statistic": u1, "u_other": u2, "z": z, "df": None,
            "p_value": p, "p_method": "normal approximation, tie + "
                                       "continuity correction",
            "estimate": {"median_difference": med_a - med_b,
                         "ci95": ci_med,
                         "ci_method": f"percentile bootstrap, "
                                      f"{BOOTSTRAP_REPS} reps, seed "
                                      f"{BOOTSTRAP_SEED}" if ci_med else None},
            "effect_size": {"name": "rank-biserial r", "value": r_rb,
                            "ci95": ci_rb,
                            "magnitude": effect_magnitude_r(r_rb)}}


def paired_tests(a, b, alpha=0.05):
    """Paired design: choose paired t vs Wilcoxon by normality of diffs."""
    diffs = [x - y for x, y in zip(a, b)]
    n = len(diffs)
    ad = anderson_darling_normal(diffs)
    d = describe_values(diffs)
    nonnormal = (ad["p_value"] is not None and ad["p_value"] < alpha) or \
        (d.get("skewness") is not None and abs(d["skewness"]) > 1.0)
    if nonnormal or n < 8:
        nz = [x for x in diffs if x != 0]
        r, ties = ranks([abs(x) for x in nz])
        w_plus = sum(ri for ri, x in zip(r, nz) if x > 0)
        nn = len(nz)
        mu = nn * (nn + 1) / 4.0
        var_w = nn * (nn + 1) * (2 * nn + 1) / 24.0 \
            - sum(t ** 3 - t for t in ties) / 48.0
        z = (w_plus - mu) / math.sqrt(var_w) if var_w > 0 else 0.0
        p = min(1.0, 2 * (1 - norm_cdf(abs(z))))
        r_eff = z / math.sqrt(nn) if nn else 0.0
        return {"test": "Wilcoxon signed-rank test", "statistic_name": "W",
                "statistic": w_plus, "z": z, "df": None, "p_value": p,
                "estimate": {"median_difference": quantile(sorted(diffs), .5),
                             "ci95": None},
                "effect_size": {"name": "r (z/sqrt(n))", "value": r_eff,
                                "ci95": None,
                                "magnitude": effect_magnitude_r(r_eff)},
                "assumption": {"differences_normality": ad}}
    md, sdd = mean(diffs), sd(diffs)
    se = sdd / math.sqrt(n)
    t = md / se if se > 0 else 0.0
    half = t_ppf(1 - alpha / 2, n - 1) * se
    dz = md / sdd if sdd > 0 else 0.0
    return {"test": "Paired t-test", "statistic_name": "t", "statistic": t,
            "df": n - 1, "p_value": t_p_two_sided(t, n - 1),
            "estimate": {"mean_difference": md,
                         "ci95": [md - half, md + half]},
            "effect_size": {"name": "Cohen dz", "value": dz, "ci95": None,
                            "magnitude": effect_magnitude_d(dz)},
            "assumption": {"differences_normality": ad}}


def anova_oneway(groups):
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
    return {"test": "One-way ANOVA", "statistic_name": "F", "statistic": f,
            "df": [dfb, dfw], "p_value": f_sf(f, dfb, dfw) if dfw > 0 else None,
            "ss_between": ssb, "ss_within": ssw, "ms_within": msw,
            "effect_size": {"name": "eta-squared", "value": eta2,
                            "omega_squared": max(omega2, 0.0), "ci95": None,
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


def kruskal_wallis(groups):
    k = len(groups)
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
    h = h / tie_corr if tie_corr > 0 else h
    df = k - 1
    eps2 = max(0.0, (h - k + 1) / (n_total - k)) if n_total > k else 0.0
    return {"test": "Kruskal-Wallis H test", "statistic_name": "H",
            "statistic": h, "df": df, "p_value": chi2_sf(h, df),
            "effect_size": {"name": "epsilon-squared", "value": eps2,
                            "ci95": None,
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
    out = {"test": "Chi-square test of independence",
           "statistic_name": "chi2", "statistic": chi2, "df": df,
           "p_value": chi2_sf(chi2, df), "n": n, "table": table,
           "expected_min": min_exp,
           "effect_size": {"name": "Cramer's V", "value": cramers_v,
                           "ci95": None,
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
    xtx = [[sum(X[i][a] * X[i][b] for i in range(n)) for b in range(p)]
           for a in range(p)]
    xty = [sum(X[i][a] * y[i] for i in range(n)) for a in range(p)]
    inv = _mat_inverse(xtx)
    if inv is None:
        return {"error": "design matrix singular (perfect collinearity); "
                         "regression not fitted"}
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
    # standardized coefficients + VIF
    sy = sd(y)
    coefs = []
    for a in range(p):
        se = math.sqrt(max(mse * inv[a][a], 0.0))
        t = beta[a] / se if se > 0 else 0.0
        half = t_ppf(1 - alpha / 2, df_resid) * se
        entry = {"term": names[a], "coefficient": beta[a], "se": se,
                 "t": t, "p_value": t_p_two_sided(t, df_resid),
                 "ci95": [beta[a] - half, beta[a] + half]}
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
    return {"model": "OLS linear regression", "n": n,
            "predictors": list(x_names), "coefficients": coefs,
            "r_squared": r2, "adjusted_r_squared": adj_r2,
            "f_statistic": f_stat, "f_df": [p - 1, df_resid],
            "f_p_value": f_p, "residual_sd": math.sqrt(mse),
            "diagnostics": {"residual_normality": resid_ad,
                            "breusch_pagan": bp}}


# --------------------------------------------------------------------------
# Input reading / profiling
# --------------------------------------------------------------------------
def _is_missing(v):
    return v is None or (isinstance(v, str)
                         and v.strip().lower() in MISSING_TOKENS)


def _to_float(v):
    if _is_missing(v):
        return None
    if isinstance(v, (int, float)):
        return float(v)
    try:
        return float(str(v).strip().replace(",", ""))
    except ValueError:
        return None


def read_table(path, table=None):
    """Return (columns, rows-as-dicts, meta). CSV/TSV/JSON/SQLite."""
    ext = os.path.splitext(path)[1].lower()
    with open(path, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    meta = {"source_path": path, "sha256": sha, "source_table": table}
    if ext in (".db", ".sqlite", ".sqlite3"):
        con = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        try:
            tables = [r[0] for r in con.execute(
                "SELECT name FROM sqlite_master WHERE type='table' "
                "AND name NOT LIKE 'sqlite_%' ORDER BY name")]
            meta["tables"] = tables
            if table is None:
                if len(tables) == 1:
                    table = tables[0]
                    meta["source_table"] = table
                else:
                    raise ValueError(
                        f"SQLite file has tables {tables}; pass --table "
                        "explicitly (never guess among tables)")
            cur = con.execute(f'SELECT * FROM "{table}" LIMIT {MAX_ROWS + 1}')
            columns = [d[0] for d in cur.description]
            rows = [dict(zip(columns, r)) for r in cur.fetchall()]
        finally:
            con.close()
    elif ext in (".json", ".jsonl"):
        text = raw.decode("utf-8-sig")
        if ext == ".jsonl":
            records = [json.loads(line) for line in text.splitlines()
                       if line.strip()]
        else:
            data = json.loads(text)
            records = data if isinstance(data, list) else data.get("records", [])
        columns = []
        for rec in records:
            for k in rec:
                if k not in columns:
                    columns.append(k)
        rows = records
    else:
        try:
            text = raw.decode("utf-8-sig")
        except UnicodeDecodeError:
            text = raw.decode("gb18030")
        sample = text[:8192]
        delim = "\t" if ext == ".tsv" or sample.count("\t") > sample.count(",") \
            else ","
        reader = csv.DictReader(io.StringIO(text), delimiter=delim)
        columns = list(reader.fieldnames or [])
        rows = list(reader)
    truncated = len(rows) > MAX_ROWS
    rows = rows[:MAX_ROWS]
    meta.update({"rows": len(rows), "columns": columns,
                 "truncated_at_max_rows": truncated})
    return columns, rows, meta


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
    corrs = []
    for i, a in enumerate(numeric_cols):
        for b in numeric_cols[i + 1:]:
            pairs = [(_to_float(r.get(a)), _to_float(r.get(b))) for r in rows]
            pairs = [(x, y) for x, y in pairs if x is not None and y is not None]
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


def select_variables(columns, rows, prof, target=None, group=None,
                     predictor=None):
    """Deterministic variable selection; returns (target, group, predictor,
    rules_fired). Explicit arguments always win."""
    rules = []
    numeric = prof["numeric_columns"]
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
    else:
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
                    eta = anova_oneway(groups)["effect_size"]["value"]
                    if eta > best_eta:
                        best, best_eta = c, eta
            target = best or numeric_pool[-1]
            rules.append(f"target={target}: largest between-group eta^2 "
                         f"({best_eta:.3f}) among numeric columns")
        elif numeric_pool:
            target = numeric_pool[-1]
            rules.append(f"target={target}: last numeric column (fallback)")
    else:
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
        normality[name] = ad
    var_test = levene_brown_forsythe(list(group_values.values())) \
        if len(group_values) >= 2 else None
    min_n = min(len(v) for v in group_values.values())
    nonnormal_groups = []
    for name, ad in normality.items():
        skew = ad.get("skewness")
        if (ad["p_value"] is not None and ad["p_value"] < alpha
                and skew is not None and abs(skew) > 0.5) or \
           (skew is not None and abs(skew) > 2.0):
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
                res = mann_whitney(a, b, alpha, bootstrap=False)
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
                    f"{fmt_ci(eff.get('ci95'))}, "
                    f"{eff.get('magnitude', '')} magnitude)")
    elif eff.get("omega_squared") is not None:
        eff_text = (f"{eff.get('name')} = {fmt(eff.get('value'))} "
                    f"(omega-squared = {fmt(eff['omega_squared'])}, "
                    f"{eff.get('magnitude', '')} magnitude; omnibus "
                    "effect, pairwise CIs in post-hoc table)")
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
    lines.append("")
    return "\n".join(lines)


def report_md(results):
    v = results["variables"]
    dq = results["data_quality"]
    primary = results.get("primary_test")
    alpha = results["alpha"]
    lines = [f"# Statistical analysis report: {v['target']}"
             + (f" by {v['group']}" if v.get("group") else ""), ""]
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
                     f"skewness = {fmt(ad.get('skewness'))}"
                     + (f" ({ad['note']})" if ad.get("note") else ""))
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
        lines += ["",
                  f"- Residual normality: Anderson-Darling "
                  f"p = {fmt_p(diag['residual_normality'].get('p_value'))}; "
                  f"Breusch-Pagan heteroscedasticity "
                  f"p = {fmt_p((diag.get('breusch_pagan') or {}).get('p_value'))}; "
                  "VIF > 5 flags collinearity concern.",
                  "- Regression is exploratory/associational; coefficients "
                  "are not causal effects.", ""]
    cat = results.get("categorical_association")
    if cat:
        lines += ["## Categorical association", "",
                  f"- {cat['columns'][0]} x {cat['columns'][1]}: "
                  f"{cat['test']}, chi2 = {fmt(cat['statistic'])}, "
                  f"df = {cat['df']}, p = {fmt_p(cat.get('primary_p_value', cat['p_value']))}, "
                  f"Cramer's V = {fmt(cat['effect_size']['value'])}, "
                  f"n = {cat['n']}."
                  + (f" Warning: {cat['warning']}." if cat.get("warning")
                     else ""), ""]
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
    if not case:
        return []
    contract = case.get("output_contract") or {}
    if isinstance(contract, dict):
        fields = contract.get("fields") or contract.get("required_fields")
        if isinstance(fields, list):
            return [str(x.get("name", x)) if isinstance(x, dict) else str(x)
                    for x in fields]
        return list(contract.keys())
    if isinstance(contract, list):
        return [str(x.get("name", x)) if isinstance(x, dict) else str(x)
                for x in contract]
    return []


def run_analysis(data_path, table=None, target=None, group=None,
                 predictor=None, paired=False, alpha=0.05,
                 correction="holm"):
    columns, rows, meta = read_table(data_path, table)
    prof = profile(columns, rows)
    target, group, predictor, rules = select_variables(
        columns, rows, prof, target, group, predictor)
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
    }
    for col in prof["numeric_columns"]:
        vals = [_to_float(r.get(col)) for r in rows]
        d = describe_values(vals, alpha)
        d["missing"] = missing_by_col[col]
        results["descriptive"]["numeric_columns"][col] = d
    if target is None:
        limits.append("no usable numeric target column; descriptive "
                      "profile only, no test performed")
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
    if group is not None and len(usable_groups) >= 2:
        if len(usable_groups) < len(group_values):
            small = [k for k in group_values if k not in usable_groups]
            limits.append(f"group(s) {small} have n < 3 and are excluded "
                          "from the primary test (descriptives retained)")
        primary, rationale, rejected, assumptions = choose_group_test(
            usable_groups, alpha, paired=paired)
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
    elif group is not None:
        limits.append("fewer than two groups with n >= 3; no group test "
                      "performed, descriptive statistics only")
    else:
        limits.append("no group column detected; no group comparison "
                      "performed")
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
        chosen = [c for _, c in ranked[:8]]
        complete = [r for r in rows
                    if _to_float(r.get(target)) is not None
                    and all(_to_float(r.get(c)) is not None for c in chosen)]
        if chosen and len(complete) > len(chosen) + 5:
            y = [_to_float(r.get(target)) for r in complete]
            x_cols = [[_to_float(r.get(c)) for r in complete] for c in chosen]
            reg = ols(y, x_cols, chosen, alpha)
            if reg and "coefficients" in reg:
                reg["note"] = ("exploratory; predictors capped at 8 by "
                               "|r| with target; listwise-complete rows")
                results["regression"] = reg
            elif reg:
                limits.append(f"regression not fitted: {reg.get('error')}")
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
    if results["primary_test"] is None and results.get("regression"):
        reg = results["regression"]
        results["primary_test"] = {
            "test": "OLS linear regression (overall F test)",
            "statistic_name": "F", "statistic": reg["f_statistic"],
            "df": reg["f_df"], "p_value": reg["f_p_value"],
            "effect_size": {"name": "R-squared", "value": reg["r_squared"],
                            "adjusted_r_squared":
                                reg["adjusted_r_squared"],
                            "ci95": None,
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
    elif results["primary_test"] is None and results.get("correlation"):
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
    case_id = (case or {}).get("case_id", "unknown_case")
    primary = results.get("primary_test")
    summary = significance_sentence(primary, results["alpha"]) \
        if primary else ("Descriptive analysis only; no hypothesis test "
                         "was performed and no significance claim is made.")
    known = {
        "case_id": case_id,
        "status": results.get("status", "partial"),
        "summary": summary,
        "findings": summary,
        "conclusion": summary,
        "method": (results.get("method_selection") or {}).get(
            "chosen", "descriptive statistics only"),
        "methods": (results.get("method_selection") or {}).get(
            "chosen", "descriptive statistics only"),
        "report": "report.md",
        "statistics_table": "stats_table.md",
        "effect_size": (primary or {}).get("effect_size"),
        "p_value": (primary or {}).get("p_value"),
        "test": (primary or {}).get("test"),
        "files": files or [],
        "sources": [f"{results['source']['source_path']} "
                    f"rows={results['source']['rows']} "
                    f"sha256={results['source']['sha256']}"],
        "assumptions": results["variables"]["selection_rules"],
        "warnings": [],
        "uncertainty": ("; ".join(results["limits"]) if results["limits"]
                        else "none beyond interpretation boundaries in "
                             "report.md"),
        "change_records": [
            "missing values: listwise within each analysis, counts in "
            "report.md; no imputation",
            f"duplicate rows retained: "
            f"{results['data_quality']['duplicate_rows_excess']} excess",
            "no values coerced, removed, or transformed silently"],
        "limits": results["limits"],
    }
    result = {}
    for field in contract_fields(case):
        if field in known:
            result[field] = known[field]
        else:
            result[field] = ("see report.md / stats_results.json "
                             "(generated by stats_analysis.py)")
    for key, value in known.items():
        result.setdefault(key, value)
    return result


def write_delivery(results, out_dir, case=None):
    os.makedirs(out_dir, exist_ok=True)
    files = ["report.md", "stats_table.md", "stats_results.json",
             "result.json", "stats_analysis.py"]
    here = os.path.dirname(os.path.abspath(__file__))
    validator = os.path.join(here, "validate_output.py")
    if os.path.isfile(validator):
        files.append("validate_output.py")
    with open(os.path.join(out_dir, "report.md"), "w", encoding="utf-8") as f:
        f.write(report_md(results))
    with open(os.path.join(out_dir, "stats_table.md"), "w",
              encoding="utf-8") as f:
        f.write(stats_table_md(results))
    with open(os.path.join(out_dir, "stats_results.json"), "w",
              encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2, default=str)
    result = build_result_json(results, case, files)
    with open(os.path.join(out_dir, "result.json"), "w", encoding="utf-8") as f:
        json.dump(result, f, ensure_ascii=False, indent=2)
    shutil.copyfile(os.path.abspath(__file__),
                    os.path.join(out_dir, "stats_analysis.py"))
    if os.path.isfile(validator):
        shutil.copyfile(validator,
                        os.path.join(out_dir, "validate_output.py"))
    return result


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
    print(f"self-test: {'ALL PASSED' if not failures else failures}")
    return 0 if not failures else 1


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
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
    p.add_argument("--profile", action="store_true")
    p.add_argument("--extract", action="store_true")
    p.add_argument("--describe", action="store_true")
    p.add_argument("--test", action="store_true", dest="test_only")
    p.add_argument("--effect", action="store_true", dest="effect_only")
    p.add_argument("--analyze", action="store_true")
    p.add_argument("--self-test", action="store_true")
    args = p.parse_args(argv)
    if args.self_test:
        return self_test()
    if not args.data:
        p.error("--data is required (or --self-test)")
    if args.extract:
        columns, rows, meta = read_table(args.data, args.table)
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
        columns, rows, meta = read_table(args.data, args.table)
        prof = profile(columns, rows)
        target, group, predictor, rules = select_variables(
            columns, rows, prof, args.target, args.group, args.predictor)
        print(json.dumps({"source": meta, "profile": prof,
                          "suggested": {"target": target, "group": group,
                                        "predictor": predictor,
                                        "rules": rules}},
                         ensure_ascii=False, indent=2, default=str))
        return 0
    results = run_analysis(args.data, args.table, args.target, args.group,
                           args.predictor, args.paired, args.alpha,
                           args.correction)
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
                              results["multiple_comparison"]},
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
        if not args.out_dir:
            p.error("--analyze requires --out-dir")
        case = None
        if args.case:
            with open(args.case, encoding="utf-8") as f:
                case = json.load(f)
        result = write_delivery(results, args.out_dir, case)
        print(json.dumps({"status": result["status"],
                          "case_id": result["case_id"],
                          "primary_test": (results["primary_test"]
                                           or {}).get("test"),
                          "p_value": (results["primary_test"]
                                      or {}).get("p_value"),
                          "files": result["files"],
                          "limits": results["limits"]},
                         ensure_ascii=False, indent=2))
        return 0
    p.error("choose one of --profile/--extract/--describe/--test/"
            "--effect/--analyze/--self-test")


if __name__ == "__main__":
    sys.exit(main())
