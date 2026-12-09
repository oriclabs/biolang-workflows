#!/usr/bin/env python3
"""Day 14: Statistics for Bioinformatics — Python equivalent."""

import math
from decimal import Decimal

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


def bl_round(x, places):
    """Round as BioLang does: x * 10^places to the nearest whole number, halves
    away from zero. (Python's round() works on the exact binary value, so it
    gives 3.92 for a 3.925 that BioLang shows as 3.93.)"""
    factor = 10 ** places
    return math.copysign(math.floor(abs(x) * factor + 0.5), x) / factor


def fmt(value):
    """A number written the way BioLang prints it: never in e-notation,
    and 1.0 rather than 1 for a whole float."""
    if value is None:
        return "nil"
    if isinstance(value, bool) or type(value).__name__ in ("bool", "bool_"):
        return "true" if value else "false"
    if isinstance(value, float):
        if value == int(value) and abs(value) < 1e16:
            return f"{value:.1f}"
        text = repr(float(value))
        return format(Decimal(text), "f") if "e" in text else text
    return str(value)


def quantile(values, q):
    """Linear interpolation between order statistics (R type 7, NumPy's
    default), written as BioLang computes it."""
    values = sorted(values)
    pos = q * (len(values) - 1)
    lower, upper = math.floor(pos), math.ceil(pos)
    frac = pos - lower
    return values[lower] * (1.0 - frac) + values[upper] * frac


def plain_sum(values):
    """Add floats one after another, as BioLang does. (Python 3.12's sum()
    compensates for rounding, so the last digit can differ.)"""
    total = 0.0
    for v in values:
        total += v
    return total


def print_table(df):
    """Print a DataFrame the way BioLang prints a table."""
    def tag(values):
        present = [v for v in values if v is not None and v == v]
        if present and all(isinstance(v, int) for v in present):
            return "<int>"
        if present and all(isinstance(v, (int, float)) for v in present):
            return "<dbl>"
        return "<str>"
    columns = [str(c) for c in df.columns]
    values = [[None if v != v else v for v in df[c].tolist()] for c in df.columns]
    types = [tag(v) for v in values]
    rows = [[fmt(v) for v in row] for row in zip(*values)]
    widths = [max(len(h), len(t), *(len(r[i]) for r in rows))
              for i, (h, t) in enumerate(zip(columns, types))]

    def line(cells):
        return "|".join(f" {c:<{w}} " for c, w in zip(cells, widths)).rstrip()

    print(f"Table: {len(rows)} rows x {len(columns)} cols")
    print(line(columns))
    print(line(types))
    print(" " + "+".join("-" * (w + 2) for w in widths)[1:-1])
    for row in rows:
        print(line(row))
    print()


def describe(df):
    """Per-column count, missing values, mean, sample std, min and max,
    as BioLang's describe() gives them (nil for text columns)."""
    rows = []
    for column in df.columns:
        values = [float(v) for v in df[column].dropna()] if df[column].dtype.kind in "if" else []
        dtype = {"i": "int", "f": "float"}.get(df[column].dtype.kind, "str")
        row = {"column": column, "dtype": dtype, "count": len(df),
               "null_count": int(df[column].isna().sum()),
               "mean": None, "std": None, "min": None, "max": None}
        if values:
            mean = plain_sum(values) / len(values)
            row.update(mean=mean,
                       std=math.sqrt(plain_sum((x - mean) ** 2 for x in values) / (len(values) - 1)),
                       min=min(values), max=max(values))
        rows.append(row)
    return pd.DataFrame(rows)


# Step 1: Descriptive statistics
print("=== Step 1: Descriptive Statistics ===\n")

expression = np.array([5.2, 8.1, 3.4, 6.7, 4.1, 9.3, 7.5, 2.8])
print(f"Mean:     {bl_round(np.mean(expression), 2)}")
print(f"Median:   {bl_round(np.median(expression), 2)}")
print(f"Stdev:    {bl_round(np.std(expression, ddof=1), 2)}")
print(f"Variance: {bl_round(np.var(expression, ddof=1), 2)}")
print(f"Min:      {np.min(expression)}")
print(f"Max:      {np.max(expression)}")
print(f"Range:    {bl_round(np.max(expression) - np.min(expression), 2)}")
print(f"Q25:      {bl_round(quantile(expression, 0.25), 2)}")
print(f"Q75:      {bl_round(quantile(expression, 0.75), 2)}")
print()

data = pd.read_csv("data/experiment.csv")
print("Experiment data summary:")
print_table(describe(data))
print()

# Step 2: t-tests (Welch's: the groups need not have equal variances)
print("=== Step 2: t-tests ===\n")

normal = [5.2, 4.8, 5.1, 4.9, 5.3]
tumor = [8.1, 7.9, 8.5, 7.6, 8.3]
t_stat, p_val = stats.ttest_ind(normal, tumor, equal_var=False)
print("Two-sample t-test:")
print(f"  t-statistic: {bl_round(t_stat, 3)}")
print(f"  p-value: {p_val:.6e}")
print(f"  Significant: {fmt(p_val < 0.05)}")
print()

before = [10.2, 8.5, 12.1, 9.8, 11.3]
after = [7.1, 6.2, 8.5, 7.0, 8.8]
t_paired, p_paired = stats.ttest_rel(before, after)
print(f"Paired t-test p-value: {p_paired:.6e}")
print()

observed = [2.1, 1.9, 2.3, 2.0, 2.2]
t_one, p_one = stats.ttest_1samp(observed, 2.0)
print(f"One-sample t-test p-value: {p_one:.6e}")
print()

# Step 3: Wilcoxon rank-sum (Mann-Whitney U, exact for small samples)
print("=== Step 3: Wilcoxon Rank-Sum Test ===\n")

control = [1.2, 3.5, 2.1, 4.8, 1.5]
treated = [5.2, 8.1, 6.3, 9.5, 7.2]
u_stat, p_wilcox = stats.mannwhitneyu(control, treated, alternative="two-sided")
print(f"Wilcoxon p-value: {fmt(p_wilcox)}")
print()

# Step 4: ANOVA
print("=== Step 4: ANOVA ===\n")

ctrl = [5.0, 4.8, 5.2, 4.9]
low_dose = [6.5, 7.1, 6.8, 6.3]
high_dose = [9.2, 8.8, 9.5, 9.0]
f_stat, p_anova = stats.f_oneway(ctrl, low_dose, high_dose)
print(f"ANOVA F-statistic: {bl_round(f_stat, 2)}")
print(f"ANOVA p-value: {p_anova:.6e}")
print()

# Follow-up pairwise comparisons
pairs = [
    ("control vs low", ctrl, low_dose),
    ("control vs high", ctrl, high_dose),
    ("low vs high", low_dose, high_dose),
]
raw_ps = [stats.ttest_ind(a, b, equal_var=False).pvalue for _, a, b in pairs]
_, adj_ps, _, _ = multipletests(raw_ps, method="fdr_bh")
print("Pairwise comparisons (BH-adjusted):")
for (name, _, _), p in zip(pairs, adj_ps):
    print(f"  {name}: p = {bl_round(p, 4)}")
print()

# Step 5: Correlation
print("=== Step 5: Correlation ===\n")

gene_a = [2.1, 3.5, 4.2, 5.8, 6.1, 7.3]
gene_b = [1.8, 3.2, 3.9, 5.5, 6.4, 7.0]
r, _ = stats.pearsonr(gene_a, gene_b)
rho, _ = stats.spearmanr(gene_a, gene_b)
tau, _ = stats.kendalltau(gene_a, gene_b)
print(f"Pearson r: {bl_round(r, 3)}")
print(f"Spearman rho: {bl_round(rho, 3)}")
print(f"Kendall tau: {bl_round(tau, 3)}")
print()

# Step 6: Linear regression
print("=== Step 6: Linear Regression ===\n")

x = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
y = [2.1, 3.9, 6.2, 7.8, 10.1, 12.3]
slope, intercept, r_value, p_value, std_err = stats.linregress(x, y)
print(f"Slope: {bl_round(slope, 3)}")
print(f"Intercept: {bl_round(intercept, 3)}")
print(f"R-squared: {bl_round(r_value ** 2, 3)}")
print(f"p-value: {p_value:.6e}")
print()

# Step 7: Multiple testing correction
print("=== Step 7: Multiple Testing Correction ===\n")

raw_pvals = [0.001, 0.005, 0.01, 0.03, 0.04, 0.049, 0.06, 0.1, 0.5, 0.9]
_, bh, _, _ = multipletests(raw_pvals, method="fdr_bh")
_, bonf, _, _ = multipletests(raw_pvals, method="bonferroni")
print("Raw       | BH        | Bonferroni")
print("----------|-----------|----------")
for raw, b, bf in zip(raw_pvals, bh, bonf):
    print(f"{raw}    | {fmt(bl_round(b, 4))}   | {fmt(bl_round(bf, 4))}")
print()

# Step 8: Categorical tests
print("=== Step 8: Categorical Tests ===\n")

# Goodness of fit: are mutations spread evenly over 4 gene regions?
chi2, p_chi = stats.chisquare([30, 15, 25, 10], [20, 20, 20, 20])
print(f"Chi-square statistic: {bl_round(chi2, 2)}")
print(f"Chi-square p-value: {p_chi:.6e}")
# 2x2 table: mutated 8 responded / 2 did not; wild-type 1 / 9
odds, p_fisher = stats.fisher_exact([[8, 2], [1, 9]])
print(f"Fisher's exact p-value: {p_fisher:.6e}")
print()

# Step 9: Complete experiment analysis
print("=== Step 9: Complete Experiment Analysis ===\n")

ctrl_cols = ["control_1", "control_2", "control_3"]
trt_cols = ["treated_1", "treated_2", "treated_3"]

results = []
for _, row in data.iterrows():
    ctrl_vals = row[ctrl_cols].values.astype(float)
    trt_vals = row[trt_cols].values.astype(float)
    t, p = stats.ttest_ind(ctrl_vals, trt_vals, equal_var=False)
    results.append({
        "gene": row["gene"],
        "ctrl_mean": bl_round(np.mean(ctrl_vals), 1),
        "trt_mean": bl_round(np.mean(trt_vals), 1),
        "log2fc": bl_round(np.log2(np.mean(trt_vals) / np.mean(ctrl_vals)), 2),
        "pvalue": p,
    })

df = pd.DataFrame(results)
_, df["adj_pvalue"], _, _ = multipletests(df["pvalue"], method="fdr_bh")

print("Per-gene test results:")
print("gene       | ctrl_mean | trt_mean | log2fc | raw_p    | adj_p")
print("-----------|-----------|----------|--------|----------|------")
for r in df.itertuples():
    print(f"{r.gene}  | {r.ctrl_mean}  | {r.trt_mean}  | {r.log2fc}  | "
          f"{bl_round(r.pvalue, 4)}  | {bl_round(r.adj_pvalue, 4)}")

sig = df[df["adj_pvalue"] < 0.05]
print(f"\nSignificant genes (FDR < 0.05): {len(sig)}")
print(f"  Upregulated: {(sig['log2fc'] > 0).sum()}")
print(f"  Downregulated: {(sig['log2fc'] <= 0).sum()}")

r_rep, _ = stats.pearsonr(data["control_1"], data["control_2"])
print(f"\nReplicate correlation (control_1 vs control_2): r = {bl_round(r_rep, 3)}")

ctrl_means = data[ctrl_cols].mean(axis=1)
trt_means = data[trt_cols].mean(axis=1)
model = stats.linregress(ctrl_means, trt_means)
print("\nLinear model (control -> treated):")
print(f"  Slope: {bl_round(model.slope, 3)}")
print(f"  R-squared: {bl_round(model.rvalue ** 2, 3)}")

print("\n=== Analysis complete ===")
