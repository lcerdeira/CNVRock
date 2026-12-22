#!/usr/bin/env python3
"""
Agreement (not just correlation) between short-read and long-read blaSHV
copy ratios, on the 255 KpSC isolates that have both.

Reviewer concern: the manuscript reported Pearson r = 0.96 and described the
long-read comparison as validating the short-read copy-number values. Pearson
r is invariant to scale and offset, so it establishes linear association and
not agreement: a method reading every copy number at half its true value
would score r = 1.00.

A second problem, found while checking the validated range, is specific to
this dataset rather than general: only 9 of the 255 isolates sit above copy
ratio 2, so r is determined by a handful of high-amplification points. This
script therefore reports both the agreement statistics the reviewer asked
for and the leverage diagnostics that say how much of each is earned by
those points.

Reported:
  - Lin's concordance correlation coefficient (CCC), which penalises
    departures from the y = x line rather than from any line, with a
    bootstrap CI.
  - OLS slope and intercept, with the Deming slope alongside, because OLS
    assumes the x-axis is error-free and both platforms carry error.
  - Bland-Altman bias and limits of agreement, on the difference and on the
    log ratio (proportional error is the expected form for depth ratios).
  - The same statistics with the high-amplification points removed, which
    is what separates genuine concordance from leverage.

    python3 analysis/longread_concordance.py
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SRC  = REPO / "data/results/longread_depth/longread_depth_joined.tsv"
OUT  = REPO / "data/results/longread_concordance"
RNG  = np.random.default_rng(20261222)


def ccc(x, y):
    """Lin's concordance correlation coefficient."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    vx, vy = x.var(ddof=0), y.var(ddof=0)
    cov = ((x - x.mean()) * (y - y.mean())).mean()
    return 2 * cov / (vx + vy + (x.mean() - y.mean()) ** 2)


def deming(x, y, lam=1.0):
    """Deming slope; lam is the ratio of error variances (y over x)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    sxx = x.var(ddof=1); syy = y.var(ddof=1)
    sxy = np.cov(x, y, ddof=1)[0, 1]
    num = syy - lam * sxx + np.sqrt((syy - lam * sxx) ** 2 + 4 * lam * sxy ** 2)
    return num / (2 * sxy)


def boot_ci(stat, x, y, n=2000, alpha=0.05):
    idx = np.arange(len(x))
    vals = [stat(x[s], y[s]) for s in
            (RNG.choice(idx, len(idx), replace=True) for _ in range(n))]
    return tuple(np.percentile(vals, [100 * alpha / 2, 100 * (1 - alpha / 2)]))


def block(x, y, label):
    from scipy.stats import pearsonr, spearmanr
    x, y = np.asarray(x, float), np.asarray(y, float)
    r, _ = pearsonr(x, y)
    rho, _ = spearmanr(x, y)
    c = ccc(x, y)
    c_lo, c_hi = boot_ci(ccc, x, y)
    slope, intercept = np.polyfit(x, y, 1)
    d = y - x
    bias, sd = d.mean(), d.std(ddof=1)
    # log scale: proportional error is the expected form for a depth ratio,
    # so the limits are multiplicative. Zero-depth isolates cannot enter.
    pos = (x > 0) & (y > 0)
    lr = np.log(y[pos] / x[pos])
    return {
        "subset": label, "n": len(x),
        "pearson_r": r, "spearman_rho": rho,
        "lin_ccc": c, "ccc_lo": c_lo, "ccc_hi": c_hi,
        "ols_slope": slope, "ols_intercept": intercept,
        "deming_slope": deming(x, y),
        "ba_bias": bias, "ba_lo": bias - 1.96 * sd, "ba_hi": bias + 1.96 * sd,
        "n_log": int(pos.sum()),
        "ba_log_ratio_bias": float(np.exp(lr.mean())),
        "ba_log_lo": float(np.exp(lr.mean() - 1.96 * lr.std(ddof=1))),
        "ba_log_hi": float(np.exp(lr.mean() + 1.96 * lr.std(ddof=1))),
    }


def main():
    d = pd.read_csv(SRC, sep="\t")
    # x = long read (the reference platform), y = short read (the method)
    x, y = d.lr_crr.to_numpy(float), d.sr_crr.to_numpy(float)

    rows = [block(x, y, "all isolates")]
    for cut in (10, 5, 2):
        m = x < cut
        rows.append(block(x[m], y[m], f"long-read copy ratio < {cut}"))

    res = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    res.to_csv(OUT / "longread_concordance.tsv", sep="\t", index=False,
               float_format="%.4f")

    pd.set_option("display.width", 200)
    for _, r in res.iterrows():
        print(f"\n{r['subset']}  (n = {int(r['n'])})")
        print(f"  Pearson r          {r.pearson_r:7.3f}      "
              f"Spearman rho  {r.spearman_rho:7.3f}")
        print(f"  Lin's CCC          {r.lin_ccc:7.3f}      "
              f"95% CI        {r.ccc_lo:.3f} to {r.ccc_hi:.3f}")
        print(f"  OLS slope          {r.ols_slope:7.3f}      "
              f"intercept     {r.ols_intercept:7.3f}")
        print(f"  Deming slope       {r.deming_slope:7.3f}")
        print(f"  Bland-Altman bias  {r.ba_bias:7.3f}      "
              f"LoA           {r.ba_lo:.3f} to {r.ba_hi:.3f}")
        print(f"  log-ratio bias     {r.ba_log_ratio_bias:7.3f}x     "
              f"LoA           {r.ba_log_lo:.3f}x to {r.ba_log_hi:.3f}x "
              f"(n = {int(r.n_log)})")
    print(f"\nSaved {OUT}/longread_concordance.tsv")


if __name__ == "__main__":
    main()
