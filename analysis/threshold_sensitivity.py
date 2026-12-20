#!/usr/bin/env python3
"""
Threshold-sensitivity / ROC analysis for CNVRock detection calls (10K KpSC).

Reviewer concern: the per-gene absent/amplified thresholds (plasmid PCN
absent 0.20; chromosomal CRR amplified 1.75) could look ad hoc. This script
characterises how the calls depend on that choice by reporting, per gene
family:

  - ROC AUC of the continuous PCN separating AMRFinder+ present vs absent.
    This is a property of the ranking, averaged over all thresholds, so a
    high value does NOT establish that performance is insensitive to where
    the threshold is set -- discrimination and threshold robustness are
    different properties, and only the second is what the curve below shows.
  - the MCC-vs-threshold curve, with the operating threshold marked, so the
    sensitivity of each family to that choice can be read off directly.

    python3 analysis/threshold_sensitivity.py
"""
from __future__ import annotations
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

REPO   = Path(__file__).resolve().parents[1]
CALLS  = REPO / "data/results/33_kpsc_expansion_10k/plasmid_gene_calls.tsv"
GT     = REPO / "assets/amrfinder_gt_expansion.tsv"
OUT    = REPO / "data/results/threshold_sensitivity"

# family PCN columns -> GT presence column
FAMILIES = {
    "blaKPC":         (["pcn_blaKPC-2"], "blaKPC"),
    "blaCTX-M":       (["pcn_blaCTX-M-14", "pcn_blaCTX-M-15",
                        "pcn_blaCTX-M-27", "pcn_blaCTX-M-65"], "blaCTX-M"),
    "blaNDM":         (["pcn_blaNDM-1", "pcn_blaNDM-5"], "blaNDM"),
    "blaOXA-48-like": (["pcn_blaOXA-48", "pcn_blaOXA-181"], "blaOXA-48-like"),
    "qnrB":           (["pcn_qnrB1"], "qnrB"),
    "aac6-Ib-cr":     (["pcn_aac6-Ib-cr"], "aac6-Ib-cr"),
}
PCN_ABSENT_THRESH = 0.20   # the operating point


def roc_auc(score, label):
    """AUC via the Mann-Whitney U identity (ties = 0.5)."""
    pos = score[label == 1]; neg = score[label == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    # rank-based AUC
    order = np.argsort(np.concatenate([pos, neg]), kind="mergesort")
    ranks = np.empty(len(order)); ranks[order] = np.arange(1, len(order) + 1)
    # average ties
    allv = np.concatenate([pos, neg])
    df = pd.DataFrame({"v": allv, "r": ranks})
    df["r"] = df.groupby("v")["r"].transform("mean")
    r_pos = df["r"].values[:len(pos)]
    auc = (r_pos.sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))
    return auc


def mcc_at(score, label, thr):
    pred = (score >= thr).astype(int)
    tp = int(((pred == 1) & (label == 1)).sum())
    tn = int(((pred == 0) & (label == 0)).sum())
    fp = int(((pred == 1) & (label == 0)).sum())
    fn = int(((pred == 0) & (label == 1)).sum())
    den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return (tp * tn - fp * fn) / den if den > 0 else 0.0


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    calls = pd.read_csv(CALLS, sep="\t")
    gt = pd.read_csv(GT, sep="\t")

    thresholds = np.round(np.arange(0.05, 1.55, 0.05), 2)
    # Sized for the supplement's portrait column (6.299 in) rather than for a
    # screen. At 7.6 in native the 7.5 pt legend rendered at 7.5 x 6.299/7.6 =
    # 6.22 pt once build_supplementary.py placed it, under the 7.0 pt
    # publication floor, and no font change inside the figure could recover
    # that -- the loss happens at placement. Drawing it at column width means
    # the placement barely scales it.
    fig, ax = plt.subplots(figsize=(6.3, 4.8))
    summary = []
    for fam, (cols, gtcol) in FAMILIES.items():
        if gtcol not in gt.columns:
            continue
        d = calls[["sample_id"] + cols].merge(
            gt[["sample_id", gtcol]], on="sample_id",
            how="inner").dropna(subset=[gtcol])
        score = d[cols].fillna(0).sum(axis=1).values.astype(float)
        label = (d[gtcol].astype(float) >= 1).astype(int).values
        auc = roc_auc(score, label)
        mccs = [mcc_at(score, label, t) for t in thresholds]
        best_t = thresholds[int(np.argmax(mccs))]
        mcc_op = mcc_at(score, label, PCN_ABSENT_THRESH)
        summary.append(dict(family=fam, n=len(d), n_pos=int(label.sum()),
                            roc_auc=round(auc, 3),
                            mcc_at_operating=round(mcc_op, 3),
                            best_threshold=best_t,
                            best_mcc=round(max(mccs), 3)))
        ax.plot(thresholds, mccs, marker="o", ms=3, lw=1.4,
                label=f"{fam} (AUC {auc:.2f})")

    ax.axvline(PCN_ABSENT_THRESH, ls="--", color="#b00", lw=1.2,
               label=f"operating PCN threshold {PCN_ABSENT_THRESH}")
    ax.set_xlabel("PCN presence threshold", fontsize=10)
    ax.set_ylabel("Matthews correlation coefficient (MCC)", fontsize=10)
    # Not "Detection robustness": the panel shows MCC against threshold, and
    # three of the six families lose measurable MCC at the operating point.
    # The panel title is drawn inside the PNG, so leaving it would have put
    # the figure in contradiction with its own caption.
    ax.set_title("MCC vs PCN presence threshold, per gene family\n"
                 "(10K tier vs AMRFinder+ presence)", fontsize=11, fontweight="bold")
    # Legend BELOW the axes, not inside them. Inside, the operating-threshold
    # rule ran through the "blaCTX-M" entry; giving it a white backing fixed
    # that by covering the aac6-Ib-cr curve, which is worse -- a legend may
    # not hide the data it describes. Outside the axes it obscures nothing.
    ax.legend(fontsize=7.5, ncol=3, frameon=False,
              loc="upper center", bbox_to_anchor=(0.5, -0.13))
    ax.grid(lw=0.3, alpha=0.4)
    fig.tight_layout()
    fig.savefig(OUT / "threshold_sensitivity.png", dpi=330)

    res = pd.DataFrame(summary).sort_values("roc_auc", ascending=False)
    res.to_csv(OUT / "threshold_sensitivity.tsv", sep="\t", index=False)
    print(res.to_string(index=False))
    print(f"\nMean ROC AUC across families: {res['roc_auc'].mean():.3f}")
    print(f"Saved {OUT}/threshold_sensitivity.png and .tsv")


if __name__ == "__main__":
    main()
