#!/usr/bin/env python3
"""Reviewer-proposed rep-gene plasmid normalisation vs the chromosomal denominator.

A reviewer proposed normalising plasmid-borne AMR gene depth against a plasmid
replicon (rep) gene rather than against chromosomal depth. This implements that
protocol and scores it against the pipeline's own on identical inputs, so the
comparison is a measurement rather than an argument.

  CHROM (pipeline)   PCN = mean_g(depth_MQ0) / median(chromosomal depth_MQ20)
                     -> copies of the gene PER CELL

  REP   (reviewer)   R   = mean_g(depth_MQ0) / mean_rep(depth_MQ0)
                     -> copies of the gene PER PLASMID MOLECULE

Both numerators are identical; only the denominator differs, so any difference
in the result is attributable to the denominator alone.

These are not two estimators of one quantity. They are estimators of two
different quantities, and the analysis shows which one the manuscript needs.

Test organism is S. aureus (exp 47), where AMRFinder+ gives presence ground
truth for all five plasmid-borne panel genes across 2,962 isolates.

RESULT: the proposal fails in two distinct regimes, and which one applies is
decided by whether the isolate happens to carry the gene on the same replicon
as the reference.

  1. Reference replicon PRESENT (tetK, absent in only 0.6% of carriers).
     The ratio collapses to 1.061 with an IQR of 0.131, while the per-cell
     measurement spans 4.26 (p95 33.5). This is the proposal working exactly
     as designed: an AMR gene sits in one copy on its plasmid, so dividing by
     the replicon cancels plasmid copy number out of the ratio. Detection
     falls to chance (AUC 0.482 vs 0.989). The quantity is well defined and
     is simply not the quantity the manuscript reports.

  2. Reference replicon ABSENT (ermC in 85.0% of carriers, blaZ 29.8%,
     mupA 25.8%). The denominator is at or near zero, so the ratio explodes
     (ermC median 300.0, IQR 2234.1) or cannot be computed at all (15.9-63.8%
     of samples undefined, against 0% for the chromosomal denominator).
     This regime is not an implementation detail: AMR genes are mobile, so a
     reference-based rep denominator assumes precisely what mobility denies.

Internal control that the machinery is sound rather than the proposal
mismeasured: pI258 repA is recovered at 1.0 copies per cell in the subset
where that plasmid is present, which is the biologically expected value.

    python3 analysis/rep_gene_normalisation_comparison.py
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]

# gene -> (contig, start, end); coordinates from the panel the pipeline uses.
GENES = {
    "tetK": ("NC_007791.1", 36, 1415),
    "mupA": ("NC_007792.1", 2162, 5236),
    "ermC": ("NC_007792.1", 7865, 8599),
    "blaZ": ("NC_013319.1", 11076, 11921),
    "ermB": ("NC_013319.1", 19031, 19768),
}
BIN = 1000


def depth_per_kb(starts, ends, counts, lo, hi):
    """Length-weighted reads per kb over the bins overlapping [lo, hi].

    Bin widths are not uniform -- the terminal bin of each contig is short
    (NC_007791.1 ends at 4439, so its last bin is 439 bp). A plain mean over
    bin counts would therefore under-weight long bins and bias the ratio, so
    sum the counts and divide by the bases actually covered.
    """
    idx = np.flatnonzero((starts <= hi) & (ends >= lo))
    if idx.size == 0:
        return np.nan, 0
    width = (ends[idx] - starts[idx] + 1).sum()
    return float(counts[idx].sum()) / width * 1000.0, int(idx.size)


def read_counts(path: Path, contigs: set[str]) -> dict:
    """Parse a GATK-style counts TSV, keeping only the named contigs."""
    out = {c: [] for c in contigs}
    with open(path) as fh:
        for line in fh:
            if line[0] == "@" or line.startswith("CONTIG"):
                continue
            c, s, e, n = line.rstrip("\n").split("\t")
            if c in out:
                out[c].append((int(s), int(e), float(n)))
    return out


def best_mcc(truth, score):
    from sklearn.metrics import matthews_corrcoef
    ok = np.isfinite(score)
    if ok.sum() < 10 or len(set(truth[ok])) < 2:
        return float("nan"), float("nan")
    y, s = truth[ok], score[ok]
    grid = np.quantile(s, np.linspace(0.01, 0.99, 199))
    b = max(((matthews_corrcoef(y, (s >= t).astype(int)), t) for t in grid),
            key=lambda p: p[0])
    return round(float(b[0]), 3), round(float(b[1]), 3)


def auc(truth, score):
    from sklearn.metrics import roc_auc_score
    ok = np.isfinite(score)
    if ok.sum() < 10 or len(set(truth[ok])) < 2:
        return float("nan")
    return round(float(roc_auc_score(truth[ok], score[ok])), 4)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts-dir", type=Path,
                    default=REPO / "data/raw/saureus_readcounts_mq0")
    ap.add_argument("--chrom-store", type=Path,
                    default=REPO / "data/inputs/saureus-USA300-mq20-1000bp-npy")
    ap.add_argument("--rep-coords", type=Path,
                    default=REPO / "assets/rep_gene_coords.tsv")
    ap.add_argument("--gt", type=Path,
                    default=REPO / "assets/amrfinder_gt_saureus.tsv")
    ap.add_argument("--out-dir", type=Path,
                    default=REPO / "data/results/47_saureus")
    args = ap.parse_args()

    rep = pd.read_csv(args.rep_coords, sep="\t")
    rep = {r["contig"]: (int(r["start"]), int(r["end"]))
           for _, r in rep.iterrows()}
    contigs = set(GENES[g][0] for g in GENES)
    missing = contigs - set(rep)
    if missing:
        raise SystemExit(f"no rep gene for {sorted(missing)}; run "
                         f"analysis/derive_rep_coords.py")
    print("rep denominators:")
    for c in sorted(contigs):
        print(f"  {c}  {rep[c][0]}-{rep[c][1]}")

    files = sorted(args.counts_dir.glob("*.counts.tsv"))
    if not files:
        raise SystemExit(f"no counts files in {args.counts_dir}")
    print(f"\nreading {len(files):,} count files from {args.counts_dir.name}")

    sids, gene_depth, rep_depth = [], [], []
    rep_nbins: dict[str, int] = {}
    for i, f in enumerate(files):
        if i and i % 500 == 0:
            print(f"  {i:,}/{len(files):,}")
        c = read_counts(f, contigs)
        rows_g, rows_r = {}, {}
        for contig in contigs:
            arr = np.array(c[contig], dtype=float)
            if arr.size == 0:
                continue
            s, e, n = arr[:, 0], arr[:, 1], arr[:, 2]
            lo, hi = rep[contig]
            rows_r[contig], nb = depth_per_kb(s, e, n, lo, hi)
            rep_nbins[contig] = nb
            for g, (gc, gl, gh) in GENES.items():
                if gc != contig:
                    continue
                rows_g[g], _ = depth_per_kb(s, e, n, gl, gh)
        sids.append(f.name.split(".")[0])
        gene_depth.append([rows_g.get(g, np.nan) for g in GENES])
        rep_depth.append([rows_r.get(GENES[g][0], np.nan) for g in GENES])

    sids = np.array(sids)
    gene_depth = np.array(gene_depth)
    rep_depth = np.array(rep_depth)
    print("\nrep denominator width (bins per contig):")
    for c in sorted(rep_nbins):
        flag = "  <- 1-2 bins only; a noisy denominator" if rep_nbins[c] <= 2 else ""
        print(f"  {c}  {rep_nbins[c]} bin(s){flag}")

    # Chromosomal denominator: the per-sample median the pipeline itself uses.
    store_ids = np.array([str(s) for s in
                          np.load(args.chrom_store / "sample_ids.npy",
                                  allow_pickle=True)])
    med_path = args.chrom_store / "medians.npy"
    if med_path.exists():
        med = np.load(med_path).astype(float).ravel()
    else:
        cnt = np.load(args.chrom_store / "counts.npy")
        med = np.median(cnt, axis=1)
    pos = {s: i for i, s in enumerate(store_ids)}
    chrom_med = np.array([med[pos[s]] if s in pos else np.nan for s in sids])
    print(f"\nchromosomal median matched for "
          f"{int(np.isfinite(chrom_med).sum()):,}/{len(sids):,} samples")

    gt = pd.read_csv(args.gt, sep="\t")
    order = pd.DataFrame({"sample_id": sids}).merge(gt, on="sample_id",
                                                    how="left")

    # Diagnostic: is the reference replicon even present in the isolate?
    # The pipeline calls a plasmid gene absent below 0.20x the chromosomal
    # median (assets/saureus_ref/gene_coords_plasmid.tsv), so apply that same
    # threshold to the rep gene itself.
    ABSENT = 0.20
    rows, carrier_rows, replicon_rows = [], [], []
    with np.errstate(invalid="ignore", divide="ignore"):
        for j, g in enumerate(GENES):
            num = gene_depth[:, j]
            arm_chrom = num / np.where(chrom_med > 0, chrom_med, np.nan)
            denom_rep = rep_depth[:, j]
            arm_rep = num / np.where(denom_rep > 0, denom_rep, np.nan)

            truth = order[g].values.astype(float)
            keep = np.isfinite(truth)
            t = truth[keep]
            for label, arm in [("chrom (pipeline)", arm_chrom[keep]),
                               ("rep (reviewer)", arm_rep[keep])]:
                m, thr = best_mcc(t, arm)
                rows.append({
                    "gene": g, "arm": label,
                    "auc": auc(t, arm), "best_mcc": m, "best_thr": thr,
                    "undefined_pct": round(100 * float((~np.isfinite(arm)).mean()), 1),
                    "n": int(keep.sum()),
                })
            # Is the reference rep gene present when the AMR gene is?
            rep_pcn = denom_rep / np.where(chrom_med > 0, chrom_med, np.nan)
            car_mask = truth == 1
            rp = rep_pcn[car_mask & np.isfinite(rep_pcn)]
            gp = arm_chrom[car_mask & np.isfinite(arm_chrom)]
            replicon_rows.append({
                "gene": g, "contig": GENES[g][0],
                "n_carriers": int(car_mask.sum()),
                "rep_pcn_median": round(float(np.median(rp)), 3) if rp.size else np.nan,
                "gene_pcn_median": round(float(np.median(gp)), 3) if gp.size else np.nan,
                "pct_carriers_replicon_absent":
                    round(100 * float((rp < ABSENT).mean()), 1) if rp.size else np.nan,
            })

            # Distribution among true carriers: the decisive comparison.
            car = t == 1
            for label, arm in [("chrom (pipeline)", arm_chrom[keep][car]),
                               ("rep (reviewer)", arm_rep[keep][car])]:
                a = arm[np.isfinite(arm)]
                carrier_rows.append({
                    "gene": g, "arm": label, "n_carriers": int(car.sum()),
                    "n_defined": int(a.size),
                    "median": round(float(np.median(a)), 3) if a.size else np.nan,
                    "iqr": round(float(np.percentile(a, 75) -
                                       np.percentile(a, 25)), 3) if a.size else np.nan,
                    "p95": round(float(np.percentile(a, 95)), 3) if a.size else np.nan,
                })

    det = pd.DataFrame(rows)
    car = pd.DataFrame(carrier_rows)
    rpl = pd.DataFrame(replicon_rows)
    print("\n" + "=" * 78)
    print("DETECTION vs AMRFinder+ presence")
    print("=" * 78)
    print(det.to_string(index=False))
    print("\n" + "=" * 78)
    print("DOSAGE AMONG TRUE CARRIERS  (does the rep ratio retain any spread?)")
    print("=" * 78)
    print(car.to_string(index=False))
    print("\n" + "=" * 78)
    print(f"IS THE REFERENCE REPLICON PRESENT?  (rep PCN < {ABSENT} = replicon absent,")
    print("  the pipeline's own absence threshold -- a denominator that is not there)")
    print("=" * 78)
    print(rpl.to_string(index=False))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    det.to_csv(args.out_dir / "rep_normalisation_detection.tsv",
               sep="\t", index=False)
    car.to_csv(args.out_dir / "rep_normalisation_carriers.tsv",
               sep="\t", index=False)
    rpl.to_csv(args.out_dir / "rep_normalisation_replicon_presence.tsv",
               sep="\t", index=False)
    print(f"\nSaved to {args.out_dir}")


if __name__ == "__main__":
    main()
