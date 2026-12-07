#!/usr/bin/env python3
"""Derive plasmid replicon (rep) gene coordinates from the reference annotation.

A reviewer proposed normalising plasmid-borne AMR gene depth against a
plasmid replicon gene rather than against chromosomal depth. Testing that
proposal needs rep-gene coordinates on the same plasmid contigs the pipeline
already uses.

As with analysis/derive_mlst_coords.py, these are derived rather than typed.
Hand-transcribed coordinates have been wrong twice in this project, and a
wrong coordinate does not fail visibly -- it substitutes an arbitrary bin and
the analysis still runs. Here each rep gene is read from the reference
sequence's own GenBank record by product annotation, and the product string
is written into the output so the choice is auditable.

Replication initiator proteins are identified by product annotation rather
than by gene name, because these plasmid records carry no /gene qualifiers.
Where a contig annotates more than one candidate, the longest complete CDS is
taken (partial CDSs, marked by < or > in their location, are rejected): on
pI258 that selects the 945 bp "replication initiator protein A" over an 87 bp
partial "replication initiation protein".

    python3 analysis/derive_rep_coords.py
    python3 analysis/derive_rep_coords.py --check

Requires network access to NCBI. The committed assets/rep_gene_coords.tsv is
the artefact the analysis consumes.
"""
from __future__ import annotations

import argparse
import re
import sys
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_TSV = REPO / "assets/rep_gene_coords.tsv"

EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=nuccore&id={acc}&rettype=gbwithparts&retmode=text")

# Plasmid contigs that carry a panel AMR gene, per organism. NC_007790.1
# (pUSA01) is omitted: it carries no gene in the S. aureus panel, so a rep
# denominator on it would normalise nothing.
CONTIGS = {
    "saureus": ["NC_007791.1", "NC_007792.1", "NC_013319.1"],
}

REP_PRODUCT = re.compile(
    r"replication initiat|replication initiation factor|"
    r"\bRepA\b|\bRepB\b|\bRepE\b|^protein rep$", re.I)


def fetch_genbank(acc: str) -> str:
    # No contact details are sent: NCBI accepts anonymous E-utilities requests
    # at this volume, and the user's address is not ours to disclose.
    req = urllib.request.Request(
        EFETCH.format(acc=acc), headers={"User-Agent": "CNVRock-rep-coords/1.0"})
    with urllib.request.urlopen(req, timeout=120) as fh:
        return fh.read().decode()


def parse_cds(gb: str):
    """Yield (start, end, strand, product, partial) for every CDS."""
    for block in re.split(r"\n     (?=[a-zA-Z_]+\s{2,}\S)", gb):
        if not block.startswith("CDS"):
            continue
        loc = block.split("\n")[0][3:].strip()
        product = " ".join(re.findall(r'/product="([^"]*)"', block, re.S))
        product = re.sub(r"\s+", " ", product).strip()
        partial = "<" in loc or ">" in loc
        strand = "-" if loc.startswith("complement") else "+"
        nums = [int(n) for n in re.findall(r"\d+", loc)]
        if len(nums) < 2:
            continue
        # join(...) spans the origin; take the overall extent.
        yield min(nums), max(nums), strand, product, partial


def pick_rep(acc: str, gb: str) -> dict:
    cands = [c for c in parse_cds(gb) if REP_PRODUCT.search(c[3])]
    if not cands:
        raise RuntimeError(f"{acc}: no replication initiator CDS found")
    complete = [c for c in cands if not c[4]]
    if not complete:
        raise RuntimeError(
            f"{acc}: every replication initiator CDS is partial "
            f"({[c[3] for c in cands]}); a partial CDS would give a denominator "
            f"over the wrong span")
    start, end, strand, product, _ = max(complete, key=lambda c: c[1] - c[0])
    if len(complete) > 1:
        print(f"    {acc}: {len(complete)} complete candidates, took the "
              f"longest ({end - start + 1} bp)")
    return {"contig": acc, "start": start, "end": end, "strand": strand,
            "length": end - start + 1, "product": product}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", choices=sorted(CONTIGS), default=None)
    ap.add_argument("--check", action="store_true",
                    help="verify against the committed TSV, write nothing")
    args = ap.parse_args()

    rows = []
    for organism in ([args.organism] if args.organism else sorted(CONTIGS)):
        print(f"\n{organism}")
        for acc in CONTIGS[organism]:
            rec = pick_rep(acc, fetch_genbank(acc))
            rec["organism"] = organism
            rows.append(rec)
            print(f"  {acc:<14} {rec['start']:>7}-{rec['end']:<7} "
                  f"{rec['strand']}  {rec['length']:>4} bp   {rec['product']}")

    cols = ["organism", "contig", "start", "end", "strand", "length", "product"]
    text = "\t".join(cols) + "\n" + "\n".join(
        "\t".join(str(r[c]) for c in cols) for r in rows) + "\n"

    if args.check:
        if not OUT_TSV.exists():
            sys.exit(f"\n{OUT_TSV} does not exist")
        same = OUT_TSV.read_text() == text
        print("\nMATCHES the committed file" if same
              else "\nDIFFERS from the committed file")
        sys.exit(0 if same else 1)

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    OUT_TSV.write_text(text)
    print(f"\nwrote {OUT_TSV}  ({len(rows)} contigs)")


if __name__ == "__main__":
    main()
