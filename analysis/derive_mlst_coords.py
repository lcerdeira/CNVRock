#!/usr/bin/env python3
"""Derive MLST locus coordinates from reference genomes, by exact allele match.

WHY THIS EXISTS
---------------
The MLST-locus denominator is the baseline a reviewer proposed as an
alternative to the Conv-VAE, so every comparison against it rests on the
coordinates being right. Twice now they have not been. Coordinates were
hand-transcribed from annotation lookups into two separate analysis scripts,
and in both cases some were wrong by megabases:

  analysis/vae_ablation.py                 mdh off by 2.0 Mb; tonB omitted
  analysis/mlst_normalisation_comparison.py  arcC off by 2.7 Mb; yqiL by 137 kb

A wrong coordinate does not fail loudly. It silently substitutes an arbitrary
chromosomal bin at ~1x coverage, which still looks like a plausible
housekeeping denominator, so the comparison runs to completion and reports a
number that is simply not the quantity it claims to measure.

This script removes the hand-transcription step. It downloads the full allele
set for each locus from the scheme's own database, searches the reference
chromosome for an EXACT match to any known allele (forward and reverse
complement), and writes the result to assets/mlst_loci.tsv. Analysis scripts
read that file; nobody retypes a coordinate.

WHY EXACT MATCHING IS THE RIGHT TEST
------------------------------------
A reference genome's own MLST alleles are by definition members of the scheme's
allele set, so each locus must match some allele exactly. A locus that does not
match signals a real problem -- wrong scheme, wrong assembly, wrong contig --
rather than something to rescue with approximate alignment. Failing loudly is
the point.

The recovered allele numbers are an independent check, because they must
reconstitute the reference strain's known sequence type:

  K. pneumoniae HS11286      3-3-1-1-1-1-4   = ST11    (gapA-infB-mdh-pgi-phoE-rpoB-tonB)
  E. coli EC958              53-40-47-13-36-28-29 = ST131 (adk-fumC-gyrB-icd-mdh-purA-recA)
  S. aureus USA300 FPR3757   3-3-1-1-4-4-3   = ST8     (arcC-aroE-glpF-gmk-pta-tpi-yqiL)

If the profile this script recovers is not the strain's accepted ST, the
coordinates are wrong and the output must not be used.

USAGE
-----
    python3 analysis/derive_mlst_coords.py                 # all organisms
    python3 analysis/derive_mlst_coords.py --organism ecoli
    python3 analysis/derive_mlst_coords.py --check         # verify, write nothing

Requires network access to the scheme databases. Re-running is only necessary
if a reference genome changes; the committed assets/mlst_loci.tsv is the
artefact the analyses consume.
"""
from __future__ import annotations

import argparse
import sys
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT_TSV = REPO / "assets/mlst_loci.tsv"

# Scheme databases. Klebsiella MLST is hosted by the Institut Pasteur, not
# PubMLST -- requesting pubmlst_klebsiella_seqdef from PubMLST returns 404.
PUBMLST = "https://rest.pubmlst.org/db"
PASTEUR = "https://bigsdb.pasteur.fr/api/db"

ORGANISMS = {
    "kpsc": {
        "label":   "Klebsiella pneumoniae HS11286",
        "api":     PASTEUR,
        "db":      "pubmlst_klebsiella_seqdef",
        "loci":    ["gapA", "infB", "mdh", "pgi", "phoE", "rpoB", "tonB"],
        "contig":  "NC_016845.1",
        "fasta":   "assets/HS11286.fasta",
        "expect_st": ("ST11", "3-3-1-1-1-1-4"),
    },
    "ecoli": {
        "label":   "Escherichia coli EC958",
        "api":     PUBMLST,
        "db":      "pubmlst_escherichia_seqdef",
        "loci":    ["adk", "fumC", "gyrB", "icd", "mdh", "purA", "recA"],
        "contig":  "HG941718.1",
        "fasta":   "assets/ecoli_ref/EC958_chromosome.fasta",
        "expect_st": ("ST131", "53-40-47-13-36-28-29"),
    },
    "saureus": {
        "label":   "Staphylococcus aureus USA300 FPR3757",
        "api":     PUBMLST,
        "db":      "pubmlst_saureus_seqdef",
        "loci":    ["arcC", "aroE", "glpF", "gmk", "pta", "tpi", "yqiL"],
        "contig":  "NC_007793.1",
        "fasta":   "assets/saureus_ref/USA300_FPR3757_chromosome.fasta",
        "expect_st": ("ST8", "3-3-1-1-4-4-3"),
    },
}

COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def fetch_alleles(api: str, db: str, locus: str) -> list[tuple[str, str]]:
    url = f"{api}/{db}/loci/{locus}/alleles_fasta"
    with urllib.request.urlopen(url, timeout=120) as fh:
        text = fh.read().decode()
    if text.lstrip().startswith("{"):
        raise RuntimeError(f"{locus}: database returned an error, not FASTA: "
                           f"{text[:160]}")
    recs, name, seq = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(seq).upper()))
            name, seq = line[1:].strip(), []
        else:
            seq.append(line.strip())
    if name is not None:
        recs.append((name, "".join(seq).upper()))
    return recs


def read_contig(fasta: Path, contig: str) -> str:
    """Return one named contig's sequence from a (possibly multi-record) FASTA."""
    seq, keep, found = [], False, False
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                # Match the accession as a whole token, so NC_007790.1 cannot
                # be satisfied by a header mentioning NC_007790.11.
                tokens = line[1:].replace(",", " ").split()
                keep = contig in tokens
                found = found or keep
                continue
            if keep:
                seq.append(line.strip())
    if not found:
        raise RuntimeError(f"{fasta.name}: no record for contig {contig}")
    return "".join(seq).upper()


def locate(organism: str, spec: dict) -> list[dict]:
    fasta = REPO / spec["fasta"]
    if not fasta.exists():
        raise RuntimeError(f"missing reference FASTA: {fasta}")
    chrom = read_contig(fasta, spec["contig"])
    print(f"\n{spec['label']}  ({spec['contig']}, {len(chrom):,} bp)")

    rows, profile = [], []
    for locus in spec["loci"]:
        alleles = fetch_alleles(spec["api"], spec["db"], locus)
        hit = None
        for aname, aseq in alleles:
            if not aseq:
                continue
            pos = chrom.find(aseq)
            if pos >= 0:
                hit = (aname, pos + 1, pos + len(aseq), "+")
                break
            pos = chrom.find(revcomp(aseq))
            if pos >= 0:
                hit = (aname, pos + 1, pos + len(aseq), "-")
                break
        if hit is None:
            raise RuntimeError(
                f"{organism}/{locus}: no exact match among {len(alleles)} "
                f"alleles. Do not fall back to an approximate position -- "
                f"check the scheme and the reference contig.")
        aname, start, end, strand = hit
        # Allele names are "<locus>_<number>"; keep just the number for the
        # profile check, since that is what an ST is defined over.
        number = aname.rsplit("_", 1)[-1]
        profile.append(number)
        rows.append({"organism": organism, "locus": locus,
                     "contig": spec["contig"], "start": start, "end": end,
                     "strand": strand, "allele": number,
                     "length": end - start + 1})
        print(f"  {locus:<6} {start:>9,}-{end:<9,} {strand}  "
              f"allele {number:<4} ({end - start + 1} bp)")

    got = "-".join(profile)
    want_st, want_profile = spec["expect_st"]
    if got == want_profile:
        print(f"  profile {got} = {want_st}  [matches the reference strain]")
    else:
        raise RuntimeError(
            f"{organism}: recovered profile {got} but {spec['label']} is "
            f"{want_st} ({want_profile}). The coordinates are not "
            f"trustworthy -- refusing to write them.")
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", choices=sorted(ORGANISMS),
                    help="only this organism (default: all)")
    ap.add_argument("--check", action="store_true",
                    help="verify against the committed TSV, write nothing")
    args = ap.parse_args()

    targets = [args.organism] if args.organism else sorted(ORGANISMS)
    rows = []
    for name in targets:
        rows.extend(locate(name, ORGANISMS[name]))

    cols = ["organism", "locus", "contig", "start", "end", "strand",
            "allele", "length"]
    body = "\n".join("\t".join(str(r[c]) for c in cols) for r in rows)
    text = "\t".join(cols) + "\n" + body + "\n"

    if args.check:
        if not OUT_TSV.exists():
            sys.exit(f"\n{OUT_TSV} does not exist")
        current = OUT_TSV.read_text()
        if args.organism:
            print("\n--check with --organism compares only the lines for that "
                  "organism")
            cur = [l for l in current.splitlines()
                   if l.startswith(f"{args.organism}\t")]
            new = [l for l in text.splitlines()
                   if l.startswith(f"{args.organism}\t")]
            ok = cur == new
        else:
            ok = current == text
        print("\nMATCHES the committed file" if ok
              else "\nDIFFERS from the committed file -- re-run without --check")
        sys.exit(0 if ok else 1)

    if args.organism and OUT_TSV.exists():
        # Preserve the other organisms' rows rather than truncating the file.
        kept = [l for l in OUT_TSV.read_text().splitlines()[1:]
                if l and not l.startswith(f"{args.organism}\t")]
        body_lines = sorted(kept + body.splitlines())
        text = "\t".join(cols) + "\n" + "\n".join(body_lines) + "\n"

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    OUT_TSV.write_text(text)
    print(f"\nwrote {OUT_TSV}  ({len(rows)} loci)")


if __name__ == "__main__":
    main()
