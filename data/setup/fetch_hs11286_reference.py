#!/usr/bin/env python3
"""Download the K. pneumoniae HS11286 reference from NCBI.

`assets/HS11286.fasta` is gitignored (it is a 5.5 MB generated artefact), but
until now nothing in the repository could recreate it: both
`data/setup/get_plasmid_references.py` and `hpc/build_extended_reference.sh`
*require* it and fail if it is missing. A fresh clone therefore could not
rebuild `HS11286_extended.fasta`, which is the alignment reference for every
KpSC result in the paper. This script closes that gap.

The seven accessions and their order are fixed, because downstream code
treats NC_016845.1 as the chromosome and every later contig as plasmid, and
because `get_plasmid_references.py` extracts NC_016846.1 (pKPHS2, blaKPC-2)
from this file by position-independent name lookup but the extended
reference's contig order must stay reproducible.

Self-verifying: the assembled file must match the byte count, base count and
MD5 of the reference the published results were produced against, or the
script refuses to write it. If NCBI ever reissues one of these records the
MD5 will change, and that should be a loud failure rather than a silent
substitution of the paper's reference genome.

    python3 data/setup/fetch_hs11286_reference.py
    python3 data/setup/fetch_hs11286_reference.py --check   # verify only

No API key or login is required. NCBI asks automated clients to identify
themselves; set NCBI_EMAIL if you want to supply a contact address, otherwise
only a generic tool name is sent.
"""
from __future__ import annotations

import argparse
import hashlib
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]   # data/setup/ -> repo root
OUT = REPO / "assets" / "HS11286.fasta"

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# Order is load-bearing: chromosome first, then plasmids pKPHS1-6 exactly as
# the published reference carries them.
ACCESSIONS = [
    ("NC_016845.1", "chromosome"),
    ("NC_016838.1", "plasmid pKPHS1"),
    ("NC_016846.1", "plasmid pKPHS2"),   # carries blaKPC-2
    ("NC_016839.1", "plasmid pKPHS3"),
    ("NC_016840.1", "plasmid pKPHS4"),
    ("NC_016847.1", "plasmid pKPHS5"),
    ("NC_016841.1", "plasmid pKPHS6"),
]

# Fingerprint of the reference the published results were produced against.
EXPECT_MD5 = "9f1efc7218b76dbe0d128337d7726ee4"
EXPECT_BYTES = 5_754_012
EXPECT_BASES = 5_682_322
LINE_WIDTH = 80


def fingerprint(path: Path) -> tuple[str, int, int]:
    data = path.read_bytes()
    bases = sum(len(l) for l in data.decode().splitlines()
                if not l.startswith(">"))
    return hashlib.md5(data).hexdigest(), len(data), bases


def report(path: Path) -> bool:
    md5, nbytes, bases = fingerprint(path)
    ok = (md5 == EXPECT_MD5 and nbytes == EXPECT_BYTES
          and bases == EXPECT_BASES)
    print(f"  md5   {md5} {'==' if md5 == EXPECT_MD5 else '!='} expected")
    print(f"  bytes {nbytes:,} {'==' if nbytes == EXPECT_BYTES else '!='} "
          f"{EXPECT_BYTES:,}")
    print(f"  bases {bases:,} {'==' if bases == EXPECT_BASES else '!='} "
          f"{EXPECT_BASES:,}")
    return ok


def fetch(accession: str) -> str:
    params = {"db": "nuccore", "id": accession,
              "rettype": "fasta", "retmode": "text",
              "tool": "CNVRock-hs11286-fetch"}
    email = os.environ.get("NCBI_EMAIL", "").strip()
    if email:
        params["email"] = email
    url = f"{EFETCH}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(
        url, headers={"User-Agent": "CNVRock-hs11286-fetch/1.0"})
    last = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=120) as fh:
                text = fh.read().decode()
            if not text.startswith(">"):
                raise ValueError(f"not FASTA: {text[:120]!r}")
            return text
        except (urllib.error.URLError, ValueError, TimeoutError) as exc:
            last = exc
            time.sleep(2 ** attempt)
    raise SystemExit(f"could not fetch {accession}: {last}")


def rewrap(record: str) -> str:
    """Normalise to the 80-column layout the published reference uses."""
    lines = record.strip().split("\n")
    header, seq = lines[0], "".join(lines[1:]).upper()
    body = "\n".join(seq[i:i + LINE_WIDTH]
                     for i in range(0, len(seq), LINE_WIDTH))
    return f"{header}\n{body}\n"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true",
                    help="verify the existing file without downloading")
    ap.add_argument("--force", action="store_true",
                    help="write even if the fingerprint does not match")
    args = ap.parse_args()

    if args.check:
        if not OUT.exists():
            raise SystemExit(f"{OUT} does not exist; run without --check")
        print(f"Verifying {OUT}")
        raise SystemExit(0 if report(OUT) else 1)

    if OUT.exists():
        print(f"{OUT} already exists; verifying")
        if report(OUT):
            print("\nAlready correct, nothing to do.")
            return
        print("\nFingerprint does not match; re-downloading.")

    print(f"Fetching {len(ACCESSIONS)} records from NCBI")
    parts = []
    for acc, label in ACCESSIONS:
        rec = rewrap(fetch(acc))
        nb = sum(len(l) for l in rec.splitlines() if not l.startswith(">"))
        print(f"  {acc}  {label:16s} {nb:>9,} bp")
        parts.append(rec)
        time.sleep(0.4)          # stay inside NCBI's unauthenticated rate

    tmp = OUT.with_suffix(".fasta.tmp")
    tmp.write_text("".join(parts))
    print(f"\nVerifying assembled {tmp.name}")
    ok = report(tmp)
    if not ok and not args.force:
        tmp.unlink()
        raise SystemExit(
            "\nFingerprint does not match the reference the published results\n"
            "were produced against. Refusing to write: aligning against a\n"
            "different reference would silently change every KpSC result.\n"
            "Pass --force only if you intend to change the reference.")
    tmp.replace(OUT)
    print(f"\nWrote {OUT}" + ("" if ok else "  (FORCED, fingerprint differs)"))
    print("Next: python3 data/setup/get_plasmid_references.py")


if __name__ == "__main__":
    main()
