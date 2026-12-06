#!/bin/bash
#SBATCH --job-name=saureus_ref
#SBATCH --output=/home/lshlt19/CNVRock/logs/saureus_ref_%j.out
#SBATCH --error=/home/lshlt19/CNVRock/logs/saureus_ref_%j.err
#SBATCH --time=01:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4
#SBATCH --partition=normal

# Build the S. aureus extended reference, index it, and emit the 1 kb
# interval list.
#
# The extended FASTA is the USA300 FPR3757 chromosome concatenated with its
# three native plasmids and pI258. It is NOT tracked in git, because it is a
# byte-for-byte concatenation of five FASTAs that are: regenerating it here
# keeps the repository free of 2.9 MB of duplicated sequence while leaving the
# run reproducible from a fresh clone.
#
# The interval list is generated FROM the sequence dictionary rather than
# from the FASTA directly, so the @SQ records (name, length, M5) are the ones
# GATK will itself compute. Hand-rolling the header risks an M5 mismatch that
# only surfaces once CollectReadCounts runs, i.e. after the whole array has
# already spent its download time.
#
# Usage:
#   sbatch hpc/build_saureus_reference.sh

set -euo pipefail

REPO_DIR="/home/lshlt19/CNVRock"
ENV_BIN="/home/lshlt19/miniconda3/envs/cnvrock/bin"
export PATH="$ENV_BIN:/home/lshlt19/miniconda3/bin:$PATH"

module load bwa/0.718 samtools/1.20 gatk/4.6.0.0 java/20.0.1

REF_DIR="$REPO_DIR/assets/saureus_ref"
REF="$REF_DIR/USA300_extended.fasta"
DICT="${REF%.fasta}.dict"
INTERVALS="$REF_DIR/USA300_extended_1kb.interval_list"

# Component contigs, in the order the extended reference expects them. The
# chromosome must come first: downstream code takes NC_007793.1 as the
# chromosomal track and treats every later contig as plasmid.
COMPONENTS=(
    "USA300_FPR3757_chromosome.fasta"   # NC_007793.1  chromosome
    "NC_007790.1.fasta"                 # pUSA01
    "NC_007791.1.fasta"                 # pUSA02  (tetK)
    "NC_007792.1.fasta"                 # pUSA03  (mupA, ermC)
    "NC_013319.1.fasta"                 # pI258   (blaZ, blaR1, blaI, ermB)
)

echo "== extended reference =="
if [[ -f "$REF" ]]; then
    echo "  present, reusing: $REF"
else
    for c in "${COMPONENTS[@]}"; do
        [[ -f "$REF_DIR/$c" ]] || { echo "missing component: $REF_DIR/$c" >&2; exit 1; }
    done
    # Write to a temporary file first, so an interrupted run cannot leave a
    # truncated FASTA behind that a later run would happily reuse.
    tmp="$(mktemp "$REF_DIR/.USA300_extended.XXXXXX")"
    for c in "${COMPONENTS[@]}"; do cat "$REF_DIR/$c" >> "$tmp"; done
    mv "$tmp" "$REF"
    echo "  built from ${#COMPONENTS[@]} contigs: $REF"
fi
grep -c "^>" "$REF" | xargs -I{} echo "  {} sequences"

echo "== bwa index =="
bwa index "$REF"

echo "== samtools faidx =="
samtools faidx "$REF"

echo "== sequence dictionary =="
rm -f "$DICT"
gatk CreateSequenceDictionary -R "$REF" -O "$DICT"

echo "== 1 kb interval list =="
python3 - "$DICT" "$INTERVALS" <<'PY'
import sys
dict_path, out_path = sys.argv[1], sys.argv[2]
BIN = 1000
header, contigs = [], []
with open(dict_path) as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith("@HD"):
            header.append("@HD\tVN:1.6\tSO:unsorted")
        elif line.startswith("@SQ"):
            header.append(line)
            f = dict(p.split(":", 1) for p in line.split("\t")[1:] if ":" in p)
            contigs.append((f["SN"], int(f["LN"])))
if not any(h.startswith("@HD") for h in header):
    header.insert(0, "@HD\tVN:1.6\tSO:unsorted")

n = 0
with open(out_path, "w") as out:
    for h in header:
        out.write(h + "\n")
    for name, length in contigs:
        for start in range(1, length + 1, BIN):
            end = min(start + BIN - 1, length)
            out.write(f"{name}\t{start}\t{end}\t+\t.\n")
            n += 1
print(f"  {len(contigs)} contigs, {n} intervals -> {out_path}")
PY

echo "== done =="
ls -la "$REF".* "$DICT" "$INTERVALS"
