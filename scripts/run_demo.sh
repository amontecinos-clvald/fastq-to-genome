#!/usr/bin/env bash
set -euo pipefail
HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
DEST=${1:?Usage: run_demo.sh NEW_OUTPUT_DIR [--qc-only]}
mkdir -- "$DEST"
python3 "$HERE/scripts/make_demo.py" "$DEST/input"
bash "$HERE/scripts/fastq-to-genome" qc --fasta "$DEST/input/truth.fasta" --expected-size 40000 --out "$DEST/qc"
bash "$HERE/scripts/fastq-to-genome" assemble --mode illumina --r1 "$DEST/input/R1.fastq" --r2 "$DEST/input/R2.fastq" --expected-size 40000 --threads 2 --memory-gb 4 --out "$DEST/assembly" --plan > "$DEST/plan.json"
if [[ ${2:-} == --qc-only ]]; then exit 0; fi
bash "$HERE/scripts/fastq-to-genome" assemble --mode illumina --r1 "$DEST/input/R1.fastq" --r2 "$DEST/input/R2.fastq" --expected-size 40000 --threads 2 --memory-gb 4 --out "$DEST/assembly"
python3 "$HERE/scripts/verify_demo.py" "$DEST/input/truth.fasta" "$DEST/assembly/assembly.fasta" | tee "$DEST/verification.log"
