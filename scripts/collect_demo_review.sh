#!/usr/bin/env bash
set -euo pipefail
DEMO=$(realpath -- "${1:?demo directory}")
OUT=$(realpath -m -- "${2:?new archive path}")
[[ ! -e "$OUT" && ! -e "$OUT.sha256" ]] || { echo 'Output already exists' >&2; exit 2; }
files=()
for p in qc/summary.json qc/report.html plan.json assembly/summary.json assembly/report.html assembly/assembler.log verification.log; do
    if [[ -f "$DEMO/$p" ]]; then files+=("$p"); fi
done
((${#files[@]})) || { echo 'No review files' >&2; exit 2; }
tar -czf "$OUT" -C "$DEMO" -- "${files[@]}"
(cd -- "$(dirname -- "$OUT")" && sha256sum -- "$(basename -- "$OUT")" > "$(basename -- "$OUT").sha256")
