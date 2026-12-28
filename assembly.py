#!/usr/bin/env python3
"""Reference-free assembly orchestration and descriptive assembly QC."""
import argparse
import gzip
import hashlib
import html
import itertools
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

VERSION = '0.1.0'
DNA = re.compile(r'[ACGTRYSWKMBDHVN]+', re.I)


def open_text(path):
    path = Path(path)
    return gzip.open(path, 'rt', encoding='ascii') if path.name.endswith('.gz') else path.open(encoding='ascii')


def sha256(path):
    with open(path, 'rb') as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
        return h.hexdigest()


def reads(path):
    with open_text(path) as f:
        while True:
            h = f.readline()
            if not h:
                break
            s, p, q = (f.readline().rstrip('\r\n') for _ in range(3))
            if not h.startswith('@') or not h[1:].strip() or not p.startswith('+') or not DNA.fullmatch(s) or len(s) != len(q) or any(not 33 <= ord(c) <= 126 for c in q):
                raise ValueError(f'{path}: malformed four-line FASTQ record')
            tokens = h[1:].split()
            name = tokens[0]
            mate = name[-1] if name.endswith(('/1','/2')) else None
            if mate:
                name = name[:-2]
            if len(tokens) > 1 and re.match(r'^[12]:', tokens[1]):
                if mate and mate != tokens[1][0]:
                    raise ValueError(f'{path}: conflicting mate labels')
                mate = tokens[1][0]
            if not name:
                raise ValueError(f'{path}: empty read identifier')
            yield name, mate, len(s)


def read_stats(r1, r2=None):
    count = bases = 0
    if r2 is not None:
        for a, b in itertools.zip_longest(reads(r1), reads(r2)):
            if a is None or b is None:
                raise ValueError('FASTQ mates have different record counts')
            if a[0] != b[0] or a[1] not in (None, '1') or b[1] not in (None, '2'):
                raise ValueError('FASTQ mate IDs/order do not agree')
            count += 2
            bases += a[2] + b[2]
    else:
        for _, _, n in reads(r1):
            count += 1
            bases += n
    if not count:
        raise ValueError('No FASTQ reads')
    return {'reads': count, 'bases': bases, 'mean_read_length': bases/count}


def fasta_lengths(path):
    seen = set()
    length = gc = n_bases = acgt = 0
    records = []
    name = None
    with open_text(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    if not length:
                        raise ValueError('Empty FASTA sequence')
                    records.append(length)
                name = line[1:].split()[0] if line[1:].strip() else ''
                if not name or name in seen:
                    raise ValueError('Empty or duplicate FASTA identifier')
                seen.add(name)
                length = 0
            else:
                if name is None or not DNA.fullmatch(line):
                    raise ValueError('Invalid FASTA nucleotide sequence')
                seq = line.upper()
                length += len(seq)
                gc += seq.count('G') + seq.count('C')
                acgt += sum(seq.count(c) for c in 'ACGT')
                n_bases += seq.count('N')
    if name is None or not length:
        raise ValueError('Empty FASTA or last sequence')
    records.append(length)
    return records, gc, acgt, n_bases


def nx(lengths, target):
    acc = 0
    for i, length in enumerate(sorted(lengths, reverse=True), 1):
        acc += length
        if acc >= target:
            return length, i
    return None, None


def metrics(path, expected_size=None):
    lengths, gc, acgt, n_bases = fasta_lengths(path)
    total = sum(lengths)
    n50, l50 = nx(lengths, total/2)
    n90, l90 = nx(lengths, total*.9)
    result = {'sequences': len(lengths), 'total_bp': total, 'largest_bp': max(lengths), 'N50': n50, 'L50': l50, 'N90': n90, 'L90': l90, 'GC_pct_of_ACGT': 100*gc/acgt if acgt else None, 'N_pct': 100*n_bases/total, 'ambiguous_non_N_bp': total-acgt-n_bases, 'sequences_ge_1000bp': sum(n >= 1000 for n in lengths)}
    if expected_size:
        result['NG50'], result['LG50'] = nx(lengths, expected_size/2)
        result['assembly_to_expected_size_ratio'] = total/expected_size
    return result


def build_command(a, executable, work):
    if a.mode == 'illumina':
        return [executable, '--isolate', '-1', str(a.r1), '-2', str(a.r2), '-t', str(a.threads), '-m', str(a.memory_gb), '-o', str(work)]
    return [executable, '--'+a.mode, str(a.reads), '--threads', str(a.threads), '--out-dir', str(work)] + (['--genome-size', str(a.expected_size)] if a.expected_size else [])


def validate_args(a):
    if a.threads < 1 or a.memory_gb < 1 or (a.expected_size is not None and a.expected_size < 1):
        raise ValueError('Resource and genome size values must be positive')
    if a.mode == 'illumina':
        if a.r1 is None or a.r2 is None or a.reads is not None:
            raise ValueError('Illumina requires --r1 and --r2 only')
        if a.r1.samefile(a.r2):
            raise ValueError('R1 and R2 must differ')
        paths = [a.r1, a.r2]
    else:
        if a.reads is None or a.r1 is not None or a.r2 is not None:
            raise ValueError('Long-read modes require --reads only')
        paths = [a.reads]
    for p in paths:
        if not p.is_file():
            raise ValueError(f'Input is not a regular file: {p}')
    if a.out.exists() or a.out.is_symlink():
        raise ValueError('Output already exists; choose a new directory')
    return paths


def write_report(out, data):
    (out/'summary.json').write_text(json.dumps(data, indent=2)+'\n')
    rows = ''.join(f'<tr><th>{html.escape(str(k))}</th><td>{html.escape(str(v))}</td></tr>' for k,v in data.get('metrics', {}).items())
    text = f'<!doctype html><html lang="en"><meta charset="utf-8"><title>Assembly report</title><style>body{{font:16px system-ui;max-width:900px;margin:40px auto;padding:0 16px;color:#24343d}}table{{border-collapse:collapse;width:100%}}th,td{{text-align:left;border-bottom:1px solid #ddd;padding:10px}}h1{{color:#174f5a}}</style><h1>Genome assembly | {html.escape(data["status"])}</h1><p>{html.escape(data.get("mode", "FASTA-only"))}</p><p>Descriptive continuity metrics, not evidence of completeness or correctness.</p><table>{rows}</table><p>{html.escape(data.get("error", ""))}</p></html>'
    (out/'report.html').write_text(text)


def run(a):
    paths = validate_args(a)
    stats = read_stats(*paths)
    tool = (shutil.which('spades.py') or shutil.which('spades')) if a.mode == 'illumina' else shutil.which('flye')
    executable = tool or ('spades.py' if a.mode == 'illumina' else 'flye')
    cmd = build_command(a, executable, a.out/'assembler')
    data = {'version': VERSION, 'status': 'PLAN' if a.plan else 'RUNNING', 'mode': a.mode, 'command': cmd, 'read_stats': stats, 'inputs': [{'path': str(p), 'sha256': sha256(p)} for p in paths], 'threads': a.threads, 'memory_gb_spades_only': a.memory_gb if a.mode == 'illumina' else None, 'expected_size': a.expected_size}
    if a.plan:
        print(json.dumps(data, indent=2))
        return 0
    if not tool:
        raise ValueError(f'Missing executable: {executable}')
    a.out.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    try:
        v = subprocess.run([tool, '--version'], capture_output=True, text=True, check=True)
        data['assembler_version'] = (v.stdout+v.stderr).strip()
        with (a.out/'assembler.log').open('w') as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
        source = a.out/'assembler'/('contigs.fasta' if a.mode == 'illumina' else 'assembly.fasta')
        data['metrics'] = metrics(source, a.expected_size)
        shutil.copyfile(source, a.out/'assembly.fasta')
        data['assembly_sha256'] = sha256(a.out/'assembly.fasta')
        data['status'] = 'PASS'
    except (OSError, ValueError, subprocess.SubprocessError) as e:
        data['status'], data['error'] = 'FAIL', str(e)
    data['elapsed_seconds'] = round(time.monotonic()-started, 3)
    write_report(a.out, data)
    print(f'{data["status"]}: {a.out}')
    return 0 if data['status'] == 'PASS' else 2


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version', action='version', version=VERSION)
    sp = p.add_subparsers(dest='action', required=True)
    q = sp.add_parser('qc', help='Compute descriptive metrics for an existing assembly')
    q.add_argument('--fasta', required=True, type=Path)
    q.add_argument('--expected-size', type=int)
    q.add_argument('--out', required=True, type=Path)
    r = sp.add_parser('assemble', help='Run SPAdes or Flye')
    r.add_argument('--mode', choices=['illumina','nano-hq','pacbio-hifi','pacbio-raw','nano-raw'], required=True)
    for name in ['r1','r2','reads','out']:
        r.add_argument('--'+name, type=Path, required=name=='out')
    r.add_argument('--threads', type=int, default=4)
    r.add_argument('--memory-gb', type=int, default=8, help='SPAdes only; not an OS memory limit')
    r.add_argument('--expected-size', type=int, help='Expected size in bp; optional')
    r.add_argument('--plan', action='store_true', help='Validate reads and print commands without executing')
    a = p.parse_args(argv)
    try:
        a.out = a.out.absolute()
        if a.action == 'qc':
            if a.expected_size is not None and a.expected_size < 1:
                raise ValueError('Expected size must be positive')
            m = metrics(a.fasta, a.expected_size)
            a.out.mkdir(parents=True, exist_ok=False)
            write_report(a.out, {'version': VERSION, 'status':'PASS', 'metrics':m, 'input_sha256': sha256(a.fasta)})
            print(f'PASS: {a.out}')
            return 0
        return run(a)
    except (ValueError, OSError, EOFError) as e:
        print(f'FAIL: {e}', file=sys.stderr)
        return 2

if __name__ == '__main__':
    sys.exit(main())
