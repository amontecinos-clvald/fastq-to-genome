#!/usr/bin/env python3
"""Check exact contig matches and union coverage of the synthetic truth only."""
import sys
from pathlib import Path

def seqs(p):
    return [''.join(x.splitlines()[1:]).upper() for x in Path(p).read_text().split('>')[1:]]
truth, = seqs(sys.argv[1]); contigs=seqs(sys.argv[2]); covered=bytearray(len(truth)); unmatched=0
for seq in contigs:
    pos=truth.find(seq)
    if pos<0:
        pos=truth.find(seq.translate(str.maketrans('ACGT','TGCA'))[::-1])
    if pos<0: unmatched+=len(seq)
    else: covered[pos:pos+len(seq)]=b'\x01'*len(seq)
fraction=sum(covered)/len(truth)
print(f'Synthetic truth coverage: {fraction:.4f}; unmatched bp: {unmatched}')
if fraction<0.90 or unmatched>0: sys.exit('DEMO FAIL')
print('DEMO PASS')
