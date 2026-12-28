#!/usr/bin/env python3
import random, sys
from pathlib import Path
p=Path(sys.argv[1]); p.mkdir(parents=True, exist_ok=False)
r=random.Random(4204)
s=''.join(r.choices('ACGT', k=40000))
(p/'truth.fasta').write_text('>toy_linear\n'+'\n'.join(s[i:i+80] for i in range(0,len(s),80))+'\n')
rc=lambda x:x.translate(str.maketrans('ACGT','TGCA'))[::-1]
with (p/'R1.fastq').open('w') as a, (p/'R2.fastq').open('w') as b:
    for i,start in enumerate(range(0,len(s)-350+1,5)):
        for f,m,read in [(a,1,s[start:start+150]),(b,2,rc(s[start+200:start+350]))]:
            f.write(f'@toy{i}/{m}\n{read}\n+\n'+ 'I'*len(read)+'\n')
