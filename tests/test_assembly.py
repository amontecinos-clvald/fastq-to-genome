import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import assembly as a

class AssemblyTests(unittest.TestCase):
    def setUp(self):
        self.t=tempfile.TemporaryDirectory(); self.addCleanup(self.t.cleanup); self.p=Path(self.t.name)
    def file(self,name,text):
        p=self.p/name; p.write_text(text); return p
    def fq(self,name='x',mate=1,filename='r.fq'):
        return self.file(filename,f'@{name}/{mate}\nACGT\n+\nIIII\n')
    def test_metrics(self):
        m=a.metrics(self.file('x.fa','>a\nACGTNN\n>b\nGGCC\n>c\nAT\n'),20)
        self.assertEqual((m['total_bp'],m['N50'],m['L50'],m['N90'],m['L90'],m['NG50']),(12,6,1,2,3,4))
        self.assertEqual(m['GC_pct_of_ACGT'],60)
    def test_ng50_unreachable(self):
        self.assertIsNone(a.metrics(self.file('x.fa','>a\nAA\n'),100)['NG50'])
    def test_no_acgt(self):
        self.assertIsNone(a.metrics(self.file('x.fa','>a\nNN\n'))['GC_pct_of_ACGT'])
    def test_ambiguity(self):
        self.assertEqual(a.metrics(self.file('x.fa','>a\nARY\n'))['ambiguous_non_N_bp'],2)
    def test_duplicate(self):
        with self.assertRaises(ValueError): a.metrics(self.file('x.fa','>a\nA\n>a desc\nC\n'))
    def test_empty(self):
        with self.assertRaises(ValueError): a.metrics(self.file('x.fa',''))
    def test_empty_last(self):
        with self.assertRaises(ValueError): a.metrics(self.file('x.fa','>a\nA\n>b\n'))
    def test_invalid_dna(self):
        with self.assertRaises(ValueError): a.metrics(self.file('x.fa','>a\nAX\n'))
    def test_paired(self):
        self.assertEqual(a.read_stats(self.fq(),self.fq(mate=2,filename='r2.fq'))['bases'],8)
    def test_bad_id(self):
        with self.assertRaises(ValueError): a.read_stats(self.fq(),self.fq(name='y',mate=2,filename='r2.fq'))
    def test_bad_mate(self):
        with self.assertRaises(ValueError): a.read_stats(self.fq(),self.fq(filename='r2.fq'))
    def test_truncated_fastq(self):
        with self.assertRaises(ValueError): a.read_stats(self.file('r.fq','@x\nACGT\n+\n'))
    def test_unequal_pairs(self):
        with self.assertRaises(ValueError): a.read_stats(self.fq(),self.file('r2.fq',''))
    def test_gzip(self):
        p=self.p/'r.fq.gz'; p.write_bytes(gzip.compress(b'@a\nAC\n+\nII\n'))
        self.assertEqual(a.read_stats(p)['bases'],2)
    def test_corrupt_gzip(self):
        p=self.p/'r.fq.gz'; p.write_bytes(gzip.compress(b'@a\nAC\n+\nII\n')[:-8])
        with self.assertRaises(EOFError): a.read_stats(p)
    def args(self,mode='illumina'):
        from argparse import Namespace
        return Namespace(mode=mode,r1=self.fq() if mode=='illumina' else None,r2=self.fq(mate=2,filename='r2.fq') if mode=='illumina' else None,reads=self.fq() if mode!='illumina' else None,out=self.p/'out',threads=2,memory_gb=4,expected_size=100,plan=False)
    def test_spades_cmd(self):
        x=self.args(); cmd=a.build_command(x,'spades.py',x.out/'assembler'); self.assertIn('--isolate',cmd); self.assertNotIn('--trusted-contigs',cmd)
    def test_flye_cmd(self):
        x=self.args('nano-hq'); cmd=a.build_command(x,'flye',x.out/'assembler'); self.assertIn('--nano-hq',cmd); self.assertNotIn('-m',cmd)
    def test_output_exists(self):
        x=self.args(); x.out.mkdir(); self.assertRaises(ValueError,a.validate_args,x)
    def test_same_file(self):
        x=self.args(); x.r2=x.r1; self.assertRaises(ValueError,a.validate_args,x)
    def test_no_dependency(self):
        with patch('assembly.shutil.which',return_value=None): self.assertRaises(ValueError,a.run,self.args())
    def test_mock_success(self):
        x=self.args()
        def fake(cmd,**kw):
            if '--version' in cmd: return subprocess.CompletedProcess(cmd,0,'fake 1','')
            work=Path(cmd[-1]); work.mkdir(); (work/'contigs.fasta').write_text('>a\nACGT\n'); return subprocess.CompletedProcess(cmd,0)
        with patch('assembly.shutil.which',return_value='/fake/spades.py'),patch('assembly.subprocess.run',side_effect=fake): self.assertEqual(a.run(x),0)
        self.assertEqual(json.loads((x.out/'summary.json').read_text())['metrics']['total_bp'],4)
    def test_mock_failure(self):
        x=self.args()
        with patch('assembly.shutil.which',return_value='/fake/spades.py'),patch('assembly.subprocess.run',side_effect=subprocess.CalledProcessError(1,['fake'])): self.assertEqual(a.run(x),2)
        self.assertEqual(json.loads((x.out/'summary.json').read_text())['status'],'FAIL')
    def test_qc_cli(self):
        self.assertEqual(a.main(['qc','--fasta',str(self.file('x.fa','>a\nAA\n')),'--out',str(self.p/'out')]),0)
        self.assertTrue((self.p/'out'/'report.html').is_file())

if __name__=='__main__': unittest.main()
