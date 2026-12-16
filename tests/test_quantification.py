import csv
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'gty'))
from v3_helpers import pooled_tpm
from gty.activity import transcription_ratio,read_matrix

class QuantificationTests(unittest.TestCase):
    def write(self,p,rows):
        p.write_text('Name\tLength\tEffectiveLength\tTPM\tNumReads\n'+''.join('\t'.join(map(str,row))+'\n' for row in rows))
    def test_component_effective_lengths_and_zero_component(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)
            self.write(p/'pe',[('a',100,50,0,10),('b',200,100,0,20)])
            self.write(p/'u1',[('a',100,100,0,10),('b',200,200,0,0)])
            self.write(p/'u2',[('a',100,0,0,0),('b',200,0,0,0)])
            pooled_tpm(p/'out',p/'pe',p/'u1',p/'u2')
            with (p/'out').open() as h: rows={r['Name']:r for r in csv.DictReader(h,delimiter='\t')}
            self.assertAlmostEqual(float(rows['a']['TPM']),600000)
            self.assertAlmostEqual(float(rows['b']['TPM']),400000)
            self.assertEqual(float(rows['a']['NumReads']),20)
            self.write(p/'u2',[('a',100,1,0,0)])
            with self.assertRaises(ValueError):pooled_tpm(p/'bad',p/'pe',p/'u2')
    def test_duplicate_invalid_effective_length_and_nan(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)
            for rows in [[('a',100,0,0,1)],[('a',100,1,0,float('nan'))],
                         [('a',100,1,0,1),('a',100,1,0,1)]]:
                self.write(p/'q',rows)
                with self.assertRaises(ValueError):pooled_tpm(p/'out',p/'q')
    def test_ratio_zero_threshold_pairing_and_reference(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)
            (p/'dna').write_text('gene_id\tD\na\t500000\nb\t500000\nc\t0\n')
            (p/'rna').write_text('gene_id\tR\na\t1000000\nb\t0\nc\t0\n')
            transcription_ratio(p/'dna',p/'rna',p/'ratio',{'R':'D'})
            self.assertEqual((p/'ratio').read_text().splitlines()[1:],['a\t2.0','b\t0.0','c\tNA'])
            with self.assertRaises(ValueError):transcription_ratio(p/'dna',p/'rna',p/'ratio',{'R':'missing'})
            (p/'rna').write_text('gene_id\tR\nother\t1000000\n')
            with self.assertRaises(ValueError):transcription_ratio(p/'dna',p/'rna',p/'ratio',{'R':'D'})
    def test_zero_sample(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);self.write(p/'q',[('a',100,0,0,0)])
            pooled_tpm(p/'out',p/'q')
            self.assertIn('\t0\t0.0', (p/'out').read_text())

if __name__=='__main__':unittest.main()
