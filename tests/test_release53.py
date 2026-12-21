import csv
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'gty'))
from v3_helpers import pooled_tpm
from gty.helpers import salmon_empty, catalog_matrix
from gty.activity import transcription_ratio
from gty.samples import load_samples


class CatalogTests(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root=p=Path(temp.name)
        (p/'cds').write_text('>b\nTTT\n>a\nAAA\n')
        self.header='Name\tLength\tEffectiveLength\tTPM\tNumReads\n'
        (p/'pe').write_text(self.header+'a\t3\t3\t1000000\t4\n')
        salmon_empty(p/'cds',p/'zero')

    def test_empty_orphans_and_missing_target(self):
        p=self.root
        pooled_tpm(p/'out',p/'pe',p/'zero',p/'zero')
        self.assertEqual((p/'components.tsv').read_text().count('empty_input'),2)
        catalog_matrix(p/'cds',p/'mat','NumReads','D',p/'out')
        self.assertEqual((p/'mat').read_text().splitlines()[1:],['a\t4.0','b\tNA'])
        self.assertIn('b\t',(p/'excluded_NumReads.tsv').read_text())

    def test_empty_library_and_na_ratio(self):
        p=self.root
        pooled_tpm(p/'out',p/'zero',p/'zero')
        catalog_matrix(p/'cds',p/'mat','TPM','D',p/'pe','R',p/'out')
        transcription_ratio(p/'mat',p/'mat',p/'ratio',{'R':'D'})
        self.assertEqual((p/'ratio').read_text().count('NA'),2)

    def test_real_difference_fails(self):
        p=self.root
        (p/'q').write_text(self.header+'b\t3\t3\t1000000\t1\n')
        with self.assertRaisesRegex(ValueError,'missing=.*a'):
            pooled_tpm(p/'out',p/'pe',p/'q')
        with self.assertRaisesRegex(ValueError,'Inconsistent targets'):
            catalog_matrix(p/'cds',p/'mat','NumReads','D',p/'pe','E',p/'q')

    def test_truncation_not_empty_marker(self):
        p=self.root
        (p/'q').write_text(self.header)
        with self.assertRaises(ValueError): pooled_tpm(p/'out',p/'q')

    def test_status(self):
        import json
        from status import report
        root=self.root
        (root/'reports').mkdir()
        (root/'reports/plan.json').write_text(json.dumps({'tasks':[{'id':k} for k in ['a','b','c']]}))
        (root/'tasks/a').mkdir(parents=True)
        (root/'tasks/a/state.json').write_text(json.dumps({'status':'success','empty_reason':'no_bins'}))
        (root/'reports/scheduler.json').write_text(json.dumps({'failed_or_blocked':{'b':'上游任务失败'}}))
        self.assertEqual(report(root),{'empty':1,'blocked':1,'pending':1})

    def test_quality(self):
        p=self.root
        x=Path(__file__).resolve().parents[1]/'project/samples.tsv'
        s=x.read_text().splitlines()
        for val in ('1.25','-1'):
            (p/'s.tsv').write_text(s[0]+'\n'+s[1].rstrip()+'\t\t\t'+val+'\t2\t2.5\n')
            if val=='-1':
                with self.assertRaises(ValueError): load_samples(p/'s.tsv',p)
            else:
                self.assertEqual(load_samples(p/'s.tsv',p)[0].volume_ul,'2')
