import copy
import csv
import gzip
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gty.samples import Sample,load_samples,COLUMNS
from gty.config import ROOT,read_yaml,load_config
from gty.engine import Engine,Command
from gty.workflow import Workflow
from gty.helpers import depth_maxbin,gene_map,check_fastq,merge_counts,combine_reference
from gty.report import make_report,TOOL_REFS
from gty.doctor import blockers,doctor

class CoreTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.root=Path(self.temp.name)
        self.cfg=read_yaml(ROOT/'project/project.yml')
        self.site=read_yaml(ROOT/'config/site.yml')
    def tearDown(self):self.temp.cleanup()
    def put(self,name,data):
        p=self.root/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(data);return p
    def table(self,rows):
        p=self.root/'samples.tsv'
        with p.open('w',newline='') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(COLUMNS);w.writerows(rows)
        return p
    def test_relative_and_repeated_directory(self):
        p=self.table([['A','A_ONT','ONT','rawdata/3rd/3rd/a.fq','','','raw','','']])
        s=load_samples(p,self.root)[0]
        self.assertEqual(s.file1,str(self.root/'rawdata/3rd/3rd/a.fq'))
    def test_duplicate_read_and_duplicate_library_rejected(self):
        p=self.table([['A','A_RNA','RNA_PE','r1.fq','r1.fq','unknown','raw','','']])
        with self.assertRaisesRegex(ValueError,'重复引用'):load_samples(p,self.root)
        p=self.table([['A','D','DNA_PE','a','b','','raw','',''],['B','D','DNA_PE','c','d','','raw','','']])
        with self.assertRaisesRegex(ValueError,'library_id'):load_samples(p,self.root)
    def test_hardlink_and_symlink_duplicates(self):
        a=self.put('a.fq','@r\nAC\n+\nII\n');(self.root/'b.fq').symlink_to(a)
        p=self.table([['A','D','DNA_PE','a.fq','b.fq','','raw','','']])
        with self.assertRaisesRegex(ValueError,'重复引用'):load_samples(p,self.root,True)
    def test_unknown_yaml_and_duplicate_key(self):
        p=self.put('project.yml','schema_version: 1\nrun_id: a\nrun_id: b\n')
        with self.assertRaisesRegex(ValueError,'重复键'):read_yaml(p)
        p.write_text('typo: true\n')
        with self.assertRaisesRegex(ValueError,'未知配置'):load_config(p,ROOT/'config/site.yml')
    def test_executable_override(self):
        p=self.put('project.yml','schema_version: 1\n')
        site=self.put('site.yml','executables:\n  fastp: /opt/fastp\n')
        c,s=load_config(p,site);self.assertEqual(s['executables']['fastp'],'/opt/fastp')
    def test_fastq_pair_validation(self):
        a=self.put('a','@read/1\nAC\n+\nII\n')
        b=self.put('b','@read/2\nTG\n+\nII\n')
        check_fastq(a,b,'0')
        b.write_text('@other/2\nTG\n+\nII\n')
        with self.assertRaisesRegex(ValueError,'ID'):check_fastq(a,b,'0')
        b.write_text('@read/2\nTG\n+\nI\n')
        with self.assertRaisesRegex(ValueError,'FASTQ'):check_fastq(a,b,'0')
    def test_maxbin_means_not_variances(self):
        p=self.put('depth.tsv','contigName\tcontigLen\ttotalAvgDepth\ta.bam\ta.bam-var\tb.bam\tb.bam-var\nc1\t1000\t6\t2\t99\t4\t88\n')
        depth_maxbin(p,self.root/'abund')
        self.assertEqual((self.root/'abund/coverage_1.tsv').read_text(),'c1\t2.0\n')
        self.assertEqual((self.root/'abund/coverage_2.tsv').read_text(),'c1\t4.0\n')
    def test_prodigal_identifiers_and_stop_policy(self):
        gff=self.put('genes.gff','ctg__long_name\tProdigal\tCDS\t2\t13\t.\t-\t0\tID=1_1;partial=00\n')
        cds=self.put('cds.fa','>ctg__long_name_1\nATGAAATGATAA\n')
        aa=self.put('aa.fa','>ctg__long_name_1 # 2 # 13 # -1 # ID=1_1\nMK**\n')
        paths=[self.root/x for x in ['genes.saf','map.tsv','clean.fa']]
        gene_map(gff,cds,aa,*paths,'error',self.root/'audit.tsv')
        self.assertIn('ctg__long_name_1\tctg__long_name\t2\t13\t-',paths[0].read_text())
        self.assertIn('\nMK\n',paths[2].read_text())
        aa.write_text('>ctg__long_name_1\nM*K*\n')
        with self.assertRaisesRegex(ValueError,'内部'):gene_map(gff,cds,aa,*paths,'error',self.root/'audit.tsv')
        gene_map(gff,cds,aa,*paths,'replace_x',self.root/'audit.tsv')
        self.assertIn('MXK',paths[2].read_text());self.assertIn('M*K*',aa.read_text())
    def test_count_reference_mismatch_rejected(self):
        a=self.put('a.tsv','Geneid\tChr\tStart\tEnd\tStrand\tLength\ta.bam\ng1\tc1\t1\t9\t+\t9\t3\n')
        b=self.put('b.tsv','Geneid\tChr\tStart\tEnd\tStrand\tLength\tb.bam\ng2\tc1\t1\t9\t+\t9\t4\n')
        with self.assertRaisesRegex(ValueError,'不一致'):merge_counts(self.root/'counts.tsv','A',a,'B',b)
    def samples(self):
        return [Sample('A','A_D','DNA_PE','/raw/A1','/raw/A2',input_stage='raw'),
            Sample('B','B_D','DNA_PE','/raw/B1','/raw/B2',input_stage='raw'),
            Sample('A','A_O','ONT','/raw/Aont',input_stage='raw'),
            Sample('B','B_R','RNA_PE','/raw/R1','/raw/R2','reverse','raw')]
    def test_plan_no_execution_and_polish_same_sample(self):
        self.cfg['assembly']['ont_mode']='nano-hq'
        e=Engine(self.root,self.cfg,self.site);w=Workflow(e,self.samples());w.run('quant')
        self.assertFalse(e.base.exists())
        polish=[t for t in e.plan if t['id'].startswith('map_polish')][0]
        args=[str(x) for x in polish['commands'][0][0].argv]
        self.assertTrue(any('qc_A_D' in x for x in args))
        self.assertFalse(any('qc_B_D' in x for x in args))
        das=next(t for t in e.plan if t['id'].startswith('das_'))['commands'][0][0].argv
        self.assertEqual(das.count('-i'),1)
        self.assertEqual(str(das[das.index('-i')+1]).count(','),2)
    def test_rna_parameters_and_reference(self):
        self.cfg['rnaseq']['reference']='dereplicated_mags'
        self.cfg['assembly']['ont_mode']='nano-hq'
        self.site['databases']['sortmerna']=['/db/rrna.fa']
        e=Engine(self.root,self.cfg,self.site);Workflow(e,self.samples()).run('rnaseq')
        rna=next(t for t in e.plan if t['id']=='count_rna_B_R')['commands'][0][0].argv
        self.assertIn('--countReadPairs',rna);self.assertEqual(rna[rna.index('-s')+1],2)
        rrna=next(t for t in e.plan if t['id']=='rrna_B_R')['commands'][0][0].argv
        self.assertIn('--paired_in',rrna);self.assertNotIn('--paired_out',rrna)
        used={c.tool for t in e.plan for pipe in t['commands'] for c in pipe if c.tool}
        self.assertFalse(used-set(TOOL_REFS))
    def test_unknown_rna_and_ont_block_execution(self):
        s=self.samples();s[-1].strandedness='unknown';self.cfg['assembly']['ont_mode']=None
        issues=blockers(self.cfg,self.site,s,'rnaseq')
        self.assertTrue(any('ont_mode' in x for x in issues))
        self.assertFalse(any('strandedness' in x for x in issues))
        self.assertEqual(blockers(self.cfg,self.site,s,'qc'),[])
    def test_engine_failure_pipe_resume_and_quoting(self):
        e=Engine(self.root,self.cfg,self.site,True)
        name='copy';root=e.directory(name);output=root/'a.txt'
        source=self.put('reads with spaces.txt','abc')
        cmd=Command([sys.executable,'-c','import pathlib,sys;pathlib.Path(sys.argv[2]).write_text(pathlib.Path(sys.argv[1]).read_text())',source,output])
        e.task(name,[[cmd]],[output],[source],'test')
        state=json.loads((root/'state.json').read_text());self.assertEqual(state['status'],'success')
        Engine(self.root,self.cfg,self.site,True).task(name,[[cmd]],[output],[source],'test')
        source.write_text('changed')
        with self.assertRaisesRegex(ValueError,'已变更'):
            Engine(self.root,self.cfg,self.site,True).task(name,[[cmd]],[output],[source],'test')
        bad=Engine(self.root,self.cfg,self.site,True)
        with self.assertRaises(RuntimeError):
            bad.task('bad',[[Command([sys.executable,'-c','import sys;sys.exit(7)']),
                Command([sys.executable,'-c','import sys;sys.stdin.read()'])]],[],description='failure')
        self.assertEqual(json.loads((bad.directory('bad')/'state.json').read_text())['status'],'failed')
        report=make_report(e.base)
        self.assertEqual(json.loads(report.read_text())['completed'],1)
    def test_output_outside_project_rejected(self):
        self.cfg['output_dir']='../escape'
        with self.assertRaisesRegex(ValueError,'子目录'):Engine(self.root,self.cfg,self.site)

    def test_doctor_probes_executable_not_first_argument(self):
        a=self.put('a.fq','@r/1\nAC\n+\nII\n')
        b=self.put('b.fq','@r/2\nAC\n+\nII\n')
        samples=[Sample('A','A_D','DNA_PE',str(a),str(b),input_stage='raw')]
        e=Engine(self.root,self.cfg,self.site);Workflow(e,samples).run('qc')
        calls=[]
        def fake_capture(argv,timeout=30):
            calls.append(argv)
            if '--json' in argv:
                stdout='[{"name":"fastp","version":"0.24.0"}]'
            elif '-c' in argv:
                self.assertEqual(argv[-1],'fastp')
                self.assertEqual(argv[4],sys.executable)
                stdout=str(sys.executable)+'\n'
            else:stdout='fastp version 0.24.0\n'
            return {'returncode':0,'stdout':stdout,'stderr':''}
        with patch('gty.doctor.capture',side_effect=fake_capture):
            report,envs=doctor(e,samples,'qc')
        self.assertEqual(report['issues'],[])
        self.assertIn('bfbin::fastp',report['tools'])
        self.assertTrue(any(c[-2:]==['fastp','--version'] for c in calls))

if __name__=='__main__':unittest.main()
