import csv,gzip,json,sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gty.config import ROOT,read_yaml,load_config
from gty.engine import Engine,OptionalReads
from gty.samples import Sample
from gty.workflow import Workflow
from gty.helpers import zero_counts,sum_counts,reference_audit

class V2Tests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name)
        self.c=read_yaml(ROOT/'project/project.yml');self.site=read_yaml(ROOT/'config/site.yml')
        self.samples=[Sample('A','D','DNA_PE','/a','/b',input_stage='raw'),Sample('A','R','RNA_PE','/c','/d','reverse','raw')]
    def tearDown(self):self.tmp.cleanup()
    def plan(self):
        e=Engine(self.root,self.c,self.site);Workflow(e,self.samples).run('rnaseq');return {t['id']:t for t in e.plan}
    def argv(self,tasks,name):return tasks[name]['commands'][0][0].argv
    def test_requested_settings_and_mate_direction(self):
        t=self.plan();a=self.argv(t,'assemble_short_s_A')
        self.assertIn('--only-assembler',a);self.assertEqual(a[a.index('-k')+1],'21,33,55,77,99,127')
        self.assertTrue(any(isinstance(x,OptionalReads) and x.flag=='-s' for x in a))
        a=self.argv(t,'semibin_short_s_A');self.assertIn('wastewater',a);self.assertNotIn('--epochs',a)
        self.assertEqual(a[a.index('-m')+1],1000)
        for tag,strand in [('count_rna_R',2),('count_rna_R_U1',2),('count_rna_R_U2',1)]:
            a=self.argv(t,tag);self.assertEqual(a[a.index('-s')+1],strand)
            self.assertEqual('--countReadPairs' in a,tag=='count_rna_R')
        self.assertEqual(self.argv(t,'maxbin_short_s_A')[self.argv(t,'maxbin_short_s_A').index('-min_contig_length')+1],500)
    def test_self_supervised_parameters(self):
        self.c['semibin']['mode']='self_supervised';a=self.argv(self.plan(),'semibin_short_s_A')
        self.assertIn('--self-supervised',a);self.assertNotIn('--environment',a)
        self.assertEqual(a[a.index('--epochs')+1],20);self.assertEqual(a[a.index('--batch-size')+1],1024)
    def test_unknown_strand_defers_matrix_but_preprocesses(self):
        self.samples[-1].strandedness='unknown';t=self.plan()
        self.assertIn('rrna_R_U2',t);self.assertIn('count_strandcheck_R_2',t);self.assertNotIn('matrix_rna',t);self.assertNotIn('count_rna_R',t)
    def test_empty_orphan_omitted_from_assembly(self):
        empty=self.root/'empty.gz';full=self.root/'full.gz'
        with gzip.open(empty,'wt'):pass
        with gzip.open(full,'wt') as f:f.write('@a\nAC\n+\nII\n')
        e=Engine(self.root,self.c,self.site)
        self.assertEqual(e.expand([OptionalReads('-s',[empty])]),[])
        self.assertEqual(e.expand([OptionalReads('-U',[empty,full])]),['-U',str(full)])
    def test_empty_counts_and_component_total(self):
        saf=self.root/'a.saf';saf.write_text('GeneID\tChr\tStart\tEnd\tStrand\ng\tc\t1\t9\t+\n')
        a=self.root/'a.tsv';b=self.root/'b.tsv';zero_counts(saf,a);zero_counts(saf,b)
        b.write_text(b.read_text().replace('\t0\n','\t3\n'));Path(str(b)+'.summary').write_text('Status\tB\nAssigned\t3\n')
        out=self.root/'total.tsv';sum_counts(out,a,b)
        self.assertIn('\t3.0\n',out.read_text())
    def test_reference_sequence_mismatch_stops(self):
        paths=[self.root/x for x in ['ref','cds','aa','gff','coords','manifest']]
        for p,data in zip(paths,['>c\nATGAAATAA\n','>g\nATGAAATAA\n','>g\nMK*\n','#gff','gene_id\tcontig_id\tstart\tend\tstrand\ng\tc\t1\t9\t+\n']):p.write_text(data)
        reference_audit(*paths);self.assertEqual(json.loads(paths[-1].read_text())['genes'],1)
        paths[1].write_text('>g\nATGCCCTAA\n')
        with self.assertRaisesRegex(ValueError,'differs'):reference_audit(*paths)
    def test_report_description_does_not_invalidate_task(self):
        e=Engine(self.root,self.c,self.site,True);out=e.directory('zero')/'empty.fq'
        e.task('zero',[[e.internal('empty_files',out)]],[out],description='first')
        e2=Engine(self.root,self.c,self.site,True)
        e2.task('zero',[[e2.internal('empty_files',out)]],[out],description='new report wording')
    def test_bad_kmer_rejected(self):
        cfg=self.root/'project.yml';cfg.write_text('assembly:\n  spades_kmers: [21, 32]\n')
        with self.assertRaisesRegex(ValueError,'spades_kmers'):load_config(cfg,ROOT/'config/site.yml')

    def test_empty_map_and_count_runtime(self):
        from gty.helpers import empty_files
        self.site['conda']=str(ROOT/'tests/fake_conda.py');self.site['executables']={}
        e=Engine(self.root,self.c,self.site,True);w=Workflow(e,[])
        ref=self.root/'ref.fa';ref.write_text('>c\nATGAAATAA\n')
        u=self.root/'empty.fq.gz';empty_files(u)
        prefix=w.index('empty',ref)
        bam=w.map_reads('empty',ref,prefix,[],singles=[u])
        saf=self.root/'genes.saf';saf.write_text('GeneID\tChr\tStart\tEnd\tStrand\ng\tc\t1\t9\t+\n')
        count=w.count('empty',bam,{'saf':saf},0,10,False)
        self.assertIn('\t0\n',count.read_text())
        state=json.loads((e.directory('map_empty')/'state.json').read_text())
        self.assertFalse(any(c['tool']=='bowtie2' for c in state['executed_commands']))
    def test_function_query_combined_and_protection(self):
        import sqlite3
        from gty.results import query
        folder=self.root/'02_genes';(folder/'matrices').mkdir(parents=True)
        db=sqlite3.connect(folder/'query.sqlite')
        db.executescript("CREATE TABLE genes(gene_id,MAG,contig_id,start,end,strand); CREATE TABLE functions(gene_id,source,kind,value); INSERT INTO genes VALUES('g','MAG_A','c',1,9,'+'); INSERT INTO functions VALUES('g','eggNOG','KO','K03381');")
        db.commit();db.close()
        (folder/'matrices/dna_gene_counts.tsv').write_text('gene_id\tD\ng\t4\n')
        out=self.root/'subset';self.assertEqual(query(self.root,out,ko='K03381',combined=True),1)
        text=(out/'combined.tsv').read_text();self.assertIn('dna_gene_counts::D',text);self.assertIn('K03381',text)
        with self.assertRaises(ValueError):query(self.root,folder,ko='K03381')

if __name__=='__main__':unittest.main()
