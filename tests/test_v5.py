"""Regression cases for the public release. No project data."""
import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest

from gty.engine import Engine, Pattern, Command, fingerprint
from gty.config import ROOT, read_yaml
from gty.empty_bins import recognized, select_tables
from gty.helpers import bins_table, collect_bins, normalize_rrna
from gty.samples import load_samples, Sample, assign_codes
from gty.workflow_v3 import Workflow


class ReleaseTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.p=Path(tmp.name)
        self.cfg=read_yaml(ROOT/'project/project.yml')
        self.site=read_yaml(ROOT/'config/site.yml')

    def test_named_and_absolute_environment(self):
        for env in ['anno','/opt/annotation with spaces']:
            self.site['environments']['annotation']=env
            self.site['databases']['sortmerna']=['/db/rrna']
            engine=Engine(self.p,self.cfg,self.site)
            from gty.contigs import Supplement
            samples=load_samples(ROOT/'project/samples.tsv',self.p)
            main=Engine(self.p,self.cfg,self.site)
            Workflow(main,samples).run('rnaseq')
            self.assertFalse({'eggnog','interproscan','salmon_index','salmon_dna_index','unified_rna'} & main.ids)
            self.assertIn('map_rna_Example_RNA',main.ids)
            Supplement(engine,samples).build(self.p/'previous',[self.p/'input.fa'])
            self.assertIn('map_rna_Example_RNA',engine.ids)
            self.assertNotIn('coverm_rna_Example_RNA',engine.ids)
            commands=[c for t in engine.plan for pipe in t['commands'] for c in pipe if c.tool=='salmon']
            self.assertGreater(len(commands),3)
            for c in commands:
                self.assertEqual(c.argv[4],env)
                self.assertEqual(c.argv[c.argv.index('-p',6)+1],4)

    def test_meta_empty_and_resume(self):
        e=Engine(self.p,self.cfg,self.site,execute=True,defer=True)
        root=e.directory('metabat_a')
        log='0 bins (0 bases in total) formed.\n[00:00:01] Finished'
        c=Command([sys.executable,'-c','print('+repr(log)+')'],tool='metabat2')
        e.task('metabat_a',[[c]],[Pattern(str(root/'bin.*.fa'))])
        for _ in range(2):
            e.execute_task(e.plan[0])
        self.assertEqual(json.loads((root/'state.json').read_text())['empty_reason'],'metabat_zero_bins')
        table=e.directory('table_metabat_a')/'contig2bin.tsv'
        table.parent.mkdir()
        bins_table(root,table,'metabat2')
        self.assertEqual(table.read_text(),'')
        other=self.p/'another.tsv'
        other.write_text('x\ty\n')
        das=e.directory('das_a')
        das.mkdir()
        args=['']*6+['-i',str(table)+','+str(other),'-l','metabat2,maxbin2']
        self.assertTrue(select_tables(args,das,{}))
        self.assertEqual(args[7::2],[str(other),'maxbin2'])
        self.assertFalse(select_tables(['']*6+['-i',str(table),'-l','metabat2'],das,{}))
        self.assertRaises(ValueError,collect_bins,self.p/'out',das/'DASTool_DASTool_bins')
        self.assertRaises(ValueError,fingerprint,[Pattern(str(self.p/'bin.*.fa'))])

    def test_das_known_empty_only(self):
        log=self.p/'command.log'
        text='Error:  No bins with bin-score >0.5 found. Adjust score_threshold to report bins with lower quality.\nExecution halted\n'
        args=['--score_threshold','0.5']
        log.write_text('Error: database failed\n'+text)
        self.assertFalse(recognized('DAS_Tool',1,self.p,args,{}))
        log.write_text(text+'ERROR conda.cli.main_run:execute(127): failed\n')
        self.assertFalse(recognized('DAS_Tool',1,self.p,['--score_threshold','0.8'],{}))
        self.assertFalse(recognized('DAS_Tool',2,self.p,args,{}))
        self.assertTrue(recognized('DAS_Tool',1,self.p,args,{}))
        good=self.p/'other'
        good.mkdir()
        (good/'bin.fa').write_text('>a\nACGT\n')
        collect_bins(self.p/'out',self.p/'DASTool_DASTool_bins',good)
        self.assertEqual(len(list((self.p/'out').glob('*.fa'))),1)

    def test_sample_codes(self):
        samples=[Sample(str(i),str(i),'DNA_PE','x','y') for i in range(28)]
        samples[-1].sample_code='A1'
        assign_codes(samples)
        self.assertEqual(samples[0].sample_code,'B1')
        self.assertEqual(samples[25].sample_code,'A2')
        samples[0].sample_code='A1'
        self.assertRaises(ValueError,assign_codes,samples)
        samples[0].sample_code='B/4'
        self.assertRaises(ValueError,assign_codes,samples)

    def test_copy_compressed_reads(self):
        for n,side in enumerate(['fwd','rev'],1):
            (self.p/('r_'+side+'.fq.gz')).write_bytes(gzip.compress(f'@read/{n}\nACGT\n+\nIIII\n'.encode()))
        normalize_rrna(self.p/'r',self.p/'1.gz',self.p/'2.gz')
        self.assertEqual((self.p/'r_rev.fq.gz').read_bytes(),(self.p/'2.gz').read_bytes())

    def test_candidate_and_unbinned_do_not_imply_representative_membership(self):
        from gty.gene_ids import aliases, read_table
        cid='short_s_a__c00000001'
        cid2='short_s_a__c00000002'
        (self.p/'contig_origin.tsv').write_text(
            'contig_id\tgenome\tcandidate_MAGs\tstatus\n'
            +cid+'\tNA\tMAG_000173\tclustered_not_selected\n'
            +cid2+'\tNA\tNA\toutside_collected_bins\n')
        (self.p/'cluster_members.tsv').write_text(
            'representative_gene\tmember_gene\tcontig_id\tMAG\n'
            +cid+'_1\t'+cid+'_1\t'+cid+'\tNA\n'
            +cid+'_1\t'+cid2+'_2\t'+cid2+'\tNA\n')
        aliases(self.p,[Sample('a','lib','DNA_PE','x','y',sample_code='B2')])
        ids=list(read_table(self.p/'short_IDs.tsv'))
        self.assertEqual([r['short_id'] for r in ids],['M0173_B2_D000001_G001','M0000_B2_U000002_G002'])
        self.assertEqual(list(read_table(self.p/'cluster_origins.tsv'))[0]['direct_MAG_count'],'0')

    def test_group_and_platform_codes_distinguish_origins(self):
        from gty.gene_ids import assembly_codes
        samples=[Sample('a','d','DNA_PE','x','y',assembly_group='ab',sample_code='A1'),
                 Sample('a','l','ONT','z',sample_code='A1')]
        codes=assembly_codes(samples)
        self.assertEqual(codes['long_s_a_ONT'],'A1_ONT')
        self.assertEqual(codes['short_g_ab'],'GROUP_0001')
        self.assertEqual(len(set(codes.values())),3)

    def test_single_functional_reference_dna_only(self):
        from gty.contigs import Supplement
        sample=Sample('a','a_d','DNA_PE','/r1','/r2',input_stage='clean',sample_code='A1')
        self.cfg['rnaseq']['enabled']=False
        self.cfg['annotation']['interproscan']=False
        main=Engine(self.p,self.cfg,self.site)
        Workflow(main,[sample]).run('rnaseq')
        child=Engine(self.p,dict(self.cfg,run_id='other'),self.site)
        Supplement(child,[sample]).build(main.base,[self.p/'input.fa'])
        self.assertFalse({'unified_dna','salmon_dna_index','eggnog','interproscan'} & main.ids)
        self.assertTrue({'eggnog','unified_dna','salmon_dna_index'}<=child.ids)
        self.assertFalse({'salmon_index','index_rna_reference','unified_rna','interproscan'} & child.ids)

    def test_complete_mag_proteins_and_contig_without_genes(self):
        from gty.catalog import export_members
        m=self.p/'01_MAG'
        d=self.p/'02_genes'
        m.mkdir()
        (d/'nonredundant').mkdir(parents=True)
        (m/'contig_genome.tsv').write_text('contig_id\tgenome\toriginal_contig_id\nc1\tMAG_000001\ta\nc2\tMAG_000001\tb\n')
        (d/'gene_coordinates.tsv').write_text('gene_id\tcontig_id\tstart\tend\tstrand\ng1\tc1\t1\t6\t+\ng2\tc1\t7\t12\t+\n')
        (d/'nonredundant/cluster_members.tsv').write_text('member_gene\tcontig_id\tMAG\trepresentative_gene\ng1\tc1\tMAG_000001\tg1\ng2\tc1\tMAG_000001\tg1\n')
        (d/'genes.fna').write_text('>g1\nATGAAA\n>g2\nATGAAG\n')
        (d/'proteins.clean.faa').write_text('>g2\nMK\n>g1\nMK\n')
        export_members(self.p,m/'members')
        dest=m/'members/MAG_000001'
        self.assertIn('c2',(dest/'contigs.tsv').read_text())
        self.assertEqual((dest/'proteins.faa').read_text().count('>'),2)
        self.assertIn('MAG_000001\t2\t2\t2',(m/'members/index.tsv').read_text())
