"""Workflow wiring test with synthetic tool outputs, NOT a biological benchmark."""
import gzip
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gty.config import ROOT,read_yaml
from gty.engine import Engine
from gty.workflow_v3 import Workflow
from gty.samples import Sample
from gty.report import make_report

class IntegrationTests(unittest.TestCase):
    def test_entire_pipeline_and_resume(self):
        self.exercise(False)

    def test_supplement_and_disk(self):
        self.exercise(True)

    def exercise(self, short_only):
        with tempfile.TemporaryDirectory(prefix='gty test ') as temp:
            root=Path(temp)
            c=read_yaml(ROOT/'project/project.yml');site=read_yaml(ROOT/'config/site.yml')
            fake=ROOT/'tests/fake_conda.py'
            fake.chmod(0o755)
            site['conda']=str(fake);site['executables']={}
            checkm_db=root/'checkm2.dmnd';checkm_db.write_text('synthetic database')
            site['databases']['checkm2']=str(checkm_db)
            db=root/'rrna.fa';db.write_text('>r\nACGT\n');site['databases']['sortmerna']=[str(db)]
            c['assembly']['ont_mode']='nano-hq';c['rnaseq']['reference']='dereplicated_mags'
            c['rnaseq']['salmon']=True;c['qc']['filtlong']=True
            c['activity']={'pairs':{'B_R':'B_D'},'minimum_dna_tpm':0}
            if short_only:
                site['environments']['annotation']=str(root/'absolute environment')
            samples=[]
            for sample,lib,kind in [('A','A_D','DNA_PE'),('B','B_D','DNA_PE'),('A','A_O','ONT'),('B','B_R','RNA_PE')]:
                if short_only and kind=='ONT':continue
                a=root/(lib+'_R1.fq.gz');b=root/(lib+'_R2.fq.gz')
                for path,mate in [(a,1),(b,2)]:
                    with gzip.open(path,'wt') as f:f.write(f'@read/{mate}\nACGT\n+\nIIII\n')
                samples.append(Sample(sample,lib,kind,str(a),str(b) if kind.endswith('_PE') else '',
                                      'reverse' if kind=='RNA_PE' else '', 'raw'))
            e=Engine(root,c,site,True,defer=True)
            if short_only:
                from unittest.mock import patch
                from gty.cli import main
                from gty.samples import write_samples
                write_samples(samples,root/'samples.tsv')
                with patch('gty.cli.load_config',return_value=(c,site)), patch('gty.cli.doctor',return_value=({'issues':[],'tools':{}},{})):
                    for _ in range(2):
                        self.assertEqual(main(['run','--workdir',str(root),'--until','rnaseq']),0)
                self.assertTrue((e.base/'reports/contig_plan.json').exists())
                self.assertTrue((e.base.with_name(c['run_id']+'_contig')/'deliver/summary.json').is_file())
            else:
                Workflow(e,samples).run('rnaseq');e.save_plan();e.run_pending()
            from gty.results import export_results,query
            export_results(e.base)
            self.assertGreater(query(e.base,root/'subset',mag='MAG_000001'),0)
            from gty.final_tables import finalize
            finalize(e.base,c)
            self.assertFalse((e.base/'02_genes/unified').exists())
            self.assertFalse((e.base/'tasks/eggnog').exists())
            self.assertFalse((e.base/'tasks/salmon_index').exists())
            self.assertIn('MAG_000002',(e.base/'01_MAG/members/MAG_000002/proteins.faa').read_text())
            self.assertIn('MAG_000001',(e.base/'01_MAG/members/MAG_000002/genes.tsv').read_text())
            self.assertTrue((e.base/'01_MAG/MAG_integrated.tsv').exists())
            report=make_report(e.base)
            summary=json.loads(report.read_text())
            self.assertGreater(summary['completed'],45 if short_only else 70)
            self.assertEqual(summary['failed_or_interrupted'],[])
            matrix=e.directory('map_rna_B_R')/'alignment.bam'
            self.assertTrue((e.base/'reports/references.ris').exists())
            if short_only:
                from gty.samples import write_samples
                from gty.engine import atomic_json
                from gty.cli import main
                import subprocess
                (e.base/'run.lock').touch()
                write_samples(samples,e.base/'reports/samples.resolved.tsv')
                finalize(e.base,c)
                self.assertEqual(query(e.base,root/'alias_lookup',gene='M0001_A1_C000001_G001'),1)
                atomic_json(e.base/'reports/configuration_1.json',dict(project=c,site=site))
                args=['--workdir',str(root),'--source',c['run_id']]
                base=e.base.with_name(c['run_id']+'_contig')
                self.assertEqual(main(['contigs',*args,'--check']),0)
                self.assertTrue((base/'deliver/eggnog.tsv').is_file())
                self.assertTrue((base/'deliver/interpro.tsv').is_file())
                self.assertEqual((base/'deliver/annotation_inputs.tsv').read_text().count('tasks/nr_mags/proteins.faa'),2)
                self.assertEqual((e.base/'reports/annotation_inputs.tsv').read_text().count('not_run'),2)
                self.assertTrue((base/'deliver/RNA_DNA_TPM_ratio.tsv').exists())
                self.assertIn('B_R',(base/'deliver/rna_TPM.tsv').read_text())
                self.assertIn('MAG_000002',(base/'deliver/candidate_contig_genes.tsv').read_text())
                self.assertFalse((e.base/'02_genes/functional_relations.tsv').exists())
                self.assertIn('K00001',(base/'deliver/functional_relations.tsv').read_text())
                self.assertEqual(query(e.base,root/'lookup',mag='MAG_000002',ko='K00001'),1)
                for folder,ref in [(base,'all_contigs'),(e.base,'mag_reference')]:
                    state=json.loads((folder/'tasks/map_rna_B_R/state.json').read_text())
                    self.assertEqual(state['inputs'][0],str(folder/'tasks'/ref/'reference.fa'))
                    self.assertTrue((folder/'tasks/map_rna_B_R/alignment.bam.bai').exists())
                subprocess.run([sys.executable,str(ROOT/'check_outputs.py'),str(e.base)],check=True)
                self.assertEqual(main(['contigs',*args,'--run']),0)
                dest=base/'deliver'
                self.assertEqual(json.loads((dest/'summary.json').read_text())['matched_MAG_genes'],2)
                self.assertIn('M0001_A1_C000001_G001',(dest/'short_IDs.tsv').read_text())
                self.assertIn('MAG_000001;MAG_000002',(dest/'cluster_origins.tsv').read_text())
                with tempfile.TemporaryDirectory() as disk:
                    for _ in range(2):
                        subprocess.run([sys.executable,str(ROOT/'export_disk.py'),*args,'--copy',disk,'--include-bam'],check=True)
                    delivery=Path(disk)/('GTY_'+c['run_id'])
                    self.assertTrue((delivery/'SHA256SUMS.txt').is_file())
                    self.assertFalse((delivery/'07_Relationships/candidate_bins').exists())
                    self.assertTrue((delivery/'00_Summary/gene_MAG_abundance_summary.tsv').is_file())
                    unit=delivery/'01_MAG/members/MAG_000002'
                    for key in ['genome.fa','genes.gff','proteins.raw.faa','proteins.faa','gene_clusters.tsv','summary.tsv']:
                        self.assertTrue((unit/key).is_file(),key)
                    self.assertIn('K00001',(unit/'annotations.tsv').read_text())
                    for folder in ['05_Contig_genes','01_MAG']:
                        self.assertTrue((delivery/folder/'RNA_mapping/map_rna_B_R/alignment.bam').exists())
                with tempfile.TemporaryDirectory() as disk:
                    subprocess.run([sys.executable,str(ROOT/'export_disk.py'),*args,'--copy',disk,'--include-candidate-mags'],check=True)
                    delivery=Path(disk)/('GTY_'+c['run_id'])
                    self.assertTrue(list((delivery/'07_Relationships/candidate_bins').glob('*.fa')))
                    self.assertFalse(list(delivery.rglob('*.bam')))
                return
            first=matrix.stat().st_mtime_ns
            resumed=Engine(root,c,site,True,defer=True);Workflow(resumed,samples).run('rnaseq');resumed.run_pending()
            self.assertEqual(matrix.stat().st_mtime_ns,first)

if __name__=='__main__':unittest.main()
