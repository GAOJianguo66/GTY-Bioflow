"""The same launcher must work for different projects and unrelated sample IDs."""
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
import yaml
ROOT=Path(__file__).resolve().parents[1]

class PortabilityTests(unittest.TestCase):
    def test_two_independent_projects(self):
        import os
        with tempfile.TemporaryDirectory(prefix='gty portability ') as folder:
            for number in (1,2):
                project=Path(folder)/('project '+str(number));project.mkdir()
                cfg={'samples':'libraries.tsv','run_id':'new_run_'+str(number),'output_dir':'output'}
                (project/'project.yml').write_text(yaml.safe_dump(cfg))
                (project/'libraries.tsv').write_text(
                    'sample_id\tlibrary_id\tdata_type\tfile1\tfile2\tstrandedness\tinput_stage\tassembly_group\tnotes\n'
                    f'S{number}\tLIB{number}\tDNA_PE\treads/one.fq\treads/two.fq\t\traw\t\t\n')
                env=dict(os.environ,GTY_PYTHON=sys.executable)
                for launcher in ('RUN.sh','START_RUN03.sh'):
                    result=subprocess.run(['bash',str(ROOT/launcher),'plan','--workdir',str(project),'--until','qc'],
                                          env=env,cwd=folder,text=True,capture_output=True)
                    self.assertEqual(result.returncode,0,result.stdout+result.stderr)
                plan=json.loads((project/'output'/cfg['run_id']/'reports/plan.json').read_text())
                self.assertEqual([task['id'] for task in plan['tasks']],['qc_LIB'+str(number)])
                self.assertNotIn('LIB'+str(3-number),json.dumps(plan))
                self.assertFalse((project/'samples.run03.tsv').exists())
                self.assertFalse((project/'project.v03.yml').exists())

if __name__=='__main__':unittest.main()
