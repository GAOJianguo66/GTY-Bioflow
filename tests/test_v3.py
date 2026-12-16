import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'gty'))
from gty.engine import Engine, Command
from gty.config import read_yaml, ROOT
from v3_helpers import pooled_tpm, representatives

class ReleaseTests(unittest.TestCase):
    def test_scheduler_dependency_and_skip(self):
        with tempfile.TemporaryDirectory() as folder:
            cfg = read_yaml(ROOT/'project/project.yml')
            site = read_yaml(ROOT/'config/site.yml')
            for retry in range(2):
                e = Engine(folder, cfg, site, execute=True, defer=True)
                a, b = e.directory('a')/'out', e.directory('b')/'out'
                e.task('a', [[Command([sys.executable, '-c', 'from pathlib import Path;import sys;Path(sys.argv[1]).write_text("ready")', a])]], [a])
                e.task('b', [[Command([sys.executable, '-c', 'from pathlib import Path;import sys;Path(sys.argv[2]).write_text(Path(sys.argv[1]).read_text())', a,b])]], [b], [a])
                e.run_pending()
                self.assertEqual(b.read_text(), 'ready')

    def test_failure_blocks_only_dependents(self):
        with tempfile.TemporaryDirectory() as folder:
            cfg = read_yaml(ROOT/'project/project.yml')
            e = Engine(folder,cfg,read_yaml(ROOT/'config/site.yml'),execute=True,defer=True)
            a=e.directory('bad')/'out';b=e.directory('child')/'out';c=e.directory('independent')/'out'
            e.task('bad', [[Command([sys.executable,'-c','raise SystemExit(2)'])]], [a])
            e.task('child', [[Command([sys.executable,'-c','raise SystemExit(99)'])]], [b], [a])
            e.task('independent', [[Command([sys.executable,'-c','from pathlib import Path;import sys;Path(sys.argv[1]).write_text("ok")',c])]], [c])
            with self.assertRaises(RuntimeError):e.run_pending()
            self.assertEqual(c.read_text(),'ok')
            self.assertFalse(b.exists())

    def test_pooled_tpm(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            for name, counts in [('pe',(10,20)),('u',(10,0))]:
                (root/name).write_text('Name\tLength\tEffectiveLength\tNumReads\na\t100\t100\t%d\nb\t200\t200\t%d\n'%counts)
            pooled_tpm(root/'out',root/'pe',root/'u')
            rows=(root/'out').read_text().splitlines()
            self.assertAlmostEqual(float(rows[1].split('\t')[3]), 1e6*2/3)
            self.assertEqual(float(rows[1].split('\t')[4]),20)
            (root/'u').write_text('Name\tLength\tNumReads\na\t100\t-1\n')
            with self.assertRaises(ValueError):pooled_tpm(root/'out',root/'pe',root/'u')

if __name__=='__main__':unittest.main()
