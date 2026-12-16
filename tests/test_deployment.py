import importlib.util
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('deploy',ROOT/'deploy.py')
d=importlib.util.module_from_spec(spec);spec.loader.exec_module(d)
class DeploymentTests(unittest.TestCase):
    def test_manifest_and_reference_versions(self):
        m=d.manifest(ROOT/'deployment/manifest.json')
        self.assertEqual(m['profiles']['rrna']['pins']['sortmerna'],'4.3.7')
        roles=[r for p in m['profiles'].values() for r in p['roles']]
        self.assertEqual(len(roles),len(set(roles)))
        self.assertEqual(set(roles),{'qc','assembly','binning','checkm2','taxonomy','annotation','interpro','longread','polish','rnaseq'})
    def test_inventory_failure_is_not_success(self):
        with patch.object(d,'capture',return_value={'returncode':0,'stdout':'not json','stderr':''}):
            packages,result=d.inventory('/conda','/environment')
        self.assertEqual(packages,{})
        self.assertEqual(result['returncode'],-1)
    def test_versions_differ_and_missing(self):
        checks=d.package_check({'x':{'version':'2'}},{'pins':{'x':'1','y':'3'}})
        self.assertEqual([c['status'] for c in checks],['different','missing'])
    def test_solver_failure_never_installs(self):
        import argparse
        with tempfile.TemporaryDirectory(prefix='gty deploy ') as td:
            args=argparse.Namespace(prefix_root=td+'/envs',profiles=None,out=td+'/report',solve_timeout=1)
            data={'profiles':{'one':{'roles':['qc'],'specs':['fastp=1'],'pins':{'fastp':'1'},'tools':[]}}}
            with patch.object(d,'capture',return_value={'returncode':1,'stdout':'','stderr':'no solve'}) as call:
                with self.assertRaises(ValueError):d.prepare(args,data,'/fake conda')
            self.assertEqual(call.call_count,1)
            self.assertIn('--dry-run',call.call_args.args[0])
            self.assertFalse(Path(td+'/envs').exists())
            self.assertFalse(Path(td+'/report/ready.json').exists())
    def test_plan_refuses_existing_environment(self):
        import argparse
        with tempfile.TemporaryDirectory() as td:
            Path(td+'/envs/one').mkdir(parents=True)
            args=argparse.Namespace(prefix_root=td+'/envs',profiles=None,out=td+'/out',solve_timeout=1)
            with patch.object(d,'capture') as call:
                with self.assertRaises(ValueError):d.prepare(args,{'profiles':{'one':{'roles':[],'specs':['x']}}},'/conda')
                call.assert_not_called()
    def test_modified_plan_refused(self):
        import argparse
        with tempfile.TemporaryDirectory() as td:
            path=Path(td)/'plan.json';path.write_text('{}')
            d.write_json(path.parent/'ready.json',{'plan_sha256':'wrong'})
            with patch.object(d.subprocess,'run') as call:
                with self.assertRaises(ValueError):d.install(argparse.Namespace(plan=str(path)))
                call.assert_not_called()
    def test_scan_reports_exact_versions_and_missing_roles(self):
        import argparse
        data={'profiles':{'one':{'pins':{'fastp':'1'},'roles':['qc'],'tools':[]},'two':{'pins':{'salmon':'2'},'roles':['annotation'],'tools':[]}}}
        with tempfile.TemporaryDirectory() as td:
            args=argparse.Namespace(out=td+'/report',timeout=1,interproscan=None)
            with patch.object(d,'capture',return_value={'returncode':0,'stdout':json.dumps({'envs':['/env/a']})}),patch.object(d,'inventory',return_value=({'fastp':{'version':'1'}},{'returncode':0})):
                self.assertEqual(d.scan(args,data,'/conda'),0)
            site=json.loads(Path(td+'/report/site.candidate.yml').read_text())
            self.assertEqual(site['environments']['qc'],'/env/a')
            self.assertEqual(site['environments']['annotation'],'MISSING_two')
    def test_tool_inherited_from_other_environment_is_failure(self):
        values=[{'returncode':0,'stdout':'/other/bin/fastp\n','stderr':''},{'returncode':0,'stdout':'fastp 1','stderr':''}]
        with patch.object(d,'capture',side_effect=values):result=d.probe({'exe':'fastp','args':['--version']},'/conda','/wanted')
        self.assertEqual(result['status'],'probe_failed')
    def test_absolute_environment_prefix_in_analysis_commands(self):
        from gty.engine import Engine
        from gty.config import load_config
        with tempfile.TemporaryDirectory(prefix='space path ') as td:
            path=Path(td);(path/'project.yml').write_text('run_id: test\n')
            site=d.site_template('/conda',{'qc':td+'/env qc'})
            (path/'site.yml').write_text(json.dumps(site))
            cfg,site=load_config(path/'project.yml',path/'site.yml')
            engine=Engine(path,cfg,site)
            command=engine.cmd('qc','fastp',['--version'])
            self.assertEqual(command.argv[3:6],['-p',td+'/env qc','fastp'])
    def test_install_records_lock_and_resumes_without_recreating(self):
        import argparse, hashlib, sys
        with tempfile.TemporaryDirectory(prefix='deploy install ') as td:
            out=Path(td);prefix=out/'env'
            profile={'pins':{'demo':'1'},'tools':[]}
            command={'profile':'demo','prefix':str(prefix),'argv':[sys.executable,'-c','from pathlib import Path; import sys; Path(sys.argv[1]).mkdir()',str(prefix)]}
            plan={'conda':'/fake','manifest':{'profiles':{'demo':profile}},'commands':[command]}
            d.write_json(out/'plan.json',plan)
            d.write_json(out/'ready.json',{'plan_sha256':hashlib.sha256((out/'plan.json').read_bytes()).hexdigest()})
            packages={'demo':{'name':'demo','version':'1'}}
            args=argparse.Namespace(plan=str(out/'plan.json'))
            with patch.object(d,'inventory',return_value=(packages,{'returncode':0})),patch.object(d,'capture',return_value={'returncode':0,'stdout':'@EXPLICIT\nhttps://example.invalid/demo\n'}):
                self.assertEqual(d.install(args),0)
                self.assertTrue(prefix.is_dir())
                self.assertTrue((out/'demo.explicit.txt').is_file())
                self.assertEqual(d.install(args),0)
            with patch.object(d,'inventory',return_value=({'demo':{'version':'2'}},{'returncode':0})):
                with self.assertRaises(ValueError):d.install(args)

if __name__=='__main__':unittest.main()
