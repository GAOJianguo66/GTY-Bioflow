#!/usr/bin/env python3
"""Portable Conda inventory and isolated deployment (stdlib only, Python >=3.10)."""
import argparse
import csv
import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2, ensure_ascii=False) + '\n')
    tmp.replace(path)

def capture(argv, timeout=120):
    try:
        p = subprocess.run(list(map(str, argv)), capture_output=True, text=True,
                           errors='replace', timeout=timeout)
        return {'argv': list(map(str, argv)), 'returncode': p.returncode,
                'stdout': p.stdout, 'stderr': p.stderr}
    except (OSError, subprocess.TimeoutExpired) as e:
        return {'argv': list(map(str, argv)), 'returncode': -1, 'stdout': '', 'stderr': str(e)}

def conda_path(value):
    candidate = value or os.environ.get('CONDA_EXE') or shutil.which('conda')
    found = shutil.which(candidate) if candidate else None
    if not found:
        raise ValueError('找不到 Conda。请先安装/初始化 Miniforge，或指定 --conda /绝对路径/conda。')
    return str(Path(found).absolute())

def manifest(path):
    data = json.loads(Path(path).read_text())
    if data.get('schema_version') != 1 or not data.get('profiles'):
        raise ValueError('不支持的部署清单')
    for key, profile in data['profiles'].items():
        if not re.fullmatch(r'[a-z][a-z0-9_]*', key):
            raise ValueError('非法 profile 名称')
        if not profile.get('specs') or not all(isinstance(x,str) and not x.startswith('-') for x in profile['specs']):
            raise ValueError('每个 profile 必须指定 specs')
    return data

def inventory(conda, prefix):
    result = capture([conda, 'list', '-p', str(prefix), '--json'])
    if result['returncode']:
        return {}, result
    try:
        return {p['name']: p for p in json.loads(result['stdout'])}, result
    except (ValueError, KeyError, TypeError) as e:
        result['returncode'] = -1
        result['stderr'] += '\nInvalid conda list JSON: ' + str(e)
        return {}, result

def package_check(packages, profile):
    return [{'package': name, 'expected': version,
             'actual': packages.get(name, {}).get('version'),
             'status': ('missing' if name not in packages else
                        'match' if packages[name]['version'] == version else 'different')}
            for name, version in profile.get('pins', {}).items()]

def probe(tool, conda=None, prefix=None, timeout=90):
    exe = tool['exe']
    pre = [conda, 'run', '--no-capture-output', '-p', str(prefix)] if prefix else []
    if prefix:
        lookup = capture(pre + [sys.executable, '-c',
            'import shutil,sys; p=shutil.which(sys.argv[1]); print(p or ""); sys.exit(0 if p else 2)', exe], timeout)
        lines = lookup['stdout'].strip().splitlines()
        resolved = lines[-1] if not lookup['returncode'] and lines else None
    else:
        resolved = shutil.which(exe)
    if not resolved:
        return {'tool': exe, 'path': None, 'status': 'missing'}
    result = capture(pre + [resolved, *tool['args']], timeout)
    # Several bioinformatics tools intentionally return 1 for help/version.
    ok = result['returncode'] in tool.get('ok_codes', [0])
    if prefix and not Path(resolved).absolute().is_relative_to(Path(prefix).absolute()):
        ok = False  # Reject tools inherited from another PATH environment.
    return {'tool': exe, 'path': resolved, 'status': 'probe_ok' if ok else 'probe_failed', **result}

def site_template(conda, envs):
    return {'conda': conda, 'environments': envs,
            'databases': {'eggnog':'/CHANGE_ME/eggnog', 'gtdbtk':'/CHANGE_ME/gtdbtk',
                          'checkm2':'/CHANGE_ME/checkm2.dmnd', 'sortmerna':['/CHANGE_ME/sortmerna.fasta']},
            'executables': {'interproscan':'/CHANGE_ME/interproscan/interproscan.sh'}}

def unique_output(path):
    path = Path(path).expanduser().absolute()
    if path.exists() and any(path.iterdir()):
        raise ValueError(f'输出目录非空，避免覆盖已有记录，请换一个 --out：{path}')
    path.mkdir(parents=True, exist_ok=True)
    return path

def scan(args, data, conda):
    out = unique_output(args.out)
    result = capture([conda, 'env', 'list', '--json'])
    if result['returncode']:
        write_json(out/'conda_error.json', result)
        raise ValueError('无法枚举 Conda 环境，见 conda_error.json')
    prefixes = sorted(set(json.loads(result['stdout'])['envs']))
    report = {'generated_at': datetime.datetime.now(datetime.timezone.utc).isoformat(),
              'conda': conda, 'active_prefix': os.environ.get('CONDA_PREFIX'),
              'current_path_tools': [], 'environments': {}, 'candidates': {}}
    tools = {t['exe']:t for p in data['profiles'].values() for t in p['tools']}
    for tool in tools.values():
        report['current_path_tools'].append(probe(tool, timeout=args.timeout))
    if args.interproscan:
        report['external_interproscan'] = probe({'exe':args.interproscan,'args':['--version'],'ok_codes':[0]}, timeout=args.timeout)
    rows = []
    for prefix in prefixes:
        print('SCAN', prefix, flush=True)
        packages, raw = inventory(conda, prefix)
        record = {'packages': packages, 'inventory': raw, 'profiles': {}, 'tools': []}
        relevant = {}
        for name, profile in data['profiles'].items():
            checks = package_check(packages, profile)
            record['profiles'][name] = checks
            for check in checks:
                rows.append({'environment':prefix, 'profile':name, **check})
            if checks and all(c['status']=='match' for c in checks):
                report['candidates'].setdefault(name, []).append(prefix)
            if any(c['status']!='missing' for c in checks):
                relevant.update({t['exe']: t for t in profile['tools']})
        for tool in relevant.values():
            record['tools'].append(probe(tool, conda, prefix, args.timeout))
        report['environments'][prefix] = record
    envs = {}
    for name, profile in data['profiles'].items():
        candidates = report['candidates'].get(name, [])
        for role in profile['roles']:
            envs[role] = candidates[0] if len(candidates)==1 else 'MISSING_'+name
    tool_rows = []
    for prefix, records in [('CURRENT_PATH', report['current_path_tools'])] + [(p,r['tools']) for p,r in report['environments'].items()]:
        for record in records:
            tool_rows.append({'environment':prefix,'tool':record['tool'],'path':record.get('path'),'status':record['status'],'version_output':(record.get('stdout','')+' '+record.get('stderr','')).replace('\n',' ')[:1500]})
    with (out/'tool_versions.tsv').open('w',newline='') as f:
        writer=csv.DictWriter(f,['environment','tool','path','status','version_output'],delimiter='\t');writer.writeheader();writer.writerows(tool_rows)
    write_json(out/'inventory.json', report)
    write_json(out/'site.candidate.yml', site_template(conda, envs))
    with (out/'package_comparison.tsv').open('w', newline='') as f:
        fields = ['environment','profile','package','expected','actual','status']
        writer=csv.DictWriter(f, fields, delimiter='\t'); writer.writeheader(); writer.writerows(rows)
    print(f'检查结果：{out}\nsite.candidate.yml 仅为候选配置；MISSING、版本差异和数据库路径必须人工核对。')
    return 0

def prepare(args, data, conda):
    root = Path(args.prefix_root).expanduser().absolute()
    profiles = args.profiles.split(',') if args.profiles else list(data['profiles'])
    unknown = set(profiles)-data['profiles'].keys()
    if unknown:
        raise ValueError('未知 profiles: '+','.join(sorted(unknown)))
    out = unique_output(args.out)
    write_json(out/'manifest.json', data)
    envs = {}; commands = []
    for name in profiles:
        profile = data['profiles'][name]
        prefix = root/name
        if prefix.exists():
            raise ValueError(f'目标环境已存在，拒绝修改：{prefix}；使用 scan 检查复用，或另选 --prefix-root。')
        argv = [conda, 'create', '-y', '-p', str(prefix), '--override-channels',
                '-c', 'conda-forge', '-c', 'bioconda', '--strict-channel-priority', *profile['specs']]
        commands.append({'profile':name,'prefix':str(prefix),'argv':argv})
        for role in profile['roles']:
            envs[role] = str(prefix)
    for name, profile in data['profiles'].items():
        for role in profile['roles']:
            envs.setdefault(role, 'MISSING_'+name)
    write_json(out/'site.yml', site_template(conda, envs))
    write_json(out/'plan.json', {'commands':commands,'manifest':data,'conda':conda})
    failures = []
    for command in commands:
        print('SOLVE', command['profile'], flush=True)
        result = capture(command['argv']+['--dry-run','--json'], args.solve_timeout)
        write_json(out/(command['profile']+'.solve.json'), result)
        if result['returncode']:
            failures.append(command['profile'])
    if failures:
        raise ValueError('以下环境固定版本无法解析：'+','.join(failures)+'。未安装任何环境；查看 *.solve.json，不会自动降级或换最新版。')
    write_json(out/'ready.json', {'plan_sha256': hashlib.sha256((out/'plan.json').read_bytes()).hexdigest()})
    print(f'全部解析通过。部署计划：{out}/plan.json\n安装：bash {ROOT}/DEPLOY.sh install --plan {out}/plan.json')
    return 0

def install(args):
    path = Path(args.plan).expanduser().absolute()
    data = json.loads(path.read_text()); out = path.parent
    ready = json.loads((out/'ready.json').read_text())
    if hashlib.sha256(path.read_bytes()).hexdigest()!=ready['plan_sha256']:
        raise ValueError('计划在解析后被修改，请重新生成 plan。')
    receipt_path = out/'installed.json'
    receipts = json.loads(receipt_path.read_text()) if receipt_path.exists() else {}
    for command in data['commands']:
        name=command['profile']; prefix=Path(command['prefix'])
        if name in receipts:
            packages,raw=inventory(data['conda'],prefix)
            if raw['returncode'] or packages != receipts[name]['packages']:
                raise ValueError(f'{name} 已安装环境发生变化；停止，避免混用。')
            probes=[probe(t,data['conda'],prefix) for t in data['manifest']['profiles'][name]['tools']]
            write_json(out/(name+'.tools.json'),probes)
            if any(t['status']!='probe_ok' for t in probes):
                raise ValueError(f'{name} 已安装但软件探测仍失败，请查看 tools.json')
            print('VERIFIED SKIP', name, flush=True)
            continue
        if prefix.exists():
            raise ValueError(f'未确认的已有/部分安装环境：{prefix}。不会删除；检查后另选 prefix-root 重新 plan。')
        print('INSTALL',name,flush=True)
        with (out/(name+'.install.log')).open('w') as log:
            p=subprocess.run(command['argv'], stdout=log, stderr=subprocess.STDOUT)
        if p.returncode:
            raise ValueError(f'{name} 安装失败，见 {name}.install.log。已完成环境保留。')
        packages,raw=inventory(data['conda'],prefix)
        checks=package_check(packages,data['manifest']['profiles'][name])
        if raw['returncode'] or any(c['status']!='match' for c in checks):
            write_json(out/(name+'.verification.json'), {'checks':checks,'inventory':raw})
            raise ValueError(f'{name} 安装版本与清单不符，见 verification.json')
        explicit=capture([data['conda'],'list','-p',str(prefix),'--explicit'])
        if explicit['returncode']:
            raise ValueError(f'{name} 无法导出 explicit lock')
        (out/(name+'.explicit.txt')).write_text(explicit['stdout'])
        probes=[probe(t,data['conda'],prefix) for t in data['manifest']['profiles'][name]['tools']]
        write_json(out/(name+'.tools.json'),probes)
        receipts[name]={'prefix':str(prefix),'packages':packages,'tools':probes}
        write_json(receipt_path,receipts)
        if any(t['status']!='probe_ok' for t in probes):
            raise ValueError(f'{name} 软件版本探测存在失败，见 {name}.tools.json；请核查后运行 doctor。')
    print(f'Conda 安装步骤完成。仍须安装 InterProScan 本体和数据库，编辑 {out}/site.yml，并运行项目 doctor。')
    return 0

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='command',required=True)
    for name in ['scan','plan']:
        p=sub.add_parser(name)
        p.add_argument('--conda')
        p.add_argument('--manifest',default=str(ROOT/'deployment/manifest.json'))
        p.add_argument('--out',required=True)
        if name=='scan':
            p.add_argument('--timeout',type=int,default=90)
            p.add_argument('--interproscan',help='外部 InterProScan 脚本的绝对路径')
        else:
            p.add_argument('--prefix-root',required=True)
            p.add_argument('--profiles',help='逗号分隔；默认全部')
            p.add_argument('--solve-timeout',type=int,default=1800)
    p=sub.add_parser('install');p.add_argument('--plan',required=True)
    args=parser.parse_args(argv)
    try:
        if args.command=='install':
            import fcntl
            lock_path=Path(args.plan).expanduser().absolute().parent/'.install.lock'
            with lock_path.open('a') as lock:
                try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
                except BlockingIOError:raise ValueError('同一计划正在安装，请等待原进程结束。')
                return install(args)
        data=manifest(args.manifest);conda=conda_path(args.conda)
        return scan(args,data,conda) if args.command=='scan' else prepare(args,data,conda)
    except (ValueError,OSError,KeyError,TypeError) as e:
        print('ERROR:',e,file=sys.stderr);return 1

if __name__=='__main__': sys.exit(main())
