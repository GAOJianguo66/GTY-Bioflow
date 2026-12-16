"""Read-only server preflight; never installs packages or downloads databases."""
import json
import os
import subprocess
import sys
import re
from pathlib import Path
from .config import STAGES
from .engine import atomic_json
from .helpers import check_fastq

VERSION_ARGS = {
 'fastp':['--version'], 'megahit':['--version'], 'metaspades.py':['--version'],
 'NanoPlot':['--version'], 'filtlong':['--version'], 'flye':['--version'],
 'bowtie2':['--version'], 'bowtie2-build':['--version'], 'samtools':['--version'],
 'pilon':['--version'], 'metabat2':['--help'], 'run_MaxBin.pl':[],
 'SemiBin2':['--version'], 'DAS_Tool':['--version'], 'checkm2':['--version'],
 'dRep':['--version'], 'gtdbtk':['--version'], 'prodigal':['-v'],
 'emapper.py':['--version'], 'interproscan':['--version'],
 'coverm':['--version'], 'sortmerna':['--version'], 'featureCounts':['-v'],
 'cd-hit-est':['-h'], 'salmon':['--version'], 'jgi_summarize_bam_contig_depths':['--help']}

def blockers(cfg,site,samples,until):
    errors = []
    reached = set(STAGES[:STAGES.index(until)+1])
    if 'assembly' in reached and cfg['assembly']['long_reads'] and any(s.data_type=='ONT' for s in samples):
        if cfg['assembly']['ont_mode'] is None:
            errors.append('assembly.ont_mode 未确认：请按测序化学/basecaller 选择 nano-hq / nano-raw / nano-corr')
    if 'rnaseq' in reached and cfg['rnaseq']['enabled']:
        rna = [s for s in samples if s.data_type=='RNA_PE']
        if rna and cfg['rnaseq']['reference'] is None:
            errors.append('rnaseq.reference 未指定')
        for s in rna:
            strand = cfg['rnaseq']['strandedness'].get(s.library_id,s.strandedness)
            if strand not in {'unstranded','forward','reverse'}:
                pass  # Unknown strand permits preprocessing; counting remains deferred.
        if cfg['rnaseq']['remove_rrna'] and any(s.input_stage!='non_rrna' for s in rna):
            if not site['databases']['sortmerna']:
                errors.append('site.yml databases.sortmerna 未填写现有 FASTA 库路径')
    return errors

def capture(argv, timeout=180):
    try:
        p = subprocess.run(list(map(str,argv)),capture_output=True,text=True,timeout=timeout)
        return {'returncode':p.returncode,'stdout':p.stdout,'stderr':p.stderr}
    except (OSError,subprocess.TimeoutExpired) as exc:
        return {'returncode':-1,'stdout':'','stderr':str(exc)}

def doctor(engine,samples,until,read_limit=1000):
    issues = blockers(engine.cfg,engine.site,samples,until)
    tools = {}
    for task in engine.plan + getattr(engine,'contig_plan',[]):
        for pipeline in task['commands']:
            for c in pipeline:
                if c.tool:
                    tools[(c.env,c.tool)] = str(c.argv[5])
    for env, tool in list(tools):
        if tool == 'emapper.py':
            tools[(env, 'git')] = engine.site['executables'].get('git', 'git')
    # When RNA is blocked/unexpanded, still inspect its basic tools without inventing a reference.
    if until == 'rnaseq' and engine.cfg['rnaseq']['enabled'] and any(s.data_type=='RNA_PE' for s in samples):
        for role,tool in [('rnaseq','sortmerna'),('binning','bowtie2'),('binning','samtools')]:
            if tool=='sortmerna' and (not engine.cfg['rnaseq']['remove_rrna'] or not any(s.data_type=='RNA_PE' and s.input_stage!='non_rrna' for s in samples)):
                continue
            tools[(engine.site['environments'][role],tool)] = engine.site['executables'].get(tool,tool)
    report = {'issues':issues,'tools':{},'environments':{},'databases':engine.site['databases'],
              'fastq_check_records':read_limit,'python':sys.version}
    conda = engine.site['conda']
    base = engine.base/'reports'
    base.mkdir(parents=True,exist_ok=True)
    for env in sorted({env for env,tool in tools}):
        print(f'CHECK environment {env}',flush=True)
        r = capture([conda,'list',('-p' if Path(env).is_absolute() else '-n'),env,'--json'])
        report['environments'][env] = r
        if r['returncode'] != 0:
            issues.append(f'conda 环境不可读取: {env}')
        else:
            try:
                report['environments'][env]['packages'] = json.loads(r['stdout'])
            except ValueError:
                issues.append(f'conda list 未返回 JSON: {env}')
        explicit = capture([conda,'list',('-p' if Path(env).is_absolute() else '-n'),env,'--explicit'])
        (base/('env_'+__import__('hashlib').sha256(env.encode()).hexdigest()[:12]+'.explicit.txt')).write_text(explicit['stdout']+explicit['stderr'],encoding='utf-8')
    for (env,tool),exe in tools.items():
        print(f'CHECK {env}: {tool}',flush=True)
        # This exact Python snippet receives the executable as argv, never shell interpolation.
        lookup = capture([conda,'run',('-p' if Path(env).is_absolute() else '-n'),env,sys.executable,'-c',
            'import shutil,sys; p=shutil.which(sys.argv[1]); print(p or ""); sys.exit(0 if p else 2)',exe])
        record = {'executable':exe,'lookup':lookup}
        if lookup['returncode'] != 0:
            issues.append(f'{env}: 找不到/不能执行 {exe}')
        else:
            record['version_probe'] = capture([conda,'run','--no-capture-output',('-p' if Path(env).is_absolute() else '-n'),env,exe,
                                               *VERSION_ARGS.get(tool,['--version'])])
            resolved=lookup['stdout'].strip().splitlines()
            if resolved and Path(resolved[-1]).is_file():
                stat=Path(resolved[-1]).stat()
                record['file_identity']=[resolved[-1],stat.st_size,stat.st_mtime_ns]
            if record['version_probe']['returncode'] in {-1,126,127}:
                issues.append(f'{env}: {tool} 版本探测无法运行或超时')
            if tool in {'SemiBin2','salmon','featureCounts','gtdbtk'}:
                subcommands={'SemiBin2':['single_easy_bin','--help'],'salmon':['index','--help'],'featureCounts':['-h'],'gtdbtk':['classify_wf','--help']}
                h=capture([conda,'run','--no-capture-output',('-p' if Path(env).is_absolute() else '-n'),env,exe,*subcommands[tool]])
                record['capabilities_probe']=h;text=h['stdout']+'\n'+h['stderr']
                required={'SemiBin2':['--sequencing-type','--environment'] if engine.cfg['semibin']['mode']=='pretrained' else ['--sequencing-type','--self-supervised','--epochs','--batch-size'],
                    'salmon':['--keepDuplicates'] if engine.cfg['rnaseq']['salmon_keep_duplicates'] else [],
                    'featureCounts':['--primary','--countReadPairs'],'gtdbtk':[]}[tool]
                for flag in required:
                    if flag not in text:issues.append(f'{tool}: installed help does not confirm {flag}; see capabilities_probe')
            if tool=='interproscan':
                help_result=capture([conda,'run','--no-capture-output',('-p' if Path(env).is_absolute() else '-n'),env,exe,'--help'])
                record['applications_probe']=help_result
                text=help_result['stdout']+'\n'+help_result['stderr']
                available={m.lower() for m in re.findall(r'^\s*([A-Za-z0-9_]+)\s+\([^)]+\)\s*:',text,re.M)}
                if engine.cfg['annotation']['interpro_residue'] and '--enable-tsv-residue-annot' not in text:
                    issues.append('InterProScan help does not confirm --enable-tsv-residue-annot; verify installed version')
                requested=engine.cfg['annotation']['interpro_applications']
                if requested and not available:
                    issues.append('无法从 InterProScan --help 识别成员库；请核实安装版本和帮助输出')
                elif any(x.lower() not in available for x in requested):
                    issues.append(f'InterProScan 配置成员库不可用: {requested}; 本机提供: {sorted(available)}')
        report['tools'][env+'::'+tool] = record
    reached = set(STAGES[:STAGES.index(until)+1])
    dbkeys = []
    if 'mag' in reached and engine.cfg['binning']['enabled']:
        dbkeys += ['checkm2']
        if engine.cfg['mag']['taxonomy']:
            dbkeys += ['gtdbtk']
    if any(tool=='emapper.py' for env,tool in tools):
        dbkeys += ['eggnog']
    for key in dbkeys:
        p = engine.site['databases'][key]
        if p and not Path(p).exists():
            issues.append(f'数据库路径不存在: {key}: {p}')
    if any(tool=='sortmerna' for env,tool in tools):
        for p in engine.site['databases']['sortmerna']:
            if not Path(p).is_file():
                issues.append(f'rRNA FASTA 文件不存在: {p}')
    for s in samples:
        try:
            for p in s.paths():
                if not p.is_file() or p.stat().st_size==0:
                    raise ValueError(f'不存在或为空: {p}')
            check_fastq(s.file1,s.file2,str(read_limit))
        except (ValueError,OSError,EOFError) as exc:
            issues.append(f'{s.library_id}: {exc}')
    # Package identities are retained; upgrades in already-used environments require a new run_id.
    lock = base/'environment_lock.json'
    current = {env:r.get('packages') for env,r in report['environments'].items() if r.get('packages')}
    if lock.exists():
        old = json.loads(lock.read_text())
        for env,pkgs in current.items():
            if env in old and old[env] != pkgs:
                issues.append(f'{env} 软件包已改变；请用新的 run_id，避免跨版本续跑')
    tool_lock=base/'tool_lock.json'
    if tool_lock.exists():
        old=json.loads(tool_lock.read_text())
        for key,value in report['tools'].items():
            if key in old and old[key].get('file_identity')!=value.get('file_identity'):
                issues.append(f'{key} 可执行文件路径或文件状态已改变；请使用新 run_id')
    atomic_json(base/'preflight.json',report)
    return report,current
