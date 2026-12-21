import argparse
import fcntl
import json
import sys
import time
import signal
from pathlib import Path
from . import __version__
from .config import ROOT,STAGES,load_config
from .samples import load_samples,write_samples
from .engine import Engine,atomic_json
from .workflow_v3 import Workflow
from .doctor import doctor
from .report import make_report

def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ['contigs']:
        from .contigs import entry as supplement
        return supplement(argv[1:])
    p=argparse.ArgumentParser(epilog='补跑全 contig 基因目录请用 RUN.sh contigs --help',description='GTY Bioflow: project-local reproducible metagenome/metatranscriptome analysis')
    p.add_argument('--version',action='version',version=__version__)
    sub=p.add_subparsers(dest='command',required=True)
    for command in ['validate','plan','doctor','run','report','query']:
        q=sub.add_parser(command)
        q.add_argument('--workdir',required=True,help='项目工作目录，不是软件目录')
        q.add_argument('--config',default='project.yml',help='相对 workdir 或绝对路径')
        q.add_argument('--site',default=str(ROOT/'config/site.yml'))
        if command in {'plan','doctor','run'}:
            q.add_argument('--until',choices=STAGES,default='rnaseq')
        if command in {'validate','doctor','run'}:
            q.add_argument('--read-check',type=int,default=1000,help='每个文库检查前 N 对 FASTQ；0 为全量')
        if command=='query':
            for flag in ['mag','gene','ko','ec','keyword']:q.add_argument('--'+flag)
            q.add_argument('--out',required=True)
            q.add_argument('--combined',action='store_true')
        if command=='validate':q.add_argument('--check-files',action='store_true')
        if command=='run':q.add_argument('--retry-failed',action='store_true',help='归档失败任务目录后重试，不覆盖成功结果')
    args=p.parse_args(argv)
    workdir=Path(args.workdir).expanduser().resolve()
    if not workdir.is_dir():
        raise ValueError('工作目录不存在')
    if getattr(args,'read_check',0)<0:
        raise ValueError('--read-check 不能为负数')
    cfg,site=load_config(workdir/args.config,Path(args.site).expanduser().resolve())
    if args.command=='query':
        from .results import query
        e=Engine(workdir,cfg,site)
        print(query(e.base,workdir/args.out,args.mag,args.gene,args.ko,args.ec,args.keyword,args.combined))
        return 0
    if args.command=='report':
        e=Engine(workdir,cfg,site)
        from .results import export_results
        e.base.mkdir(parents=True,exist_ok=True)
        with (e.base/'run.lock').open('a') as lock:
            try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:raise ValueError('Run is active; wait before rebuilding results')
            print(make_report(e.base,cfg['report']['references']))
            print(export_results(e.base))
            from .final_tables import finalize
            finalize(e.base, cfg)
        return 0
    samples=load_samples(workdir/cfg['samples'],workdir,
                         args.command in {'run'} or getattr(args,'check_files',False))
    if args.command=='validate':
        if args.check_files:
            from .helpers import check_fastq
            for s in samples:check_fastq(s.file1,s.file2,str(args.read_check))
        print(f'OK: {len(samples)} libraries; {len({s.sample_id for s in samples})} biological samples')
        print('File contents checked' if args.check_files else 'Table-only validation; server paths not checked')
        return 0
    # Always construct the entire requested stage range before starting expensive commands.
    e=Engine(workdir,cfg,site)
    workflow=Workflow(e,samples)
    workflow.run(args.until)
    full=args.until=='rnaseq' and cfg['contigs']['enabled']
    if full:
        if 'nr_mags' not in e.ids or not cfg['quantification']['dna']:
            raise ValueError('全 contig 分析需要主项目 MAG 及 DNA 定量。若只运行部分分析，请显式设置 contigs.enabled: false')
        from .contigs import Supplement
        target=e.base.with_name(e.base.name+'_contig')
        preview=Engine(workdir,dict(cfg,run_id=target.name),site)
        Supplement(preview,samples).build(e.base,[workflow.assemblies[k]['reference'] for k in sorted(workflow.assemblies)])
        e.contig_plan=preview.plan
        e.note('主流程完成后将顺序执行全 contig 分析，结果目录 '+str(target/'deliver'))
        if target.is_symlink() or (target.exists() and any(target.iterdir()) and not (target/'source.json').is_file()):
            raise ValueError('全 contig 输出目录冲突，请先归档 '+str(target))
    e.base.mkdir(parents=True,exist_ok=True)
    with (e.base/'run.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise ValueError('同一 run_id 已有命令运行，请勿并发写入')
        sheet=e.base/'reports/samples.resolved.tsv'
        if sheet.is_file() and (e.base/'tasks').exists():
            old_codes={s.sample_id:s.sample_code for s in load_samples(sheet,workdir)}
            if old_codes!={s.sample_id:s.sample_code for s in samples}:
                raise ValueError('样品编码与原运行不符。请沿用原 sample_code 或新建 run_id')
        plan=e.save_plan()
        if full:
            atomic_json(sheet.parent/'contig_plan.json',{'tasks':preview.plan,'destination':target})
            print('CONTIG PLAN:',len(preview.plan),'tasks;',sheet.parent/'contig_plan.json',flush=True)
        write_samples(samples,sheet)
        import csv
        with (sheet.parent/'sample_quality.tsv').open('w',newline='') as stream:
            writer=csv.writer(stream,delimiter='\t')
            fields=['sample_id','library_id','sample_code','quality_note','concentration_ng_ul','volume_ul','total_ng']
            writer.writerow(fields+['calculated_ng','review'])
            for s in samples:
                calc=float(s.concentration_ng_ul)*float(s.volume_ul) if s.concentration_ng_ul and s.volume_ul else None
                flag='check_total' if calc is not None and s.total_ng and abs(float(s.total_ng)-calc)>max(1e-8,0.01*calc) else ''
                writer.writerow([getattr(s,k) for k in fields]+[calc,flag])
        if args.command=='plan':
            print(f'Planned {len(e.plan)} tasks. No analysis commands executed.\n{plan}')
            return 0
        preflight,envs=doctor(e,samples,args.until,args.read_check)
        if preflight['issues']:
            for issue in preflight['issues']:print('BLOCK:',issue,file=sys.stderr)
            print('See '+str(e.base/'reports/preflight.json'),file=sys.stderr)
            return 2
        if args.command=='doctor':
            print('Preflight passed; this does not replace a real-data pilot run.')
            return 0
        locks=e.base/'reports/environment_lock.json'
        previous=json.loads(locks.read_text()) if locks.exists() else {}
        atomic_json(locks,dict(previous,**envs))
        tool_lock=e.base/'reports/tool_lock.json'
        previous_tools=json.loads(tool_lock.read_text()) if tool_lock.exists() else {}
        atomic_json(tool_lock,dict(previous_tools,**preflight['tools']))
        atomic_json(e.base/'reports'/f'configuration_{time.time_ns()}.json',{'project':cfg,'site':site,'version':__version__})
        runner=Engine(workdir,cfg,site,execute=True,retry=args.retry_failed,defer=True)
        try:
            Workflow(runner,samples).run(args.until)
            runner.run_pending()
        finally:
            make_report(runner.base,cfg['report']['references'])
        from .results import export_results
        export_results(runner.base)
        from .final_tables import finalize
        finalize(runner.base, cfg)
        if full:
            from .contigs import run as run_contigs
            print('MAG 结果已导出，开始全 contig 分析',flush=True)
            run_contigs(workdir,runner.base,target,False)
            print('全 contig 功能注释和定量目录',target/'deliver')
        print('结果导航',runner.base/'RESULTS_README.md')
        if (runner.base/'01_MAG/members').exists():
            print('每个代表 MAG 的完整 CDS 与蛋白',runner.base/'01_MAG/members')
        print('Completed requested stages. Reports: '+str(runner.base/'reports'))
        return 0

def entry():
    def interrupted(signum, frame):
        raise KeyboardInterrupt()
    signal.signal(signal.SIGTERM, interrupted)
    try:
        return main()
    except KeyboardInterrupt:
        print('Interrupted; completed tasks retained. Inspect failed task logs before retry.',file=sys.stderr)
        return 130
    except (ValueError,RuntimeError,OSError,KeyError) as exc:
        print('ERROR: '+str(exc),file=sys.stderr)
        return 2
