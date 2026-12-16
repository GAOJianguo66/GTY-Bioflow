"""Report only successful tasks; never describe a planned command as completed."""
import csv
import json
import re
import shlex
from collections import defaultdict
from pathlib import Path
from .config import ROOT
from .engine import atomic_json

TOOL_REFS = {
 'cd-hit-est':['cdhit'], 'fastp':['fastp'], 'megahit':['megahit'], 'metaspades.py':['metaspades'],
 'NanoPlot':['nanoplot','nanopack2'], 'filtlong':['filtlong'], 'flye':['flye'],
 'bowtie2':['bowtie2'], 'bowtie2-build':['bowtie2'], 'samtools':['samtools'],
 'pilon':['pilon'], 'metabat2':['metabat2'], 'jgi_summarize_bam_contig_depths':['metabat2'],
 'run_MaxBin.pl':['maxbin2'], 'SemiBin2':['semibin2'], 'DAS_Tool':['das_tool','diamond'],
 'checkm2':['checkm2'], 'dRep':['drep'], 'gtdbtk':['gtdbtk'], 'prodigal':['prodigal'],
 'emapper.py':['eggnog','diamond'], 'interproscan':['interproscan'], 'coverm':['coverm'],
 'sortmerna':['sortmerna'], 'featureCounts':['featurecounts'], 'salmon':['salmon']}
PACKAGES = {'cd-hit-est':'cd-hit','metaspades.py':'spades','NanoPlot':'nanoplot','run_MaxBin.pl':'maxbin2',
 'SemiBin2':'semibin','DAS_Tool':'das_tool','jgi_summarize_bam_contig_depths':'metabat2',
 'bowtie2-build':'bowtie2','featureCounts':'subread','emapper.py':'eggnog-mapper'}

def tool_version(env,tool,preflight):
    packages = preflight.get('environments',{}).get(env,{}).get('packages',[])
    key = PACKAGES.get(tool,tool.lower())
    for p in packages:
        if p['name'].lower() == key.lower():
            return str(p['version'])
    probe = preflight.get('tools',{}).get(env+'::'+tool,{}).get('version_probe',{})
    text = probe.get('stdout','')+'\n'+probe.get('stderr','')
    m = re.search(r'(?i)(?:version|\bv|interproscan[- ])\s*(\d+\.\d+(?:[.\w-]*))',text)
    return m.group(1) if m else 'unresolved; inspect preflight.json'

def make_report(base, references=True):
    base=Path(base)
    out=base/'reports';out.mkdir(parents=True,exist_ok=True)
    preflight={}
    if (out/'preflight.json').exists():
        preflight=json.loads((out/'preflight.json').read_text())
    # A later failed preflight must not relabel old outputs with newly installed versions.
    if (out/'tool_lock.json').exists():
        preflight['tools']=json.loads((out/'tool_lock.json').read_text())
    if (out/'environment_lock.json').exists():
        preflight['environments']={env:{'packages':pkgs} for env,pkgs in
            json.loads((out/'environment_lock.json').read_text()).items()}
    states=[]
    for p in sorted((base/'tasks').glob('*/state.json')):
        states.append(json.loads(p.read_text()))
    successful=[s for s in states if s['status']=='success']
    atomic_json(out/'empty_bins.json',{s['id']:s['empty_reason'] for s in successful if s.get('empty_reason')})
    plan=json.loads((out/'plan.json').read_text()) if (out/'plan.json').exists() else {}
    missing=sorted({t['id'] for t in plan.get('tasks',[])}-{s['id'] for s in states})
    atomic_json(out/'run_summary.json', {'completed':len(successful),'not_started':missing,'planning_notes':plan.get('notes',[]),
        'failed_or_interrupted':[s['id'] for s in states if s['status']!='success'],
        'tasks':[{'id':s['id'],'status':s['status'],'description':s['description'],'outputs':s['outputs']} for s in states]})
    groups=defaultdict(list);used=set();versions={}
    with (out/'commands.tsv').open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['task','environment','tool','argv','stdout','environment_overrides'])
        for s in successful:
            groups[s['description']].append(s)
            for c in s.get('executed_commands',[]):
                w.writerow([s['id'],c['env'],c['tool'],shlex.join(c['argv']),c.get('stdout',''),json.dumps(c.get('variables',{}))])
                if c['tool']:
                    used.add(c['tool']);versions[(c['env'],c['tool'])]=tool_version(c['env'],c['tool'],preflight)
    registry=json.loads((ROOT/'config/citations.json').read_text())
    refkeys=set()
    for t in used:
        refkeys.update(TOOL_REFS.get(t,[]))
    if any(t=='fastp' and re.match(r'^[1-9]\d*\.',v) for (env,t),v in versions.items()):
        refkeys.add('fastp1')
    with (out/'tool_versions.tsv').open('w',encoding='utf-8') as f:
        f.write('environment\ttool\tversion\n')
        for (env,t),v in sorted(versions.items()):f.write(f'{env}\t{t}\t{v}\n')
    with (out/'methods.txt').open('w',encoding='utf-8') as f:
        f.write('METHODS DRAFT — successful tasks only; review before manuscript submission.\n')
        f.write('Exact commands, including non-default parameters and file paths, are in commands.tsv.\n')
        f.write('Database paths and environment inventories are recorded in preflight.json.\n')
        for task in successful:
            if task.get('empty_reason'):
                f.write('Empty result: '+task['id']+' ('+task['empty_reason']+'). No bins contributed by this task.\n')
        if not successful:f.write('\nNo completed analysis tasks. Planning/preflight is not a biological analysis.\n')
        for desc, tasks in groups.items():
            refs=set(); names=set()
            for s in tasks:
                for c in s.get('executed_commands',[]):
                    if c['tool']:
                        t=c['tool'];names.add(f'{t} (v {versions[(c["env"],t)]})')
                        refs.update(TOOL_REFS.get(t,[]))
            links='; '.join(registry[k].get('url','') for k in sorted(refs))
            f.write('\n'+desc+'.\n')
            if names:f.write('Software: '+', '.join(sorted(names))+'. References: '+links+'\n')
            f.write('Completed tasks: '+', '.join(t['id'] for t in tasks)+'\n')
        f.write('\nNo differential-expression test was performed by this pipeline. Estimated gene counts, pooled CDS TPM, RNA/DNA TPM ratios, and genome abundance are distinct quantities. See quantification_methods.md for the exact pooling and ratio definitions.\n')
    if references:
        write_references(out,registry,refkeys)
    return out/'run_summary.json'

def write_references(out,registry,keys):
    with (out/'references.txt').open('w',encoding='utf-8') as txt, (out/'references.ris').open('w',encoding='utf-8') as ris:
        txt.write('References for directly invoked analysis tools and explicitly selected DIAMOND backends in successful tasks.\n')
        txt.write('Conda dependency versions are recorded separately; this is not an exhaustive bibliography of transitive software dependencies.\n\n')
        for key in sorted(keys):
            r=registry[key]
            txt.write(f'[{key}] '+ '; '.join(r.get('authors',[]))+f' ({r.get("year","")}). '+r['title']+'. '+r.get('journal','')+'. '+r.get('url','')+'\n\n')
            ris.write('TY  - '+r.get('type','JOUR')+'\n')
            for a in r.get('authors',[]):ris.write('AU  - '+a+'\n')
            for field,tag in [('title','TI'),('year','PY'),('journal','JO'),('volume','VL'),('issue','IS'),('doi','DO'),('url','UR')]:
                if r.get(field):ris.write(tag+'  - '+str(r[field]).replace('\n',' ')+'\n')
            if r.get('pages'):
                parts=r['pages'].split('-',1)
                ris.write('SP  - '+parts[0]+'\n')
                if len(parts)>1:ris.write('EP  - '+parts[1]+'\n')
            ris.write('ER  - \n\n')


def annotation_manifest(base, catalog, target):
    """Distinguish tool execution from a hit on any given protein."""
    tasks=Path(base)/'tasks'
    with Path(target).open('w',newline='',encoding='utf-8') as out:
        w=csv.writer(out,delimiter='\t')
        w.writerow(['catalog','tool','status','protein_input','output','bytes'])
        for task,tool,name in [('eggnog','emapper.py','annotation.emapper.annotations'),
                               ('interproscan','interproscan','annotation.tsv')]:
            state=tasks/task/'state.json'
            status=json.loads(state.read_text())['status'] if state.is_file() else 'not_run'
            if status!='success':
                w.writerow([catalog,tool,status,'NA','NA','NA'])
                continue
            record=json.loads(state.read_text())
            cmd=next(c for c in record['executed_commands'] if c['tool']==tool)
            src=Path(cmd['argv'][cmd['argv'].index('-i',6)+1])
            if src != tasks/'nr_mags/proteins.faa':
                raise ValueError('Unexpected annotation protein input: '+str(src))
            dst=tasks/task/name
            w.writerow([catalog,tool,status,src.relative_to(base),dst.relative_to(base),dst.stat().st_size])
