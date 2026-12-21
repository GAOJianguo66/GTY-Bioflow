"""Build a separate all-contig gene catalog from a completed MAG run."""
import argparse, csv, json, sys, fcntl, shutil, tempfile
from pathlib import Path
from collections import defaultdict, Counter
APP=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(APP))
from gty.engine import Engine, Command, Pattern, digest, fingerprint
from gty.helpers import fasta, write_fasta
from gty.samples import load_samples
from gty.workflow_v3 import Workflow

SCRIPT=Path(__file__).resolve()
def need(test,msg):
    if not test: raise ValueError(str(msg))
def rows(path,sep='\t'):
    with path.open(encoding='utf-8-sig') as f:
        yield from csv.DictReader(f,delimiter=sep)
def read(p): return json.loads(p.read_text())
def reference(old,refs):
    kept={}
    for r in rows(old/'01_MAG/contig_genome.tsv'):
        cid=r['original_contig_id']
        need(cid not in kept,'代表 MAG 有重复归属，请核对 '+cid)
        kept[cid]=r['genome']
    candidates=defaultdict(set)
    for p in sorted((old/'tasks/collect_bins/bins').glob('*.fa')):
        for h,s in fasta(p): candidates[h.split()[0]].add(p.stem)
    need(kept and candidates,'缺少 MAG 归属')
    grouped=set()
    db=old/'tasks/drep/drep/data_tables/Cdb.csv'
    if db.is_file(): grouped={Path(r['genome']).stem for r in rows(db,',')}
    seen=set()
    with open('reference.fa','w') as fa, open('contig_genome.tsv','w') as m:
        w=csv.writer(m,delimiter='\t')
        w.writerow(['contig_id','genome','assembly','candidate_MAGs','status','length'])
        for p in refs:
            key=p.parent.name.removeprefix('normalize_')
            n=0
            for h,s in fasta(p):
                cid=h.split()[0]
                need(s and cid.startswith(key+'__c') and cid not in seen,cid)
                seen.add(cid)
                n+=1
                bins=candidates.get(cid,set())
                mag=kept.get(cid,'NA')
                if mag!='NA': need(mag in bins,'MAG 来源不符 '+cid)
                status=('representative' if mag!='NA' else 'clustered_not_selected' if bins & grouped
                        else 'other_candidate' if bins else 'outside_collected_bins')
                write_fasta(fa,cid,s)
                w.writerow([cid,mag,key,';'.join(sorted(bins)) or 'NA',status,len(s)])
            need(n,p)
    need(set(kept)<=seen,'代表 MAG 包含未知 contig')
    need(not (set(candidates)-seen),'候选 MAG 中存在未匹配的 contig')
    print(len(seen),'contigs')

class Supplement(Workflow):
    functional_catalog = True
    def d(self,name):
        if name.startswith(('qc_','rrna_')): return self.old/'tasks'/name
        return super().d(name)
    def add(self,name,commands,outputs,inputs=(),description=''):
        if name.startswith('map_rna_'):
            # A planned index is not on disk yet. Track each expected component.
            inputs=[p for item in inputs for p in (
                [Path(item.value.replace('*',suffix)) for suffix in ('1','2','3','4','rev.1','rev.2')]
                if isinstance(item,Pattern) else [item])]
        if name.startswith(('salmon_','map_rna_')) or name in {'index_rna_reference','genes_mags','audit_mags','cdhit_mags','nr_mags','eggnog','interproscan','unified_dna','unified_rna'} or name.startswith(('pooled_dna_','pooled_rna_')):
            return super().add(name,commands,outputs,inputs,description)
    def build(self,old,refs):
        self.old=old
        self.qc()  # resolve old file paths only; add() drops preprocessing tasks
        d=self.d('all_contigs')
        self.mag_ref=d/'reference.fa'
        self.mag_map=d/'contig_genome.tsv'
        files=[old/'01_MAG/contig_genome.tsv',old/'tasks/collect_bins/bins']
        db=old/'tasks/drep/drep/data_tables/Cdb.csv'
        if db.exists(): files.append(db)
        self.e.task('all_contigs',[[Command([sys.executable,SCRIPT,'_reference',old,*refs])]],
                    [self.mag_ref,self.mag_map],[*refs,*files,SCRIPT])
        self.annotation()
        self.quant()
        self.rnaseq()
        need({'nr_mags','unified_dna','salmon_dna_index'}<=self.e.ids,'缺少 DNA 基因定量任务')

def export(old,base,samples,ids,cfg):
    t=base/'tasks'
    dest=base/'deliver'
    tmp=Path(tempfile.mkdtemp(dir=base,prefix='export_'))
    def copy(src,name):
        target=tmp/name
        target.parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(t/src,target)
    copy('all_contigs/contig_genome.tsv','contig_origin.tsv')
    copy('genes_mags/gene_coordinates.tsv','all_gene_coordinates.tsv')
    copy('cdhit_mags/genes.fna','genes.fna')
    for name in ['proteins.faa','gene_coordinates.tsv','cluster_members.tsv']: copy('nr_mags/'+name,name)
    from gty.gene_ids import aliases
    aliases(tmp,samples)
    from gty.report import annotation_manifest
    annotation_manifest(base,'contig',tmp/'annotation_inputs.tsv')
    if 'interproscan' in ids:
        for ext in ['tsv','xml','gff3']:
            copy('interproscan/annotation.'+ext,'interpro.'+ext)
    if 'eggnog' in ids: copy('eggnog/annotation.emapper.annotations','eggnog.tsv')
    genome={r['contig_id']:r['genome'] for r in rows(old/'01_MAG/contig_genome.tsv')}
    orig={r['contig_id']:r['original_contig_id'] for r in rows(old/'01_MAG/contig_genome.tsv')}
    previous={r['member_gene']:r['representative_gene'] for r in rows(old/'02_genes/nonredundant/cluster_members.tsv')}
    def key(r,cid): return (cid,r['start'],r['end'],r['strand'])
    by_position=defaultdict(list)
    for r in rows(old/'02_genes/gene_coordinates.tsv'):
        by_position[key(r,orig[r['contig_id']])].append((r['gene_id'],genome[r['contig_id']]))
    reps={r['gene_id'] for r in rows(tmp/'gene_coordinates.tsv')}
    need(reps,'空基因目录')
    match={}
    for r in rows(tmp/'all_gene_coordinates.tsv'):
        k=key(r,r['contig_id'])
        if k in by_position: match[r['gene_id']]=by_position.pop(k)
    count=Counter()
    with (tmp/'MAG_gene_links.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['contig_catalog_rep','contig_gene','MAG_gene','MAG_catalog_rep','match','direct_MAG'])
        for r in rows(tmp/'cluster_members.tsv'):
            g=r['member_gene']
            need(r['representative_gene'] in reps,g)
            count['all_genes']+=1
            for mg,mag in match.get(g,[]):
                w.writerow([r['representative_gene'],g,mg,previous[mg],'same_contig_coordinates_strand',mag])
                count['matched_MAG_genes']+=1
        for group in by_position.values():
            for mg,mag in group:
                w.writerow(['NA','NA',mg,previous[mg],'no_exact_coordinate_match',mag])
                count['unmatched_MAG_genes']+=1
    need(count['matched_MAG_genes']+count['unmatched_MAG_genes']==len(previous),'MAG 关联记录不完整')
    count['representatives']=len(reps)
    del orig,genome,previous,by_position,match
    for kind in ['dna','rna']:
        if 'unified_'+kind not in ids: continue
        for metric in ['NumReads','TPM']:
            name=kind+'_'+metric+'.tsv'
            copy('unified_'+kind+'/'+metric+'.tsv',name)
            remaining=reps.copy()
            for r in rows(tmp/name): remaining.remove(r['gene_id'])
            need(not remaining,name+' 缺少代表基因')
    pairs=cfg.get('activity',{}).get('pairs',{})
    if pairs and 'unified_rna' in ids:
        from gty.activity import transcription_ratio
        transcription_ratio(tmp/'dna_TPM.tsv',tmp/'rna_TPM.tsv',tmp/'RNA_DNA_TPM_ratio.tsv',
                            pairs,cfg['activity']['minimum_dna_tpm'])
    from gty.catalog import finish_catalog
    finish_catalog(old,base,tmp,ids,reps)
    from gty.delivery import supplement_reports
    supplement_reports(old,base,tmp,ids,reps)
    count['annotation_tasks']=sorted(ids & {'eggnog','interproscan'})
    (tmp/'summary.json').write_text(json.dumps(count,indent=2))
    (tmp/'README.txt').write_text("""全量目录包含原项目 通过长度过滤的全部组装 contig。genes.fna 与 proteins.faa 为非冗余代表序列。
cluster_members.tsv 按 member_gene 连接 all_gene_coordinates.tsv，按 representative_gene 连接注释和定量。
MAG 列只表示实际保留的代表 MAG。NA 可在 contig_origin.tsv 查询候选 MAG。
outside_collected_bins 表示未进入收集的候选集合。other_candidate 不推断淘汰原因。
MAG_gene_links.tsv 只记录旧 MAG 基因与新目录的同 contig、同坐标、同链对应，未匹配单列。
本版功能注释和 Salmon 定量只使用全 contig 目录。RNA 回贴另见 rna_mapping.tsv。孤端 reads 按原项目配置处理。
short_IDs.tsv 给出短名和原始 ID。cluster_origins.tsv 中的样品是组装来源，定量请查 TPM 和 NumReads。
""")
    if dest.exists():
        need((dest/'summary.json').exists(),'未知交付目录，停止')
        dest.rename(base/('previous_'+tmp.name))
    tmp.rename(dest)
    print('完成',dest,dict(count))

def entry(argv):
    from gty.samples import ID
    parser = argparse.ArgumentParser(prog='RUN.sh contigs', description='对已完成的 MAG 项目补跑全 contig 基因分析')
    parser.add_argument('--workdir',type=Path,required=True)
    parser.add_argument('--output-dir',default='results')
    parser.add_argument('--source',required=True,help='原 MAG 项目的 run_id')
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check',action='store_true')
    mode.add_argument('--run',action='store_true')
    args=parser.parse_args(argv)
    work=args.workdir.expanduser().resolve()
    output=(work/args.output_dir).resolve()
    need(ID.fullmatch(args.source) and '..' not in args.source,'非法 run_id')
    need(output!=work and output.is_relative_to(work),'非法输出目录')
    old=output/args.source
    base=output/(args.source+'_contig')
    need(old.is_dir() and not old.is_symlink() and not base.is_symlink(),'原目录不存在或目录冲突')
    with (old/'run.lock').open('rb') as lock:
        fcntl.flock(lock,fcntl.LOCK_SH|fcntl.LOCK_NB)
        run(work,old,base,args.check)
    return 0

def run(work,old,base,check):
    from gty.engine import atomic_json
    from gty import __version__
    configs=sorted((old/'reports').glob('configuration_*.json'))
    need(configs,'缺少原运行的配置快照')
    snap=read(configs[-1])
    cfg,site=snap['project'],snap['site']
    need(cfg['run_id']==old.name and (work/cfg['output_dir']).resolve()==old.parent,'快照与原目录不一致')
    cfg['run_id']=base.name
    samples=load_samples(old/'reports/samples.resolved.tsv',work,False)
    done=set(read(old/'reports/scheduler.json')['completed'])
    names=sorted(n for n in done if n.startswith(('normalize_short_','normalize_long_')))
    need(all(Path(n).name==n for n in names),'非法组装任务名')
    required={'nr_mags','collect_bins','mag_reference','genes_mags'}
    if cfg['rnaseq']['enabled'] and any(s.data_type=='RNA_PE' for s in samples):
        required.update('map_rna_'+s.library_id for s in samples if s.data_type=='RNA_PE')
    need(names and (set(names)|required) <= done,'原项目缺少任务 '+str(sorted((set(names)|required)-done)))
    refs=[old/'tasks'/n/'contigs.fa' for n in names]
    e=Engine(work,cfg,site,execute=True,retry=True,defer=True)
    e.code_hash=digest([e.code_hash,SCRIPT.read_text()])
    Supplement(e,samples).build(old,refs)
    if cfg['rnaseq']['enabled'] and any(s.data_type=='RNA_PE' for s in samples):
        need('unified_rna' in e.ids and 'index_rna_reference' in e.ids,'补跑计划缺少 RNA')
    checked=set()
    produced=set()
    for task in e.plan:
        for path in task['inputs']:
            if path.is_relative_to(base):
                need(path in produced, '计划缺少上游输出 '+str(path))
        produced.update(task['outputs'])
    for r in e.plan:
        for p in r['outputs']: need(p.is_relative_to(e.directory(r['id'])),p)
        for p in r['inputs']:
            if p.is_relative_to(base): continue
            need(p.exists(),p)
            if p.is_relative_to(old/'tasks'):
                n=p.relative_to(old/'tasks').parts[0]
                if n in checked: continue
                st=read(old/'tasks'/n/'state.json')
                need(st['status']=='success' and st['output_fingerprint']==fingerprint(st['outputs']),n+' 原结果已变化')
                checked.add(n)
    for name in ['01_MAG/contig_genome.tsv','02_genes/nonredundant/cluster_members.tsv','02_genes/gene_coordinates.tsv']:
        need((old/name).is_file(),name)
    identity={'source':str(old),'configuration':digest([cfg,site]),'version':__version__,
              'source_version':snap.get('version'),'sample_sheet':digest([vars(s) for s in samples])}
    tag=base/'source.json'
    if base.exists() and any(base.iterdir()):
        need(tag.is_file() and read(tag)==identity,'补跑目录已由其他版本或配置使用，请先归档')
    print('组装数',len(refs),'文库数',len(samples),'任务数',len(e.plan),'磁盘可用 GiB',shutil.disk_usage(work).free//2**30)
    print('使用原项目的过滤、聚类、定量配置。输出',base)
    if check: return print('输入与计划检查通过，未运行外部软件')
    base.mkdir(exist_ok=True)
    with (base/'run.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        atomic_json(tag,identity)
        e.save_plan()
        for record in e.plan:
            print('CONTIG',record['id'],flush=True)
            e.execute_task(record)
        from gty.report import make_report
        for name in ('tool_lock.json','environment_lock.json','preflight.json'):
            if (old/'reports'/name).is_file() and snap.get('version')==__version__:
                shutil.copyfile(old/'reports'/name,base/'reports'/name)
        make_report(base,cfg['report']['references'])
        shutil.copyfile(APP/'QUANTIFICATION_METHODS.md',base/'reports/quantification_methods.md')
        export(old,base,samples,e.ids,cfg)
        atomic_json(base/'reports/scheduler.json',{'completed':sorted(e.ids),'failed_or_blocked':{}})
        print('结果导航',base/'deliver/OUTPUTS.md')
        print('全 contig 基因、注释与定量',base/'deliver')
        print('全 contig 序列',base/'tasks/all_contigs/reference.fa')
        if 'unified_rna' in e.ids:
            print('RNA 对全 contig 的回贴路径表',base/'deliver/rna_mapping.tsv')

if __name__=='__main__':
    if sys.argv[1:2]==['_reference']:
        reference(Path(sys.argv[2]),list(map(Path,sys.argv[3:])))
    else:
        sys.exit(entry(sys.argv[1:]))
