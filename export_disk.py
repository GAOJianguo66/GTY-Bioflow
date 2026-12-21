"""Verify and copy a local project and its companion contig analysis to a disk."""
import argparse, csv, hashlib, json, os, shutil, sys, re
from pathlib import Path
from collections import Counter
items={}
optional=[]
def need(ok,msg):
    if not ok: raise SystemExit(str(msg))
def add(path,key,required=True):
    if not path.is_file():
        need(not required,'缺少文件 '+str(path))
        optional.append(key)
        return
    need(path.resolve().is_relative_to(P.resolve()),'文件指向项目外 '+str(path))
    need(key not in items and not any(c in key for c in '\r\n\t\\'),'文件名冲突 '+key)
    items[key]=path
def tree(path,key):
    files=sorted(p for p in path.rglob('*') if p.is_file() and not p.name.startswith('.'))
    need(files,'空目录或目录不存在 '+str(path))
    for p in files: add(p,key+'/'+p.relative_to(path).as_posix())
def gather():
    manifest=A/'reports/scheduler.json'
    done=set(json.loads(manifest.read_text())['completed'])
    assemblies=sorted(n[10:] for n in done if n.startswith(('normalize_short_','normalize_long_')))
    need(assemblies,'未找到组装记录')
    for name in assemblies:
        need(Path(name).name==name,name)
        norm=T/('normalize_'+name)
        dest='04_Assemblies/'+name+'/'
        state=json.loads((norm/'state.json').read_text())
        need(state['status']=='success' and len(state['inputs'])==1,name)
        raw=Path(state['inputs'][0])
        origin=raw.resolve().relative_to(T.resolve()).parts[0]
        need(origin=='assemble_'+name or (name.startswith('long_') and origin.startswith('polish_'+name+'_')),raw)
        add(raw,dest+'before_filter/'+raw.name)
        for f in ['contigs.fa','contig_map.tsv']:add(norm/f,dest+'filtered/'+f)
        for f in ['scaffolds.fasta','assembly_graph_with_scaffolds.gfa','assembly_graph.fastg','contigs.paths','scaffolds.paths']:
            add(raw.parent/f,dest+'assembly_extra/'+f,False)
        add(T/('depth_'+name)/'depth.tsv',dest+'depth.tsv',False)
    for n in ['01_MAG','02_genes','03_qc']:tree(A/n,n)
    for n in ['01_MAG/MAG_integrated.tsv','02_genes/nonredundant/cluster_members.tsv']:
        need(n in items,n)
    if args.include_candidate_mags: tree(T/'collect_bins/bins','07_Relationships/candidate_bins')
    for path in ['collect_bins/bin_sources.tsv','checkm2/checkm2/quality_report.tsv','drep/drep/data_tables/Wdb.csv','drep/drep/data_tables/Cdb.csv']:
        add(T/path,'07_Relationships/'+Path(path).name,not path.endswith('Cdb.csv'))
    for p in sorted((T/'gtdbtk/gtdbtk').glob('gtdbtk.*.summary.tsv')):add(p,'07_Relationships/GTDB_representatives/'+p.name)
    for n in ['annotation_inputs.tsv','methods.txt','references.ris','references.txt','quantification_methods.md','empty_bins.json','excluded_das_'+A.name+'.json','confirmed_zero_metabat.json']:
        add(A/'reports'/n,'08_Methods/'+n,False)
    for p in sorted(T.glob('qc_*/fastp.html')):
        if p.parent.name in done:add(p,'03_qc/fastp/'+p.parent.name+'.html')
    secondary=set(json.loads((B/'reports/scheduler.json').read_text())['completed'])
    for kind in ('dna','rna'):
        if kind=='rna' and 'unified_rna' not in secondary:continue
        for metric in ('TPM','NumReads'):
            key=kind+'_'+metric+'.tsv'
            need((B/'deliver'/key).is_file(),'contig 分析缺少 '+key)
    for source,label in [(A,'02_genes'),(B,'06_Contig_genes')]:
        add(source/'tasks/cdhit_mags/genes.fna.clstr',label+'/genes.fna.clstr')
    for path in ('methods.txt','references.txt','references.ris','tool_versions.tsv'):
        add(B/'reports'/path,'08_Methods/contig/'+path,False)
    for n in sorted(secondary):
        if n.startswith('map_rna_'):
            for f in ['flagstat.txt']+(['alignment.bam','alignment.bam.bai'] if args.include_bam else []):
                add(B/'tasks'/n/f,'06_Contig_genes/RNA_mapping/'+n+'/'+f)
                add(T/n/f,'01_MAG/RNA_mapping/'+n+'/'+f)
    add(A/'RESULTS_README.md','RESULTS_README.md',False)
    tree(B/'deliver','06_Contig_genes')
    for n in ['summary.json','MAG_gene_links.tsv','contig_origin.tsv','genes.fna','proteins.faa','short_IDs.tsv','cluster_origins.tsv']:
        need('06_Contig_genes/'+n in items,'补跑交付文件缺失 '+n)
    add(B/'tasks/all_contigs/reference.fa','06_Contig_genes/all_filtered_contigs.fa')
    for f in ['genes.fna','proteins.faa','proteins.clean.faa','genes.gff','genes.saf','protein_cleanup.tsv']:
        add(B/'tasks/genes_mags'/f,'06_Contig_genes/before_clustering/'+f)
    add(A/'reports/sample_quality.tsv','00_Summary/sample_quality.tsv',False)
    add(A/'reports/tool_versions.tsv','08_Methods/tool_versions.tsv',False)
    # Route generated tables to their disk locations without copying twice.
    original=dict(items)
    items.clear()
    for key,path in original.items():
        folder,_,rest=key.partition('/')
        if folder=='02_genes': key='02_MAG_genes/'+rest
        if key=='01_MAG/MAG_mapping_summary.tsv': key='00_Summary/MAG_mapping_summary.tsv'
        if folder=='06_Contig_genes':
            if rest.startswith(('MAG_members/','MAG_annotations/')):
                key='01_MAG/members/'+rest.split('/',1)[1]
            elif rest in ('gene_MAG_assignment_summary.tsv','gene_MAG_abundance_summary.tsv','others_members.tsv','summary.json','quant_components.tsv','unquantified.tsv'):
                key='00_Summary/'+rest
            elif rest in ('MAG_gene_links.tsv','candidate_contig_genes.tsv','contig_origin.tsv','cluster_members.tsv','cluster_origins.tsv','sample_codes.tsv','assembly_codes.tsv','short_IDs.tsv'):
                key='07_Relationships/'+rest
            elif rest.startswith(('before_clustering/','RNA_mapping/')) or rest in ('all_filtered_contigs.fa','all_gene_coordinates.tsv','rna_mapping.tsv'):
                key='05_Contig_genes/'+rest
            else: key='06_Nonredundant/'+rest
        need(key not in items,'交付文件重名 '+key)
        items[key]=path
    print('组装数',len(assemblies),'文件数',len(items),'可选文件未提供',len(optional))
    sizes=Counter()
    for k,v in items.items():sizes[k.split('/')[0]]+=v.stat().st_size
    for k in sorted(sizes):print(k,round(sizes[k]/2**30,3),'GiB')
    print('合计 %.2f GiB'%(sum(sizes.values())/2**30))
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(4194304),b''): h.update(block)
    return h.hexdigest()
def info(p):
    s=p.stat()
    return s.st_size,s.st_mtime_ns
def copy(d):
    need(d.is_dir(),'目标目录需已存在')
    d=d.resolve()
    need(not d.is_relative_to(P.resolve()),'请选择项目之外的硬盘目录')
    dest=d/('GTY_'+A.name)
    need(not dest.is_symlink(),'目标目录不能是符号链接')
    dest.mkdir(exist_ok=True)
    tmp=dest/'.gty_copy_in_progress'
    need(not tmp.is_symlink(),tmp)
    tmp.mkdir(exist_ok=True)
    import fcntl
    lock=(tmp/'lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    def target(k):
        out=dest/k
        need(out.resolve()==out,'目标路径含符号链接 '+k)
        return out
    total=sum(p.stat().st_size for k,p in items.items() if not target(k).exists())
    need(shutil.disk_usage(d).free>=total+16777216,'硬盘可用空间不足')
    rows=[]
    for i,(k,p) in enumerate(sorted(items.items()),1):
        out=target(k)
        out.parent.mkdir(parents=True,exist_ok=True)
        before=info(p)
        if out.exists():
            need(out.is_file() and out.stat().st_size==before[0],'目标已有不同文件，停止 '+k)
            h=sha(p)
            need(h==sha(out),'目标校验不一致，停止 '+k)
        else:
            part=tmp/'current.part'
            need(not part.is_symlink(),part)
            if part.exists():part.unlink()
            hh=hashlib.sha256()
            with p.open('rb') as src,part.open('xb') as dst:
                for block in iter(lambda:src.read(4194304),b''):
                    hh.update(block)
                    dst.write(block)
                dst.flush()
                os.fsync(dst.fileno())
            h=hh.hexdigest()
            need(info(p)==before and sha(part)==h and not out.exists(),'复制校验失败 '+k)
            part.rename(out)
        need(info(p)==before,'源文件发生变化 '+k)
        rows.append(h+'  '+k+'\n')
        if i%50==0:print('已校验',i,'/',len(items),flush=True)
    for name,body in [('README.txt',README),('SHA256SUMS.txt',''.join(rows))]:
        f=target(name)
        if f.exists():need(f.read_text(encoding='utf8')==body,'已有不同版本 '+name)
        else:
            with f.open('x',encoding='utf8') as handle:handle.write(body)
    print('复制及 SHA256 校验完成',dest,len(rows))
README="""GTY Bioflow 0.5.3 交付导航
00_Summary 质控、MAG 回贴比例、基因簇数量及按文库分组的丰度占比。空文库和未定量基因见 quant_components.tsv 与 unquantified.tsv。
01_MAG 分类和丰度，members/<MAG>/ 含序列、坐标和全 contig 代表注释。proteins.faa 是清理后的蛋白。旧数据可用文件以清单为准。
02_MAG_genes MAG 成员和独立 CDS 聚类，保留同一基因组内的各拷贝。
03_qc 读段质控与比对统计。
04_Assemblies 每个组装过滤前后的序列和 ID 映射。
05_Contig_genes 全部保留的 contig、聚类前基因和蛋白、RNA 比对统计。BAM 按需附带。
06_Nonredundant 全 contig 代表序列、功能注释和定量。原流程说明内的路径以服务器为准。
07_Relationships 聚类、候选记录、短编号、MAG_gene_links.tsv。使用 contig_catalog_rep 连接定量，不能将共享的总丰度重复计入各 MAG。候选基因组仅按需附带。
08_Methods 方法、引用与版本信息。请引用实际使用的工具与数据库。
在交付目录运行 sha256sum -c SHA256SUMS.txt 核查数据文件。
"""
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--include-candidate-mags',action='store_true',help='附带筛选前的候选 MAG FASTA')
    a.add_argument('--include-bam',action='store_true',help='同时交付两套 RNA BAM 和索引')
    a.add_argument('--copy',type=Path,metavar='EXISTING_DISK_DIRECTORY')
    a.add_argument('--workdir',type=Path,required=True)
    a.add_argument('--source',required=True)
    a.add_argument('--output-dir',default='results')
    args=a.parse_args()
    P=args.workdir.expanduser().resolve()
    need(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9._-]*',args.source) and '..' not in args.source,'非法 run_id')
    A=(P/args.output_dir).resolve()/args.source
    B=A.with_name(A.name+'_contig')
    T=A/'tasks'
    need(A.parent!=P and A.parent.is_relative_to(P) and not A.is_symlink() and not B.is_symlink(),'非法项目路径')
    import fcntl
    locks=[]
    for folder in (A,B):
        handle=(folder/'run.lock').open('rb')
        fcntl.flock(handle,fcntl.LOCK_SH|fcntl.LOCK_NB)
        locks.append(handle)
    need(json.loads((B/'source.json').read_text())['source']==str(A),'补跑与主项目不一致')
    gather()
    if args.copy:copy(args.copy)
    else:print('仅检查，未写入。使用 --copy 指定硬盘目录。')
