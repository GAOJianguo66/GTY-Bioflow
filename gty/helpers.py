"""Small streaming adapters; no external packages. Invoked by the task engine."""
import csv
import gzip
import json
import re
import shutil
import sys
from pathlib import Path

def opn(path, mode='rt'):
    return gzip.open(path, mode) if str(path).endswith('.gz') else open(path, mode)

def fasta(path):
    name, seq = None, []
    with opn(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(seq)
                name, seq = line[1:], []
            else:
                if name is None:
                    raise ValueError(f'非法 FASTA: {path}')
                seq.append(line)
    if name is not None:
        yield name, ''.join(seq)

def write_fasta(handle, name, seq):
    handle.write('>' + name + '\n')
    for i in range(0, len(seq), 80):
        handle.write(seq[i:i+80] + '\n')

def normalize(source, output, prefix, minimum, mapping):
    seen, count = set(), 0
    with open(output, 'w') as out, open(mapping, 'w') as m:
        m.write('contig_id\toriginal_id\tlength\n')
        for head, seq in fasta(source):
            old = head.split()[0]
            if old in seen:
                raise ValueError(f'重复 contig ID: {old}')
            seen.add(old)
            if len(seq) < int(minimum):
                continue
            count += 1
            new = f'{prefix}__c{count:08d}'
            write_fasta(out, new, seq)
            m.write(f'{new}\t{old}\t{len(seq)}\n')
    if not count:
        raise ValueError('过滤后没有 contig；请检查组装和长度阈值')

def concatenate(output, *inputs):
    with open(output, 'wb') as out:
        for p in inputs:
            with opn(p, 'rb') as f:
                shutil.copyfileobj(f, out)

def depth_maxbin(source, outdir):
    """JGI depth has contigName, contigLen, totalAvgDepth, then mean/variance pairs."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    with open(source) as f:
        reader = csv.reader(f, delimiter='\t')
        header = next(reader)
        if len(header) < 5 or (len(header) - 3) % 2:
            raise ValueError('JGI depth 表列数异常')
        indices = list(range(3, len(header), 2))
        paths = [outdir/f'coverage_{i+1}.tsv' for i in range(len(indices))]
        handles = [p.open('w') for p in paths]
        try:
            for row in reader:
                for idx, h in zip(indices, handles):
                    value = float(row[idx])
                    if value < 0:
                        raise ValueError('负覆盖度')
                    h.write(f'{row[0]}\t{value}\n')
        finally:
            for h in handles:
                h.close()
        (outdir/'abundance.list').write_text(''.join(str(p) + '\n' for p in paths))

def bin_paths(directory):
    return sorted(p for p in Path(directory).rglob('*') if p.is_file() and
                  any(p.name.endswith(e) for e in ['.fa','.fasta','.fna','.fa.gz','.fasta.gz','.fna.gz']))

def bins_table(directory, output, prefix):
    seen = set()
    with open(output, 'w') as out:
        for i, p in enumerate(bin_paths(directory), 1):
            for header, seq in fasta(p):
                contig = header.split()[0]
                if contig in seen:
                    raise ValueError(f'同一路分箱中 contig 重复: {contig}')
                seen.add(contig)
                out.write(f'{contig}\t{prefix}_{i:06d}\n')
    if not seen and not (Path(directory)/'zero_bins.json').is_file():
        raise ValueError(f'该工具没有产生 bin: {directory}。查看日志并明确禁用该路后用新 run_id 重跑')

def collect_bins(outdir, *directories):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    n = 0
    with (outdir.parent/'bin_sources.tsv').open('w') as m:
        m.write('genome\tsource\n')
        for directory in directories:
            for p in bin_paths(directory):
                n += 1
                dest = outdir/f'MAG_{n:06d}.fa'
                with dest.open('w') as f:
                    for h, s in fasta(p):
                        write_fasta(f, h.split()[0], s)
                m.write(f'{dest.name}\t{p}\n')
    if n == 0:
        raise ValueError('没有可供 CheckM2 评估的 bin')

def quality_csv(report, bindir, output):
    paths = {p.stem: p.name for p in Path(bindir).glob('*.fa')}
    seen = set()
    with open(report) as f, open(output, 'w', newline='') as out:
        w = csv.writer(out)
        w.writerow(['genome','completeness','contamination'])
        for r in csv.DictReader(f, delimiter='\t'):
            name = r['Name']
            if name.endswith('.fa'):
                name = name[:-3]
            if name not in paths or name in seen:
                raise ValueError(f'CheckM2 名称不匹配或重复: {name}')
            seen.add(name)
            values = [float(r[k]) for k in ['Completeness','Contamination']]
            w.writerow([paths[name], *values])
    if seen != set(paths):
        raise ValueError('CheckM2 未返回所有 bin 的质量信息')

def combine_reference(bindir, output, mapping):
    seen = set()
    with open(output,'w') as out, open(mapping,'w') as m:
        m.write('contig_id\tgenome\toriginal_contig_id\n')
        for p in sorted(Path(bindir).glob('*.fa')):
            for head, seq in fasta(p):
                old = head.split()[0]
                # Prefix again because different MAGs/assemblies may retain related contigs.
                new = p.stem + '__' + old
                if new in seen:
                    raise ValueError(f'重复参考 ID: {new}')
                seen.add(new)
                write_fasta(out, new, seq)
                m.write(f'{new}\t{p.stem}\t{old}\n')
    if not seen:
        raise ValueError('dRep 没有保留 MAG；请查看质量阈值与 dRep 日志')

def coverm_definition(mapping, output):
    with open(mapping) as f, open(output,'w') as out:
        for r in csv.DictReader(f,delimiter='\t'):
            out.write(r['genome']+'\t'+r['contig_id']+'\n')

def gene_map(gff, cds, proteins, saf, mapping, cleaned, policy, audit):
    records = []
    with open(gff) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip().split('\t')
            if len(fields) != 9 or fields[2] != 'CDS':
                continue
            attrs = dict(v.split('=', 1) for v in fields[8].split(';') if '=' in v)
            old_id = attrs['ID']
            ordinal = old_id.rsplit('_',1)[-1]
            gene = fields[0] + '_' + ordinal
            records.append((gene,fields[0],fields[3],fields[4],fields[6],old_id))
    dna = {h.split()[0] for h,s in fasta(cds)}
    aa = {h.split()[0] for h,s in fasta(proteins)}
    expected = {r[0] for r in records}
    if not expected or expected != dna or expected != aa or len(expected) != len(records):
        raise ValueError('Prodigal GFF/CDS/蛋白 ID 不一致，拒绝生成错误坐标映射')
    with open(saf,'w') as f, open(mapping,'w') as m:
        f.write('GeneID\tChr\tStart\tEnd\tStrand\n')
        m.write('gene_id\tcontig_id\tstart\tend\tstrand\tprodigal_gff_id\n')
        for r in records:
            f.write('\t'.join(r[:5]) + '\n')
            m.write('\t'.join(r) + '\n')
    problems = []
    with open(cleaned,'w') as out, open(audit,'w') as log:
        log.write('gene_id\tterminal_stops_removed\tinternal_stops\taction\n')
        for h, seq in fasta(proteins):
            gene = h.split()[0]
            trimmed = seq.rstrip('*')
            terminal = len(seq) - len(trimmed)
            internal = trimmed.count('*')
            action = 'unchanged'
            if terminal:
                action = 'trim_terminal'
            if internal:
                action = 'replace_internal_with_X' if policy == 'replace_x' else 'error'
                if policy == 'error':
                    problems.append(gene)
                else:
                    trimmed = trimmed.replace('*','X')
            if not trimmed:
                raise ValueError(f'空蛋白: {gene}')
            log.write(f'{gene}\t{terminal}\t{internal}\t{action}\n')
            write_fasta(out,gene,trimmed)
    if problems:
        raise ValueError(f'蛋白含内部 *，未删除残基: {problems[:10]}；见 {audit}')

def copy_fastq_gz(source, dest):
    if source.suffix == '.gz':
        shutil.copyfile(source, dest)
    else:
        with source.open('rb') as src, gzip.open(dest,'wb',compresslevel=1) as dst:
            shutil.copyfileobj(src,dst,1024*1024)

def normalize_rrna(prefix, out1, out2):
    for suffix, dest in [('_fwd',out1),('_rev',out2)]:
        found = [Path(str(prefix)+suffix+ext) for ext in ['.fq','.fastq','.fq.gz','.fastq.gz']
                 if Path(str(prefix)+suffix+ext).exists()]
        if len(found) != 1:
            raise ValueError(f'SortMeRNA 输出无法唯一识别: {prefix}{suffix}; 检查安装版本和日志')
        copy_fastq_gz(found[0],dest)
    if next(fastq_records(out1),None) is not None or next(fastq_records(out2),None) is not None:
        check_fastq(out1,out2,'1000')

def fastq_records(path):
    with opn(path) as f:
        while True:
            head = f.readline()
            if not head:
                break
            seq, plus, quality = f.readline().rstrip(), f.readline(), f.readline().rstrip()
            if not head.startswith('@') or not plus.startswith('+') or len(seq) != len(quality) or not seq:
                raise ValueError(f'非法或截断的 FASTQ: {path}')
            yield re.sub(r'/[12]$','',head[1:].split()[0])

def check_fastq(file1, file2='', limit='1000'):
    it1 = fastq_records(file1)
    it2 = fastq_records(file2) if file2 else None
    n = 0
    while int(limit) == 0 or n < int(limit):
        a = next(it1,None)
        b = next(it2,None) if it2 else None
        if a is None:
            if b is not None:
                raise ValueError('R1/R2 数量不同')
            break
        if it2 and a != b:
            raise ValueError(f'R1/R2 reads ID 或顺序不同: {a}, {b}')
        n += 1
    if n == 0:
        raise ValueError(f'FASTQ 没有 reads: {file1}')

def merge_counts(output, *items):
    # items alternate library_id / featureCounts file; count matrix only, no differential test.
    libs, rows, annotation = [], {}, None
    if len(items) % 2:
        raise ValueError('count 输入参数必须成对')
    for lib, path in zip(items[::2],items[1::2]):
        libs.append(lib)
        data = {}
        with open(path) as f:
            reader = csv.reader((l for l in f if not l.startswith('#')),delimiter='\t')
            header = next(reader)
            if len(header) != 7:
                raise ValueError('每个 featureCounts 文件必须恰好有一个 BAM 列')
            current = {}
            for r in reader:
                current[r[0]] = r[1:6]
                data[r[0]] = r[6]
        if annotation is not None and current != annotation:
            raise ValueError('count 文件参考/基因集合不一致')
        annotation = current
        rows[lib] = data
    with open(output,'w') as f:
        f.write('gene_id\t'+'\t'.join(libs)+'\n')
        for gene in annotation or {}:
            f.write(gene+'\t'+'\t'.join(rows[lib][gene] for lib in libs)+'\n')

def genome_counts(counts, contig_map, gene_map_path, output):
    with open(contig_map) as f:
        genomes = {r['contig_id']:r['genome'] for r in csv.DictReader(f,delimiter='\t')}
    with open(gene_map_path) as f:
        genes = {r['gene_id']:genomes.get(r['contig_id'],'unassigned') for r in csv.DictReader(f,delimiter='\t')}
    sums = {}
    with open(counts) as f:
        reader = csv.reader(f,delimiter='\t'); header = next(reader)
        for r in reader:
            g = genes[r[0]]
            sums.setdefault(g,[0.0]*(len(header)-1))
            sums[g] = [a+float(b) for a,b in zip(sums[g],r[1:])]
    with open(output,'w') as f:
        f.write('genome\t'+'\t'.join(header[1:])+'\n')
        for g, vals in sorted(sums.items()):
            f.write(g+'\t'+'\t'.join(f'{v:g}' for v in vals)+'\n')

def empty_sam(reference):
    print('@HD\tVN:1.6\tSO:unsorted')
    for h,s in fasta(reference): print(f'@SQ\tSN:{h.split()[0]}\tLN:{len(s)}')

def empty_files(*paths):
    for p in paths:
        with opn(p,'wb'): pass

def normalize_single_rrna(prefix, output):
    found=[Path(str(prefix)+e) for e in ['.fq','.fastq','.fq.gz','.fastq.gz'] if Path(str(prefix)+e).exists() and str(prefix)+e != str(output)]
    # Some SortMeRNA versions already emit the requested compressed filename.
    if Path(output).exists() and not found: return
    if len(found)!=1: raise ValueError(f'Cannot identify single-end SortMeRNA output: {prefix}')
    copy_fastq_gz(found[0],output)

def sum_counts(output,*inputs):
    rows=None;header=None
    from collections import Counter
    summary=Counter()
    for path in inputs:
        with open(path) as f:
            reader=csv.reader((l for l in f if not l.startswith('#')),delimiter='\t');h=next(reader)
            data=list(reader)
        if rows is None:
            rows=data;header=h
        else:
            if [r[:6] for r in rows]!=[r[:6] for r in data]: raise ValueError('Component count reference mismatch')
            for a,b in zip(rows,data): a[6]=str(float(a[6])+float(b[6]))
        with open(str(path)+'.summary') as f:
            reader=csv.reader(f,delimiter='\t');next(reader)
            for r in reader: summary[r[0]]+=float(r[1])
    with open(output,'w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header[:6]+['PE_fragments_plus_orphan_reads']);w.writerows(rows)
    with open(str(output)+'.summary','w') as f:
        f.write('Status\tPE_fragments_plus_orphan_reads\n')
        for k,v in sorted(summary.items()): f.write(f'{k}\t{v:g}\n')

def reference_audit(ref,cds,aa,gff,coords,output):
    import hashlib
    def load(path):
        data={}
        for h,s in fasta(path):
            key=h.split()[0]
            if key in data: raise ValueError(f'Duplicate sequence ID: {key}')
            data[key]=s
        return data
    contigs=load(ref);dna=load(cds);protein=load(aa)
    with open(coords) as f: rows=list(csv.DictReader(f,delimiter='\t'))
    if set(dna)!=set(protein) or set(dna)!={r['gene_id'] for r in rows}: raise ValueError('Reference ID mismatch')
    comp=str.maketrans('ACGTRYMKSWBDHVNacgtrymkswbdhvn','TGCAYRKMSWVHDBNtgcayrkmswvhdbn')
    for r in rows:
        seq=contigs[r['contig_id']];a,b=int(r['start']),int(r['end'])
        if not 1<=a<=b<=len(seq): raise ValueError('Coordinate outside reference')
        expected=seq[a-1:b]
        if r['strand']=='-': expected=expected.translate(comp)[::-1]
        if expected.upper()!=dna[r['gene_id']].upper(): raise ValueError('CDS sequence differs from genomic coordinates: '+r['gene_id'])
    groups={}
    for g,s in dna.items(): groups.setdefault(hashlib.sha256(s.upper().encode()).hexdigest(),[]).append(g)
    with open(Path(output).with_name('duplicate_cds.tsv'),'w') as f:
        f.write('sequence_sha256\tgene_id\tcopy_count\n')
        for h,genes in groups.items():
            if len(genes)>1:
                for g in genes:f.write(f'{h}\t{g}\t{len(genes)}\n')
    def sha(p):
        h=hashlib.sha256()
        with open(p,'rb') as f:
            for block in iter(lambda:f.read(1048576),b''):h.update(block)
        return h.hexdigest()
    files={str(p):sha(p) for p in [ref,cds,aa,gff,coords]}
    result={'reference_version':hashlib.sha256(json.dumps(files,sort_keys=True).encode()).hexdigest(),'files':files,'contigs':len(contigs),'genes':len(dna),'duplicate_sequence_groups':sum(len(v)>1 for v in groups.values())}
    Path(output).write_text(json.dumps(result,indent=2))

def read_statistics(output,*items):
    with open(output,'w') as f:
        f.write('component\tread_records\n')
        for label,path in zip(items[::2],items[1::2]):
            n=sum(1 for _ in fastq_records(path));f.write(f'{label}\t{n}\n')

EMPTY_COMPONENT = '#GTY_EMPTY_FASTQ_V1'
def salmon_empty(cds,output):
    Path(output).parent.mkdir(parents=True,exist_ok=True)
    Path(output).write_text(EMPTY_COMPONENT+'\n')

def catalog_matrix(reference, output, metric, *items):
    """Sorted pooled files allow one streaming pass across all libraries."""
    from contextlib import ExitStack
    import math
    libs=items[::2]
    if len(items)!=2*len(libs) or not libs or len(set(libs))!=len(libs):
        raise ValueError('Invalid library list')
    lengths={}
    for h,seq in fasta(reference):
        key=h.split()[0]
        if key in lengths or not seq: raise ValueError('Invalid reference '+key)
        lengths[key]=len(seq)
    if not lengths: raise ValueError('Empty CDS reference')
    with ExitStack() as stack:
        readers={}
        for lib,path in zip(libs,items[1::2]):
            stream=stack.enter_context(open(path))
            if stream.readline().strip()==EMPTY_COMPONENT: continue
            stream.seek(0)
            readers[lib]=csv.DictReader(stream,delimiter='\t')
        current={k:next(v,None) for k,v in readers.items()}
        if not all(current.values()): raise ValueError('Unexpected empty pooled quantification')
        missing=stack.enter_context(open(Path(output).with_name('excluded_'+metric+'.tsv'),'w'))
        missing.write('gene_id\treason\n')
        totals=[0.0]*len(libs)
        out=stack.enter_context(open(output,'w'))
        out.write('gene_id\t'+'\t'.join(libs)+'\n')
        for g in sorted(lengths):
            hits=[k for k,v in current.items() if v and v['Name']==g]
            if readers and len(hits)!=len(readers):
                if hits: raise ValueError(f'Inconsistent targets at {g}, missing in {set(readers)-set(hits)}')
                missing.write(g+'\tabsent_from_all_nonempty_quant_files\n')
            vals=[]
            for i,lib in enumerate(libs):
                r=current.get(lib)
                if not r or r['Name']!=g:
                    vals.append('NA')
                    continue
                x=float(r[metric])
                if not math.isfinite(x) or x<0 or int(r['Length'])!=lengths[g]:
                    raise ValueError(f'Invalid {metric} or length: {lib} {g}')
                vals.append(r[metric])
                totals[i]+=x
                current[lib]=next(readers[lib],None)
            out.write(g+'\t'+'\t'.join(vals)+'\n')
        for lib,r in current.items():
            if r: raise ValueError(f"Unknown, duplicate or unordered target: {lib} {r['Name']}")
        if metric=='TPM':
            for lib,total in zip(libs,totals):
                if total and not math.isclose(total,1e6,rel_tol=1e-5):
                    raise ValueError('TPM sum invalid: '+lib)

def salmon_matrix(output,column,*items):
    libs=[];values={};ids=None
    for lib,path in zip(items[::2],items[1::2]):
        with open(path) as f: data={r['Name']:r[column] for r in csv.DictReader(f,delimiter='\t')}
        if ids is not None and set(data)!=ids: raise ValueError('Salmon IDs differ between libraries')
        ids=set(data);libs.append(lib);values[lib]=data
    with open(output,'w') as f:
        f.write('gene_id\t'+'\t'.join(libs)+'\n')
        for g in sorted(ids or []):f.write(g+'\t'+'\t'.join(values[l][g] for l in libs)+'\n')

def zero_counts(saf,output):
    with open(saf) as f,open(output,'w') as out:
        out.write('Geneid\tChr\tStart\tEnd\tStrand\tLength\tempty_component\n')
        for r in csv.DictReader(f,delimiter='\t'):
            out.write('\t'.join([r['GeneID'],r['Chr'],r['Start'],r['End'],r['Strand'],str(int(r['End'])-int(r['Start'])+1),'0'])+'\n')
    Path(str(output)+'.summary').write_text('Status\tempty_component\nAssigned\t0\n')

OPERATIONS = {f.__name__: f for f in [normalize, concatenate, depth_maxbin, bins_table,
    collect_bins, quality_csv, combine_reference, gene_map, normalize_rrna,
    check_fastq, merge_counts, genome_counts, coverm_definition, empty_sam, empty_files, normalize_single_rrna, sum_counts, reference_audit, read_statistics, salmon_empty, catalog_matrix, salmon_matrix, zero_counts]}

if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1] not in OPERATIONS:
        raise SystemExit('Unknown helper operation')
    OPERATIONS[sys.argv[1]](*sys.argv[2:])
