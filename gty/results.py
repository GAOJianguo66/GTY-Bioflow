"""Rebuildable, streaming result export. Never reruns biological tools."""
import csv
import hashlib
import json
import shutil
import sqlite3
from pathlib import Path

def table(path, fields, rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore',lineterminator='\n');w.writeheader();w.writerows(rows)

def read(path):
    with Path(path).open() as f: yield from csv.DictReader(f,delimiter='\t')

def read_annotations(tasks,ok,add):
    if 'eggnog' in ok:
        header=None
        with (tasks/'eggnog/annotation.emapper.annotations').open() as f:
            for line in f:
                if line.startswith('#query'):header=line.lstrip('#').rstrip().split('\t');continue
                if line.startswith('#') or not line.strip():continue
                if header is None:raise ValueError('eggNOG header missing')
                r=dict(zip(header,line.rstrip('\n').split('\t')));g=r['query']
                for key,kind in [('KEGG_ko','KO'),('EC','EC'),('GOs','GO')]:
                    for value in r.get(key,'').split(','):add(g,'eggNOG',kind,value.removeprefix('ko:'))
                for key in ['Description','Preferred_name','COG_category']:add(g,'eggNOG',key,r.get(key,''))
    if 'interproscan' in ok:
        with (tasks/'interproscan/annotation.tsv').open() as f:
            for line in f:
                if not line.strip():continue
                r=line.rstrip('\n').split('\t')
                if len(r)<11:raise ValueError('Invalid InterProScan TSV')
                add(r[0],r[3],'signature',r[4]);add(r[0],r[3],'description',r[5])
                if len(r)>11:add(r[0],'InterPro','IPR',r[11])
                if len(r)>12:add(r[0],'InterPro','description',r[12])
                if len(r)>13:
                    for value in r[13].split('|'):add(r[0],'InterPro','GO',value)

def export_results(base):
    base=Path(base);tasks=base/'tasks';out=base/'02_genes';out.mkdir(parents=True,exist_ok=True)
    states={p.parent.name:json.loads(p.read_text()) for p in tasks.glob('*/state.json')}
    ok={k for k,v in states.items() if v.get('status')=='success'}
    copies=[]
    def copy(task,src,dst):
        if task not in ok: return
        a=tasks/task/src;b=base/dst
        if not a.is_file(): raise ValueError('Successful task missing output: '+str(a))
        b.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(a,b);copies.append((str(b.relative_to(base)),str(a.relative_to(base))))
    for name in ['reference.fa','contig_genome.tsv']:copy('mag_reference',name,'01_MAG/'+name)
    for name in ['genes.fna','proteins.faa','proteins.clean.faa','genes.gff','genes.saf','gene_coordinates.tsv','protein_cleanup.tsv']:copy('genes_mags',name,'02_genes/'+name)
    for name in ['manifest.json','duplicate_cds.tsv']:copy('audit_mags',name,'02_genes/'+name)
    copy('eggnog','annotation.emapper.annotations','02_genes/annotations/eggnog.tsv')
    copy('interproscan','annotation.tsv','02_genes/annotations/interproscan.tsv')
    for tag in ['dna','rna']:
        for name in ['gene_counts.tsv','genome_gene_counts.tsv']:copy('matrix_'+tag,name,'02_genes/matrices/'+tag+'_'+name)
    for component in ['PE','U1','U2']:
        for column in ['TPM','NumReads']:copy('salmon_matrix_'+component,column+'.tsv','02_genes/matrices/salmon_'+component+'_'+column+'.tsv')
    if 'cdhit' in ok:
        for name in ['clustered.fna','clustered.fna.clstr']:copy('cdhit',name,'02_genes/clusters/'+name)
    for task in sorted(ok):
        if task.startswith('coverm_') and task!='coverm_definition':copy(task,'abundance.tsv','01_MAG/abundance/'+task+'.tsv')
        if task.startswith('rna_stats_'):copy(task,'read_counts.tsv','03_qc/'+task+'.tsv')
        if task.startswith('count_'):copy(task,'counts.tsv.summary','03_qc/assignment/'+task+'.summary.tsv')
        if task.startswith('map_'):copy(task,'flagstat.txt','03_qc/mapping/'+task+'.flagstat.txt')
        if task.startswith('qc_'):copy(task,'fastp.json','03_qc/fastp/'+task+'.json')
    for kind in ['dna', 'rna']:
        for metric in ['TPM', 'NumReads']:
            copy('unified_'+kind, metric+'.tsv', '02_genes/unified/'+kind+'_'+metric+'.tsv')
    for name in ['proteins.faa', 'gene_coordinates.tsv', 'cluster_members.tsv']:
        copy('nr_mags', name, '02_genes/nonredundant/'+name)
    copy('cdhit_mags', 'genes.fna', '02_genes/nonredundant/genes.fna')
    # Representative quality is joined by exact genome stem, never by row order.
    if 'drep' in ok and 'checkm2' in ok:
        quality={r['Name'].removesuffix('.fa'):r for r in read(tasks/'checkm2/checkm2/quality_report.tsv')}
        sources={r['genome'].removesuffix('.fa'):r['source'] for r in read(tasks/'collect_bins/bin_sources.tsv')}
        tax={}
        if 'gtdbtk' in ok:
            for p in (tasks/'gtdbtk/gtdbtk').glob('gtdbtk.*.summary.tsv'):
                for r in read(p):tax[r['user_genome']]=r.get('classification','NA')
        mag_rows=[]
        for p in sorted((tasks/'drep/drep/dereplicated_genomes').glob('*.fa')):
            if p.stem not in quality:raise ValueError('Representative MAG lacks quality record: '+p.stem)
            r=quality[p.stem];mag_rows.append({'MAG':p.stem,'completeness':r['Completeness'],'contamination':r['Contamination'],'classification':tax.get(p.stem,'NA'),'source':sources.get(p.stem,'NA')})
            copy('drep','drep/dereplicated_genomes/'+p.name,'01_MAG/genomes/'+p.name)
        table(base/'01_MAG/MAG_summary.tsv',['MAG','completeness','contamination','classification','source'],mag_rows)
    # Build normalized query tables; large quantitative matrices remain streamed TSV.
    dbpath=out/'query.sqlite';tmp=out/'query.sqlite.tmp';tmp.unlink(missing_ok=True)
    db=sqlite3.connect(tmp)
    try:
        db.executescript('CREATE TABLE genes(gene_id TEXT PRIMARY KEY,MAG TEXT,contig_id TEXT,start INT,end INT,strand TEXT); CREATE TABLE functions(gene_id TEXT,source TEXT,kind TEXT,value TEXT); CREATE TABLE metadata(key TEXT PRIMARY KEY,value TEXT);')
        if 'mag_reference' in ok and 'genes_mags' in ok:
            magmap={r['contig_id']:r['genome'] for r in read(tasks/'mag_reference/contig_genome.tsv')}
            for r in read(tasks/'genes_mags/gene_coordinates.tsv'):
                if r['contig_id'] not in magmap:raise ValueError('Gene contig absent from MAG map')
                db.execute('INSERT INTO genes VALUES(?,?,?,?,?,?)',(r['gene_id'],magmap[r['contig_id']],r['contig_id'],int(r['start']),int(r['end']),r['strand']))
        def add(g,source,kind,value):
            if not value or value in {'-','NA'}:return
            if not db.execute('SELECT 1 FROM genes WHERE gene_id=?',(g,)).fetchone():raise ValueError('Annotation ID absent from gene table: '+g)
            db.execute('INSERT INTO functions VALUES(?,?,?,?)',(g,source,kind,value))
        read_annotations(tasks,ok,add)
        db.executescript('CREATE INDEX mag_idx ON genes(MAG); CREATE INDEX func_idx ON functions(kind,value); CREATE INDEX func_gene_idx ON functions(gene_id);')
        for name,sql in [('gene_information.tsv','SELECT * FROM genes'),('functional_relations.tsv','SELECT * FROM functions')]:
            if name=='functional_relations.tsv' and not {'eggnog','interproscan'} & ok:
                continue
            cur=db.execute(sql);fields=[d[0] for d in cur.description]
            table(out/name,fields,(dict(zip(fields,row)) for row in cur))
        # Validate every matrix against this reference, including Salmon duplicate IDs retained by index.
        if 'genes_mags' in ok:
            expected={r[0] for r in db.execute('SELECT gene_id FROM genes')}
            for matrix in (out/'matrices').glob('*.tsv'):
                if 'genome_gene_counts' in matrix.name:continue
                with matrix.open() as f:
                    rd=csv.reader(f,delimiter='\t');next(rd);seen=set()
                    for row in rd:
                        if row[0] in seen or row[0] not in expected:raise ValueError('Invalid/duplicate matrix ID: '+str(matrix))
                        seen.add(row[0])
                if seen!=expected:raise ValueError('Incomplete matrix gene IDs: '+str(matrix))
        db.execute('INSERT INTO metadata VALUES(?,?)',('source_tasks',json.dumps(sorted(ok))))
        db.commit()
    finally:db.close()
    tmp.replace(dbpath)
    table(base/'reports/result_files.tsv',['file','source'],({'file':a,'source':b} for a,b in copies))
    table(base/'03_qc/task_status.tsv',['task','status'],({'task':k,'status':v['status']} for k,v in sorted(states.items())))
    from .config import ROOT
    shutil.copyfile(ROOT/'OUTPUTS.md',base/'RESULTS_README.md')
    return dbpath

def query(base,output,mag=None,gene=None,ko=None,ec=None,keyword=None,combined=False):
    base=Path(base);dbpath=base/'02_genes/query.sqlite'
    if not dbpath.exists():raise ValueError('Run report first to build query index')
    db=sqlite3.connect('file:'+str(dbpath)+'?mode=ro',uri=True)
    aliases=base/'02_genes/nonredundant/short_IDs.tsv'
    if gene and gene.startswith('M') and aliases.is_file():
        gene=next((r['member_gene'] for r in read(aliases) if r['short_id']==gene),gene)
    # A query never modifies either catalog. Relate only exact MAG loci to annotated clusters.
    companion=base.with_name(base.name+'_contig')/'deliver'
    if (companion/'functional_relations.tsv').exists() and (companion/'MAG_gene_links.tsv').exists():
        db.execute('CREATE TEMP TABLE functions(gene_id,source,kind,value)')
        db.execute('CREATE TEMP TABLE links(rep,member)')
        db.executemany('INSERT INTO links VALUES (?,?)',((r['contig_catalog_rep'],r['MAG_gene'])
                       for r in read(companion/'MAG_gene_links.tsv') if r['match']=='same_contig_coordinates_strand'))
        db.execute('CREATE INDEX link_idx ON links(rep)')
        db.executemany('INSERT INTO functions SELECT member,?,?,? FROM links WHERE rep=?',
            (('contig_cluster/'+r['source'],r['kind'],r['value'],r['gene_id'])
             for r in read(companion/'functional_relations.tsv')))
        db.execute('CREATE INDEX query_gene_idx ON functions(gene_id)')
    where=[];args=[]
    for col,val in [('MAG',mag),('gene_id',gene)]:
        if val:where.append('g.'+col+'=?');args.append(val)
    for kind,val in [('KO',ko),('EC',ec)]:
        if val:where.append('EXISTS(SELECT 1 FROM functions f WHERE f.gene_id=g.gene_id AND kind=? AND value=?)');args += [kind,val]
    if keyword:where.append('EXISTS(SELECT 1 FROM functions f WHERE f.gene_id=g.gene_id AND instr(lower(value),lower(?))>0)');args.append(keyword)
    sql='SELECT * FROM genes g'+(' WHERE '+' AND '.join(where) if where else '')+' ORDER BY gene_id'
    output=Path(output).resolve()
    if output.is_relative_to(companion.parent.resolve()) or output==base.resolve() or any(output.is_relative_to((base/x).resolve()) for x in ['tasks','reports','01_MAG','02_genes','03_qc']):raise ValueError('Query output must not overwrite canonical results')
    if output.exists() and any(output.iterdir()):raise ValueError('Query output directory must be new or empty')
    output.mkdir(parents=True,exist_ok=True)
    cur=db.execute(sql,args);fields=[d[0] for d in cur.description];rows=cur.fetchall();ids={r[0] for r in rows}
    table(output/'genes.tsv',fields,(dict(zip(fields,r)) for r in rows))
    cur=db.execute('SELECT gene_id,source,kind,value FROM functions');fields=[d[0] for d in cur.description]
    table(output/'functions.tsv',fields,(dict(zip(fields,r)) for r in cur if r[0] in ids))
    for p in (base/'02_genes/matrices').glob('*.tsv'):
        if 'genome_gene_counts' in p.name:continue
        with p.open() as f,(output/p.name).open('w') as dst:
            header=next(f);dst.write(header)
            for line in f:
                if line.split('\t',1)[0] in ids:dst.write(line)
    if combined:
        if not any([mag,gene,ko,ec,keyword]):raise ValueError('Combined export requires at least one filter')
        data={row[0]:dict(zip(['gene_id','MAG','contig_id','start','end','strand'],row)) for row in rows}
        columns=['gene_id','MAG','contig_id','start','end','strand','functions_json']
        for g in data:
            data[g]['functions_json']=json.dumps(db.execute('SELECT source,kind,value FROM functions WHERE gene_id=?',(g,)).fetchall(),ensure_ascii=False)
        for p in (output).glob('*.tsv'):
            if p.name in {'genes.tsv','functions.tsv','combined.tsv'}:continue
            with p.open() as f:
                rd=csv.DictReader(f,delimiter='\t');fields=rd.fieldnames or []
                if not fields or fields[0]!='gene_id':continue
                cols={k:p.stem+'::'+k for k in fields[1:]};columns.extend(cols.values())
                for row in rd:
                    if row['gene_id'] in data:
                        data[row['gene_id']].update({cols[k]:v for k,v in row.items() if k in cols})
        table(output/'combined.tsv',columns,data.values())
    db.close();return len(ids)
