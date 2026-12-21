"""Derived tables for the complete contig catalog. No reinference of MAG abundance."""
import csv
from collections import Counter
from .catalog import Writers
from .gene_ids import read_table


def supplement_reports(old, base, dest, ids, reps):
    tasks=base/'tasks'
    with (dest/'quant_components.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['pool','task','status'])
        for name in sorted(ids):
            if name.startswith(('pooled_dna_','pooled_rna_')):
                for r in read_table(tasks/name/'components.tsv'):
                    w.writerow([name,r['task'],r['status']])
    excluded=None
    with (dest/'unquantified.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['type','gene_id','reason'])
        for kind in ('dna','rna'):
            if 'unified_'+kind not in ids: continue
            folder=tasks/('unified_'+kind)
            import filecmp
            if not filecmp.cmp(folder/'excluded_TPM.tsv',folder/'excluded_NumReads.tsv',shallow=False):
                raise ValueError('TPM/NumReads target mismatch')
            import hashlib
            digest=hashlib.sha256()
            for r in read_table(folder/'excluded_TPM.tsv'):
                digest.update((r['gene_id']+'\n').encode())
                w.writerow([kind,r['gene_id'],r['reason']])
            real=any(r['pool'].startswith('pooled_'+kind+'_') and r['status']=='quantified'
                     for r in read_table(dest/'quant_components.tsv'))
            if real:
                if excluded is not None and excluded!=digest.digest():
                    raise ValueError('DNA/RNA Salmon targets differ. Check index flags and excluded_TPM.tsv')
                excluded=digest.digest()
    groups={}
    names=['Others','Single_MAG','Multiple_MAGs']
    for r in read_table(dest/'cluster_origins.tsv'):
        g=r['representative_gene']
        if g in groups: raise ValueError('Duplicate cluster '+g)
        groups[g]=min(2,int(r['direct_MAG_count']))
    if groups.keys()!=reps: raise ValueError('Cluster summary ID mismatch')
    counts=Counter(groups.values())
    with (dest/'gene_MAG_assignment_summary.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['group','clusters','pct'])
        for i,name in enumerate(names): w.writerow([name,counts[i],100*counts[i]/len(groups)])
    other=Counter()
    for row in read_table(dest/'short_IDs.tsv'):
        if groups[row['representative_gene']]==0: other[row['status_code']]+=1
    with (dest/'others_members.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['origin_code','member_genes'])
        w.writerows(sorted(other.items()))
    with (dest/'gene_MAG_abundance_summary.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['type','metric','library','total','NA_count',*[n+'_pct' for n in names]])
        for kind in ('dna','rna'):
            for metric in ('TPM','NumReads'):
                p=dest/(kind+'_'+metric+'.tsv')
                if not p.is_file(): continue
                with p.open() as stream:
                    rows=csv.reader(stream,delimiter='\t')
                    libs=next(rows)[1:]
                    sums=[[0.0]*len(libs) for _ in names]
                    missing=[0]*len(libs)
                    for row in rows:
                        bucket=sums[groups[row[0]]]
                        for i,v in enumerate(row[1:]):
                            if v=='NA': missing[i]+=1
                            else: bucket[i]+=float(v)
                    for i,lib in enumerate(libs):
                        total=sum(x[i] for x in sums)
                        w.writerow([kind,metric,lib,total if missing[i]<len(groups) else 'NA',missing[i],
                                    *[100*x[i]/total if total else 'NA' for x in sums]])
    del groups
    # Leave the primary run immutable when adding a catalog to a prior project.
    root=dest/'MAG_annotations'
    known={r['genome'] for r in read_table(old/'01_MAG/contig_genome.tsv')}
    links={}
    matched=set()
    files=Writers(root)
    try:
        import re
        for mag in known:
            if not re.fullmatch(r'MAG_[0-9]+',mag): raise ValueError(mag)
            (root/mag).mkdir(parents=True)
            files.get(mag,'gene_clusters.tsv').write('MAG_gene\tMAG_catalog_rep\tcontig_gene\tcontig_catalog_rep\tmatch\n')
            files.get(mag,'annotations.tsv').write('MAG_gene\tcontig_catalog_rep\tsource\tkind\tvalue\tstatus\n')
        for r in read_table(dest/'MAG_gene_links.tsv'):
            m,g,rep=r['direct_MAG'],r['MAG_gene'],r['contig_catalog_rep']
            if m not in known: raise ValueError(m)
            csv.writer(files.get(m,'gene_clusters.tsv'),delimiter='\t').writerow([g,r['MAG_catalog_rep'],r['contig_gene'],rep,r['match']])
            if rep!='NA': links.setdefault(rep,[]).append((m,g))
            else: files.get(m,'annotations.tsv').write(f'{g}\tNA\tNA\tNA\tNA\tno_exact_coordinate_match\n')
        for r in read_table(dest/'functional_relations.tsv'):
            rep=r['gene_id']
            if rep not in links: continue
            matched.add(rep)
            for m,g in links[rep]:
                csv.writer(files.get(m,'annotations.tsv'),delimiter='\t').writerow([g,rep,r['source'],r['kind'],r['value'],'cluster_annotation'])
        for rep,genes in links.items():
            if rep not in matched:
                for m,g in genes:
                    files.get(m,'annotations.tsv').write(f'{g}\t{rep}\tNA\tNA\tNA\tno_function_record\n')
    finally:
        files.close()
