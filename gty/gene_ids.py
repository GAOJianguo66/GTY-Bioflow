"""Readable aliases are local to a run. Original gene IDs remain join keys."""
import csv
import re
from itertools import groupby
from pathlib import Path


def read_table(path):
    with Path(path).open(newline='',encoding='utf-8-sig') as stream:
        yield from csv.DictReader(stream,delimiter='\t')


def assembly_codes(samples):
    # Group labels and platform suffixes cannot collide with user sample codes.
    codes = {'short_s_'+s.sample_id:s.sample_code for s in samples if s.data_type=='DNA_PE'}
    for s in samples:
        if s.data_type in {'ONT','HIFI'}:
            codes['long_s_'+s.sample_id+'_'+s.data_type]=s.sample_code+'_'+s.data_type
    groups=sorted({s.assembly_group for s in samples if s.assembly_group})
    for i,group in enumerate(groups,1):
        codes['short_g_'+group]=f'GROUP_{i:04d}'
    return codes


def aliases(folder, samples):
    codes = assembly_codes(samples)
    used=set()
    candidates = {}
    flags = {'representative':'C', 'clustered_not_selected':'D', 'other_candidate':'X'}
    for row in read_table(folder/'contig_origin.tsv'):
        used.add(row['contig_id'].rsplit('__c',1)[0])
        if row['status']=='outside_collected_bins':
            continue
        tag = flags[row['status']]
        genome = row['genome'] if tag=='C' else row['candidate_MAGs']
        number = int(genome[4:]) if re.fullmatch(r'MAG_\d+',genome) else 0
        candidates[row['contig_id']] = number,tag
    with (folder/'assembly_codes.tsv').open('w') as out:
        writer=csv.writer(out,delimiter='\t')
        writer.writerow(['assembly','assembly_code','input_sample_codes'])
        for key in sorted(used):
            inputs=sorted({s.sample_code for s in samples if s.assembly_group==key.removeprefix('short_g_') and s.data_type=='DNA_PE'}) if key.startswith('short_g_') else [codes[key].split('_')[0]]
            writer.writerow([key,codes[key],';'.join(inputs)])
    with (folder/'sample_codes.tsv').open('w') as out:
        writer=csv.writer(out,delimiter='\t')
        writer.writerow(['sample_code','sample_id','library_id','data_type'])
        writer.writerows((s.sample_code,s.sample_id,s.library_id,s.data_type) for s in samples)
    with (folder/'short_IDs.tsv').open('w') as ids, (folder/'cluster_origins.tsv').open('w') as origins:
        a=csv.writer(ids,delimiter='\t')
        a.writerow(['short_id','member_gene','representative_gene','contig_id','sample_code','MAG','status_code'])
        b=csv.writer(origins,delimiter='\t')
        b.writerow(['representative_gene','representative_short_id','member_count','assembly_sample_codes','direct_MAG_count','direct_MAGs'])
        for rep, members in groupby(read_table(folder/'cluster_members.tsv'),lambda r:r['representative_gene']):
            mags, sources, alias = set(),set(),None
            for n,row in enumerate(members,1):
                cid,gene = row['contig_id'],row['member_gene']
                prefix, serial = cid.rsplit('__c',1)
                code = codes[prefix]
                number,tag = candidates.get(cid,(0,'U'))
                if gene.rsplit('_',1)[0]!=cid:
                    raise ValueError('Gene ID/contig mismatch: '+gene)
                index=int(gene.rsplit('_',1)[1])
                short=f'M{number:04d}_{code}_{tag}{int(serial):06d}_G{index:03d}'
                a.writerow([short,gene,rep,cid,code,row['MAG'],tag])
                if gene==rep:
                    alias=short
                if row['MAG']!='NA':
                    mags.add(row['MAG'])
                sources.add(code)
            if not alias:
                raise ValueError('Missing cluster representative: '+rep)
            b.writerow([rep,alias,n,';'.join(sorted(sources)),len(mags),';'.join(sorted(mags)) or 'NA'])


def mag_aliases(base):
    """Resolve original assembly IDs before computing MAG gene aliases."""
    from .samples import load_samples
    base=Path(base)
    sheet=base/'reports/samples.resolved.tsv'
    members=base/'02_genes/nonredundant/cluster_members.tsv'
    links=base/'01_MAG/contig_genome.tsv'
    if not all(p.is_file() for p in (sheet,members,links)):
        return
    original={r['contig_id']:r['original_contig_id'] for r in read_table(links)}
    codes=assembly_codes(load_samples(sheet,base))
    with members.with_name('short_IDs.tsv').open('w') as out:
        writer=csv.writer(out,delimiter='\t')
        writer.writerow(['short_id','member_gene','representative_gene','contig_id','sample_code','MAG','status_code'])
        for row in read_table(members):
            cid=row['contig_id']
            prefix,serial=original[cid].rsplit('__c',1)
            code=codes[prefix]
            index=int(row['member_gene'].rsplit('_',1)[1])
            number=int(row['MAG'].removeprefix('MAG_'))
            writer.writerow([f'M{number:04d}_{code}_C{int(serial):06d}_G{index:03d}',row['member_gene'],
                             row['representative_gene'],cid,code,row['MAG'],'C'])
