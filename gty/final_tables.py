import csv
from pathlib import Path
from .credits import AUTHOR_NAME, GITHUB_URL


def finalize(base, cfg=None):
    base = Path(base)
    summary = base/'01_MAG/MAG_summary.tsv'
    if summary.exists():
        with summary.open() as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            fields = list(reader.fieldnames)
            rows = list(reader)
        lookup = {row['MAG']: row for row in rows}
        mapping=[]
        for path in sorted((base/'01_MAG/abundance').glob('coverm_*.tsv')):
            kind = 'RNA' if path.stem.startswith('coverm_rna_') else 'DNA'
            sample = path.stem.removeprefix('coverm_rna_' if kind=='RNA' else 'coverm_')
            with path.open() as handle:
                reader = csv.reader(handle, delimiter='\t')
                header = next(reader)
                if len(header) != 4:
                    raise ValueError('Expected three CoverM metrics: '+str(path))
                columns = [kind+'_'+sample+'_'+metric for metric in ['relative_abundance', 'mean', 'covered_fraction']]
                fields.extend(columns)
                seen = set()
                for row in reader:
                    if len(row) != 4 or row[0] in seen:
                        raise ValueError('Invalid CoverM row: '+str(path))
                    seen.add(row[0])
                    if row[0] in lookup:
                        lookup[row[0]].update(zip(columns,row[1:]))
                    elif row[0].lower() != 'unmapped':
                        raise ValueError('Unknown MAG in CoverM output: '+row[0])
                    else:
                        u=float(row[1])
                        if not 0<=u<=100: raise ValueError('Invalid CoverM unmapped value')
                        mapping.append([kind,sample,100-u,u])
                if not any(x.lower()=='unmapped' for x in seen):
                    mapping.append([kind,sample,'NA','NA'])
            for row in rows:
                for column in columns:
                    row.setdefault(column, 'NA')
        with (base/'01_MAG/MAG_mapping_summary.tsv').open('w') as f:
            w=csv.writer(f,delimiter='\t')
            w.writerow(['type','library','MAG_pct','unmapped_pct'])
            w.writerows(mapping)
        with (base/'01_MAG/MAG_integrated.tsv').open('w') as handle:
            writer=csv.DictWriter(handle, fields, delimiter='\t')
            writer.writeheader()
            writer.writerows(rows)
    from .activity import read_matrix, transcription_ratio
    root = base/'02_genes/unified'
    members_path = base/'02_genes/nonredundant/cluster_members.tsv'
    representatives = set()
    member_mags = {}
    if members_path.exists():
        with members_path.open() as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                gene = row['representative_gene']; representatives.add(gene)
                member_mags.setdefault(gene,set()).add(row['MAG'])
        source = base/'02_genes/gene_information.tsv'
        if source.exists():
            with source.open() as handle:
                reader=csv.DictReader(handle,delimiter='\t')
                fields=list(reader.fieldnames)+['cluster_member_MAGs']
                rows=[]
                for row in reader:
                    if row['gene_id'] in representatives:
                        row['cluster_member_MAGs']=';'.join(sorted(member_mags[row['gene_id']]))
                        rows.append(row)
            with (base/'02_genes/nonredundant/gene_information.tsv').open('w') as handle:
                writer=csv.DictWriter(handle,fields,delimiter='\t');writer.writeheader();writer.writerows(rows)
    for kind in ('dna','rna'):

        if (root/(kind+'_TPM.tsv')).exists():
            _, values = read_matrix(root/(kind+'_TPM.tsv'))
            if set(values) != representatives:
                raise ValueError('Quantification genes do not match representative catalog: '+kind)
    pairs = (cfg or {}).get('activity', {}).get('pairs', {})
    if pairs and (root/'rna_TPM.tsv').exists():
        transcription_ratio(root/'dna_TPM.tsv', root/'rna_TPM.tsv',
                            root/'RNA_DNA_TPM_ratio.tsv', pairs,
                            cfg['activity']['minimum_dna_tpm'])
    from .gene_ids import mag_aliases
    mag_aliases(base)
    from .catalog import export_members
    export_members(base,base/'01_MAG/members')
    from .config import ROOT
    import shutil
    (base/'reports').mkdir(exist_ok=True, parents=True)
    from .report import annotation_manifest
    annotation_manifest(base,'MAG',base/'reports/annotation_inputs.tsv')
    shutil.copyfile(ROOT/'QUANTIFICATION_METHODS.md', base/'reports/quantification_methods.md')
    if AUTHOR_NAME:
        with (base/'reports/methods.txt').open('a') as handle:
            from . import __version__
            handle.write(f'\nWorkflow software: {AUTHOR_NAME}. GTY Bioflow v{__version__}. Author profile: {GITHUB_URL}\n')
