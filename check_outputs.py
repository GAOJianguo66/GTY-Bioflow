#!/usr/bin/env python3
"""Read-only checks for a completed MAG project and the companion gene catalog."""
import argparse
import json
from pathlib import Path
from gty.activity import read_matrix


def check(base):
    issues=[]
    def require(path,allow_empty=False):
        if not path.is_file() or (not allow_empty and not path.stat().st_size):
            issues.append(str(path)+' missing or empty')
    def tasks(root):
        manifest=root/'reports/plan.json'
        require(manifest)
        if not manifest.exists():return set()
        ids={t['id'] for t in json.loads(manifest.read_text())['tasks']}
        for name in ids:
            state=root/'tasks'/name/'state.json'
            require(state)
            if state.exists() and json.loads(state.read_text())['status']!='success':
                issues.append(name+' failed or incomplete')
            if name.startswith('map_rna_'):
                for f in ('alignment.bam','alignment.bam.bai','flagstat.txt'):
                    require(state.parent/f)
        return ids
    main=tasks(base)
    for f in ['01_MAG/MAG_integrated.tsv','01_MAG/members/index.tsv','01_MAG/contig_genome.tsv',
              '02_genes/nonredundant/cluster_members.tsv','02_genes/proteins.clean.faa','02_genes/genes.fna']:
        require(base/f)
    configs=sorted((base/'reports').glob('configuration_*.json'))
    if not configs:
        issues.append('No configuration snapshot')
        return issues
    cfg=json.loads(configs[-1].read_text())['project']
    if cfg.get('contigs',{}).get('enabled'):
        child=base.with_name(base.name+'_contig')
        ids=tasks(child)
        out=child/'deliver'
        require(child/'reports/scheduler.json')
        for name in ('summary.json','short_IDs.tsv','cluster_origins.tsv','contig_origin.tsv',
                     'MAG_gene_links.tsv','genes.fna','proteins.faa','annotation_inputs.tsv',
                     'functional_relations.tsv','rna_mapping.tsv'):
            require(out/name)
        if any(n.startswith(('salmon_','unified_')) or n in ('eggnog','interproscan') for n in main):
            issues.append('Unexpected second functional catalog on MAGs')
        if {n for n in main if n.startswith('map_rna_')}!={n for n in ids if n.startswith('map_rna_')}:
            issues.append('RNA mapping libraries differ between references')
        for task,name in [('eggnog','eggnog.tsv'),('interproscan','interpro.tsv')]:
            if cfg['annotation'][task]:
                require(out/name,allow_empty=True)
                if task not in ids:issues.append('Missing annotation task '+task)
        kinds=['dna']+(['rna'] if any(n.startswith('map_rna_') for n in main) else [])
        for kind in kinds:
            require(out/(kind+'_NumReads.tsv'))
            path=out/(kind+'_TPM.tsv')
            require(path)
            if path.is_file():
                try:
                    samples,rows=read_matrix(path)
                    print(kind,len(rows),'clusters',len(samples),'libraries')
                    for sample in samples:
                        if not any(r[sample] is not None for r in rows.values()):
                            print('EMPTY library:',sample)
                        elif not any(r[sample] for r in rows.values()):issues.append(sample+': all-zero TPM')
                    del rows
                except (ValueError,KeyError,StopIteration) as exc:issues.append(str(exc))
    return issues


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('run_directory',type=Path)
    errors=check(p.parse_args().run_directory)
    if errors:raise SystemExit('CHECK FAILED\n'+'\n'.join(errors))
    print('PASS: required outputs and task states checked. Biological quality requires review.')
