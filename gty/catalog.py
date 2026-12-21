"""Export actual MAG members, keeping cluster membership distinct from annotations."""
import csv
import re
import shutil
import tempfile
from collections import Counter, OrderedDict
from pathlib import Path
from .helpers import fasta, write_fasta
from .gene_ids import read_table


class Writers:
    """Limit open files even when a project has thousands of MAGs."""
    def __init__(self,root):
        self.root=root
        self.handles=OrderedDict()

    def get(self,mag,name):
        path=self.root/mag/name
        if path in self.handles:
            self.handles.move_to_end(path)
        else:
            if len(self.handles)>=48:
                self.handles.popitem(last=False)[1].close()
            self.handles[path]=path.open('a',newline='')
        return self.handles[path]

    def close(self):
        for stream in self.handles.values():
            stream.close()


def export_members(base,dest):
    """One row per actual predicted locus, including nonrepresentative copies."""
    root=base/'02_genes'
    index=base/'01_MAG/contig_genome.tsv'
    membership=root/'nonredundant/cluster_members.tsv'
    if not membership.is_file():
        return
    dest.parent.mkdir(exist_ok=True,parents=True)
    if dest.exists() and (dest.is_symlink() or not (dest/'index.tsv').is_file()):
        raise ValueError('Unknown MAG export directory: '+str(dest))
    with tempfile.TemporaryDirectory(dir=dest.parent,prefix='.members_') as folder:
        stage=Path(folder)/'new'
        stage.mkdir()
        contigs={}
        total,counts=Counter(),Counter()
        handles=Writers(stage)
        try:
            for r in read_table(index):
                m,c=r['genome'],r['contig_id']
                if not re.fullmatch(r'MAG_[0-9]+',m) or c in contigs:
                    raise ValueError('Ambiguous MAG identity: '+m+' '+c)
                contigs[c]=(m,r['original_contig_id'])
                if not total[m]:
                    (stage/m).mkdir()
                    handles.get(m,'contigs.tsv').write('MAG\tcontig_id\toriginal_contig_id\tassembly\tlength_bp\n')
                    handles.get(m,'genes.tsv').write('MAG\tcontig_id\toriginal_contig_id\tgene_id\tprotein_id\tstart\tend\tstrand\tMAG_catalog_rep\n')
                    for name in ('genes.fna','proteins.faa'):
                        (stage/m/name).touch()
                total[m]+=1

            genes={}
            for r in read_table(membership):
                c,g=r['contig_id'],r['member_gene']
                if g in genes or contigs[c][0]!=r['MAG']:
                    raise ValueError('Inconsistent cluster member: '+g)
                genes[g]=(c,r['representative_gene'])
            seen=set()
            for r in read_table(root/'gene_coordinates.tsv'):
                g,c=r['gene_id'],r['contig_id']
                m,orig=contigs[c]
                if g in seen or genes[g][0]!=c:
                    raise ValueError('Inconsistent gene coordinates: '+g)
                seen.add(g)
                counts[m]+=1
                csv.writer(handles.get(m,'genes.tsv'),delimiter='\t').writerow(
                    [m,c,orig,g,g,r['start'],r['end'],r['strand'],genes[g][1]])
            if seen!=genes.keys():
                raise ValueError('Missing MAG gene coordinates')
            sources=[('genes.fna','genes.fna'),('proteins.clean.faa','proteins.faa')]
            if (root/'proteins.faa').is_file(): sources.append(('proteins.faa','proteins.raw.faa'))
            for m in total:
                for _,name in sources: (stage/m/name).touch()
                if (root/'genes.gff').exists(): handles.get(m,'genes.gff').write('##gff-version 3\n')
            validated={}
            if (base/'01_MAG/reference.fa').is_file():
                for head,seq in fasta(base/'01_MAG/reference.fa'):
                    c=head.split()[0]
                    if c in validated or not seq: raise ValueError(c)
                    validated[c]=len(seq)
                    write_fasta(handles.get(contigs[c][0],'genome.fa'),c,seq)
                if validated.keys()!=contigs.keys(): raise ValueError('Missing MAG contigs')
            for c,(m,original) in contigs.items():
                assembly=original.rsplit('__c',1)[0] if '__c' in original else 'NA'
                csv.writer(handles.get(m,'contigs.tsv'),delimiter='\t').writerow(
                    [m,c,original,assembly,validated.get(c,'NA')])
            if (root/'genes.gff').exists():
                with (root/'genes.gff').open() as src_gff:
                    for line in src_gff:
                        if line.startswith('##FASTA'): break
                        if line.startswith('#') or not line.strip(): continue
                        handles.get(contigs[line.split('\t')[0]][0],'genes.gff').write(line)
            info=base/'01_MAG/MAG_summary.tsv'
            if info.is_file():
                for r in read_table(info):
                    m=r['MAG']
                    if m not in total: raise ValueError(m)
                    w=csv.writer(handles.get(m,'summary.tsv'),delimiter='\t')
                    w.writerow([*r,'contigs','genes'])
                    w.writerow([*r.values(),total[m],counts[m]])
            for src,name in sources:
                seen.clear()
                for head,seq in fasta(root/src):
                    g=head.split()[0]
                    if g in seen or not seq:
                        raise ValueError('Duplicate or empty sequence: '+g)
                    seen.add(g)
                    m=contigs[genes[g][0]][0]
                    write_fasta(handles.get(m,name),g,seq)
                if seen!=genes.keys():
                    raise ValueError('Missing sequence in '+src)
        finally:
            handles.close()
        with (stage/'index.tsv').open('w') as out:
            out.write('MAG\tcontigs\tgenes\tproteins\tdirectory\n')
            for m in sorted(total):
                out.write(f'{m}\t{total[m]}\t{counts[m]}\t{counts[m]}\t{m}/\n')
        previous=Path(folder)/'previous'
        if dest.exists():
            dest.rename(previous)
        try:
            stage.rename(dest)
        except BaseException:
            if previous.exists():
                previous.rename(dest)
            raise


def finish_catalog(old,base,tmp,ids,reps):
    from .results import read_annotations
    with (tmp/'functional_relations.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['gene_id','source','kind','value'])
        def emit(g,source,kind,value):
            if g not in reps:
                raise ValueError('Annotation ID does not match contig catalog: '+g)
            if value and value not in ('-','NA'):
                w.writerow([g,source,kind,value])
        read_annotations(base/'tasks',ids,emit)
    with (tmp/'rna_mapping.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['library_id','reference','bam','index','statistics'])
        for task in sorted(ids):
            if not task.startswith('map_rna_'):
                continue
            paths=['tasks/all_contigs/reference.fa']+['tasks/'+task+'/'+name for name in
                    ('alignment.bam','alignment.bam.bai','flagstat.txt')]
            if not all((base/path).is_file() for path in paths):
                raise ValueError('Incomplete contig mapping: '+task)
            w.writerow([task.removeprefix('map_rna_'),*paths])
    # Include candidates even if their MAG was not selected or their contig has no CDS.
    candidates={r['contig_id']:(r['candidate_MAGs'].split(';'),r['genome']) for r in
                read_table(tmp/'contig_origin.tsv') if r['candidate_MAGs']!='NA'}
    unseen=set(candidates)
    with (tmp/'candidate_contig_genes.tsv').open('w') as stream:
        w=csv.writer(stream,delimiter='\t')
        w.writerow(['candidate_MAG','contig_id','contig_gene','contig_catalog_rep','direct_representative_MAG'])
        for r in read_table(tmp/'cluster_members.tsv'):
            cid=r['contig_id']
            if cid not in candidates:
                continue
            unseen.discard(cid)
            bins,mag=candidates[cid]
            for candidate in bins:
                w.writerow([candidate,cid,r['member_gene'],r['representative_gene'],mag])
        for cid in sorted(unseen):
            bins,mag=candidates[cid]
            for candidate in bins:
                w.writerow([candidate,cid,'NA','NA',mag])
    if not (old/'01_MAG/members/index.tsv').is_file():
        export_members(old,tmp/'MAG_members')
    shutil.copyfile(Path(__file__).resolve().parents[1]/'OUTPUTS.md',tmp/'OUTPUTS.md')
