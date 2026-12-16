"""Explicit v0.3 reference and quantification adapters."""
import csv
import math
import sys
from pathlib import Path
from helpers import fasta, write_fasta


def representatives(clustered, proteins, coordinates, genome_map, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    ids = {h.split()[0] for h, seq in fasta(clustered)}
    proteins = dict((h.split()[0], seq) for h, seq in fasta(proteins))
    if not ids or not ids <= proteins.keys():
        raise ValueError('Representative CDS/protein IDs inconsistent')
    with (output/'proteins.faa').open('w') as handle:
        for gene in sorted(ids):
            write_fasta(handle, gene, proteins[gene])
    with open(coordinates) as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames
        coords = {r['gene_id']: r for r in reader}
    with (output/'gene_coordinates.tsv').open('w') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(coords[g] for g in sorted(ids))
    with open(genome_map) as handle:
        mags = {r['contig_id']: r['genome'] for r in csv.DictReader(handle, delimiter='\t')}
    clusters, members, representative = [], [], None
    with open(str(clustered)+'.clstr') as handle:
        for line in handle:
            if line.startswith('>'):
                if members:
                    clusters.append((representative, members))
                members, representative = [], None
            else:
                gene = line.split('>', 1)[1].split('...', 1)[0]
                members.append(gene)
                if line.rstrip().endswith('*'):
                    representative = gene
        if members:
            clusters.append((representative, members))
    seen = set()
    with (output/'cluster_members.tsv').open('w') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['representative_gene', 'member_gene', 'contig_id', 'MAG'])
        for representative, members in clusters:
            if representative not in ids:
                raise ValueError('Missing cluster representative')
            for gene in members:
                if gene in seen:
                    raise ValueError('Duplicate cluster membership')
                seen.add(gene)
                contig = coords[gene]['contig_id']
                writer.writerow([representative, gene, contig, mags[contig]])
    if seen != coords.keys():
        raise ValueError('Cluster membership does not cover every input gene')


def pooled_tpm(output, *quant_files):
    """Pipeline pooled TPM: sum NumReads/EffectiveLength, then normalize once.

    Components are disjoint PE fragments and QC orphan reads. This is not a
    joint Salmon fit. Component native estimates are retained for auditing.
    """
    counts, lengths, rates = {}, {}, {}
    expected = None
    if not quant_files:
        raise ValueError('No quantification components')
    for path in quant_files:
        seen = set()
        with open(path) as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            if not {'Name','Length','EffectiveLength','NumReads'} <= set(reader.fieldnames or []):
                raise ValueError('Missing Salmon columns: '+str(path))
            for row in reader:
                gene = row['Name']
                count, length, effective = float(row['NumReads']), int(row['Length']), float(row['EffectiveLength'])
                if not gene or gene in seen or length <= 0 or not math.isfinite(count) or count < 0:
                    raise ValueError('Invalid Salmon count/length/ID')
                if not math.isfinite(effective) or effective < 0 or (effective == 0 and count > 0):
                    raise ValueError('Invalid effective length')
                if gene in lengths and lengths[gene] != length:
                    raise ValueError('Reference lengths differ')
                seen.add(gene)
                counts[gene] = counts.get(gene, 0) + count
                rates[gene] = rates.get(gene, 0) + (count/effective if count else 0)
                lengths[gene] = length
        if not seen or (expected is not None and seen != expected):
            raise ValueError('Component gene sets differ or empty')
        expected = seen
    total = math.fsum(rates.values())
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_name(output.name+'.tmp')
    with temporary.open('w') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['Name', 'Length', 'EffectiveLength', 'TPM', 'NumReads'])
        for gene in sorted(counts):
            # Equivalent pooled effective length; preserves C/L = pooled rate.
            effective = counts[gene]/rates[gene] if rates[gene] else lengths[gene]
            writer.writerow([gene, lengths[gene], effective,
                             rates[gene]/total*1e6 if total else 0, counts[gene]])
    temporary.replace(output)


if __name__ == '__main__':
    {'representatives': representatives, 'pooled_tpm': pooled_tpm}[sys.argv[1]](*sys.argv[2:])
