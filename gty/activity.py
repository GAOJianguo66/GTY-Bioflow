"""Paired RNA/DNA relative transcription index; never an absolute copy number."""
import csv
import math
from pathlib import Path


def read_matrix(path):
    with Path(path).open() as handle:
        reader = csv.reader(handle, delimiter='\t')
        header = next(reader)
        if len(header) < 2 or len(header) != len(set(header)):
            raise ValueError('Invalid matrix header: '+str(path))
        rows = {}
        for row in reader:
            if len(row) != len(header) or row[0] in rows:
                raise ValueError('Duplicate ID or malformed matrix: '+str(path))
            values = [None if v=='NA' else float(v) for v in row[1:]]
            if any(not math.isfinite(v) or v < 0 for v in values if v is not None):
                raise ValueError('Nonfinite/negative abundance: '+str(path))
            rows[row[0]] = dict(zip(header[1:], values))
    if not rows:
        raise ValueError('Empty gene matrix: '+str(path))
    for sample in header[1:]:
        total = math.fsum((row[sample] or 0) for row in rows.values())
        if total and not math.isclose(total, 1e6, rel_tol=1e-5):
            raise ValueError('TPM column does not sum to 1e6: '+sample)
    return header[1:], rows


def transcription_ratio(dna_path, rna_path, output, pairs, minimum_dna_tpm=0):
    dna_samples, dna = read_matrix(dna_path)
    rna_samples, rna = read_matrix(rna_path)
    if dna.keys() != rna.keys():
        raise ValueError('DNA/RNA gene universes differ')
    if set(pairs)-set(rna_samples) or set(pairs.values())-set(dna_samples):
        raise ValueError('Activity pairing references missing library')
    output=Path(output);output.parent.mkdir(parents=True,exist_ok=True)
    temp=output.with_name(output.name+'.tmp')
    with temp.open('w') as handle:
        writer=csv.writer(handle,delimiter='\t');writer.writerow(['gene_id',*pairs])
        for gene in sorted(dna):
            writer.writerow([gene,*[rna[gene][rna_id]/dna[gene][dna_id]
                if rna[gene][rna_id] is not None and dna[gene][dna_id] is not None and dna[gene][dna_id] > minimum_dna_tpm else 'NA'
                for rna_id,dna_id in pairs.items()]])
    temp.replace(output)
    with output.with_name('RNA_DNA_pairing.tsv').open('w') as handle:
        writer=csv.writer(handle,delimiter='\t')
        writer.writerow(['RNA_library','DNA_library','minimum_DNA_TPM_exclusive'])
        writer.writerows((a,b,minimum_dna_tpm) for a,b in pairs.items())
