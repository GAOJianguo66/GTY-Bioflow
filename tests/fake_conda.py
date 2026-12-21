#!/usr/bin/env python3
"""TEST DOUBLE ONLY. Produces synthetic files, performs NO biological analysis.
Never install this file as conda or put it on a production PATH.
"""
import csv
import gzip
import shutil
import sys
from pathlib import Path

def val(flag):return args[args.index(flag)+1]
def many(flag):
    i=args.index(flag)+1;out=[]
    while i<len(args) and not args[i].startswith('-'):
        out.append(args[i]);i+=1
    return out
def put(path,text):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text)
def fasta(path):
    name=None;seq=[]
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            if name:yield name,''.join(seq)
            name=line[1:].split()[0];seq=[]
        else:seq.append(line)
    if name:yield name,''.join(seq)
def copy_read(source,target):
    src=gzip.open(source,'rb') if source.endswith('.gz') else open(source,'rb')
    dst=gzip.open(target,'wb') if target.endswith('.gz') else open(target,'wb')
    with src,dst:shutil.copyfileobj(src,dst)

args=sys.argv[1:]
if args[0]!='run':raise SystemExit('fake_conda only implements run for tests')
i=1+int(args[1]=='--no-capture-output');assert args[i] in ('-n','-p');args=args[i+2:];tool=args[0];args=args[1:]
if tool=='fastp':
    copy_read(val('-i'),val('-o'));copy_read(val('-I'),val('-O'))
    if '--unpaired1' in args:
        copy_read(val('-i'),val('--unpaired1'));copy_read(val('-I'),val('--unpaired2'))
    put(val('--json'),'{}');put(val('--html'),'<p>synthetic QC</p>')
elif tool=='NanoPlot':put(Path(val('-o'))/'NanoStats.txt','synthetic long-read stats')
elif tool=='filtlong':
    source=args[-1]
    with (gzip.open(source,'rt') if source.endswith('.gz') else open(source)) as f:sys.stdout.write(f.read())
elif tool in {'megahit','metaspades.py','flye'}:
    folder=val('--out-dir') if tool=='flye' else val('-o')
    filename={'megahit':'final.contigs.fa','metaspades.py':'contigs.fasta','flye':'assembly.fasta'}[tool]
    put(Path(folder)/filename,'>contig_1\n'+'ATGAAATAA'+'ATG'*997+'\n')
elif tool=='bowtie2-build':
    for suffix in ['1','2','3','4','rev.1','rev.2']:put(args[-1]+'.'+suffix+'.bt2l','synthetic index')
elif tool=='bowtie2':sys.stdout.write('synthetic SAM stream\n')
elif tool=='samtools':
    if args[0]=='sort':put(val('-o'),sys.stdin.read())
    elif args[0]=='index':put(args[-1]+'.bai','synthetic index')
    elif args[0]=='flagstat':sys.stdout.write('synthetic flagstat\n')
    elif args[0]!='quickcheck':raise SystemExit('unexpected samtools command')
elif tool=='pilon':
    put(Path(val('--outdir'))/(val('--output')+'.fasta'),Path(val('--genome')).read_text())
elif tool=='jgi_summarize_bam_contig_depths':
    bams=args[args.index('--outputDepth')+2:]
    # Find matching normalize task from depth task ID; only tests use this lookup.
    key=Path(val('--outputDepth')).parent.name.removeprefix('depth_')
    ref=Path(val('--outputDepth')).parent.parent/('normalize_'+key)/'contigs.fa'
    cols=['contigName','contigLen','totalAvgDepth']
    for b in bams:cols += [Path(b).name,Path(b).name+'-var']
    text='\t'.join(cols)+'\n'
    for h,s in fasta(ref):text+='\t'.join([h,str(len(s)),'10']+['10','1']*len(bams))+'\n'
    put(val('--outputDepth'),text)
elif tool=='metabat2':put(val('-o')+'.1.fa',Path(val('-i')).read_text())
elif tool=='run_MaxBin.pl':put(val('-out')+'.001.fasta',Path(val('-contig')).read_text())
elif tool=='SemiBin2':
    dest=Path(val('-o'))/'output_bins/bin.1.fa.gz';dest.parent.mkdir(parents=True,exist_ok=True)
    with gzip.open(dest,'wt') as f:f.write(Path(val('-i')).read_text())
elif tool=='DAS_Tool':put(val('-o')+'_DASTool_bins/bin.1.fa',Path(val('-c')).read_text())
elif tool=='checkm2':
    text='Name\tCompleteness\tContamination\n'
    for p in sorted(Path(val('--input')).glob('*.fa')):text+=p.stem+'\t95\t1\n'
    put(Path(val('--output-directory'))/'quality_report.tsv',text)
elif tool=='dRep':
    dest=Path(args[1]);genomes=many('-g')
    for g in genomes:put(dest/'dereplicated_genomes'/Path(g).name,Path(g).read_text())
    put(dest/'data_tables/Wdb.csv','genome\n'+'\n'.join(Path(g).name for g in genomes))
elif tool=='gtdbtk':put(Path(val('--out_dir'))/'gtdbtk.bac120.summary.tsv','user_genome\tclassification\nMAG_1\td__Bacteria\n')
elif tool=='prodigal':
    cds=[];proteins=[];gff=['##gff-version 3']
    for n,(h,s) in enumerate(fasta(val('-i')),1):
        gene=h+'_1';cds.append('>'+gene+'\nATGAAATAA\n');proteins.append('>'+gene+'\nMK*\n')
        gff.append(f'{h}\tProdigal\tCDS\t1\t9\t.\t+\t0\tID={n}_1;partial=00')
    put(val('-d'),''.join(cds));put(val('-a'),''.join(proteins));put(val('-o'),'\n'.join(gff)+'\n')
elif tool=='emapper.py':
    gene=next(fasta(val('-i')))[0]
    put(Path(val('--output_dir'))/(val('--output')+'.emapper.annotations'),'#query\tKEGG_ko\n'+gene+'\tko:K00001\n')
elif tool=='interproscan':
    for ext in ['tsv','xml','gff3']:put(val('-b')+'.'+ext,'' if ext=='tsv' else 'synthetic InterPro result\n')
elif tool=='featureCounts':
    with open(val('-a')) as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    text='Geneid\tChr\tStart\tEnd\tStrand\tLength\t'+args[-1]+'\n'
    for r in rows:text+='\t'.join([r['GeneID'],r['Chr'],r['Start'],r['End'],r['Strand'],'9','2'])+'\n'
    put(val('-o'),text);put(val('-o')+'.summary','Status\tBAM\nAssigned\t2\n')
elif tool=='coverm':
    definition=Path(val('--genome-definition')).read_text().splitlines()
    genomes=sorted({line.split('\t')[0] for line in definition})
    put(val('--output-file'),'Genome\tRelative Abundance (%)\tMean\tCovered Fraction\nunmapped\t0\tNA\tNA\n'+''.join(g+'\t50\t10\t0.9\n' for g in genomes))
elif tool=='cd-hit-est':
    records=list(fasta(val('-i')))
    # Collapse identical synthetic CDS into a single representative.
    first=records[0][0]
    put(val('-o'),'>'+first+'\n'+records[0][1]+'\n')
    put(val('-o')+'.clstr','>Cluster 0\n'+''.join(str(i)+'\t'+str(len(seq))+'nt, >'+gene+'... '+('*' if i==0 else 'at +/100.00%')+'\n' for i,(gene,seq) in enumerate(records)))
elif tool=='sortmerna':
    reads=[args[i+1] for i,a in enumerate(args) if a=='--reads']
    for source,suffix in zip(reads,['_fwd.fq','_rev.fq'] if len(reads)==2 else ['.fq']):copy_read(source,val('--other')+suffix)
elif tool=='salmon':
    if args[0]=='index':
        put(Path(val('-i'))/'versionInfo.json','{}');put(Path(val('-i'))/'ids.txt','\n'.join(h for h,s in fasta(val('-t'))))
    else:
        genes=(Path(val('-i'))/'ids.txt').read_text().splitlines()
        put(Path(val('-o'))/'quant.sf','Name\tLength\tEffectiveLength\tTPM\tNumReads\n'+''.join(g+'\t9\t9\t'+str(1e6/len(genes))+'\t1\n' for g in genes))
else:raise SystemExit('Unknown synthetic tool '+tool)
