"""Pipeline construction. Inputs/outputs are explicit; no scanning of rawdata trees."""
from collections import defaultdict
from pathlib import Path
from .engine import Pattern, OptionalReads
from .config import STAGES

class Workflow:
    functional_catalog = True
    def __init__(self, engine, samples):
        self.e, self.samples = engine, samples
        self.c = engine.cfg
        self.threads = self.c['resources']['threads']
        self.reads, self.assemblies, self.das_dirs = {}, {}, []
        self.orphans = {}
        self.bam_reads = {}
        self.mag_ref = self.mag_map = self.repdir = self.mag_genes = None

    def add(self, name, commands, outputs, inputs=(), description=''):
        self.e.task(name, commands, outputs, inputs, description)

    def d(self, name):
        return self.e.directory(name)

    def run(self, until):
        for stage in STAGES[:STAGES.index(until)+1]:
            getattr(self, stage)()

    def qc(self):
        c, e = self.c['qc'], self.e
        for s in self.samples:
            pair = [Path(s.file1)] + ([Path(s.file2)] if s.file2 else [])
            name = 'qc_' + s.library_id
            root = self.d(name)
            if s.input_stage not in {'raw','clean','non_rrna'}:
                raise ValueError(f'{s.library_id}: 执行/计划前请填写 input_stage')
            if s.data_type.endswith('_PE') and s.input_stage == 'raw':
                a,b = root/'R1.fq.gz', root/'R2.fq.gz'
                fastp_threads = min(self.threads, 16)
                extras = []
                orphan = [root/"U1.fq.gz",root/"U2.fq.gz"] if c["keep_unpaired"] else []
                if orphan: extras += ["--unpaired1",orphan[0],"--unpaired2",orphan[1]]
                if c["detect_adapter_for_pe"]: extras += ["--detect_adapter_for_pe"]
                self.orphans[s.library_id] = orphan
                self.add(name, [[e.cmd('qc','fastp','-i',pair[0],'-I',pair[1],'-o',a,'-O',b,
                    '-w',fastp_threads,*extras,'--length_required',c['fastp_min_length'],
                    '--qualified_quality_phred',c['fastp_qualified_quality'],
                    '--html',root/'fastp.html','--json',root/'fastp.json')],
                    [e.internal('check_fastq',a,b,1000)]],
                    [a,b,*orphan,root/'fastp.json',root/'fastp.html'],pair,'Paired-end QC with fastp; validate paired identifiers')
                pair = [a,b]
            if s.data_type in {'ONT','HIFI'}:
                if c['nanoplot']:
                    name = 'nanoplot_' + s.library_id
                    root = self.d(name)
                    self.add(name, [[e.cmd('longread','NanoPlot','--fastq',pair[0],'-t',self.threads,
                        '-o',root/'report')]], [root/'report/NanoStats.txt'],pair,
                        'Long-read quality summary before optional length filtering')
                if c['filtlong'] and s.input_stage == 'raw':
                    name = 'filtlong_' + s.library_id
                    root = self.d(name)
                    output = root/'filtered.fastq'
                    self.add(name, [[e.cmd('longread','filtlong','--min_length',c['long_min_length'],
                        pair[0],stdout=output)], [e.internal('check_fastq',output,'',1000)]],
                        [output],pair,'Length-only long-read filter; no percentage/target-base subsampling')
                    pair = [output]
            self.reads[s.library_id] = pair

    def index(self, tag, reference, role='binning'):
        name = 'index_' + tag
        prefix = self.d(name)/'reference'
        self.add(name, [[self.e.cmd(role,'bowtie2-build','--large-index','--threads',self.threads,
                  reference,prefix)]], [Path(str(prefix)+'.'+suffix+'.bt2l') for suffix in
                    ['1','2','3','4','rev.1','rev.2']], [reference], 'Build large Bowtie2 index')
        return prefix

    def map_reads(self, tag, reference, prefix, pairs, role='binning', singles=()):
        e = self.e
        name = 'map_' + tag
        root = self.d(name)
        bam = root/'alignment.bam'
        # Total mapper + sorter workers stay near the requested budget.
        mapper_threads = max(1,self.threads//2)
        sorter_threads = max(0,self.threads-mapper_threads-1)
        r1 = ','.join(str(x[0]) for x in pairs)
        r2 = ','.join(str(x[1]) for x in pairs)
        read_args = ['-1',r1,'-2',r2] if pairs else []
        if singles: read_args += [OptionalReads('-U',list(singles))]
        mapper = e.cmd(role,'bowtie2','--'+self.c['mapping']['preset'],'-x',prefix,*read_args,'-p',mapper_threads)
        mapper.empty_inputs=[p for pair in pairs for p in pair]+list(singles);mapper.empty_reference=str(reference)
        self.bam_reads[str(bam)]=mapper.empty_inputs
        commands = [[mapper,
                     e.cmd(role,'samtools','sort','-@',sorter_threads,'-m',
                           str(self.c['resources']['sort_memory_mb'])+'M','-T',root/'sort',
                           '-o',bam,'-')],
                    [e.cmd(role,'samtools','quickcheck','-v',bam)],
                    [e.cmd(role,'samtools','index','-@',max(0,self.threads-1),bam)],
                    [e.cmd(role,'samtools','flagstat','-@',max(0,self.threads-1),bam,
                           stdout=root/'flagstat.txt')]]
        self.add(name, commands, [bam,Path(str(bam)+'.bai'),root/'flagstat.txt'],
                 [reference,Pattern(str(prefix)+'.*.bt2l'),*[p for pair in pairs for p in pair],*singles],
                 'Bowtie2 mapping, coordinate sorting, BAM integrity check and alignment statistics')
        return bam

    def assembly(self):
        e,c = self.e,self.c['assembly']
        groups = defaultdict(list)
        for s in self.samples:
            if s.data_type == 'DNA_PE' and c['short_reads']:
                key = ('g_'+s.assembly_group if c['coassembly'] and s.assembly_group else 's_'+s.sample_id)
                groups['short_'+key].append(s)
        for key, samples in groups.items():
            name = 'assemble_'+key
            root = self.d(name)
            pairs = [self.reads[s.library_id] for s in samples]
            inputs = [p for pair in pairs for p in pair]
            singles = [p for s in samples for p in self.orphans.get(s.library_id,[])]
            inputs += singles
            assembler = c['short_read_assembler']
            if assembler == 'megahit':
                contigs = root/'megahit/final.contigs.fa'
                cmds = [[e.cmd('assembly','megahit','-1',','.join(str(p[0]) for p in pairs),
                    '-2',','.join(str(p[1]) for p in pairs),'-o',root/'megahit',
                    '-t',self.threads,'-m',int(self.c['resources']['memory_gb']*1024**3),
                    '--min-contig-len',c['min_contig_length'],'--presets',c['megahit_preset'],OptionalReads('-r',singles))]]
            else:
                # Concatenate reads within this explicitly chosen group as one PE library.
                merge = 'merge_'+key
                mr = self.d(merge)
                a,b = mr/'R1.fastq',mr/'R2.fastq'
                self.add(merge, [[e.internal('concatenate',a,*[p[0] for p in pairs])],
                                [e.internal('concatenate',b,*[p[1] for p in pairs])]],
                         [a,b],inputs,'Merge reads only within an explicit assembly group')
                extra = ['-k',','.join(map(str,c['spades_kmers']))]
                if c['spades_only_assembler']: extra += ['--only-assembler']
                if singles:
                    u=self.d('merge_unpaired_'+key)/'U.fastq'
                    self.add('merge_unpaired_'+key,[[e.internal('concatenate',u,*singles)]],[u],singles,'Merge retained single reads for assembly')
                    extra += [OptionalReads('-s',[u])]
                contigs = root/'spades/contigs.fasta'
                cmds = [[e.cmd('assembly','metaspades.py','-1',a,'-2',b,'-o',root/'spades',
                         '-t',self.threads,'-m',self.c['resources']['memory_gb'],*extra)]]
                inputs = [a,b]+([u] if singles else [])
            self.add(name,cmds,[contigs],inputs,'Short-read assembly with '+assembler)
            self.register_assembly(key,contigs,[s.sample_id for s in samples],'short_read')
        long_groups = defaultdict(list)
        for s in self.samples:
            if s.data_type in {'ONT','HIFI'} and c['long_reads']:
                long_groups[(s.sample_id,s.data_type)].append(s)
        for (sample,kind), samples in long_groups.items():
            key = f'long_s_{sample}_{kind}'
            name = 'assemble_'+key
            root = self.d(name)
            reads = [self.reads[s.library_id][0] for s in samples]
            mode = 'pacbio-hifi' if kind == 'HIFI' else c['ont_mode']
            if mode is None:
                if e.execute:
                    raise ValueError('ONT mode 未确认')
                mode = 'CONFIRM_ONT_MODE'
                e.note('ONT chemistry/basecaller 尚未确认：需设置 assembly.ont_mode 才能运行三代组装')
            args = ['--'+mode,*reads,'--meta','--threads',self.threads,'--out-dir',root/'flye',
                    '--iterations',c['flye_iterations']]
            if kind == 'ONT' and c['ont_read_error'] is not None:
                args += ['--read-error',c['ont_read_error']]
            contigs = root/'flye/assembly.fasta'
            self.add(name,[[e.cmd('longread','flye',*args)]],[contigs],reads,'Metagenomic long-read assembly with Flye')
            matches = [s for s in self.samples if s.data_type == 'DNA_PE' and s.sample_id == sample]
            if self.c['polishing']['enabled'] and matches:
                for iteration in range(1,self.c['polishing']['rounds']+1):
                    tag = f'polish_{key}_{iteration}'
                    index = self.index(tag,contigs,'polish')
                    bam = self.map_reads(tag,contigs,index,[self.reads[s.library_id] for s in matches],'polish')
                    polish_singles=[p for s in matches for p in self.orphans.get(s.library_id,[])]
                    ubam=self.map_reads(tag+'_unpaired',contigs,index,[],'polish',singles=polish_singles) if polish_singles else None
                    name = tag
                    root = self.d(name)
                    output = root/'pilon/polished.fasta'
                    self.add(name,[[e.cmd('polish','pilon','-Xms512m','-Xmx128g','--genome',contigs,'--frags',bam,
                       *(['--unpaired',ubam] if ubam else []),'--outdir',root/'pilon','--output','polished','--fix','bases','--changes',
                       variables={'JAVA_TOOL_OPTIONS':'-Xmx128g'})]],
                       [output],[contigs,bam,Path(str(bam)+'.bai')]+([ubam,Path(str(ubam)+'.bai')] if ubam else []),
                       'Pilon base polishing using only DNA reads from the same biological sample')
                    contigs = output
            elif self.c['polishing']['enabled']:
                e.note(f'{key}: 无同样本二代 DNA，保留 Flye 组装，不进行跨样本纠错')
            self.register_assembly(key,contigs,[sample],'long_read')
        if not self.assemblies:
            raise ValueError('没有组装任务；至少启用一种有输入数据的组装模式')

    def register_assembly(self,key,source,samples,kind):
        name = 'normalize_'+key
        root = self.d(name)
        ref = root/'contigs.fa'
        self.add(name,[[self.e.internal('normalize',source,ref,key,
            self.c['assembly']['min_contig_length'],root/'contig_map.tsv')]],
            [ref,root/'contig_map.tsv'],[source],'Stable assembly-specific contig identifiers and length filtering')
        self.assemblies[key] = {'reference':ref,'samples':set(samples),'kind':kind}

    def coverage_samples(self, assembly):
        dna = [s for s in self.samples if s.data_type == 'DNA_PE']
        choice = self.c['binning']['coverage']
        if choice == 'all_dna':
            return dna
        if choice == 'same_sample':
            return [s for s in dna if s.sample_id in assembly['samples']]
        if isinstance(choice,list):
            missing = set(choice)-{s.library_id for s in dna}
            if missing:
                raise ValueError(f'coverage 中不是 DNA library_id: {sorted(missing)}')
            if len(set(choice)) != len(choice):
                raise ValueError('coverage library_id 重复')
            return [s for s in dna if s.library_id in choice]
        raise ValueError('binning.coverage 应为 all_dna / same_sample / library_id 列表')

    def binning(self):
        e,c = self.e,self.c['binning']
        if not c['enabled']:
            e.note('分箱关闭；MAG、MAG 注释与定量阶段不执行')
            return
        if not any(c[k] for k in ['metabat2','maxbin2','semibin2']):
            raise ValueError('至少启用一路分箱')
        for key, assembly in self.assemblies.items():
            ref = assembly['reference']
            samples = self.coverage_samples(assembly)
            if not samples:
                raise ValueError(f'{key}: 当前覆盖度选项下没有二代 DNA；此版分箱需要二代覆盖度')
            index = self.index(key,ref)
            bams = [self.map_reads(key+'_'+s.library_id,ref,index,[self.reads[s.library_id]], singles=self.orphans.get(s.library_id,[])) for s in samples]
            name = 'depth_'+key
            depth = self.d(name)/'depth.tsv'
            self.add(name,[[e.cmd('binning','jgi_summarize_bam_contig_depths','--outputDepth',depth,*bams)]],
                     [depth],bams,'Multi-sample contig depth with JGI depth summarizer')
            tables, labels = [],[]
            if c['metabat2']:
                name = 'metabat_'+key
                root = self.d(name)
                self.add(name,[[e.cmd('binning','metabat2','-i',ref,'-a',depth,'-o',root/'bin',
                    '-t',self.threads,'-m',c['min_contig_length'],'-s',c['metabat_min_bin_size'])]],
                    [Pattern(str(root/'bin.*.fa'))],[ref,depth],'MetaBAT2 binning')
                tables.append(self.make_bin_table(name,root,'metabat2'));labels.append('metabat2')
            if c['maxbin2']:
                prep = 'maxbin_depth_'+key
                abund = self.d(prep)/'abund'
                self.add(prep,[[e.internal('depth_maxbin',depth,abund)]],
                    [abund],[depth],'Convert each JGI mean-depth column to MaxBin two-column abundance format')
                name = 'maxbin_'+key
                root = self.d(name)
                self.add(name,[[e.cmd('binning','run_MaxBin.pl','-contig',ref,'-out',root/'bin',
                   '-abund_list',abund/'abundance.list','-thread',self.threads,
                   '-min_contig_length',c['maxbin_min_contig_length'],'-markerset',c['maxbin_markers'])]],
                   [Pattern(str(root/'bin.*.fasta'))],[ref,abund],'MaxBin2 binning with explicit marker set')
                tables.append(self.make_bin_table(name,root,'maxbin2'));labels.append('maxbin2')
            if c['semibin2']:
                name = 'semibin_'+key
                root = self.d(name)
                bins = root/'semibin/output_bins'
                sc=self.c['semibin']
                selected=list(bams)
                if sc['mode']=='pretrained':
                    matches=[s for s in self.samples if s.data_type=='DNA_PE' and s.sample_id in assembly['samples']]
                    if len(assembly['samples']) != 1 or not matches:
                        raise ValueError(f'{key}: pretrained SemiBin requires one biological sample with matched DNA; select self_supervised explicitly')
                    if sc['coverage'] != 'same_sample':
                        raise ValueError('pretrained SemiBin requires coverage: same_sample')
                    selected=[self.map_reads('semibin_'+key,ref,index,[self.reads[s.library_id] for s in matches],
                        singles=[p for s in matches for p in self.orphans.get(s.library_id,[])])]
                    mode=['--environment',sc['environment']]
                else:
                    if sc['coverage']=='same_sample':
                        selected=[bam for sample,bam in zip(samples,bams) if sample.sample_id in assembly['samples']]
                        if not selected: raise ValueError('No same-sample BAM for self-supervised SemiBin')
                    mode=['--self-supervised','--epochs',sc['epochs'],'--batch-size',sc['batch_size']]
                self.add(name,[[e.cmd('binning','SemiBin2','single_easy_bin',*mode,
                    '-i',ref,'-b',*selected,'-o',root/'semibin','-t',sc['threads'],
                    '-m',sc['min_len'],'--sequencing-type',assembly['kind'])]],
                    [bins],[ref,*selected],'SemiBin2 '+sc['mode']+'; explicit independent threads and contig minimum')
                tables.append(self.make_bin_table(name,bins,'semibin2'));labels.append('semibin2')
            name = 'das_'+key
            root = self.d(name)
            prefix = root/'DASTool'
            bins = root/'DASTool_DASTool_bins'
            self.add(name,[[e.cmd('binning','DAS_Tool','-i',','.join(map(str,tables)),
                 '-l',','.join(labels),'-c',ref,'-o',prefix,'--threads',self.threads,
                 '--search_engine','diamond','--score_threshold',c['das_score_threshold'],'--write_bins')]],
                 [bins],[ref,*tables],'DAS Tool integration of all enabled binners')
            self.das_dirs.append(bins)

    def make_bin_table(self, tag, directory, label):
        name = 'table_'+tag
        table = self.d(name)/'contig2bin.tsv'
        self.add(name,[[self.e.internal('bins_table',directory,table,label)]],
                 [table],[directory],'Convert FASTA bins (including gzip) into contig-to-bin table')
        return table

    def mag(self):
        if not self.c['binning']['enabled']:
            return
        e,c = self.e,self.c['mag']
        name = 'collect_bins'
        bins = self.d(name)/'bins'
        self.add(name,[[e.internal('collect_bins',bins,*self.das_dirs)]],
                 [bins,self.d(name)/'bin_sources.tsv'],self.das_dirs,'Collect bins with globally unique genome names')
        name = 'checkm2'
        root = self.d(name)
        report = root/'checkm2/quality_report.tsv'
        args = ['predict','--threads',self.threads,'--input',bins,'--extension','fa',
                '--output-directory',root/'checkm2']
        db = e.site['databases']['checkm2']
        if db:
            args += ['--database_path',db]
        self.add(name,[[e.cmd('checkm2','checkm2',*args,variables={'TMPDIR':'/tmp','TMP':'/tmp','TEMP':'/tmp'})]],[report],[bins]+([db] if db else []),
                 'CheckM2 completeness and contamination; retain existing database configuration')
        name = 'quality_csv'
        quality = self.d(name)/'genome_information.csv'
        self.add(name,[[e.internal('quality_csv',report,bins,quality)]],[quality],[report,bins],
                 'Pass CheckM2 estimates to dRep without rerunning CheckM1')
        name = 'drep'
        root = self.d(name)
        self.repdir = root/'drep/dereplicated_genomes'
        self.add(name,[[e.cmd('binning','dRep','dereplicate',root/'drep','-g',Pattern(str(bins/'*.fa')),
            '-p',self.threads,'--genomeInfo',quality,'-comp',c['completeness'],'-con',c['contamination'],
            '-pa',c['primary_ani'],'-sa',c['secondary_ani'],'-l',c['minimum_length'])]],
            [self.repdir,root/'drep/data_tables/Wdb.csv'],[bins,quality],
            'Quality filtering and genome dereplication using CheckM2 quality information')
        name = 'mag_reference'
        root = self.d(name)
        self.mag_ref, self.mag_map = root/'reference.fa',root/'contig_genome.tsv'
        self.add(name,[[e.internal('combine_reference',self.repdir,self.mag_ref,self.mag_map)]],
            [self.mag_ref,self.mag_map],[self.repdir],'Build shared MAG reference and retain contig-to-genome mapping')
        if c['taxonomy']:
            name = 'gtdbtk'
            root = self.d(name)
            db = e.site['databases']['gtdbtk']
            self.add(name,[[e.cmd('taxonomy','gtdbtk','classify_wf','--genome_dir',self.repdir,
                '--out_dir',root/'gtdbtk','--extension','fa','--cpus',self.threads,*(['--skip_ani_screen'] if c['skip_ani_screen'] else []),
                variables={'GTDBTK_DATA_PATH':db})]],
                [Pattern(str(root/'gtdbtk/gtdbtk.*.summary.tsv'))],[self.repdir],
                'GTDB-Tk classification; bacterial and archaeal summaries retained')

    def genes(self,tag,ref):
        e = self.e
        name = 'genes_'+tag
        root = self.d(name)
        cds,aa,gff = root/'genes.fna',root/'proteins.faa',root/'genes.gff'
        saf,link,clean,audit = root/'genes.saf',root/'gene_coordinates.tsv',root/'proteins.clean.faa',root/'protein_cleanup.tsv'
        self.add(name,[[e.cmd('annotation','prodigal','-i',ref,'-d',cds,'-a',aa,'-o',gff,'-f','gff','-p','meta')],
            [e.internal('gene_map',gff,cds,aa,saf,link,clean,
                        self.c['annotation']['internal_stop_policy'],audit)]],
            [cds,aa,gff,saf,link,clean,audit],[ref],
            'Prokaryotic CDS/protein/GFF prediction; explicit coordinate mapping; preserve original proteins')
        self.add('audit_'+tag,[[e.internal('reference_audit',ref,cds,aa,gff,link,self.d('audit_'+tag)/'manifest.json')]],
            [self.d('audit_'+tag)/'manifest.json',self.d('audit_'+tag)/'duplicate_cds.tsv'],[ref,cds,aa,gff,link],'Verify reference sequences, coordinates, IDs and SHA256 identities')
        return {'cds':cds,'aa':aa,'gff':gff,'saf':saf,'link':link,'clean':clean}

    def annotation(self):
        if self.mag_ref is None:
            return
        e,c = self.e,self.c['annotation']
        self.mag_genes = self.genes('mags',self.mag_ref)
        protein = self.mag_genes['clean']
        if c['cdhit']:
            name='cdhit';root=self.d(name);out=root/'clustered.fna'
            self.add(name,[[e.cmd('annotation','cd-hit-est','-i',self.mag_genes['cds'],'-o',out,'-c',c['cdhit_identity'],'-aS',c['cdhit_coverage'],'-G',0,'-g',0,'-T',self.threads,'-M',int(self.c['resources']['memory_gb']*1024))]],[out,Path(str(out)+'.clstr')],[self.mag_genes['cds']], 'Optional all-reference CDS similarity clusters; never replaces gene-level count reference')
        if c['eggnog']:
            name = 'eggnog'
            root = self.d(name)
            self.add(name,[[e.cmd('annotation','emapper.py','-i',protein,'--itype','proteins',
                '-m','diamond','--data_dir',e.site['databases']['eggnog'],'--cpu',self.threads,
                '--output','annotation','--output_dir',root)]],
                [root/'annotation.emapper.annotations'],[protein],'eggNOG-mapper protein functional annotation')
        if c['interproscan']:
            name = 'interproscan'
            root = self.d(name)
            args = ['-i',protein,'-b',root/'annotation','-f','TSV,XML,GFF3','-cpu',self.threads,
                    '-iprlookup','-goterms','-pa','-dp','-T',root/'scratch']
            if c['interpro_residue']: args += ['--enable-tsv-residue-annot']
            if c['interpro_applications']:
                args += ['-appl',','.join(c['interpro_applications'])]
            self.add(name,[[e.cmd('interpro','interproscan',*args)]],
                [root/'annotation.tsv',root/'annotation.xml',root/'annotation.gff3'],[protein],
                'InterProScan on a separate protein copy with explicit stop-codon handling')

    def count(self,tag,bam,genes,strand,mapq,paired=True):
        name = 'count_'+tag
        root = self.d(name)
        counts = root/'counts.tsv'
        cmd=self.e.cmd('rnaseq','featureCounts','-T',self.threads,'-F','SAF',
            '-a',genes['saf'],'-o',counts,*(['-p','--countReadPairs','-B','-C'] if paired else []),'--primary',
            '-s',strand,'-Q',mapq,bam)
        cmd.empty_inputs=self.bam_reads.get(str(bam),[])
        cmd.empty_argv=self.e.internal('zero_counts',genes['saf'],counts).argv
        self.add(name,[[cmd]],[counts,Path(str(counts)+'.summary')],
            [bam,genes['saf'],*cmd.empty_inputs],'MAPQ-filtered '+('paired fragments' if paired else 'single reads')+'; primary alignments; default ambiguity exclusion')
        return counts

    def quant(self):
        if not self.c['quantification']['dna'] or self.mag_ref is None:
            return
        e = self.e
        index = self.index('dna_mags',self.mag_ref)
        definition = self.d('coverm_definition')/'genome_definition.tsv'
        self.add('coverm_definition',[[e.internal('coverm_definition',self.mag_map,definition)]],
                 [definition],[self.mag_map],'Genome definition for shared-reference BAM quantification')
        items,inputs = [],[]
        for s in self.samples:
            if s.data_type != 'DNA_PE':
                continue
            bam = self.map_reads('dna_mags_'+s.library_id,self.mag_ref,index,[self.reads[s.library_id]])
            counts = self.count('dna_'+s.library_id,bam,self.mag_genes,0,self.c['quantification']['min_mapq'])
            counts=self.with_orphan_counts('dna_'+s.library_id,self.mag_ref,index,s,genes=self.mag_genes,paired_counts=counts,strand=0,mapq=self.c['quantification']['min_mapq'])
            items += [s.library_id,counts];inputs.append(counts)
            name = 'coverm_'+s.library_id
            root = self.d(name)
            if self.orphans.get(s.library_id):
                bam=self.map_reads('dna_abundance_'+s.library_id,self.mag_ref,index,[self.reads[s.library_id]],singles=self.orphans[s.library_id])
            # Reuse competitive mapping including unmapped reads for the abundance denominator.
            self.add(name,[[e.cmd('binning','coverm','genome','--bam-files',bam,
                '--genome-definition',definition,'--threads',self.threads,
                '--methods','relative_abundance','mean','covered_fraction','--min-covered-fraction',self.c['quantification']['coverm_min_covered_fraction'],
                '--output-file',root/'abundance.tsv')]],
                [root/'abundance.tsv'],[bam,self.mag_ref,definition],
                'CoverM genome coverage/relative abundance from competitive Bowtie2 mapping')
        if items:
            self.merge_matrix('dna',items,inputs,self.mag_genes,True)

    def with_orphan_counts(self,tag,ref,index,s,genes,paired_counts,strand,mapq,singles=None):
        singles=self.orphans.get(s.library_id,[]) if singles is None else singles
        parts=[paired_counts]
        for n,path in enumerate(singles,1):
            label=tag+'_U'+str(n)
            bam=self.map_reads(label,ref,index,[],singles=[path])
            direction=(3-strand) if n==2 and strand in {1,2} else strand
            parts.append(self.count(label,bam,genes,direction,mapq,False))
        if len(parts)==1: return paired_counts
        name='count_total_'+tag;out=self.d(name)/'counts.tsv'
        self.add(name,[[self.e.internal('sum_counts',out,*parts)]],[out,Path(str(out)+'.summary')],parts,
            'Sum assigned paired fragments plus R1/R2 orphan reads; component counts retained')
        return out

    def merge_matrix(self,tag,items,inputs,genes,genome_map):
        name = 'matrix_'+tag
        root = self.d(name)
        matrix = root/'gene_counts.tsv'
        commands = [[self.e.internal('merge_counts',matrix,*items)]]
        outputs = [matrix]
        if genome_map:
            commands.append([self.e.internal('genome_counts',matrix,self.mag_map,genes['link'],root/'genome_gene_counts.tsv')])
            outputs.append(root/'genome_gene_counts.tsv')
            inputs = [*inputs,self.mag_map,genes['link']]
        self.add(name,commands,outputs,inputs,
            'Raw count matrix; genome_gene_counts is sum of assigned CDS counts, not genome abundance or TPM')

    def rnaseq(self):
        c,e = self.c['rnaseq'],self.e
        rna = [s for s in self.samples if s.data_type == 'RNA_PE']
        if not c['enabled'] or not rna:
            return
        reference = c['reference']
        if reference is None:
            if e.execute:
                raise ValueError('RNA reference 未配置')
            e.note('RNA 阶段未展开：请设置 rnaseq.reference 与各文库 strandedness 后重新 plan')
            return
        if reference == 'dereplicated_mags':
            if self.mag_ref is None:
                raise ValueError('RNA 选择 MAG 参考但分箱/MAG 阶段未启用')
            ref,genes = self.mag_ref,self.mag_genes
            genome_map = True
        elif isinstance(reference,str) and reference.startswith('assembly:'):
            key = reference.split(':',1)[1]
            if key not in self.assemblies:
                raise ValueError(f'RNA 参考组装不存在: {key}；可用: {list(self.assemblies)}')
            ref = self.assemblies[key]['reference']
            genes = self.genes('rna_reference',ref)
            genome_map = False
        else:
            raise ValueError('RNA reference 应为 dereplicated_mags / assembly:<ID>')
        index = self.index('rna_reference',ref)
        if self.functional_catalog and c['salmon']:
            name = 'salmon_index'
            salmon_index = self.d(name)/'index'
            self.add(name,[[e.cmd('annotation','salmon','index','-t',genes['cds'],
                '-i',salmon_index,'-p',self.threads,'-k',c['salmon_k'],*(['--keepDuplicates'] if c['salmon_keep_duplicates'] else []))]],[salmon_index],[genes['cds']],
                'Optional CDS Salmon index; genome alignment remains primary')
        items,inputs = [],[]
        salmon_items={'PE':[],'U1':[],'U2':[]}
        for s in rna:
            reads = self.reads[s.library_id]
            if c['remove_rrna'] and s.input_stage != 'non_rrna':
                refs = e.site['databases']['sortmerna']
                if not refs:
                    if e.execute:
                        raise ValueError('请在 site.yml 填现有 SortMeRNA FASTA 数据库路径')
                    refs = ['/CONFIRM_EXISTING_RRNA_FASTA_PATH']
                    e.note('SortMeRNA 数据库为占位符：运行前需填写现有 FASTA 库绝对路径')
                name = 'rrna_'+s.library_id
                root = self.d(name)
                output = [root/'nonrrna_R1.fq.gz',root/'nonrrna_R2.fq.gz']
                args = [v for p in refs for v in ['--ref',p]]
                args += ['--reads',reads[0],'--reads',reads[1],'--workdir',root/'work',
                    '--aligned',root/'rrna','--other',root/'nonrrna','--fastx','--paired_in',
                    '--out2','--threads',self.threads]
                self.add(name,[[e.cmd('rnaseq','sortmerna',*args)],
                    [e.internal('normalize_rrna',root/'nonrrna',*output)]],output,[*reads,*refs],
                    'SortMeRNA paired-in filtering: discard whole pair when either mate matches rRNA')
                reads = output
            singles=list(self.orphans.get(s.library_id,[]))
            if singles and c['remove_rrna'] and s.input_stage != 'non_rrna':
                filtered=[]
                for n,source in enumerate(singles,1):
                    tag='rrna_'+s.library_id+'_U'+str(n);ur=self.d(tag);out=ur/'nonrrna.fq.gz'
                    cmd=e.cmd('rnaseq','sortmerna',*[v for p in refs for v in ['--ref',p]],'--reads',source,'--workdir',ur/'work','--aligned',ur/'rrna','--other',ur/'nonrrna','--fastx','--threads',self.threads)
                    cmd.empty_inputs=[source];cmd.empty_outputs=[ur/'nonrrna.fq']
                    self.add(tag,[[cmd],[e.internal('normalize_single_rrna',ur/'nonrrna',out)]],[out],[source,*refs],'Remove rRNA from retained orphan; preserve mate origin')
                    filtered.append(out)
                singles=filtered
            stats_name='rna_stats_'+s.library_id;stats=self.d(stats_name)/'read_counts.tsv'
            stats_items=['input_R1',Path(s.file1),'input_R2',Path(s.file2),'qc_PE_R1',self.reads[s.library_id][0],'qc_PE_R2',self.reads[s.library_id][1],'retained_PE_R1',reads[0],'retained_PE_R2',reads[1]]
            for n,p in enumerate(self.orphans.get(s.library_id,[]),1): stats_items += ['qc_U'+str(n),p]
            for n,p in enumerate(singles,1): stats_items += ['retained_U'+str(n),p]
            self.add(stats_name,[[e.internal('read_statistics',stats,*stats_items)]],[stats],stats_items[1::2],'Full read-record counts; paired loss is pair-level removal, not individually classified rRNA')
            strand = c['strandedness'].get(s.library_id,s.strandedness)
            if strand not in {'unstranded','forward','reverse'}:
                e.note(f'{s.library_id}: unknown strand; only preprocessing, mapping and diagnostic counts; final quantification deferred')
                diagnostic_bam=self.map_reads('rna_'+s.library_id,ref,index,[reads])
                for direction in [0,1,2]: self.count('strandcheck_'+s.library_id+'_'+str(direction),diagnostic_bam,genes,direction,c['min_mapq'])
                continue
            else:
                strand_value = {'unstranded':0,'forward':1,'reverse':2}[strand]
            bam = self.map_reads('rna_'+s.library_id,ref,index,[reads])
            for direction in [0,1,2]: self.count('strandcheck_'+s.library_id+'_'+str(direction),bam,genes,direction,c['min_mapq'])
            counts = self.count('rna_'+s.library_id,bam,genes,strand_value,c['min_mapq'])
            counts=self.with_orphan_counts('rna_'+s.library_id,ref,index,s,genes,counts,strand_value,c['min_mapq'],singles)
            items += [s.library_id,counts];inputs.append(counts)
            if self.functional_catalog and c['salmon']:
                name = 'salmon_'+s.library_id
                root = self.d(name)
                libtype = {'unstranded':'IU','forward':'ISF','reverse':'ISR'}.get(strand,'CONFIRM_STRAND')
                cmd=e.cmd('annotation','salmon','quant','-i',salmon_index,'-l',libtype,
                    '-1',reads[0],'-2',reads[1],'-p',self.threads,'--validateMappings',*(['--gcBias'] if c['salmon_gc_bias'] else []),'-o',root/'quant')
                cmd.empty_inputs=reads;cmd.empty_argv=e.internal('salmon_empty',genes['cds'],root/'quant/quant.sf').argv
                self.add(name,[[cmd]],[root/'quant/quant.sf'],[salmon_index,*reads,genes['cds']],
                    'Optional paired Salmon CDS estimates (TPM/NumReads); not differential expression')
                salmon_items['PE'] += [s.library_id,root/'quant/quant.sf']
                for n,path in enumerate(singles,1):
                    component='U'+str(n);tag='salmon_'+s.library_id+'_'+component;sr=self.d(tag);sf=sr/'quant/quant.sf'
                    direction=(3-strand_value) if n==2 and strand_value in {1,2} else strand_value
                    lib={0:'U',1:'SF',2:'SR'}[direction]
                    cmd=e.cmd('annotation','salmon','quant','-i',salmon_index,'-l',lib,'-r',path,'-p',self.threads,'--validateMappings',
                        '--fldMean',c['salmon_fld_mean'],'--fldSD',c['salmon_fld_sd'],'-o',sr/'quant')
                    cmd.empty_inputs=[path];cmd.empty_argv=e.internal('salmon_empty',genes['cds'],sf).argv
                    self.add(tag,[[cmd]],[sf],[path,salmon_index,genes['cds']], 'Single-end Salmon estimates; assumed fragment length; no fragment-GC correction; separate TPM')
                    salmon_items[component] += [s.library_id,sf]

        if any(c['strandedness'].get(s.library_id,s.strandedness) not in {'unstranded','forward','reverse'} for s in rna):
            e.note('RNA final matrices deferred until every library has a confirmed strand setting')
            return
        if items: self.merge_matrix('rna',items,inputs,genes,genome_map)
        for component,entries in salmon_items.items():
            if not entries: continue
            tag='salmon_matrix_'+component;root=self.d(tag)
            self.add(tag,[[e.internal('salmon_matrix',root/(col+'.tsv'),col,*entries)] for col in ['TPM','NumReads']],
                [root/'TPM.tsv',root/'NumReads.tsv'],entries[1::2],'Salmon '+component+' matrices; never add component TPM values')
