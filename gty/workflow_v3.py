"""MAG genome mapping and shared routines for the contig gene catalog."""
import sys
from pathlib import Path
from .workflow import Workflow as PreviousWorkflow
from .engine import Command
from .config import ROOT


class Workflow(PreviousWorkflow):
    functional_catalog = False

    def helper(self, operation, *args):
        return Command([sys.executable, ROOT/'gty/v3_helpers.py', operation, *args])

    def add(self, name, commands, outputs, inputs=(), description=''):
        profile = self.c.get('task_resources', {}).get(name.split('_')[0], {})
        threads = profile.get('threads', self.threads)
        flags = {'salmon': '-p', 'sortmerna': '--threads',
                 'emapper.py': '--cpu', 'interproscan': '-cpu'}
        for pipeline in commands:
            for command in pipeline:
                flag = flags.get(command.tool)
                if flag and flag in command.argv[6:]:
                    command.argv[command.argv.index(flag, 6)+1] = threads
        # Salmon replaces gene featureCounts in the primary workflow; MAGs use BAMs.
        if name.startswith(('count_', 'matrix_rna', 'matrix_dna', 'salmon_matrix_')):
            return
        if name.startswith('map_rna_') and name.endswith(('_U1', '_U2')):
            return
        super().add(name, commands, outputs, inputs, description)

    def genes(self, tag, ref):
        original = super().genes(tag, ref)
        root = self.d('cdhit_'+tag)
        clustered = root/'genes.fna'
        c = self.c['annotation']
        self.add('cdhit_'+tag, [[self.e.cmd('annotation', 'cd-hit-est',
            '-i', original['cds'], '-o', clustered, '-c', c['cdhit_identity'],
            '-aS', c['cdhit_coverage'], '-aL', c['cdhit_coverage'],
            '-G', 1, '-g', 1, '-d', 0, '-T', self.threads,
            '-M', self.c['resources']['memory_gb']*1024)]],
            [clustered, Path(str(clustered)+'.clstr')], [original['cds']],
            'CDS clustering: global identity; coverage of both shorter and longer sequence')
        selected = self.d('nr_'+tag)
        self.add('nr_'+tag, [[self.helper('representatives', clustered,
            original['clean'], original['link'], self.mag_map, selected)]],
            [selected/'proteins.faa', selected/'gene_coordinates.tsv', selected/'cluster_members.tsv'],
            [clustered, Path(str(clustered)+'.clstr'), original['clean'], original['link'], self.mag_map],
            'Select matching representative proteins and retain every member-to-MAG relationship')
        return dict(original, cds=clustered, clean=selected/'proteins.faa')

    def annotation(self):
        if not self.functional_catalog:
            if self.mag_ref is not None:
                self.mag_genes=self.genes('mags',self.mag_ref)
            return
        # The genes() hook performs mandatory clustering before annotation.
        flag = self.c['annotation']['cdhit']
        self.c['annotation']['cdhit'] = False
        try:
            super().annotation()
        finally:
            self.c['annotation']['cdhit'] = flag

    def definition(self):
        path = self.d('coverm_definition')/'genome_definition.tsv'
        if 'coverm_definition' not in self.e.ids:
            self.add('coverm_definition', [[self.e.internal('coverm_definition', self.mag_map, path)]],
                     [path], [self.mag_map])
        return path

    def coverm(self, name, bam, fraction):
        definition = self.definition()
        output = self.d(name)/'abundance.tsv'
        self.add(name, [[self.e.cmd('binning', 'coverm', 'genome', '--bam-files', bam,
            '--genome-definition', definition, '--threads', self.threads,
            '--methods', 'relative_abundance', 'mean', 'covered_fraction',
            '--min-covered-fraction', fraction, '--output-file', output)]],
            [output], [bam, definition], 'MAG coverage; RNA values represent transcriptional contribution')

    def pooled(self, sample, kind, quant_files):
        name = 'pooled_'+kind+'_'+sample.library_id
        output = self.d(name)/'quant.sf'
        self.add(name, [[self.helper('pooled_tpm', output, *quant_files)]],
                 [output, output.with_name('components.tsv')], quant_files,
                 'Sum component NumReads/EffectiveLength then normalize to one million; PE plus QC orphans')
        return output

    def matrices(self, kind, entries):
        root = self.d('unified_'+kind)
        self.add('unified_'+kind,
            [[self.e.internal('catalog_matrix', self.mag_genes['cds'], root/(metric+'.tsv'), metric, *entries)]
             for metric in ('TPM', 'NumReads')],
            [root/'TPM.tsv', root/'NumReads.tsv',root/'excluded_TPM.tsv',root/'excluded_NumReads.tsv'], [self.mag_genes['cds'],*entries[1::2]])

    def quant(self):
        if not self.c['quantification']['dna'] or self.mag_ref is None:
            return
        if not self.functional_catalog:
            index = self.index('dna_mags', self.mag_ref)
            for sample in self.samples:
                if sample.data_type!='DNA_PE':
                    continue
                lib=sample.library_id
                bam=self.map_reads('dna_mags_'+lib,self.mag_ref,index,[self.reads[lib]],
                                   singles=self.orphans.get(lib,[]))
                self.coverm('coverm_'+lib,bam,self.c['quantification']['coverm_min_covered_fraction'])
            return
        salmon_index = self.d('salmon_dna_index')/'index'
        self.add('salmon_dna_index', [[self.e.cmd('annotation', 'salmon', 'index',
            '-t', self.mag_genes['cds'], '-i', salmon_index, '-p', self.threads,
            '-k', self.c['rnaseq']['salmon_k'], *(['--keepDuplicates'] if self.c['rnaseq']['salmon_keep_duplicates'] else []))]], [salmon_index], [self.mag_genes['cds']])
        entries = []
        for sample in self.samples:
            if sample.data_type != 'DNA_PE':
                continue
            reads = self.reads[sample.library_id]
            singles = self.orphans.get(sample.library_id, [])
            files = []
            for component, sources in [('PE', reads)] + [('U'+str(n), [p]) for n,p in enumerate(singles,1)]:
                tag = 'salmon_dna_'+sample.library_id+'_'+component
                root = self.d(tag)
                args = ['-l', 'IU', '-1', sources[0], '-2', sources[1]] if component=='PE' else ['-l', 'U', '-r', sources[0]]
                command = self.e.cmd('annotation', 'salmon', 'quant', '-i', salmon_index,
                    *args, '--validateMappings', '--noEffectiveLengthCorrection', '-p', 4, '-o', root/'quant')
                command.empty_inputs = sources
                command.empty_argv = self.e.internal('salmon_empty', self.mag_genes['cds'], root/'quant/quant.sf').argv
                output = root/'quant/quant.sf'
                self.add(tag, [[command]], [output], [salmon_index, *sources])
                files.append(output)
            entries += [sample.library_id, self.pooled(sample, 'dna', files)]
        if entries:
            self.matrices('dna', entries)

    def rnaseq(self):
        if self.c['rnaseq']['reference'] != 'dereplicated_mags':
            raise ValueError('This MAG release requires rnaseq.reference: dereplicated_mags')
        super().rnaseq()
        entries = []
        for sample in self.samples:
            if sample.data_type != 'RNA_PE' or not self.c['rnaseq']['enabled']:
                continue
            strand = self.c['rnaseq']['strandedness'].get(sample.library_id, sample.strandedness)
            if strand not in {'unstranded', 'forward', 'reverse'}:
                raise ValueError('Confirm RNA strandedness before full quantification: '+sample.library_id)
            if not self.functional_catalog:
                bam=self.d('map_rna_'+sample.library_id)/'alignment.bam'
                self.coverm('coverm_rna_'+sample.library_id,bam,0.0)
                continue
            components = [''] + ['_U'+str(n) for n,_ in enumerate(self.orphans.get(sample.library_id, []),1)]
            files = [self.d('salmon_'+sample.library_id+suffix)/'quant/quant.sf' for suffix in components]
            entries += [sample.library_id, self.pooled(sample, 'rna', files)]
        if entries:
            self.matrices('rna', entries)

    def map_reads(self, tag, reference, prefix, pairs, role='binning', singles=()):
        if tag.startswith('rna_') and not tag.endswith(('_U1', '_U2')):
            library = tag[len('rna_'):]
            sample = next((s for s in self.samples if s.library_id == library), None)
            if sample is not None:
                singles = self.orphans.get(library, [])
                if self.c['rnaseq']['remove_rrna'] and sample.input_stage != 'non_rrna':
                    singles = [self.d('rrna_'+library+'_U'+str(n))/'nonrrna.fq.gz'
                               for n, _ in enumerate(singles, 1)]
        return super().map_reads(tag, reference, prefix, pairs, role, singles)
