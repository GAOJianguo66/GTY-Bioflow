# GTY Bioflow 0.5.3 — quantification definition

## Reference and analysis units
Prodigal CDS are clustered across all length-filtered assembled contigs with CD-HIT-EST at 95%
global nucleotide identity and at least 90% coverage of BOTH sequences.
Representative CDS, matching proteins and all member-to-MAG links are retained.
Both DNA and RNA use the same representative CDS universe. Functional annotation
uses matching representative proteins. Shared clusters are not assigned in full
to each member MAG. MAG quantities are independently calculated from genome BAMs.

## TPM calculation and PE/orphan integration
For gene g and disjoint read component c (PE, retained QC orphan U1, orphan U2):

    rate[g,c] = Salmon_NumReads[g,c] / Salmon_EffectiveLength[g,c]
    rate[g] = sum_c rate[g,c]
    sample_TPM[g] = 1,000,000 * rate[g] / sum_h rate[h]
    sample_NumReads[g] = sum_c Salmon_NumReads[g,c]

A paired fragment is one count unit; a singleton is one count unit. An orphan
must not also occur in the paired input. Native component quant.sf files are
preserved. With one component this reduces to the usual effective-length TPM
normalization. With several components this is a PIPELINE-DERIVED pooled TPM,
not a joint Salmon likelihood fit and not a direct sum/mean of component TPM.
Component-specific fragment-length assumptions and bias correction remain
relevant, especially if the orphan fraction is large. Single-end RNA fragment
length defaults are explicitly configurable (mean 200, SD 80); they are not
measurements of this experiment. PE RNA enables GC correction when configured;
singletons do not. DNA disables effective-length correction because genomic
fragments are not bounded by transcript ends. The resulting DNA TPM is a
length-normalized relative gene-abundance measure, not a transcript count.
A measured target with zero assigned fragments is reported as zero. A verified empty input component stores the single marker #GTY_EMPTY_FASTQ_V1 at the internal quant.sf path. Do not parse that marker as native Salmon output. The pool omits empty components and records components.tsv. If all inputs are empty the final column contains NA. A nonempty component with a missing header, no target rows, duplicate IDs or inconsistent target sets fails validation.

Both indexes use rnaseq.salmon_keep_duplicates. The final matrices use the sorted representative CDS IDs. A target absent from every real component is NA and listed in unquantified.tsv. Investigate exclusions against the reference and Salmon logs before interpreting the results. Consistent omissions alone cannot distinguish index exclusions from shared input errors. quant_components.tsv identifies empty inputs. The three group percentages use only observed values, with NA for a zero denominator.

## Paired transcript/gene ratio

    relative_transcription_index[g,s] = RNA_TPM[g,s] / DNA_TPM[g,paired(s)]

Pairing is explicit in activity.pairs (library IDs). DNA TPM less than or equal
to activity.minimum_dna_tpm gives NA. Default threshold 0 masks zero denominators;
it does not claim low positive denominators are reliable. No pseudocount,
log-transform, or secondary normalization is silently applied. RNA=0 with
positive DNA gives 0. No matching DNA means no ratio column; RNA TPM remains.
The output is a dimensionless, compositional, gene-abundance-corrected RELATIVE
transcription index. It is not absolute transcript copies per cell or per gram.
Counts are estimated counts; TPM and ratios are not substitutes for replicate-
aware count-based differential analysis. GPM is not silently substituted for TPM.

## Citation scope
Freitag TE, Prosser JI (2009), "Correlation of Methane Production and Functional
Gene Transcriptional Activity in a Peat Soil", Applied and Environmental
Microbiology 75:6679–6687, DOI 10.1128/AEM.01021-09, measures mcrA genes and
transcripts using qPCR/RT-qPCR. It supports the biological motivation for a
transcript/gene ratio; it does NOT specify sequencing TPM or PE/orphan pooling.
The supplied laboratory methods paragraph supports Salmon gene/transcript
quantification followed by an RNA/DNA abundance ratio, but gives no formula
for PE/orphan integration. The pooled-rate rule above is therefore an explicit
software analysis convention, not attributed to that paper.
Salmon field definitions: https://salmon.readthedocs.io/en/latest/file_formats.html
Salmon citation: Patro et al. (2017), Nature Methods 14:417–419,
DOI 10.1038/nmeth.4197.

## Methods text template (edit versions and database releases from reports)
Coding sequences were predicted from all length-filtered contigs using Prodigal and
clustered using CD-HIT-EST at 95% global nucleotide identity and 90% coverage
of both sequences. Matching representative proteins were functionally annotated.
Quality-controlled DNA reads and non-rRNA RNA reads were quantified against the
same representative CDS catalog using Salmon. Paired fragments and retained
singletons were quantified separately. Their estimated counts divided by their
component-specific effective lengths were summed per gene and normalized to
one million across the catalog to produce one pooled TPM profile per sample.
Relative transcription indices were calculated by dividing RNA TPM by DNA TPM
from the explicitly matched sample; zero DNA denominators were reported as
missing. MAG DNA abundance and MAG RNA transcriptional contribution were
quantified independently from genome alignments using CoverM.

This is a method template, not evidence that a run completed. reports/methods.txt,
commands.tsv, environment_lock.json, tool_lock.json and state.json files record
what actually ran. Confirm the database release and numerical quality thresholds
before using any methods text in a manuscript.

## Independent RNA alignments

Processed RNA reads are aligned separately to the full length-filtered contig
reference and to the representative MAG reference. The two BAM files have
different coordinate systems and independent mapping competition. Neither is
an input to Salmon. Only the MAG alignments are summarized by CoverM.
MAG CDS clustering retains sequences and provenance for follow-up. The sole
functional annotation and gene quantification catalog is built from all
retained contigs. Read MAG_gene_links.tsv for exact coordinate matches and
cluster_members.tsv for cluster membership. A cluster assignment alone cannot
establish that a particular representative MAG contains a specific gene copy.
