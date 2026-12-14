# Snakemake workflow: snakemake_rnaseq_combined_workflow

[![Snakemake](https://img.shields.io/badge/snakemake-≥5.2.1-brightgreen.svg)](https://snakemake.bitbucket.io)
[![Build Status](https://travis-ci.org/snakemake-workflows/rna-seq-star-deseq2.svg?branch=master)](https://travis-ci.org/snakemake-workflows/rna-seq-star-deseq2)
[![Snakemake-Report](https://img.shields.io/badge/snakemake-report-green.svg)](https://cdn.rawgit.com/snakemake-workflows/rna-seq-star-deseq2/master/.test/report.html)

This workflow performs trimming with trimmomatic sliding window, runs alignment with STAR and/or HISAT2, produces a featureCounts file and then runs QC before and after trimming to generate 3 multiqc reports..

## Authors

* Hans Vasquez-Gross (@hansvg)

## Usage

### Simple

#### Step 1: Install workflow

clone this workflow to your local computer

#### Step 2: Configure workflow

Configure the workflow according to your needs via editing the file `config.yaml` and units.tsv.

To help fill out the units.tsv, you can use MS Excel to create the 4 columns sample,units,fq1,fq2

Then in the directory where you have your fastq files, run the following command to get the full path to the files. This can be easily copy/pasted into the correct column.
`ls -d1 $PWD/*R1.fastq.gz`

Likewise, once the worksheet is filled out, copy the table and paste it into an empty units.tsv file.

Paired-end and single-end samples can be mixed in one `units.tsv`: leave `fq2` empty for single-end rows. PE and SE samples are counted in separate featureCounts runs and then merged into one table per aligner/trimmer.

#### Coverage QC

Salmon runs get their own MultiQC report (`qc/multiqc_report_salmon_{trimmer}.html`) with salmon, FastQC and trimming results. When `runmosdepth` is enabled, Salmon streams `--writeMappings` into a temporary coordinate-sorted BAM (`temp()`) so `mosdepth` can report transcriptome coverage in the Salmon MultiQC report before the temporary BAM/index are deleted.

For STAR and HISAT2 alignments, `runmosdepth` (genome and merged-exon coverage) and `runrseqcgenebody` (gene body coverage) add per-sample coverage sections to the aligned MultiQC report. Both are on by default. RNA-seq only covers transcribed regions, so genome-wide fractions are low; use the exon-region results as the main measure.

BAM indexes default to `.csi` (`bam_index: "csi"` in `config.yaml`), which supports both standard genomes and large genomes with chromosomes exceeding the 512 Mb `.bai` limit. Set `bam_index: "bai"` if standard `.bai` indexes are specifically needed.

If the annotation has no exon lines (e.g. bacterial GTFs with only gene/CDS), `feature_type: "auto"` switches coverage regions and gene body coverage to `CDS`, and `runpicardrnaseqmetrics: "auto"` skips Picard RNA-seq metrics, which need exons. Also set `-t CDS -g gene_id` in the `featurecounts` string in `config.yaml`.

#### Optional: rRNA removal with SortMeRNA

Set `runsortmerna: "true"` in `config.yaml` and list rRNA reference fasta files (comma separated) in `sortmerna_refs`. After trimming, SortMeRNA splits out rRNA reads and only the remaining reads are aligned. Its logs are added to the aligned MultiQC report. For PE data the default `--paired_in` drops a pair if either mate is rRNA.

#### Step 3: Execute workflow

Test your configuration by performing a dry-run via

    snakemake --use-conda -n

Execute the workflow locally via

    snakemake --use-conda --cores $N

using `$N` cores or run it in a cluster environment via

    snakemake --use-conda --cluster qsub --jobs 100

or

    snakemake --use-conda --drmaa --jobs 100

See the [Snakemake documentation](https://snakemake.readthedocs.io/en/stable/executable.html) for further details.

