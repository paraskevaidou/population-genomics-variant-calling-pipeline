# Population Genomics Variant Calling Pipeline (HPC)

A high-performance computing (HPC) pipeline for population genomics analysis using Illumina sequencing data. The workflow includes raw read quality control, trimming, mapping to a reference genome, BAM processing, duplicate marking, variant calling with GATK, joint genotyping, and variant filtering.

This pipeline is designed for execution on HPC clusters using SLURM job scripts and parallel processing.

## Table of Contents

- [Overview](#overview)
- [Requirements](#requirements)
- [Pipeline Workflow](#pipeline-workflow)
- [Pipeline Steps](#pipeline-steps)
  - [5.1 Raw Data Quality Control](#51-raw-data-quality-control)
  - [5.2 Read Trimming](#52-read-trimming)
  - [5.3 Reference Genome Indexing](#53-reference-genome-indexing)
  - [5.4 Read Alignment](#54-read-alignment)
  - [5.5 Post-Mapping Quality Control](#55-post-mapping-quality-control)
  - [5.6 Duplicate Marking](#56-duplicate-marking)
  - [5.7 Add Read Groups](#57-add-read-groups)
  - [5.8 Variant Calling (GATK)](#58-variant-calling-gatk)
  - [5.9 Joint Genotyping](#59-joint-genotyping)
  - [5.10 Variant Filtering](#510-variant-filtering)
- [Outputs](#outputs)
- [Notes](#notes)
- [Acknowledgements](#acknowledgements)

## Overview

This pipeline performs end-to-end population genomics analysis from raw sequencing reads to filtered SNP datasets suitable for downstream population genetic analyses such as population structure, PCA, phylogenetics, and association studies.

The workflow is applicable to:

- ddRAD-Seq data
- Whole Genome Sequencing (WGS)
- Resequencing projects
- Population genomics studies
- SNP discovery pipelines

The pipeline is optimized for HPC environments and uses SLURM job arrays for parallel processing of multiple samples.

## Requirements

The pipeline uses the following software tools:

| Tool | Purpose |
|------|---------|
| FastQC | Raw read quality control |
| MultiQC | Aggregate QC reports |
| Cutadapt | Adapter and quality trimming |
| BWA-MEM | Read alignment |
| SAMtools | BAM processing |
| Picard | Duplicate marking and read groups |
| GATK | Variant calling and filtering |
| BCFtools | VCF merging |
| VCFtools | SNP filtering |
| SLURM | HPC job scheduling |

All tools are loaded via HPC modules.

## Pipeline Workflow

Raw FASTQ → FastQC / MultiQC → Cutadapt trimming → Reference genome indexing → BWA alignment → BAM sorting & indexing → Alignment QC → Duplicate marking → Add read groups → GATK HaplotypeCaller (GVCF) → Joint genotyping → VCF merging → Variant filtering → Final SNP dataset


## Pipeline Steps

### 5.1 Raw Data Quality Control

The first step is to assess the quality of raw sequencing data using FastQC. MultiQC is then used to aggregate all FastQC reports into a single summary report.

This step evaluates:

- Per-base sequence quality
- GC content
- Adapter contamination
- Sequence duplication levels
- Overrepresented sequences

Example FastQC execution:

```bash
module load fastqc
fastqc *.fastq.gz -o 02FastQC_reports/
```

Then run MultiQC:

```bash
multiqc 02FastQC_reports/
```

### 5.2 Read Trimming

Trimming removes adapter sequences, low-quality bases, and very short reads. This improves mapping accuracy and variant calling reliability.

Cutadapt is used for trimming paired-end reads:

```bash
cutadapt -q 20 --quality-base 33 -m 50 \
 -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
 -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
 -o sample_R1_trimmed.fastq.gz \
 -p sample_R2_trimmed.fastq.gz \
 sample_R1.fastq.gz sample_R2.fastq.gz
```

After trimming, FastQC can be run again to confirm improved read quality.

### 5.3 Reference Genome Indexing

Before alignment, the reference genome must be indexed for BWA, Samtools, and Picard.

```
module load bwa samtools picard

REFERENCE=reference.fa

bwa index $REFERENCE
samtools faidx $REFERENCE

java -jar picard.jar CreateSequenceDictionary \
R=$REFERENCE \
O=$REFERENCE.dict
```

Generated index files include:

- ```.fai```
- ```.dict```
- ```.bwt```
- ```.pac```
- ```.ann```
- ```.amb```
- ```.sa```

### 5.4 Read Alignment

Trimmed reads are aligned to the reference genome using BWA-MEM.

```bash
bwa mem -t 4 reference.fa \
 sample_R1_trimmed.fastq.gz \
 sample_R2_trimmed.fastq.gz \
 | samtools view -Sb - \
 | samtools sort -o sample.sorted.bam
```

Index BAM file:

```bash
samtools index sample.sorted.bam
```

Generate alignment statistics:

```bash
samtools flagstat sample.sorted.bam > sample.flagstat.txt
samtools idxstats sample.sorted.bam > sample.idxstats.txt
```

These statistics help evaluate mapping efficiency and genome coverage.

### 5.5 Post-Mapping Quality Control
Post-mapping QC ensures that alignment was successful and identifies potential problems such as:

- Low alignment rate
- Contamination
- Uneven genome coverage
- Overrepresented scaffolds
- Mapping bias

Common tools:

- ```samtools flagstat```
- ```samtools stats```
- ```samtools idxstats```
- ```bamtools stats```

### 5.6 Duplicate Marking
PCR duplicates can bias variant calling by artificially inflating read depth. Duplicate reads are marked using Samtools or Picard.

Using Samtools:

```bash
samtools sort -n sample.sorted.bam -o sample.name_sorted.bam
samtools fixmate -m sample.name_sorted.bam sample.fixmate.bam
samtools sort sample.fixmate.bam -o sample.coord_sorted.bam
samtools markdup -r sample.coord_sorted.bam sample.rmdup.bam
samtools index sample.rmdup.bam
```

Using Picard:

```bash
java -jar picard.jar MarkDuplicates \
I=sample.sorted.bam \
O=sample.pcd.rmdup.bam \
M=sample.metrics.txt \
REMOVE_DUPLICATES=false \
CREATE_INDEX=true
```

### 5.7 Add Read Groups

GATK requires read group information in BAM files before variant calling.

```bash
java -jar picard.jar AddOrReplaceReadGroups \
I=sample.rmdup.bam \
O=sample.rg.rmdup.bam \
RGID=sample \
RGLB=lib1 \
RGPL=ILLUMINA \
RGPU=unit1 \
RGSM=sample
```

Index the BAM file:

```bash
samtools index sample.rg.rmdup.bam
```

### 5.8 Variant Calling (GATK)
Variants are called per sample using GATK HaplotypeCaller in GVCF mode.

``` bash
gatk HaplotypeCaller \
 -R reference.fa \
 -I sample.rg.rmdup.bam \
 -O sample.g.vcf.gz \
 -ERC GVCF
```

This generates per-sample GVCF files that will be used for joint genotyping.

### 5.9 Joint Genotyping
After generating GVCFs for all samples:

1. Perform joint genotyping per chromosome
2. Merge VCF files using bcftools
3. Compress and index the merged VCF

Example merge:

```bash
bcftools concat chr*.vcf.gz -Oz -o merged.vcf.gz
tabix -p vcf merged.vcf.gz
5.10 Variant Filtering
```

Hard filtering is applied using GATK VariantFiltration.

Typical filtering thresholds include:

- QD < 2.0
- FS > 60.0
- MQ < 40.0
- MQRankSum < -12.5
- ReadPosRankSum < -8.0
- SOR > 3.0

Example filtering:

```bash
gatk VariantFiltration \
 -R reference.fa \
 -V merged.vcf.gz \
 -O merged.filtered.vcf.gz \
 --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0" \
 --filter-name "FAIL"
```

After filtering, retain only PASS variants for downstream analysis.

## Outputs

The pipeline produces the following outputs:

| Output | Description |
|--------|-------------|
| FastQC reports | Raw read quality reports |
| Trimmed FASTQ | Adapter-removed reads |
| Sorted BAM | Aligned reads |
| Deduplicated BAM | Processed alignments |
| GVCF files | Per-sample variant files |
| Joint VCF | Combined variant file |
| Filtered VCF | High-quality variants |
| SNP dataset | Final dataset for population genomics |

## Notes
- SLURM job arrays are used for parallel processing
- BAM files must contain read groups before running GATK
- Variant filtering should be applied to the merged VCF, not per chromosome
- Intermediate BAM files can be deleted to save storage space
- Base Quality Score Recalibration (BQSR) is optional depending on coverage
- Filtering thresholds may need adjustment depending on data quality and organism

## Acknowledgements
This pipeline was developed by Professor K. Sagonas as part of the population genomics coursework of the MSc Applied Bioinformatics program (AUTH/IHU).


















