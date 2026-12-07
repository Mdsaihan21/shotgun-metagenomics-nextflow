# Shotgun Metagenomics Analysis using Nextflow

## Overview
A Nextflow DSL2 workflow for paired-end shotgun metagenomic analysis of a human gut sample from a psoriasis-related study.

## Sample Information
- Study: PRJNA634145
- Run: SRR11851406
- BioSample: SAMN14986051
- Group: Healthy
- Data: Paired-end shotgun metagenomic sequencing

## Workflow
1. SRA download using SRA Toolkit
2. Raw read quality control using FastQC
3. Read trimming using fastp
4. Post-trimming quality control using FastQC
5. Quality report generation using MultiQC
6. Taxonomic classification using Kraken2
7. Species abundance estimation using Bracken

## Results

### Quality Control
- Raw reads: 9,350,907 read pairs
- Trimmed reads: 9,044,562 read pairs
- Reads retained: 96.72%
- Q30: 91.42%
- GC content: 47.65%

### Kraken2
- Total sequences: 9,044,562
- Classified: 3,600,994 (39.81%)
- Unclassified: 5,443,568 (60.19%)

### Top Bracken Species
| Species | Estimated reads | Fraction |
|---|---:|---:|
| Segatella copri | 1,454,679 | 40.63% |
| Faecalibacterium prausnitzii | 215,515 | 6.02% |
| Roseburia faecis | 145,299 | 4.06% |
| Ligilactobacillus ruminis | 138,981 | 3.88% |
| Blautia wexlerae | 116,773 | 3.26% |

These results represent one Healthy sample only. They do not establish differences between psoriasis and healthy groups.

## Requirements
- Linux or WSL Ubuntu
- Java
- Nextflow
- SRA Toolkit
- FastQC
- fastp
- MultiQC
- Kraken2
- Bracken
- Kraken2 database compatible with Bracken

## Run
Download or reuse FASTQ files:
```bash
nextflow run download.nf
```

Run the complete analysis:
```bash
nextflow run main.nf
```

The FASTQ files and Kraken2 database must be available locally. They are not included in this repository.

## Configuration
- Executor: Local
- CPUs: 2
- Memory: 4 GB
- Maximum concurrent processes: 1
- Bracken read length: 150 bp

## Repository Structure
```text
shotgun-metagenomics-nextflow/
├── main.nf
├── download.nf
├── nextflow.config
├── metadata/
│   └── samplesheet.csv
├── docs/
├── .gitignore
└── README.md
```

## Author
Mohammed Saihan S

M.Sc. Bioinformatics, REVA University, Bengaluru

GitHub: https://github.com/Mdsaihan21
