
nextflow.enable.dsl=2

params.samplesheet = "${projectDir}/metadata/samplesheet.csv"
params.fastq_dir   = "${projectDir}/raw_data/fastq"
params.sra_dir     = "${projectDir}/raw_data/sra"
params.db          = "${projectDir}/database"
params.outdir      = "${projectDir}/results"
params.read_length = 150
/*
 * PROCESS 1: DOWNLOAD OR REUSE FASTQ
 */
process FETCH_FASTQ {

    tag "$sample"
    cpus 2

    publishDir "${params.fastq_dir}", mode: 'copy'

    input:
    tuple val(sample), val(group)

    output:
    tuple val(sample), val(group),
          path("${sample}_1.fastq"),
          path("${sample}_2.fastq")

    script:
    """
    set -euo pipefail

    mkdir -p "${params.sra_dir}"
    mkdir -p temp

    R1_SOURCE="${params.fastq_dir}/${sample}_1.fastq"
    R2_SOURCE="${params.fastq_dir}/${sample}_2.fastq"

    if [[ -s "\$R1_SOURCE" && -s "\$R2_SOURCE" ]]; then

        echo "Reusing existing FASTQ: ${sample}"

        cp "\$R1_SOURCE" "${sample}_1.fastq"
        cp "\$R2_SOURCE" "${sample}_2.fastq"

    else

        echo "Downloading SRA: ${sample}"

        SRA_FILE="${params.sra_dir}/${sample}/${sample}.sra"

        if [[ ! -s "\$SRA_FILE" ]]; then
            prefetch --max-size 100G \
                --output-directory "${params.sra_dir}" \
                "${sample}"
        else
            echo "Reusing existing SRA: ${sample}"
        fi

        if [[ ! -s "\$SRA_FILE" ]]; then
            echo "ERROR: SRA file missing for ${sample}"
            exit 1
        fi

        echo "Converting SRA to FASTQ"

        fasterq-dump "\$SRA_FILE" \
            --split-files \
            --threads ${task.cpus} \
            --temp temp \
            --outdir .

    fi

    test -s "${sample}_1.fastq"
    test -s "${sample}_2.fastq"

    echo "FASTQ preparation completed: ${sample}"
    """
}

/*
 * PROCESS 2: RAW FASTQC
 */
process FASTQC_RAW {

    tag "$sample"
    cpus 1

    publishDir "${params.outdir}/fastqc/raw", mode: 'copy'

    input:
    tuple val(sample), val(group), path(read1), path(read2)

    output:
    tuple val(sample),
          path("*_fastqc.zip"),
          path("*_fastqc.html")

    script:
    """
    fastqc --threads ${task.cpus} ${read1} ${read2}
    """
}

/*
 * PROCESS 3: FASTP
 */
process FASTP {

    tag "$sample"
    cpus 2

    publishDir "${params.outdir}/fastp", mode: 'copy'

    input:
    tuple val(sample), val(group), path(read1), path(read2)

    output:
    tuple val(sample), val(group),
          path("${sample}_1.trimmed.fastq.gz"),
          path("${sample}_2.trimmed.fastq.gz"),
          path("${sample}_fastp.html"),
          path("${sample}_fastp.json")

    script:
    """
    fastp \
        -i ${read1} \
        -I ${read2} \
        -o ${sample}_1.trimmed.fastq.gz \
        -O ${sample}_2.trimmed.fastq.gz \
        --thread ${task.cpus} \
        --html ${sample}_fastp.html \
        --json ${sample}_fastp.json
    """
}

/*
 * PROCESS 4: TRIMMED FASTQC
 */
process FASTQC_TRIMMED {

    tag "$sample"
    cpus 1

    publishDir "${params.outdir}/fastqc/trimmed", mode: 'copy'

    input:
    tuple val(sample), val(group), path(read1), path(read2)

    output:
    tuple val(sample),
          path("*_fastqc.zip"),
          path("*_fastqc.html")

    script:
    """
    fastqc --threads ${task.cpus} ${read1} ${read2}
    """
}

/*
 * PROCESS 7: MULTIQC REPORT
 */
process MULTIQC {

    tag "MultiQC_Report"
    cpus 1

    publishDir "${params.outdir}/multiqc", mode: 'copy'

    input:
    path(reports)

    output:
    path("multiqc_report.html")
    path("multiqc_report_data")

    script:
    """
    multiqc . \
        --filename multiqc_report.html \
        --outdir . \
        --force
    """
}


/*
 * PROCESS 5: KRAKEN2
 */
process KRAKEN2 {

    tag "$sample"
    cpus 2

    publishDir "${params.outdir}/kraken2", mode: 'copy'

    input:
    tuple val(sample), val(group), path(read1), path(read2)

    output:
    tuple val(sample), val(group),
          path("${sample}_report.txt"),
          path("${sample}_output.txt")

    script:
    """
    kraken2 \
        --db "${params.db}" \
        --threads ${task.cpus} \
        --paired \
        ${read1} ${read2} \
        --report ${sample}_report.txt \
        --output ${sample}_output.txt
    """
}

/*
 * PROCESS 6: BRACKEN
 */
process BRACKEN {

    tag "$sample"
    cpus 1

    publishDir "${params.outdir}/bracken", mode: 'copy'

    input:
    tuple val(sample), val(group), path(report), path(output)

    output:
    tuple val(sample), val(group),
          path("${sample}_species.bracken")

    script:
    """
    bracken \
        -d "${params.db}" \
        -i ${report} \
        -o ${sample}_species.bracken \
        -r ${params.read_length} \
        -l S \
        -t 10
    """
}

/*
 * MAIN WORKFLOW
 */
workflow {

    samples_ch = Channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->

            def sample = row.Run
            def group = row.Group ?: 'Unspecified'

            if (!sample) {
                error "Sample sheet contains an empty Run value"
            }

            tuple(sample, group)
        }

    // Download or reuse FASTQ files
    FETCH_FASTQ(samples_ch)

    // Raw quality assessment
    FASTQC_RAW(FETCH_FASTQ.out)

    // Trimming
    FASTP(FETCH_FASTQ.out)

    // Quality assessment after trimming
    FASTQC_TRIMMED(
        FASTP.out.map { sample, group, r1, r2, html, json ->
            tuple(sample, group, r1, r2)
        }
    )
    
    /*
     * Collect FastQC and Fastp reports
     */

    multiqc_reports_ch = FASTQC_RAW.out
        .flatMap { sample, zip, html -> [zip] }
        .mix(
            FASTP.out.flatMap {
                sample, group, r1, r2, html, json -> [json]
            }
        )
        .mix(
            FASTQC_TRIMMED.out.flatMap {
                sample, zip, html -> [zip]
            }
        )
        .collect()

	    // Generate combined MultiQC report
    MULTIQC(multiqc_reports_ch)


    // Kraken2 taxonomic classification
    KRAKEN2(
        FASTP.out.map { sample, group, r1, r2, html, json ->
            tuple(sample, group, r1, r2)
        }
    )

    // Bracken species abundance
    BRACKEN(KRAKEN2.out)
}
