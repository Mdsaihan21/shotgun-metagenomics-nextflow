nextflow.enable.dsl=2

params.samplesheet = "${projectDir}/metadata/samplesheet.csv"
params.fastq_dir = "${projectDir}/raw_data/fastq"
params.sra_dir = "${projectDir}/raw_data/sra"

process FETCH_FASTQ {

    tag "$sample"
    cpus 2
    maxForks 1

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

    mkdir -p temp

    R1_SOURCE="${params.fastq_dir}/${sample}_1.fastq"
    R2_SOURCE="${params.fastq_dir}/${sample}_2.fastq"

    if [[ -s "\$R1_SOURCE" && -s "\$R2_SOURCE" ]]; then
        echo "Existing paired FASTQ found: ${sample}"
        cp "\$R1_SOURCE" "${sample}_1.fastq"
        cp "\$R2_SOURCE" "${sample}_2.fastq"
    else
        echo "Downloading ${sample}"

        SRA_FILE="${params.sra_dir}/${sample}/${sample}.sra"

        mkdir -p "${params.sra_dir}"

        if [[ ! -s "\$SRA_FILE" ]]; then
            prefetch "${sample}" \
                --max-size 100G \
                --output-directory "${params.sra_dir}"
        fi

        test -s "\$SRA_FILE"

        fasterq-dump "\$SRA_FILE" \
            --split-files \
            --threads ${task.cpus} \
            --temp temp \
            --outdir .

        test -s "${sample}_1.fastq"
        test -s "${sample}_2.fastq"
    fi

    echo "Completed: ${sample}"
    """
}

workflow {

    Channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            tuple(row.Run, row.Group)
        }
        .set { samples_ch }

    FETCH_FASTQ(samples_ch)
}
