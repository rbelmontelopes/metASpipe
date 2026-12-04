#!/usr/bin/env nextflow


// Process: Dustmasker
process dustmasker {
    tag {"${sample_id}_${fasta.baseName}"}
    conda "${projectDir}/envs/dustmasker.yml"
    publishDir {"${params.outdir}/${sample_id}/masked_contigs"}, mode: 'copy', pattern: "*.gz"

    input:
    tuple val(sample_id), path(fasta)

    output:
    tuple val(sample_id), path("${fasta}.masked"),    emit: masked_out
    tuple val(sample_id), path("${fasta}.masked.gz"), emit: masked_gz

    script:
    """
    dustmasker -in "${fasta}" -out "${fasta}.masked" -outfmt fasta
    pigz -p ${task.cpus} -c "${fasta}.masked" > "${fasta}.masked.gz"
    """
}
