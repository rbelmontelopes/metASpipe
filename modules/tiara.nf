#!/usr/bin/env nextflow

// Process: Tiara
process tiara {
    tag {"$sample_id"}
    publishDir {"${params.outdir}/${sample_id}/tiara"}, mode: 'copy', pattern: "*.{tsv,txt}"

    conda "${baseDir}/envs/tiara.yml"

    input:
    tuple val(sample_id), path(genome)

    output:
    tuple val(sample_id), path("*_${genome.getBaseName()}.fasta"), emit: tiara_out
    path "${genome}.tiara_out.tsv"
    path "${genome}_tiara_sdout.txt"

    script:
    """
    tiara \\
        -i ${genome} \\
        -o ${genome}.tiara_out.tsv \\
        -t ${task.cpus} --probabilities \\
        --tf all \\
        &> ${genome}_tiara_sdout.txt
    """
}
