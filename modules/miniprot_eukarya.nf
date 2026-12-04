#!/usr/bin/env nextflow

// Process: Miniprot eukarya
process miniprot_eukarya {
    tag {"$sample_id"}
    conda "${projectDir}/envs/miniprot.yml"
    publishDir {"${params.outdir}/${sample_id}/miniprot_eukarya"}, mode: 'copy'

    input:
    tuple val(sample_id), path(input_file)
    path protein_db

    output:
    tuple val(sample_id), path("${sample_id}_euk_genes.gff3"), emit: miniprot_eukarya_gff_out

    script:
    def clean_id = sample_id.replaceAll('_', '')
    """
    if [ ! -s "${input_file}" ]; then
        echo "##gff-version 3" > "${sample_id}_euk_genes.gff3"
        exit 0
    fi

    miniprot \\
        --gff-only \\
        -P "Euk${clean_id}_" \\
        -t ${task.cpus} \\
        "${input_file}" \\
        "${protein_db}" > "${sample_id}_euk_genes.gff3"
    """
}
