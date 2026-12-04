#!/usr/bin/env nextflow

// Process: Generate miniprot protein file
process generate_miniprot_euk_protein_file {
    tag {"$sample_id"}
    
    conda "${baseDir}/envs/gffread.yml"
    
    publishDir {"${params.outdir}/${sample_id}/miniprot_eukarya"}, mode: 'copy'

    input:
    tuple val(sample_id), path(input_file), path(gff)

    output:
    tuple val(sample_id), path("${sample_id}_miniprot_eukarya_proteins.faa"), emit: miniprot_eukarya_proteins_out

    script:
    """
    if [ \$(grep -vc '^#' "${gff}") -eq 0 ]; then
        touch "${sample_id}_miniprot_eukarya_proteins.faa"
        exit 0
    fi
    
    gffread -g "${input_file}" -y ${sample_id}_miniprot_eukarya_proteins.faa "${gff}"
    """
}
