#!/usr/bin/env nextflow

//annotate the protein outputs from the mmseqs
process eggnog_mapper {
    tag {"${category}_${tax_scope}"}
    cpus params.eggnog_cpus ?: params.cpus
    maxForks params.eggnog_max_forks ?: 1
    conda "${projectDir}/envs/eggnog_v3.yml"
    publishDir {"${params.outdir}/eggnog/${category}"}, mode: 'copy'

    input:
    tuple val(category), path(faa), val(tax_scope)
    path eggnog_db_dir

    output:
    tuple val(category), path("${category}.emapper.annotations"), emit: annotations
    tuple val(category), path("${category}.emapper.orthologs"),   emit: orthologs

    script:
    """
    if [ ! -s "${faa}" ]; then
        touch "${category}.emapper.annotations"
        touch "${category}.emapper.orthologs"
        exit 0
    fi

    PKG_DIR=\$(python -c "import os, eggnogmapper; print(os.path.dirname(os.path.dirname(eggnogmapper.__file__)))")
    mkdir -p "\${PKG_DIR}/data"

    emapper.py \\
        -i "${faa}" \\
        -o "${category}" \\
        --itype proteins \\
        -m mmseqs \\
        --data_dir "${eggnog_db_dir}" \\
        --tax_scope "${tax_scope}" \\
        --start_sens ${params.mmseqs_start_sens ?: 3} \\
        --sens_steps ${params.mmseqs_sens_steps ?: 1} \\
        --final_sens ${params.mmseqs_final_sens ?: 5.7} \\
        --report_orthologs \\
        --cpu ${task.cpus}
    """
}
