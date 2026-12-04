#!/usr/bin/env nextflow

//Process: Generate miniprot protein file
process pyrodigal_prok {
    tag {"${sample_id}_${category}"}
    conda "${projectDir}/envs/pyrodigal.yml"
    publishDir {"${params.outdir}/${sample_id}/pyrodigal"}, mode: 'copy'

    input:
    tuple val(sample_id), val(category), path(fasta)

    output:
    tuple val(sample_id), val(category), path("${sample_id}_${category}_proteins.faa"), emit: proteins

    script:
    def clean_id = sample_id.replaceAll('_', '')
    def cat_tag  = category.take(4).capitalize()
    def prefix   = "${cat_tag}${clean_id}_"
    """
    if [ ! -s "${fasta}" ]; then
        touch "${sample_id}_${category}_proteins.faa"
        exit 0
    fi

    pyrodigal \\
        -i "${fasta}" \\
        -a raw_prots.faa \\
        -p meta \\
        -j ${task.cpus} > /dev/null

    awk -v pfx="${prefix}" '
        /^>/ {
            n++
            orig = substr(\$1, 2)
            \$1 = sprintf(">%s%06d", pfx, n)
            print \$0 " orig_id=" orig
            next
        }
        { print }
    ' raw_prots.faa > "${sample_id}_${category}_proteins.faa"
    """
}


