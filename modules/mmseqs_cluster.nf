#!/usr/bin/env nextflow

process mmseqs_cluster {
    tag {"$category"}
    conda "${projectDir}/envs/eggnog_v3.yml"
    publishDir {"${params.outdir}/clustered_proteins/${category}"}, mode: 'copy'

    input:
    tuple val(category), path(faa_files)

    output:
    tuple val(category), path("${category}_nr.faa"),       emit: rep_fasta
    tuple val(category), path("${category}_clusters.tsv"), emit: cluster_tsv

    script:
    """
    cat ${faa_files} > pooled_${category}.faa

    if [ ! -s "pooled_${category}.faa" ]; then
        touch "${category}_nr.faa"
        touch "${category}_clusters.tsv"
        exit 0
    fi

    mmseqs easy-linclust \\
        pooled_${category}.faa \\
        "${category}_clust" \\
        tmp_mmseqs \\
        --min-seq-id ${params.mmseqs_min_seq_id ?: 0.99} \\
        -c ${params.mmseqs_cov ?: 0.8} \\
        --cov-mode 0 \\
        --threads ${task.cpus}

    mv "${category}_clust_rep_seq.fasta" "${category}_nr.faa"
    mv "${category}_clust_cluster.tsv" "${category}_clusters.tsv"
    rm -rf tmp_mmseqs pooled_${category}.faa "${category}_clust_all_seqs.fasta"
    """
}

