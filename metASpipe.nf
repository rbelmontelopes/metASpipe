#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Multi-sample pipeline running Tiara, Dustmasker, Miniprot / Pyrodigal,
 * MMseqs2 dereplication, eggNOG-mapper v3, annotation propagation,
 * functional summaries, and pan-genome enrichment.
 */

// Default parameter declarations (overridden by -params-file params.yml)
params.outdir           = "results"
params.samples          = null
params.protein_db       = null
params.eggnog_db_dir    = null
params.db_cache_dir     = "${projectDir}/databases"
params.cpus             = 8
params.eggnog_cpus      = 16
params.eggnog_max_forks = 1
params.dmnd_sensmode    = "mid-sensitive"
params.metadata_cols    = ['location']
params.core_threshold   = 0.90
params.shell_threshold  = 0.15
params.min_go_depth = 2
params.fdr_cutoff          = 0.05
params.min_fold_enrichment = 1.5
params.mmseqs_start_sens = 3
params.mmseqs_sens_steps = 1
params.mmseqs_final_sens = 5.7


include { tiara }                                from './modules/tiara.nf'
include { dustmasker }                           from './modules/dustmasker.nf'
include { miniprot_eukarya }                     from './modules/miniprot_eukarya.nf'
include { generate_miniprot_euk_protein_file }   from './modules/generate_euk_protein_file_miniprot.nf'
include { pyrodigal_prok }                       from './modules/pyrodigal_prok.nf'
include { download_eggnog_db }                   from './modules/download_eggnog_db.nf'
include { mmseqs_cluster }                       from './modules/mmseqs_cluster.nf'
include { eggnog_mapper }                        from './modules/eggnog_mapper.nf'
include { propagate_annotations }                from './modules/propagate_annotations.nf'
include { summarize_annotations }                from './modules/summarize_annotations.nf'
include { core_accessory_enrichment }            from './modules/core_accessory_enrichment.nf'
include { continuous_correlations } 		 from './modules/continuous_correlations.nf'
include { plot_pangenome_summary }  		 from './modules/plot_pangenome_summary.nf'

workflow {
    // Validate required inputs
    if (!params.samples)    error "Please provide a samples CSV via --samples or -params-file params.yml"
    if (!params.protein_db) error "Please provide a protein FASTA via --protein_db or -params-file params.yml"

    // Value channel for samples.csv (used by downstream metadata summaries)
    samples_csv_ch = Channel.value(file(params.samples, checkIfExists: true))

    // Load samples.csv rows once
    csv_rows_ch = Channel
        .fromPath(params.samples, checkIfExists: true)
        .splitCsv(header: true)

    samples_ch = csv_rows_ch.map { row ->
        tuple(row.sample_id, file(row.genome, checkIfExists: true))
    }

    // Build clean_id -> original sample_id map for annotation propagation
    sample_id_map_ch = csv_rows_ch
        .map { row -> [(row.sample_id.replaceAll('_', '')): row.sample_id] }
        .collect()
        .map { list_of_maps -> list_of_maps.collectEntries() }

    // Reference protein database for Miniprot (value channel)
    protein_db_ch = file(params.protein_db, checkIfExists: true)

    // 1. Run Tiara & flatten outputs: (sample_id, fasta_file)
    tiara_out_ch = tiara(samples_ch).tiara_out
    tiara_fasta_files_ch = tiara_out_ch.flatMap { sample_id, fasta_files ->
        fasta_files.collect { fasta_file -> tuple(sample_id, fasta_file) }
    }

    // Keep only categories used downstream (skips mitochondria and unknown)
    target_cats = ['eukarya', 'bacteria', 'archaea', 'prokarya', 'plastid']
    filtered_tiara_ch = tiara_fasta_files_ch.filter { sample_id, fasta ->
        fasta.name.tokenize('_')[0] in target_cats
    }

    // 2. Run Dustmasker on the 5 target categories
    dustmasker_out_ch = dustmasker(filtered_tiara_ch).masked_out

    // Tag each masked FASTA with its category
    categorized_ch = dustmasker_out_ch.map { sample_id, fasta ->
        def category = fasta.name.tokenize('_')[0]
        tuple(sample_id, category, fasta)
    }

    // 3A. Eukarya -> Miniprot + gffread
    eukarya_masked_ch = categorized_ch
        .filter { sample_id, category, fasta -> category == 'eukarya' }
        .map { sample_id, category, fasta -> tuple(sample_id, fasta) }

    miniprot_gff_ch = miniprot_eukarya(eukarya_masked_ch, protein_db_ch).miniprot_eukarya_gff_out
    protein_input_ch = eukarya_masked_ch.join(miniprot_gff_ch)
    protein_euk_ch = generate_miniprot_euk_protein_file(protein_input_ch).miniprot_eukarya_proteins_out

    euk_tagged_ch = protein_euk_ch.map { sample_id, faa ->
        tuple(sample_id, 'eukarya', faa)
    }

    // 3B. Bacteria, Prokarya, Archaea, Plastid -> Pyrodigal
    prok_plastid_ch = categorized_ch
        .filter { sample_id, category, fasta ->
            category in ['bacteria', 'prokarya', 'archaea', 'plastid']
        }

    pyrodigal_prok(prok_plastid_ch)

    // 4. Combine all proteins & cluster within each category across samples
    all_proteins_ch = euk_tagged_ch.mix(pyrodigal_prok.out.proteins)

    grouped_by_cat_ch = all_proteins_ch
        .map { sample_id, category, faa -> tuple(category, faa) }
        .groupTuple()

    mmseqs_out = mmseqs_cluster(grouped_by_cat_ch)

    // 5. Attach --tax_scope per category and run eggNOG-mapper v3 on representatives
    tax_scope_map = [
        eukarya  : 'Eukaryota',
        bacteria : 'Bacteria',
        archaea  : 'Archaea',
        prokarya : 'auto',
        plastid  : 'Bacteria'
    ]

    eggnog_input_ch = mmseqs_out.rep_fasta.map { category, nr_faa ->
        tuple(category, nr_faa, tax_scope_map[category])
    }

    eggnog_db_ch = params.eggnog_db_dir
        ? Channel.value(file(params.eggnog_db_dir, checkIfExists: true))
        : download_eggnog_db().db_dir

    eggnog_mapper(eggnog_input_ch, eggnog_db_ch)

    // 6. Propagate representative annotations back to per-sample tables & sharing matrix
    propagate_in_ch = mmseqs_out.cluster_tsv.join(eggnog_mapper.out.annotations)
    propagate_annotations(propagate_in_ch, sample_id_map_ch)

    // 7. Summarize functional ontologies & run core/accessory enrichment by metadata
    summary_in_ch = propagate_annotations.out.sharing_matrix.join(eggnog_mapper.out.annotations)
    summarize_annotations(summary_in_ch, samples_csv_ch, params.metadata_cols)
    core_accessory_enrichment(summary_in_ch, samples_csv_ch, params.metadata_cols,eggnog_db_ch)
    
    if (params.continuous_cols) {
        continuous_correlations(
            summarize_annotations.out.sample_matrices,
            samples_csv_ch,
            params.continuous_cols,
            eggnog_db_ch
        )
    }
    
    all_summaries_ch  = core_accessory_enrichment.out.summary_table.collect()
    all_enrich_ch     = core_accessory_enrichment.out.enrichment_tables.collect().ifEmpty([])

    plot_pangenome_summary(all_summaries_ch, all_enrich_ch, params.metadata_cols)
}


