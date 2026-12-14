#!/usr/bin/env nextflow

// Process to summarize the annotations
process summarize_annotations {
    tag {"$category"}
    conda "${baseDir}/envs/eggnog_v3.yml"
    publishDir {"${params.outdir}/functional_summaries/${category}"}, mode: 'copy'

    input:
    tuple val(category), path(sharing_matrix), path(annotations_tsv)
    path samples_csv
    val metadata_cols

    output:
    tuple val(category), path("sample_matrices/*.tsv"), emit: sample_matrices
    path "grouped_matrices/*/*.tsv",                    optional: true, emit: grouped_matrices
    path "${category}_annotation_overview.tsv",         emit: overview
    
    script:
    def cols_list = !metadata_cols ? [] : (metadata_cols instanceof List)
        ? metadata_cols
        : metadata_cols.toString().split(',').collect { it.trim() }.findAll { it }
    def kegg_excl_list = !params.exclude_kegg_prefixes ? [] : (params.exclude_kegg_prefixes instanceof List)
        ? params.exclude_kegg_prefixes
        : params.exclude_kegg_prefixes.toString().split(',').collect { it.trim() }.findAll { it }
    def kegg_excl_json = groovy.json.JsonOutput.toJson(kegg_excl_list)

    def cols_json = groovy.json.JsonOutput.toJson(cols_list)
    """
    mkdir -p sample_matrices grouped_matrices

    python3 - << 'EOF'
    import csv
    import json
    import os
    import re
    from collections import defaultdict

    category = "${category}"
    requested_cols = json.loads('${cols_json}')

    EXCL_KEGG = tuple(str(p) for p in json.loads('${kegg_excl_json}'))

    def clean_kegg_pathway(term):
        if term.startswith("map") or term.startswith("ko"):
            digits = term[3:] if term.startswith("map") else term[2:]
            if len(digits) == 5 and digits.isdigit():
                if EXCL_KEGG and digits.startswith(EXCL_KEGG):
                    return None
                return f"map{digits}"
        return term



    # 1. Load sample metadata from samples.csv
    sample_meta = {}
    with open("${samples_csv}", "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        available_cols = reader.fieldnames or []
        valid_cols = [c for c in requested_cols if c in available_cols]
        for row in reader:
            sid = row["sample_id"].strip()
            sample_meta[sid] = {
                c: (row.get(c, "Unassigned") or "Unassigned").strip()
                for c in valid_cols
            }

    # Sorted unique levels per valid metadata column
    col_levels = {
        c: sorted({sample_meta[s][c] for s in sample_meta})
        for c in valid_cols
    }

    # 2. Load gene counts per rep_id from gene_sharing_matrix.tsv
    rep_counts = {}
    with open("${sharing_matrix}", "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\\t")
        matrix_samples = [
            c for c in reader.fieldnames
            if c not in ("rep_id", "annotated", "num_samples_shared", "total_genes")
        ]
        for row in reader:
            rep_id = row["rep_id"]
            rep_counts[rep_id] = {s: int(row[s]) for s in matrix_samples}

    # 3. Parse eggNOG-mapper v3 annotations header and target fields
    target_fields = [
        "COG_category", "GOs", "EC", "KEGG_ko", "KEGG_Pathway",
        "KEGG_Module", "KEGG_Reaction", "KEGG_Class", "KEGG_rclass",
        "BRITE", "CAZy", "BiGG_Reaction", "PFAMs"
    ]

    col_idx = {}
    term_sample_counts = {f: defaultdict(lambda: defaultdict(int)) for f in target_fields}
    annotated_reps = set()

    with open("${annotations_tsv}", "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#query"):
                headers = line.rstrip("\\n").lstrip("#").split("\\t")
                col_idx = {name: i for i, name in enumerate(headers)}
                continue
            if not line.strip():
                continue

            parts = line.rstrip("\\n").split("\\t")
            rep_id, _ = line.rstrip("\\n").split("\\t", 1)
            if rep_id not in rep_counts:
                continue
            annotated_reps.add(rep_id)
            counts_by_sample = rep_counts[rep_id]

            for field in target_fields:
                if field not in col_idx or col_idx[field] >= len(parts):
                    continue
                raw_val = parts[col_idx[field]].strip()
                if not raw_val or raw_val == "-":
                    continue

                terms = [t.strip() for t in raw_val.split(",") if t.strip() and t.strip() != "-"]
                if field == "KEGG_Pathway":
                    terms = [c for c in (clean_kegg_pathway(t) for t in terms) if c is not None]


                for term in set(terms):
                    for s, cnt in counts_by_sample.items():
                        if cnt > 0:
                            term_sample_counts[field][term][s] += cnt

    # 4. Write sample-level and metadata-grouped matrices for each present ontology
    for col in valid_cols:
        os.makedirs(f"grouped_matrices/{col}", exist_ok=True)

    for field in target_fields:
        if field not in col_idx:
            continue
        terms_dict = term_sample_counts[field]

        # Per-sample matrix
        with open(f"sample_matrices/{category}_{field}_samples.tsv", "w", encoding="utf-8", newline="") as out:
            w = csv.writer(out, delimiter="\\t")
            w.writerow([field, "total_genes"] + matrix_samples)
            for term in sorted(terms_dict.keys()):
                row_vals = [terms_dict[term][s] for s in matrix_samples]
                w.writerow([term, sum(row_vals)] + row_vals)

        # Grouped matrix per metadata column
        for col in valid_cols:
            levels = col_levels[col]
            out_path = f"grouped_matrices/{col}/{category}_{field}_by_{col}.tsv"
            with open(out_path, "w", encoding="utf-8", newline="") as out:
                w = csv.writer(out, delimiter="\\t")
                w.writerow([field, "total_genes"] + levels)
                for term in sorted(terms_dict.keys()):
                    grp_vals = {lvl: 0 for lvl in levels}
                    for s, cnt in terms_dict[term].items():
                        lvl = sample_meta.get(s, {}).get(col, "Unassigned")
                        grp_vals[lvl] += cnt
                    ordered_vals = [grp_vals[lvl] for lvl in levels]
                    w.writerow([term, sum(ordered_vals)] + ordered_vals)

    # 5. Write overall per-sample overview including all metadata columns
    with open(f"{category}_annotation_overview.tsv", "w", encoding="utf-8", newline="") as out:
        w = csv.writer(out, delimiter="\\t")
        w.writerow(["sample_id"] + valid_cols + ["total_genes", "annotated_genes", "unannotated_genes", "pct_annotated"])
        for s in matrix_samples:
            tot = sum(rep_counts[r][s] for r in rep_counts)
            ann = sum(rep_counts[r][s] for r in annotated_reps)
            unann = tot - ann
            pct = round((ann / tot * 100), 2) if tot > 0 else 0.0
            meta_vals = [sample_meta.get(s, {}).get(c, "Unassigned") for c in valid_cols]
            w.writerow([s] + meta_vals + [tot, ann, unann, pct])
    EOF
    """
}


