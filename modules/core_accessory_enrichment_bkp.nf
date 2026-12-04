#!/usr/bin/env nextflow

process core_accessory_enrichment {
    tag "$category"
    conda "${projectDir}/envs/tiara.yml"
    publishDir "${params.outdir}/pangenome_enrichment/${category}", mode: 'copy'

    input:
    tuple val(category), path(sharing_matrix), path(annotations_tsv)
    path samples_csv
    val metadata_cols

    output:
    path "${category}_pangenome_tiers.tsv",           emit: tiers_table
    path "${category}_pangenome_summary.tsv",         emit: summary_table
    path "enrichment/${category}_*_enrichment.tsv",   optional: true, emit: enrichment_tables

    script:
    def cols_list = !metadata_cols ? [] : (metadata_cols instanceof List)
        ? metadata_cols
        : metadata_cols.toString().split(',').collect { it.trim() }.findAll { it }
    def cols_json = groovy.json.JsonOutput.toJson(cols_list)
    def core_thr  = params.core_threshold ?: 0.90
    def shell_thr = params.shell_threshold ?: 0.15
    def min_grp   = params.min_group_size ?: 3
    """
    mkdir -p enrichment

    python3 - << 'EOF'
    import csv
    import json
    from collections import defaultdict
    from scipy.stats import hypergeom

    category = "${category}"
    requested_cols = json.loads('${cols_json}')
    CORE_THR = float("${core_thr}")
    SHELL_THR = float("${shell_thr}")
    MIN_GROUP_SIZE = int("${min_grp}")
    MISSING_TOKENS = {"", "na", "n/a", "nan", "null", "none", "unassigned", "."}

    def is_missing(val):
        return val is None or val.strip().lower() in MISSING_TOKENS

    def bh_fdr(pvals):
        n = len(pvals)
        if n == 0:
            return []
        indexed = sorted(enumerate(pvals), key=lambda x: x[1])
        qvals = [1.0] * n
        prev = 1.0
        for rank in range(n, 0, -1):
            idx, p = indexed[rank - 1]
            q = min(prev, p * n / rank)
            qvals[idx] = q
            prev = q
        return qvals

    def classify_tier(freq):
        if freq >= CORE_THR:
            return "Core"
        elif freq >= SHELL_THR:
            return "Shell"
        else:
            return "Cloud"

    # 1. Load metadata (preserving None for missing entries)
    sample_meta = {}
    with open("${samples_csv}", "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        avail = reader.fieldnames or []
        valid_cols = [c for c in requested_cols if c in avail]
        for row in reader:
            sid = row["sample_id"].strip()
            sample_meta[sid] = {}
            for c in valid_cols:
                raw_v = row.get(c, "")
                sample_meta[sid][c] = None if is_missing(raw_v) else raw_v.strip()

    # 2. Load gene presence/absence from gene_sharing_matrix.tsv
    rep_presence = {}
    with open("${sharing_matrix}", "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\\t")
        samples = [
            c for c in reader.fieldnames
            if c not in ("rep_id", "annotated", "num_samples_shared", "total_genes")
        ]
        for row in reader:
            rep_id = row["rep_id"]
            rep_presence[rep_id] = {s for s in samples if int(row[s]) > 0}

    n_total_samples = len(samples)
    all_reps = sorted(rep_presence.keys())

    # Group samples per metadata level, keeping only levels with >= MIN_GROUP_SIZE
    col_level_samples = {}
    for col in valid_cols:
        lvl_map = defaultdict(set)
        for s in samples:
            lvl = sample_meta.get(s, {}).get(col)
            if lvl is not None:
                lvl_map[lvl].add(s)
        col_level_samples[col] = {
            lvl: s_set for lvl, s_set in lvl_map.items()
            if len(s_set) >= MIN_GROUP_SIZE
        }

    # 3. Classify every rep_id globally and per qualifying metadata level
    tiers_header = ["rep_id", "global_prevalence", "global_tier"]
    for col in valid_cols:
        if not col_level_samples[col]:
            continue
        tiers_header.extend([f"{col}_exclusive_to", f"{col}_present_levels"])
        for lvl in sorted(col_level_samples[col].keys()):
            tiers_header.append(f"{col}_{lvl}_tier")

    tier_sets = defaultdict(set)

    with open(f"{category}_pangenome_tiers.tsv", "w", encoding="utf-8", newline="") as out:
        w = csv.writer(out, delimiter="\\t")
        w.writerow(tiers_header)

        for rep_id in all_reps:
            pres = rep_presence[rep_id]
            g_freq = len(pres) / n_total_samples if n_total_samples > 0 else 0.0
            g_tier = classify_tier(g_freq)
            tier_sets[f"Global_{g_tier}"].add(rep_id)

            row_out = [rep_id, round(g_freq, 4), g_tier]

            for col in valid_cols:
                lvl_dict = col_level_samples[col]
                if not lvl_dict:
                    continue
                present_lvls = [lvl for lvl, s_set in sorted(lvl_dict.items()) if len(pres & s_set) > 0]
                excl = present_lvls[0] if len(present_lvls) == 1 else ("Shared" if present_lvls else "None_in_valid_groups")
                if len(present_lvls) == 1:
                    tier_sets[f"{col}_Exclusive_{present_lvls[0]}"].add(rep_id)

                row_out.extend([excl, ",".join(present_lvls)])

                for lvl in sorted(lvl_dict.keys()):
                    s_set = lvl_dict[lvl]
                    l_freq = len(pres & s_set) / len(s_set)
                    l_tier = classify_tier(l_freq) if len(pres & s_set) > 0 else "Absent"
                    if l_tier != "Absent":
                        tier_sets[f"{col}_{lvl}_{l_tier}"].add(rep_id)
                        tier_sets[f"{col}_{lvl}_AllPresent"].add(rep_id)
                    row_out.append(l_tier)

            w.writerow(row_out)

    # Write summary counts per gene set
    with open(f"{category}_pangenome_summary.tsv", "w", encoding="utf-8", newline="") as out:
        w = csv.writer(out, delimiter="\\t")
        w.writerow(["category", "gene_set", "num_clusters", "pct_of_catalog"])
        tot_reps = len(all_reps)
        for gset_name in sorted(tier_sets.keys()):
            cnt = len(tier_sets[gset_name])
            pct = round((cnt / tot_reps * 100), 2) if tot_reps > 0 else 0.0
            w.writerow([category, gset_name, cnt, pct])

    # 4. Load annotations for hypergeometric enrichment
    enrich_fields = ["COG_category", "KEGG_ko", "KEGG_Pathway", "GOs", "CAZy", "PFAMs"]
    col_idx = {}
    term_bg_reps = {f: defaultdict(set) for f in enrich_fields}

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
            if rep_id not in rep_presence:
                continue

            for f in enrich_fields:
                if f not in col_idx or col_idx[f] >= len(parts):
                    continue
                raw = parts[col_idx[f]].strip()
                if not raw or raw == "-":
                    continue
                terms = [t.strip() for t in raw.split(",") if t.strip() and t.strip() != "-"]
                for t in set(terms):
                    term_bg_reps[f][t].add(rep_id)

    # 5. Run hypergeometric enrichment for each gene set vs full catalog
    M = len(all_reps)
    if M > 0:
        for f in enrich_fields:
            if f not in col_idx or not term_bg_reps[f]:
                continue
            results = []
            for gset_name, gset_reps in sorted(tier_sets.items()):
                N = len(gset_reps)
                if N < 5 or N == M:
                    continue
                for term, bg_set in term_bg_reps[f].items():
                    n_bg = len(bg_set)
                    if n_bg < 3:
                        continue
                    k = len(gset_reps & bg_set)
                    if k < 2:
                        continue
                    pval = float(hypergeom.sf(k - 1, M, n_bg, N))
                    fold = (k / N) / (n_bg / M)
                    results.append([gset_name, term, k, N, n_bg, M, round(fold, 3), pval])

            if results:
                qvals = bh_fdr([r[7] for r in results])
                for r, q in zip(results, qvals):
                    r.append(q)
                results.sort(key=lambda x: (x[0], x[8]))
                with open(f"enrichment/{category}_{f}_enrichment.tsv", "w", encoding="utf-8", newline="") as out:
                    w = csv.writer(out, delimiter="\\t")
                    w.writerow([
                        "gene_set", f, "genes_in_set_with_term", "genes_in_set",
                        "genes_in_bg_with_term", "total_catalog_genes",
                        "fold_enrichment", "p_value", "fdr_q_value"
                    ])
                    for r in results:
                        w.writerow(r)
    EOF
    """
}


