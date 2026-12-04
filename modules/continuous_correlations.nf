#!/usr/bin/env nextflow

// calculate correlations for continuous metadata 
process continuous_correlations {
    tag {"$category"}
    conda "${projectDir}/envs/tiara.yml"
    publishDir {"${params.outdir}/continuous_correlations/${category}"}, mode: 'copy'

    input:
    tuple val(category), path(sample_matrices)
    path samples_csv
    val continuous_cols
    path eggnog_db_dir

    output:
    path "*_correlations.tsv", optional: true, emit: correlation_tables

    script:
    def cols_list = !continuous_cols ? [] : (continuous_cols instanceof List)
        ? continuous_cols
        : continuous_cols.toString().split(',').collect { it.trim() }.findAll { it }
    def cols_json    = groovy.json.JsonOutput.toJson(cols_list)
    def min_samples  = params.min_corr_samples ?: 5
    def min_go_depth = params.min_go_depth != null ? params.min_go_depth : 2
    """
    python3 - << 'EOF'
    import csv
    import glob
    import json
    import math
    import os
    from collections import defaultdict, deque
    from scipy.stats import spearmanr

    category = "${category}"
    requested_cols = json.loads('${cols_json}')
    MIN_SAMPLES = int("${min_samples}")
    MIN_GO_DEPTH = int("${min_go_depth}")
    MISSING_TOKENS = {"", "na", "n/a", "nan", "null", "none", "."}

    def parse_float(val):
        if val is None or val.strip().lower() in MISSING_TOKENS:
            return None
        try:
            num = float(val.strip())
            return None if math.isnan(num) or math.isinf(num) else num
        except ValueError:
            return None

    def bh_fdr(pvals):
        n = len(pvals)
        if n == 0:
            return []
        indexed = sorted(enumerate(pvals), key=lambda x: x)
        qvals = [1.0] * n
        prev = 1.0
        for rank in range(n, 0, -1):
            idx, p = indexed[rank - 1]
            q = min(prev, p * n / rank)
            qvals[idx] = q
            prev = q
        return qvals

    # 0. Parse go-basic.obo for namespace, term name, and shortest depth from root
    def parse_go_obo(obo_path):
        go_info = {}
        alt_map = {}
        children = defaultdict(set)
        roots = []

        if not os.path.isfile(obo_path):
            return go_info, alt_map, {}

        cur_id, cur_name, cur_ns, cur_alts, cur_parents, is_obs = None, "", "", [], [], False

        def commit():
            if not cur_id or is_obs:
                return
            go_info[cur_id] = (cur_ns, cur_name)
            for a in cur_alts:
                alt_map[a] = cur_id
            if not cur_parents and cur_ns in ("biological_process", "molecular_function", "cellular_component"):
                roots.append(cur_id)
            for p in cur_parents:
                children[p].add(cur_id)

        with open(obo_path, "r", encoding="utf-8") as fh:
            for raw in fh:
                line = raw.strip()
                if line == "[Term]":
                    commit()
                    cur_id, cur_name, cur_ns, cur_alts, cur_parents, is_obs = None, "", "", [], [], False
                elif line.startswith("[") and line.endswith("]"):
                    commit()
                    cur_id = None
                elif cur_id is not None or line.startswith("id: "):
                    if line.startswith("id: "):
                        cur_id = line[4:].strip()
                    elif line.startswith("name: "):
                        cur_name = line[6:].strip()
                    elif line.startswith("namespace: "):
                        cur_ns = line[11:].strip()
                    elif line.startswith("alt_id: "):
                        cur_alts.append(line[8:].strip())
                    elif line.startswith("is_a: "):
                        p_id = line[6:].split("!").strip()
                        cur_parents.append(p_id)
                    elif line.startswith("relationship: part_of "):
                        p_id = line[22:].split("!").strip()
                        cur_parents.append(p_id)
                    elif line == "is_obsolete: true":
                        is_obs = True
        commit()

        depths = {}
        q = deque()
        for r in roots:
            depths[r] = 0
            q.append(r)
        while q:
            node = q.popleft()
            d = depths[node] + 1
            for ch in children.get(node, ()):
                if ch not in depths or d < depths[ch]:
                    depths[ch] = d
                    q.append(ch)

        return go_info, alt_map, depths

    go_info, go_alt_map, go_depths = parse_go_obo(os.path.join("${eggnog_db_dir}", "go-basic.obo"))

    # 1. Load numeric metadata per sample, ignoring missing values
    meta_by_col = {}
    with open("${samples_csv}", "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        avail = reader.fieldnames or []
        valid_cols = [c for c in requested_cols if c in avail]
        for c in valid_cols:
            meta_by_col[c] = {}
        for row in reader:
            sid = row["sample_id"].strip()
            for c in valid_cols:
                num = parse_float(row.get(c, ""))
                if num is not None:
                    meta_by_col[c][sid] = num
    # 2. Helper to run Spearman correlations on one ontology table
    def run_spearman_table(out_field, mat_samples, parsed_rows, is_go=False):
        if not parsed_rows:
            return
        sample_totals = {s: 0.0 for s in mat_samples}
        for _, counts in parsed_rows:
            for s, v in counts.items():
                sample_totals[s] += v

        for col in valid_cols:
            valid_samples = [
                s for s in mat_samples
                if s in meta_by_col[col] and sample_totals[s] > 0
            ]
            if len(valid_samples) < MIN_SAMPLES:
                continue

            x_vals = [meta_by_col[col][s] for s in valid_samples]
            if len(set(x_vals)) < 2:
                continue

            results = []
            for term, counts in parsed_rows:
                y_rel = [counts[s] / sample_totals[s] for s in valid_samples]
                n_nonzero = sum(1 for v in y_rel if v > 0)
                if n_nonzero < 3 or len(set(y_rel)) < 2:
                    continue

                rho, pval = spearmanr(x_vals, y_rel)
                if math.isnan(rho) or math.isnan(pval):
                    continue
                mean_rel_pct = (sum(y_rel) / len(y_rel)) * 100.0
                if is_go:
                    t_name = go_info.get(term, ("", ""))
                    t_depth = go_depths.get(term, -1)
                    results.append([
                        term, t_name, t_depth, len(valid_samples), n_nonzero,
                        round(mean_rel_pct, 5), round(float(rho), 4), float(pval)
                    ])
                else:
                    results.append([
                        term, len(valid_samples), n_nonzero,
                        round(mean_rel_pct, 5), round(float(rho), 4), float(pval)
                    ])

            if results:
                pval_idx = 7 if is_go else 5
                qvals = bh_fdr([r[pval_idx] for r in results])
                for r, q in zip(results, qvals):
                    r.append(q)
                results.sort(key=lambda x: x[pval_idx + 1])

                out_name = f"{category}_{out_field}_vs_{col}_correlations.tsv"
                with open(out_name, "w", encoding="utf-8", newline="") as out:
                    w = csv.writer(out, delimiter="\\t")
                    if is_go:
                        w.writerow([
                            out_field, "term_name", "go_depth",
                            "n_valid_samples", "n_nonzero_samples",
                            "mean_rel_abundance_pct", "spearman_rho", "p_value", "fdr_q_value"
                        ])
                    else:
                        w.writerow([
                            out_field, "n_valid_samples", "n_nonzero_samples",
                            "mean_rel_abundance_pct", "spearman_rho", "p_value", "fdr_q_value"
                        ])
                    for r in results:
                        w.writerow(r)

    # 3. Iterate over sample matrices (splitting GOs into sub-ontologies)
    for mat_path in sorted(glob.glob("*_samples.tsv")):
        base = os.path.basename(mat_path)
        field = base[len(category) + 1 : -len("_samples.tsv")]

        with open(mat_path, "r", encoding="utf-8") as fh:
            reader = csv.reader(fh, delimiter="\\t")
            header = next(reader, None)
            if not header or len(header) < 3:
                continue
            mat_samples = header[2:]
            rows = list(reader)

        if not rows:
            continue

        if field == "GOs":
            go_buckets = {
                "GO_biological_process": {},
                "GO_molecular_function": {},
                "GO_cellular_component": {}
            }
            for r in rows:
                prim_id = go_alt_map.get(r.strip(), r.strip())
                if prim_id not in go_info:
                    continue
                ns, _ = go_info[prim_id]
                if go_depths.get(prim_id, 999) < MIN_GO_DEPTH:
                    continue
                sub_field = f"GO_{ns}"
                if sub_field not in go_buckets:
                    continue
                if prim_id not in go_buckets[sub_field]:
                    go_buckets[sub_field][prim_id] = {s: 0.0 for s in mat_samples}
                for i, s in enumerate(mat_samples):
                    go_buckets[sub_field][prim_id][s] += float(r[i + 2])

            for sub_field, term_map in go_buckets.items():
                parsed_sub = [(t, term_map[t]) for t in sorted(term_map.keys())]
                run_spearman_table(sub_field, mat_samples, parsed_sub, is_go=True)
        else:
            parsed_rows = []
            for r in rows:
                term = r
                counts = {s: float(r[i + 2]) for i, s in enumerate(mat_samples)}
                parsed_rows.append((term, counts))
            run_spearman_table(field, mat_samples, parsed_rows, is_go=False)
    EOF
    """
}


