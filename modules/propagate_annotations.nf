#!/usr/bin/env nextflow

process propagate_annotations {
    tag {"$category"}
    conda "${baseDir}/envs/eggnog_v3.yml"
    publishDir {"${params.outdir}/propagated_annotations/${category}"}, mode: 'copy'

    input:
    tuple val(category), path(cluster_tsv), path(annotations_tsv)
    val sample_id_map

    output:
    path "per_sample/*.emapper.annotations", emit: sample_annotations
    tuple val(category), path("${category}_gene_sharing_matrix.tsv"), emit: sharing_matrix

    script:
    def map_json = groovy.json.JsonOutput.toJson(sample_id_map)
    """
    mkdir -p per_sample

    python3 - << 'EOF'
    import csv
    import json
    import re
    from collections import defaultdict

    sample_map = json.loads('${map_json}')
    category = "${category}"

    # 1. Load eggNOG-mapper annotations keyed by representative query ID (column 0)
    header_lines = []
    col_header = None
    annot_by_rep = {}

    with open("${annotations_tsv}", "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("##"):
                header_lines.append(line)
            elif line.startswith("#query"):
                col_header = line.rstrip("\\n").split("\\t")
            elif line.strip():
                parts = line.rstrip("\\n").split("\\t")
                annot_by_rep[parts[0]] = parts

    # Ensure output files exist for every sample even if empty
    per_sample_rows = {orig_id: [] for orig_id in sample_map.values()}
    cluster_counts = defaultdict(lambda: defaultdict(int))
    all_reps = set()

    # Regex to extract clean_id from <CatPrefix><clean_id>_<digits>
    id_pattern = re.compile(r"^(?:Euk|Bact|Arch|Plas|Prok)([^_]+)_")

    def resolve_sample(prot_id):
        m = id_pattern.match(prot_id)
        if m and m.group(1) in sample_map:
            return sample_map[m.group(1)]
        return "UNKNOWN"

    # 2. Read MMseqs cluster TSV (rep_id \\t member_id) and propagate
    with open("${cluster_tsv}", "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            rep_id, member_id = line.rstrip("\\n").split("\\t")[:2]
            all_reps.add(rep_id)
            orig_sample = resolve_sample(member_id)
            cluster_counts[rep_id][orig_sample] += 1

            if rep_id in annot_by_rep and orig_sample in per_sample_rows:
                row = list(annot_by_rep[rep_id])
                row[0] = member_id  # replace representative ID with member protein ID
                per_sample_rows[orig_sample].append(row)

    # 3. Write per-sample .emapper.annotations
    for orig_sample, rows in per_sample_rows.items():
        out_path = f"per_sample/{orig_sample}_{category}.emapper.annotations"
        with open(out_path, "w", encoding="utf-8") as out:
            for h in header_lines:
                out.write(h)
            if col_header:
                out.write("\\t".join(col_header) + "\\n")
            for r in rows:
                out.write("\\t".join(r) + "\\n")

    # 4. Write cross-sample gene sharing & abundance matrix
    ordered_samples = sorted(sample_map.values())
    with open(f"{category}_gene_sharing_matrix.tsv", "w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\\t")
        writer.writerow(["rep_id", "annotated", "num_samples_shared", "total_genes"] + ordered_samples)
        for rep_id in sorted(all_reps):
            counts = [cluster_counts[rep_id][s] for s in ordered_samples]
            n_shared = sum(1 for c in counts if c > 0)
            total = sum(counts)
            is_annot = "yes" if rep_id in annot_by_rep else "no"
            writer.writerow([rep_id, is_annot, n_shared, total] + counts)
    EOF
    """
}

