#!/usr/bin/env nextflow

process plot_pangenome_summary {
    tag {"all_categories"}
    conda "${projectDir}/envs/plotting.yml"
    publishDir {"${params.outdir}/pangenome_plots_and_filtered"}, mode: 'copy'

    input:
    path summary_files
    path enrichment_files
    val metadata_cols

    output:
    path "filtered_enrichment/*.tsv", optional: true, emit: filtered_enrichment
    path "plots/*.{png,pdf}",         optional: true, emit: plots

    script:
    def cols_list = !metadata_cols ? [] : (metadata_cols instanceof List)
        ? metadata_cols
        : metadata_cols.toString().split(',').collect { it.trim() }.findAll { it }
    def cols_json = groovy.json.JsonOutput.toJson(cols_list)
    def fdr_cut   = params.fdr_cutoff ?: 0.05
    def fold_cut  = params.min_fold_enrichment ?: 1.5
    """
    mkdir -p filtered_enrichment plots
    export MPLBACKEND=Agg

    python3 - << 'EOF'
    import glob
    import json
    import math
    import os
    import pandas as pd
    import matplotlib.pyplot as plt

    requested_cols = json.loads('${cols_json}')
    FDR_CUT = float("${fdr_cut}")
    FOLD_CUT = float("${fold_cut}")

    cat_order = ["eukarya", "bacteria", "archaea", "plastid", "prokarya"]
    tier_colors = {"Core": "#1b7837", "Shell": "#7fbf7b", "Cloud": "#af8dc3"}

    # 1. Load & combine *_pangenome_summary.tsv across all categories
    sum_dfs = []
    for f in sorted(glob.glob("*_pangenome_summary.tsv")):
        if os.path.getsize(f) > 0:
            sum_dfs.append(pd.read_csv(f, sep="\\t"))

    if sum_dfs:
        df_sum = pd.concat(sum_dfs, ignore_index=True)
        present_cats = [c for c in cat_order if c in df_sum["category"].unique()]
        present_cats += [c for c in sorted(df_sum["category"].unique()) if c not in present_cats]

        # Plot A: Global Core / Shell / Cloud across Tiara domains (Counts + Percentages)
        glob_sub = df_sum[df_sum["gene_set"].isin(["Global_Core", "Global_Shell", "Global_Cloud"])].copy()
        if not glob_sub.empty:
            glob_sub["tier"] = glob_sub["gene_set"].str.replace("Global_", "", regex=False)
            piv_cnt = glob_sub.pivot(index="category", columns="tier", values="num_clusters").reindex(present_cats).fillna(0)
            piv_pct = glob_sub.pivot(index="category", columns="tier", values="pct_of_catalog").reindex(present_cats).fillna(0)

            for t in ["Core", "Shell", "Cloud"]:
                if t not in piv_cnt.columns:
                    piv_cnt[t] = 0
                    piv_pct[t] = 0
            piv_cnt = piv_cnt[["Core", "Shell", "Cloud"]]
            piv_pct = piv_pct[["Core", "Shell", "Cloud"]]

            fig, axes = plt.subplots(1, 2, figsize=(12, 5))
            piv_cnt.plot(kind="bar", stacked=True, color=[tier_colors[t] for t in ["Core", "Shell", "Cloud"]], ax=axes[0], width=0.65)
            axes[0].set_title("Global Pan-Genome Gene Clusters (Counts)")
            axes[0].set_ylabel("Number of Protein Clusters")
            axes[0].set_xlabel("")
            axes[0].tick_params(axis="x", rotation=30)
            axes[0].legend(title="Tier")

            piv_pct.plot(kind="bar", stacked=True, color=[tier_colors[t] for t in ["Core", "Shell", "Cloud"]], ax=axes[1], width=0.65)
            axes[1].set_title("Global Pan-Genome Composition (%)")
            axes[1].set_ylabel("Percentage of Category Catalog (%)")
            axes[1].set_xlabel("")
            axes[1].set_ylim(0, 105)
            axes[1].tick_params(axis="x", rotation=30)
            axes[1].legend(title="Tier")

            plt.tight_layout()
            fig.savefig("plots/global_pangenome_composition.png", dpi=300)
            fig.savefig("plots/global_pangenome_composition.pdf")
            plt.close(fig)

        # Plot B: Core / Shell / Cloud per categorical metadata variable (e.g., location)
        for col in requested_cols:
            prefix = f"{col}_"
            col_sub = df_sum[df_sum["gene_set"].str.startswith(prefix) & ~df_sum["gene_set"].str.endswith("_AllPresent") & ~df_sum["gene_set"].str.contains("_Exclusive_")].copy()
            if col_sub.empty:
                continue
            rem = col_sub["gene_set"].str[len(prefix):]
            col_sub["tier"] = rem.str.rsplit("_", n=1).str[1]
            col_sub["level"] = rem.str.rsplit("_", n=1).str[0]
            col_sub = col_sub[col_sub["tier"].isin(["Core", "Shell", "Cloud"])]
            if col_sub.empty:
                continue

            n_cats = len(present_cats)
            fig, axes = plt.subplots(1, n_cats, figsize=(4.2 * n_cats, 4.8), squeeze=False)
            for idx, cat in enumerate(present_cats):
                ax = axes[0][idx]
                c_df = col_sub[col_sub["category"] == cat]
                if c_df.empty:
                    ax.set_visible(False)
                    continue
                piv = c_df.pivot(index="level", columns="tier", values="num_clusters").fillna(0)
                for t in ["Core", "Shell", "Cloud"]:
                    if t not in piv.columns:
                        piv[t] = 0
                piv = piv[["Core", "Shell", "Cloud"]]
                piv.plot(kind="bar", stacked=True, color=[tier_colors[t] for t in ["Core", "Shell", "Cloud"]], ax=ax, width=0.65, legend=(idx == n_cats - 1))
                ax.set_title(cat.capitalize())
                ax.set_xlabel("")
                ax.set_ylabel("Clusters" if idx == 0 else "")
                ax.tick_params(axis="x", rotation=35)

            fig.suptitle(f"Pan-Genome Tiers by {col}", y=1.02, fontsize=13)
            plt.tight_layout()
            fig.savefig(f"plots/pangenome_by_{col}.png", dpi=300, bbox_inches="tight")
            fig.savefig(f"plots/pangenome_by_{col}.pdf", bbox_inches="tight")
            plt.close(fig)
                # 2. Filter all enrichment tables by FDR and fold-enrichment & plot top Core/Accessory hits
    sig_records = []
    for f in sorted(glob.glob("*_enrichment.tsv")):
        if os.path.getsize(f) == 0:
            continue
        df_e = pd.read_csv(f, sep="\\t")
        if df_e.empty or "fdr_q_value" not in df_e.columns:
            continue

        filt = df_e[(df_e["fdr_q_value"] <= FDR_CUT) & (df_e["fold_enrichment"] >= FOLD_CUT)].copy()
        if not filt.empty:
            out_name = os.path.basename(f).replace("_enrichment.tsv", "_significant.tsv")
            filt.to_csv(f"filtered_enrichment/{out_name}", sep="\\t", index=False)

            # Collect top Global Core & Global Cloud terms for summary bubble plot
            base = os.path.basename(f)
            cat_name = base.split("_", 1)[0]
            ont_col = filt.columns[1]
            label_col = "term_name" if "term_name" in filt.columns else ont_col

            core_acc = filt[filt["gene_set"].isin(["Global_Core", "Global_Shell", "Global_Cloud"])].copy()
            if not core_acc.empty and ont_col in ("COG_category", "KEGG_Pathway", "GO_biological_process"):
                core_acc["category"] = cat_name
                core_acc["ontology"] = ont_col
                core_acc["label"] = core_acc[label_col].astype(str).str.slice(0, 42)
                sig_records.append(core_acc[["category", "gene_set", "ontology", "label", "genes_in_set_with_term", "fold_enrichment", "fdr_q_value"]])

    if sig_records:
        df_top = pd.concat(sig_records, ignore_index=True)
        # Keep top 3 strongest terms per (category, tier) across Core, Shell, and Cloud
        df_top = df_top.sort_values("fdr_q_value").groupby(["category", "gene_set"]).head(3).head(30)

        df_top["neg_log10_fdr"] = df_top["fdr_q_value"].apply(lambda q: -math.log10(max(q, 1e-300)))
        df_top["y_label"] = df_top["category"] + " | " + df_top["gene_set"].str.replace("Global_", "") + ": " + df_top["label"]

        fig, ax = plt.subplots(figsize=(10, max(4.5, 0.38 * len(df_top))))
        sc = ax.scatter(
            df_top["fold_enrichment"],
            range(len(df_top)),
            s=df_top["genes_in_set_with_term"].clip(lower=5, upper=300) * 1.5,
            c=df_top["neg_log10_fdr"],
            cmap="viridis",
            alpha=0.85,
            edgecolors="black",
            linewidths=0.5
        )
        ax.set_yticks(range(len(df_top)))
        ax.set_yticklabels(df_top["y_label"], fontsize=8.5)
        ax.invert_yaxis()
        ax.set_xlabel("Fold Enrichment")
        ax.set_title(f"Top Enriched Core & Accessory Functions (FDR <= {FDR_CUT}, Fold >= {FOLD_CUT})")
        cbar = plt.colorbar(sc, ax=ax)
        cbar.set_label("-log10(FDR q-value)")
        plt.tight_layout()
        fig.savefig("plots/top_enriched_functions.png", dpi=300)
        fig.savefig("plots/top_enriched_functions.pdf")
        plt.close(fig)
    EOF
    """
}


