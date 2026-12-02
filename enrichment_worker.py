import os
import sys
import glob
import json
import re

import pandas as pd
import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# ---------------------------------------------------------------
# Library configuration
# ---------------------------------------------------------------
# Each Enrichr gene-set library is tagged with a category so the
# results can be filtered downstream (in the HTML viewer) by
# "what kind of evidence is this" rather than just by name.
#
# If Enrichr ever renames/retires one of these, the run for that
# single library is skipped (with a printed warning) rather than
# failing the whole job - see run_enrichr_for_direction().
LIBRARY_CATEGORIES = {
    "GO_Biological_Process_2025": "ontology",
    "GO_Molecular_Function_2025": "ontology",
    "KEGG_2021_Human": "pathway",
    "Reactome_2022": "pathway",
    "TRRUST_Transcription_Factors_2019": "regulatory",
    "ChEA_2022": "regulatory",
    "ENCODE_TF_ChIP-seq_2015": "regulatory",
    "DisGeNET": "disease",
    "GWAS_Catalog_2023": "disease",
    "Jensen_DISEASES": "disease",
    "ClinVar_2019": "disease",
}

DIRECTIONS = ["gain", "loss", "no_change"]

VARIANT_FILENAME_PATTERN = re.compile(
    r"^assoc_(?P<chrom>chr[^-]+)-(?P<pos>\d+)-(?P<ref>[ACGTacgt]+)-"
    r"(?P<alt>[ACGTacgt]+)-(?P<tf>[^-\.]+)(?:-(?P<rsid>rs\d+))?\.csv$",
    re.IGNORECASE,
)


def parse_variant_filename(file_path):
    """
    Pull chrom/pos/ref/alt/tf/rsid out of an association filename, e.g.
    assoc_chr5-14809984-C-T-AHR.csv or
    assoc_chr5-14809984-C-T-AHR-rs12345.csv

    Returns a dict of fields, or a dict with everything set to "NA"
    (except variant_id, which falls back to the filename) if the
    filename doesn't match the expected pattern.
    """

    basename = os.path.basename(file_path)
    match = VARIANT_FILENAME_PATTERN.match(basename)

    variant_id = basename[len("assoc_"):-len(".csv")] if basename.startswith("assoc_") else basename

    if not match:
        return {
            "variant_id": variant_id,
            "chrom": variant_id.split("-")[0],#"NA",
            "pos": variant_id.split("-")[1],#"NA",
            "ref": variant_id.split("-")[2],#"NA",
            "alt": variant_id.split("-")[3],#"NA",
            "tf": variant_id.split("-")[4],#"NA",
            "rsid": variant_id.split("-")[1],#None,
        }

    fields = match.groupdict()

    return {
        "variant_id": variant_id,
        "chrom": fields["chrom"],
        "pos": fields["pos"],
        "ref": fields["ref"].upper(),
        "alt": fields["alt"].upper(),
        "tf": fields["tf"],
        "rsid": fields["rsid"],
    }


# ---------------------------------------------------------------
# Step 1: load every association CSV and tag each row with its
# variant identity (from the filename) and prediction direction
# (from the SNPeBoT2_prediction column)
# ---------------------------------------------------------------
def load_association_rows(input_folder, score_threshold=4, allowed_variants=None):
    """
    Reads all assoc_*.csv files from a folder. Filtered down to
    allowed_variants matching list if provided.
    """
    csv_files = glob.glob(os.path.join(input_folder, "assoc_*.csv"))

    if not csv_files:
        print(f"Warning: No association CSV files found in '{input_folder}'")
        return pd.DataFrame()

    # Step 1 Filter: Only process files that map to selected variants
    if allowed_variants is not None:
        csv_files = [
            f for f in csv_files
            if parse_variant_filename(f).get("variant_id") in allowed_variants
        ]

    print(f"Processing {len(csv_files)} selected SNP association files...")

    all_rows = []

    for file_path in csv_files:

        try:
            df = pd.read_csv(
                file_path,
                sep=",",
                quotechar='"',
                skipinitialspace=True,
            )

            df.columns = df.columns.str.strip()

            score_col = "Score" if "Score" in df.columns else "completeness_score"

            required_cols = {score_col, "TargetGeneSymbol", "SNPeBoT2_prediction"}

            if not required_cols.issubset(df.columns):
                missing = required_cols - set(df.columns)
                print(
                    f"Skipping {os.path.basename(file_path)}: "
                    f"missing column(s) {sorted(missing)}"
                )
                continue

            df = df.rename(columns={score_col: "Score"})

            df = df[df["Score"] >= score_threshold].copy()

            if df.empty:
                continue

            df["TargetGeneSymbol"] = df["TargetGeneSymbol"].astype(str).str.strip()
            df = df[df["TargetGeneSymbol"].str.len() > 0]
            df = df[df["TargetGeneSymbol"].str.lower() != "nan"]

            df["SNPeBoT2_prediction"] = (
                df["SNPeBoT2_prediction"].astype(str).str.strip().str.lower()
            )

            variant_info = parse_variant_filename(file_path)

            for key, value in variant_info.items():
                df[key] = value

            all_rows.append(df)

        except Exception as e:
            print(f"Error parsing file {os.path.basename(file_path)}: {e}")

    if not all_rows:
        return pd.DataFrame()

    combined = pd.concat(all_rows, ignore_index=True)

    # normalize prediction direction labels to the 3 buckets we
    # know how to handle; anything else is treated as no_change
    # so it isn't silently dropped from the filterable output
    combined["direction"] = combined["SNPeBoT2_prediction"].apply(
        lambda v: v if v in DIRECTIONS else "no_change"
    )

    return combined


# ---------------------------------------------------------------
# Step 2: build a weighted gene ranking per direction
# weight = mean(Score) * number of distinct supporting SNPs
# ---------------------------------------------------------------
def build_weighted_gene_table(rows_df):
    """
    Given the rows for a single direction, return a DataFrame with
    one row per gene: TargetGeneSymbol, weight, n_supporting_snps,
    mean_score, supporting_variants (list), supporting_tfs (list).
    Sorted by weight, descending.
    """

    if rows_df.empty:
        return pd.DataFrame(
            columns=[
                "TargetGeneSymbol",
                "weight",
                "n_supporting_snps",
                "mean_score",
                "supporting_variants",
                "supporting_tfs",
            ]
        )

    records = []

    for gene, group in rows_df.groupby("TargetGeneSymbol"):

        n_snps = group["variant_id"].nunique()
        mean_score = group["Score"].mean()
        weight = mean_score * n_snps

        records.append({
            "TargetGeneSymbol": gene,
            "weight": weight,
            "n_supporting_snps": n_snps,
            "mean_score": mean_score,
            "supporting_variants": sorted(group["variant_id"].unique().tolist()),
            "supporting_tfs": sorted(group["tf"].unique().tolist()),
        })

    out = pd.DataFrame(records).sort_values("weight", ascending=False)
    out = out.reset_index(drop=True)

    return out


# ---------------------------------------------------------------
# Step 3: run Enrichr for one direction, across all configured
# libraries, tagging every result row with direction + category
# ---------------------------------------------------------------
def run_enrichr_for_direction(gene_list, direction, cutoff=0.05):
    """
    Runs gp.enrichr once per configured library for the given gene
    list. Returns a single DataFrame of all results (across all
    libraries that succeeded) with 'direction' and 'library_category'
    columns added. A library that errors out (e.g. renamed/retired
    on Enrichr's side, or a transient network issue) is skipped
    with a warning rather than failing the whole run.
    """

    if not gene_list:
        print(f"[{direction}] No genes to test - skipping Enrichr.")
        return pd.DataFrame()

    all_results = []

    for library, category in LIBRARY_CATEGORIES.items():

        try:
            enr = gp.enrichr(
                gene_list=gene_list,
                gene_sets=[library],
                organism="human",
                outdir=None,  # we manage our own output files
                cutoff=cutoff,
            )

            results_df = enr.results

            if results_df is None or results_df.empty:
                print(f"[{direction}] {library}: no significant terms.")
                continue

            results_df = results_df.copy()
            results_df["direction"] = direction
            results_df["library_category"] = category

            all_results.append(results_df)

            print(
                f"[{direction}] {library}: "
                f"{len(results_df)} terms returned."
            )

        except Exception as e:
            print(
                f"[{direction}] Skipping library '{library}' "
                f"(category={category}) due to error: {e}"
            )

    if not all_results:
        return pd.DataFrame()

    return pd.concat(all_results, ignore_index=True)


# ---------------------------------------------------------------
# Step 4: plots - one per (direction, library_category) that has
# results, for quick static viewing. The interactive HTML page
# does its own filtering on the combined CSV independently of
# these images.
# ---------------------------------------------------------------
def generate_plots(results_df, output_dir, top_n=10):

    if results_df.empty:
        return []

    plot_files = []

    for (direction, category), group in results_df.groupby(
        ["direction", "library_category"]
    ):

        subset = group.sort_values("Adjusted P-value", ascending=True).head(top_n)

        if subset.empty:
            continue

        subset = subset.copy()
        subset["minus_log10_p"] = -np.log10(subset["Adjusted P-value"] + 1e-10)

        # color by direction so plots are visually distinguishable
        # at a glance even before reading the title
        color_map = {
            "gain": "#27AE60",
            "loss": "#C0392B",
            "no_change": "#7F8C8D",
        }
        bar_color = color_map.get(direction, "#3498DB")

        plt.figure(figsize=(10, 6))
        plt.barh(
            subset["Term"],
            subset["minus_log10_p"],
            color=bar_color,
            edgecolor="#2C3E50",
        )
        plt.gca().invert_yaxis()
        plt.xlabel("-log10(Adjusted P-value)", fontweight="bold")
        plt.title(
            f"Top Enriched Terms: {category} ({direction})",
            fontweight="bold",
            fontsize=12,
        )
        plt.tight_layout()

        safe_category = category.replace(" ", "_")
        plot_name = f"{direction}_{safe_category}_top{top_n}.png"
        plot_path = os.path.join(output_dir, plot_name)

        plt.savefig(plot_path, dpi=300)
        plt.close()

        plot_files.append(plot_name)
        print(f"Generated plot: {plot_path}")

    return plot_files


# ---------------------------------------------------------------
# Step 5: disease provenance summary
# For every enriched disease-category term, trace back: which
# genes drove it -> for each gene, which TF(s)/variant(s)
# supported it and in which direction.
# ---------------------------------------------------------------
def build_disease_summary(results_df, gene_weight_tables, score_threshold,
                           p_value_cutoff=0.05, max_genes_per_term=25):
    """
    gene_weight_tables: dict direction -> weighted gene DataFrame
    (as produced by build_weighted_gene_table), used to look up
    which variants/TFs support each gene in that direction.

    Returns a list of dicts, one per (term, direction) pair from a
    disease-category library, each containing the term's stats and
    a list of supporting evidence chains
    (gene -> TFs -> variants).
    """

    if results_df.empty:
        return []

    disease_results = results_df[
        (results_df["library_category"] == "disease")
        & (results_df["Adjusted P-value"] <= p_value_cutoff)
    ].copy()

    if disease_results.empty:
        return []

    summary = []

    for _, row in disease_results.iterrows():

        direction = row["direction"]
        genes_in_term = [
            g.strip() for g in str(row.get("Genes", "")).split(";") if g.strip()
        ]

        weight_table = gene_weight_tables.get(direction)

        evidence = []

        if weight_table is not None and not weight_table.empty:

            matched = weight_table[
                weight_table["TargetGeneSymbol"].isin(genes_in_term)
            ].sort_values("weight", ascending=False)

            for _, gene_row in matched.head(max_genes_per_term).iterrows():

                evidence.append({
                    "gene": gene_row["TargetGeneSymbol"],
                    "weight": round(float(gene_row["weight"]), 3),
                    "n_supporting_snps": int(gene_row["n_supporting_snps"]),
                    "supporting_tfs": gene_row["supporting_tfs"],
                    "supporting_variants": gene_row["supporting_variants"],
                })

        summary.append({
            "term": row.get("Term", "NA"),
            "library": row.get("Gene_set", "NA"),
            "direction": direction,
            "adjusted_p_value": float(row.get("Adjusted P-value", 1.0)),
            "combined_score": float(row.get("Combined Score", 0.0))
            if "Combined Score" in row else None,
            "n_genes_in_term_total": len(genes_in_term),
            "n_genes_with_evidence": len(evidence),
            "evidence": evidence,
        })

    # most significant first
    summary.sort(key=lambda d: d["adjusted_p_value"])

    return summary


# ---------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------
def run_enrichment_analysis(rows_df, output_dir, score_threshold, cutoff=0.05):

    if rows_df.empty:
        print("No association rows passed the score threshold. Aborting.")
        return

    os.makedirs(output_dir, exist_ok=True)

    all_direction_results = []
    gene_weight_tables = {}

    for direction in DIRECTIONS:

        direction_rows = rows_df[rows_df["direction"] == direction]

        weighted_genes = build_weighted_gene_table(direction_rows)
        gene_weight_tables[direction] = weighted_genes

        weighted_genes.to_csv(
            os.path.join(output_dir, f"gene_weights_{direction}.csv"),
            index=False,
        )

        gene_list = weighted_genes["TargetGeneSymbol"].tolist()

        print(
            f"\n--- Direction: {direction} "
            f"({len(gene_list)} unique genes, "
            f"{len(direction_rows)} supporting SNP-gene rows) ---"
        )

        direction_results = run_enrichr_for_direction(
            gene_list, direction, cutoff=cutoff
        )

        if not direction_results.empty:
            all_direction_results.append(direction_results)

    if not all_direction_results:
        print("\nNo enrichment results were returned for any direction.")
        return

    combined_results = pd.concat(all_direction_results, ignore_index=True)

    combined_path = os.path.join(output_dir, "all_enrichment_results.csv")
    combined_results.to_csv(combined_path, index=False)
    print(f"\nSaved combined enrichment table to '{combined_path}'")

    # static plots, one per direction/category combo
    generate_plots(combined_results, output_dir)

    # disease provenance trace: SNP -> TF -> gene -> disease
    disease_summary = build_disease_summary(
        combined_results, gene_weight_tables, score_threshold
    )

    summary_path = os.path.join(output_dir, "disease_summary.json")
    with open(summary_path, "w") as f:
        json.dump(disease_summary, f, indent=2)
    print(f"Saved disease provenance summary to '{summary_path}'")

    # also drop a single JSON of the combined results so the HTML
    # viewer can filter/sort client-side without re-parsing a CSV
    results_json_path = os.path.join(output_dir, "all_enrichment_results.json")
    combined_results.to_json(results_json_path, orient="records")
    print(f"Saved combined enrichment results as JSON to '{results_json_path}'")

    print("\nAnalysis complete! Check the output directory for your results.")


# ---------------------------------------------------------------
# Execution block
# ---------------------------------------------------------------
if __name__ == "__main__":

    jobid = sys.argv[1]
    score_threshold = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    # Extract comma-separated target variant list from sys.argv[3]
    allowed_variants = None
    if len(sys.argv) > 3 and sys.argv[3].strip():
        allowed_variants = [v.strip() for v in sys.argv[3].split(",") if v.strip()]
        print(f"Worker restricting evaluation to {len(allowed_variants)} checked rows.")

    input_folder = f"Output_{jobid}/associations"
    #output_dir = f"Output_{jobid}/enrichment
    output_dir = f"Output_{jobid}/enrichment/{sys.argv[3]}"

    # Pass the list filter to the dataframe generator
    rows_df = load_association_rows(
        input_folder,
        score_threshold=score_threshold,
        allowed_variants=allowed_variants
    )

    run_enrichment_analysis(rows_df, output_dir, score_threshold)
