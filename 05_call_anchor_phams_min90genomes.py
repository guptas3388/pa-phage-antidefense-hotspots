#!/usr/bin/env python3
# -----------------------------------------------------------------------------
# 05 - Designate anchor phams and assign their dominant function
# Methods sections 2.2.8, 2.2.10, 2.2.11
#
# Anchor phams are protein families occurring within 4 kb of a focal
# (anti-defense, or anti-defense/orphan) gene in at least 90 DISTINCT phage
# genomes. Each anchor pham is then assigned a dominant functional category from
# its constituent genes' Pharokka annotations: a single informative annotation
# accounting for 100% of instances is assigned directly; an informative
# annotation accounting for >=10% is recorded as "related to"; otherwise the
# pham is unassigned. Non-informative labels (unknown function, hypothetical
# protein, NA) are excluded before this assignment.
#
# Usage:
#   python 05_call_anchor_phams_min90genomes.py <network_genomes.tsv> \
#          <pham_gene_functions.tsv> <out_prefix>
#
# Out: <out_prefix>_by_category.tsv, _by_annot.tsv, _by_phrog.tsv
#
# Note: the threshold applied here is 90 distinct genomes, matching Methods
# 2.2.8. Earlier versions of this script wrote filenames and console messages
# referring to 89 or 99; those labels were in error and have been corrected.
# -----------------------------------------------------------------------------
import sys
import pandas as pd

if len(sys.argv) != 4:
    sys.exit(
        "Usage: python 05_call_anchor_phams_min90genomes.py "
        "<network_genomes.tsv> <pham_gene_functions.tsv> <out_prefix>"
    )

network_file = sys.argv[1]
pham_func_file = sys.argv[2]
out_prefix = sys.argv[3]

MIN_GENOMES = 90

# === LOAD NETWORK (GENOME-BASED) ===
df = pd.read_csv(network_file, sep="\t")

# Each pham carries the same pham_n_genomes value repeated per focal gene
pham_totals = (
    df.groupby("neighbouring_gene")["pham_n_genomes"]
      .max()
      .reset_index()
      .rename(columns={
          "neighbouring_gene": "pham",
          "pham_n_genomes": "total_genomes"
      })
)

anchor_phams = (
    pham_totals[pham_totals["total_genomes"] >= MIN_GENOMES]
    .sort_values("total_genomes", ascending=False)
    .reset_index(drop=True)
)

print(f"Number of anchor phams (>={MIN_GENOMES} distinct genomes): {len(anchor_phams)}")

# === LOAD PHAROKKA ANNOTATIONS ===
func_df = pd.read_csv(pham_func_file, sep="\t")

NON_INFORMATIVE = {"unknown function", "hypothetical protein", "NA"}

# === FUNCTION ASSIGNMENT ===
def run_assignment(label_col, outfile):
    rows = []

    for pham in anchor_phams["pham"]:
        sub = func_df[func_df["pham"] == pham]

        if sub.empty:
            rows.append({
                "pham": pham,
                "function_profile": "NA",
                "assignment": "unassigned"
            })
            continue

        counts = sub[label_col].value_counts(normalize=True) * 100

        function_profile = ", ".join(
            f"{lab} ({pct:.1f}%)"
            for lab, pct in counts.items()
        )

        informative = counts.drop(
            labels=[c for c in counts.index if c in NON_INFORMATIVE],
            errors="ignore"
        )

        if informative.empty:
            assignment = "unassigned"
        else:
            top_label = informative.idxmax()
            top_pct = informative.max()

            if top_pct == 100:
                assignment = top_label
            elif top_pct >= 10:
                assignment = f"related to {top_label}"
            else:
                assignment = "unassigned"

        rows.append({
            "pham": pham,
            "function_profile": function_profile,
            "assignment": assignment
        })

    out_df = anchor_phams.merge(pd.DataFrame(rows), on="pham", how="left")
    out_df.to_csv(outfile, sep="\t", index=False)
    print(f"Saved: {outfile}")

run_assignment("category", f"{out_prefix}_by_category.tsv")
run_assignment("annot", f"{out_prefix}_by_annot.tsv")
run_assignment("phrog", f"{out_prefix}_by_phrog.tsv")
