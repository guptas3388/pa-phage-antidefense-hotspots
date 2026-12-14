#!/usr/bin/env python3
# Picks out the anchor phams (Methods 2.2.8, 2.2.10) and gives each one a
# dominant function from Pharokka (Methods 2.2.11).
# Anchor = pham next to a focal gene in >= 90 different genomes.
#
# Run with:  python 05_call_anchor_phams_min90genomes.py <network_genomes.tsv> \
#                   <pham_gene_functions.tsv> <out_prefix>

import sys
import pandas as pd

if len(sys.argv) != 4:
    sys.exit("❌ Usage: 05_call_anchor_phams_min90genomes.py <network_genomes.tsv> <pham_gene_functions.tsv> <out_prefix>")

network_file = sys.argv[1]
pham_func_file = sys.argv[2]
out_prefix = sys.argv[3]

MIN_GENOMES = 90

# ==========================================
# LOAD NETWORK (GENOME-BASED)
# ==========================================
df = pd.read_csv(network_file, sep="\t")

# Each pham has the same pham_n_genomes repeated per AD gene
pham_totals = (
    df.groupby("neighbouring_gene")["pham_n_genomes"]
      .max()                      # safe: same value per pham
      .reset_index()
      .rename(columns={
          "neighbouring_gene": "pham",
          "pham_n_genomes": "total_genomes"
      })
)

# Define anchors
anchor_phams = (
    pham_totals[pham_totals["total_genomes"] >= MIN_GENOMES]
    .sort_values("total_genomes", ascending=False)
    .reset_index(drop=True)
)

print(f"Number of anchor phams (≥{MIN_GENOMES} genomes): {len(anchor_phams)}")

# ==========================================
# LOAD PHAROKKA ANNOTATIONS
# ==========================================
func_df = pd.read_csv(pham_func_file, sep="\t")

NON_INFORMATIVE = {"unknown function", "hypothetical protein", "NA"}

# ==========================================
# FUNCTION ASSIGNMENT
# ==========================================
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

# ==========================================
# RUN MODES
# ==========================================
run_assignment("category", f"{out_prefix}_by_category.tsv")
run_assignment("annot", f"{out_prefix}_by_annot.tsv")
run_assignment("phrog", f"{out_prefix}_by_phrog.tsv")
