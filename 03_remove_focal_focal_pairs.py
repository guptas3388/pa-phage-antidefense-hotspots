#!/usr/bin/env python3
# Removes focal-focal pairs from the bedtools window output (Methods 2.2.7).
# i.e. drops rows where the neighbouring gene is itself an anti-defense gene.

import pandas as pd

# Load focal gene IDs (genes_within_4kb_of_antidefense.bed)
focal_ids = set()
with open("genes_within_4kb_of_antidefense.bed") as f:
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) >= 4:
            focal_ids.add(parts[3].split(";")[0])  # keep ID part only (before function=)

# Load bedtools window result
df = pd.read_csv("genes_within_4kb_of_antidefense.bed", sep="\t", header=None)

# Extract IDs from col4 and col10
col4_ids = df[3].str.split(";").str[0]  # A gene ID
col10_ids = df[9].str.split(";").str[0]  # B gene ID

# Keep only rows where B gene is NOT a focal gene
filtered_df = df[~col10_ids.isin(focal_ids)]

# Save
filtered_df.to_csv("filtered_genes_within_4kb_of_antidefense.bed", sep="\t", header=False, index=False)

print(f"✅ Saved {len(filtered_df)} rows (removed {len(df) - len(filtered_df)} focal–focal pairs)")
