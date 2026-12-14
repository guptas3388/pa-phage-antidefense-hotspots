#!/usr/bin/env python3
# -----------------------------------------------------------------------------
# 03 - Remove focal-focal gene pairs from neighbourhood output
# Methods section 2.2.7
#
# BEDTools window output pairs each focal (anti-defense) gene with every CDS
# within the specified window. Where two focal genes lie near each other this
# produces focal-focal pairs, which are not informative for characterising the
# surrounding genomic context. This script removes them.
#
# In : genes_within_4kb_of_antidefense.bed  (BEDTools window output)
# Out: filtered_genes_within_4kb_of_antidefense.bed
#
# Note: the original filename of this script referred to 5 kb; it operates on
# the 4 kb window files used throughout Chapter 2.
# -----------------------------------------------------------------------------
import pandas as pd

# Load focal gene IDs
focal_ids = set()
with open("genes_within_4kb_of_antidefense.bed") as f:
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) >= 4:
            focal_ids.add(parts[3].split(";")[0])  # keep ID part only (before function=)

# Load bedtools window result
df = pd.read_csv("genes_within_4kb_of_antidefense.bed", sep="\t", header=None)

# Extract IDs from col4 (gene A) and col10 (gene B)
col4_ids = df[3].str.split(";").str[0]
col10_ids = df[9].str.split(";").str[0]

# Keep only rows where gene B is NOT itself a focal gene
filtered_df = df[~col10_ids.isin(focal_ids)]

filtered_df.to_csv("filtered_genes_within_4kb_of_antidefense.bed", sep="\t", header=False, index=False)

print(f"Saved {len(filtered_df)} rows (removed {len(df) - len(filtered_df)} focal-focal pairs)")
