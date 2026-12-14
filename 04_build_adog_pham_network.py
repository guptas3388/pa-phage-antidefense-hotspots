#!/usr/bin/env python3
# Counts how many different genomes each AD/OG gene - pham pair turns up in
# (Methods 2.2.8, 2.2.10). Genome-based, not occurrence-based.
# Also writes the pham function table that 05 needs.
#
# Run with:  python 04_build_adog_pham_network.py <filtered_bed> <out_prefix>
#   AD only:    filtered_genes_within_4kb_of_antidefense.bed
#   AD + OG:    filtered_genes_within_4kb.bed

import sys
import pandas as pd
from collections import defaultdict

if len(sys.argv) != 3:
    sys.exit("❌ Usage: 04_build_adog_pham_network.py <filtered_bed> <out_prefix>")

bed_file = sys.argv[1]
out_prefix = sys.argv[2]

pharokka_file = (
    "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/"
    "again_all/sorted/annotations/pharokka/pharokka1/"
    "pharokka_proteins_summary_output.tsv"
)

network_out = f"{out_prefix}_network_genomes.tsv"
pham_func_out = f"{out_prefix}_pham_gene_functions.tsv"

# ---------------------------------------------------
# DATA STRUCTURES
# ---------------------------------------------------
# (adog, pham) → set of genomes
pair_genomes = defaultdict(set)

# pham → set of genomes (any adjacency to AD/OG)
pham_genomes = defaultdict(set)

# pham → gene IDs (for Pharokka lookup)
pham_gene_ids = defaultdict(set)

# ---------------------------------------------------
# PARSE BED FILE
# ---------------------------------------------------
print("🔍 Processing BED file (genome-based counts)...")

with open(bed_file) as f:
    for line in f:
        if not line.strip():
            continue

        fields = line.rstrip("\n").split("\t")
        if len(fields) < 10:
            continue

        genome = fields[0]

        adog_attr = fields[3]
        pham_attr = fields[9]

        # Extract AD/OG name and gene IDs
        adog = adog_attr.split("function=")[-1].split(";")[0]
        pham = pham_attr.split("function=")[-1].split(";")[0]

        adog_gid = adog_attr.split("ID=")[-1].split(";")[0]
        pham_gid = pham_attr.split("ID=")[-1].split(";")[0]

        # Genome-based counting
        pair_genomes[(adog, pham)].add(genome)
        pham_genomes[pham].add(genome)
        pham_gene_ids[pham].add(pham_gid)

print("✅ BED parsing complete.")

# ---------------------------------------------------
# WRITE GENOME-BASED NETWORK FILE
# ---------------------------------------------------
print(f"📝 Writing {network_out}...")

with open(network_out, "w") as out:
    out.write("gene_of_interest\tneighbouring_gene\tn_genomes\tpham_n_genomes\n")

    for (adog, pham), genomes in sorted(
        pair_genomes.items(),
        key=lambda x: len(x[1]),
        reverse=True
    ):
        if len(pham_genomes[pham]) >= 2:
            out.write(
                f"{adog}\t{pham}\t{len(genomes)}\t{len(pham_genomes[pham])}\n"
            )

print("✅ Network file written.")

# ---------------------------------------------------
# FUNCTION MAPPING USING PHAROKKA
# ---------------------------------------------------
print(f"📝 Writing {pham_func_out} (Pharokka)...")

phar_df = pd.read_csv(pharokka_file, sep="\t")
phar_df = phar_df.rename(columns={"ID": "gene_id"})
phar_lookup = phar_df.set_index("gene_id").to_dict("index")

with open(pham_func_out, "w") as out:
    out.write("pham\tgene_id\tphrog\tannot\tcategory\n")

    for pham in sorted(pham_gene_ids.keys()):
        for gid in sorted(pham_gene_ids[pham]):
            if gid in phar_lookup:
                phrog = phar_lookup[gid]["phrog"]
                annot = phar_lookup[gid]["annot"]
                category = phar_lookup[gid]["category"]
            else:
                phrog = annot = category = "NA"

            out.write(f"{pham}\t{gid}\t{phrog}\t{annot}\t{category}\n")

print("🎉 DONE — genome-based network + pham functions generated!")
