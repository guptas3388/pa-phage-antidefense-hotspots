#!/usr/bin/env python3
# Pulls out all the genes around each anchor pham occurrence and their distance
# from the anchor (Methods 2.2.9 at 4 kb, Methods 2.2.12 at 2.5 kb).
#
# Run with:  python 06_extract_hotspot_gene_content.py <anchor_table.tsv> <window> <out_dir>

import os
import sys
import pandas as pd

if len(sys.argv) != 4:
    sys.exit("❌ Usage: 06_extract_hotspot_gene_content.py <anchor_table.tsv> <window> <out_dir>")

high_pham_file = sys.argv[1]
WINDOW = int(sys.argv[2])
output_dir = sys.argv[3]

gff_dir = (
    "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/"
    "again_all/sorted/gff/recreate/gff_updated_outputs_final"
)

os.makedirs(output_dir, exist_ok=True)

# =============================
# LOAD HIGH-COUNT PHAMS
# =============================
print("\n🔍 Loading anchor phams...")

hp = pd.read_csv(high_pham_file, sep="\t")
raw_phams = hp["pham"].astype(str).tolist()

high_phams = set(raw_phams)
print(f"➡ Total anchor phams loaded: {len(high_phams)}")
print(f"➡ Window: ±{WINDOW} bp")

# =============================
# LOAD ALL GFF GENES
# =============================
print("\n🔍 Loading all GFF coordinates...")

gene_coords = {}
pham_locations = {}
all_gff_phams = set()

for fname in os.listdir(gff_dir):
    if not fname.endswith(".gff"):
        continue

    genome = fname.replace(".gff", "")
    path = os.path.join(gff_dir, fname)

    gene_coords[genome] = []

    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue

            fields = line.strip().split("\t")
            if len(fields) < 9:
                continue

            start = int(fields[3])
            end   = int(fields[4])
            strand = fields[6]
            attrs  = fields[8]

            if "ID=" not in attrs:
                continue

            gid = attrs.split("ID=")[-1].split(";")[0]

            if "cluster=" in attrs:
                pham = attrs.split("cluster=")[-1].split(";")[0]
                all_gff_phams.add(pham)
            else:
                pham = None

            gene_info = {
                "gene_id": gid,
                "start": start,
                "end": end,
                "strand": strand,
                "pham": pham,
                "genome": genome
            }

            gene_coords[genome].append(gene_info)

            if pham in high_phams:
                pham_locations.setdefault(pham, []).append(
                    (genome, start, end, gid)
                )

print(f"➡ Unique phams seen in GFFs: {len(all_gff_phams)}")

# =============================
# SANITY CHECK
# =============================
print("\n🧪 Sanity check of anchor phams:")

found = high_phams & all_gff_phams
missing = high_phams - all_gff_phams

print(f"✔ Anchor phams found in GFFs: {len(found)}")
print(f"⚠ Anchor phams NOT found in GFFs: {len(missing)}")

if missing:
    print("⚠ Missing examples:", list(missing)[:10])

# =============================
# PROCESS EACH PHAM
# =============================
print("\n🧩 Processing pham neighbourhoods...")

for pham in sorted(high_phams):

    if pham not in pham_locations:
        if pham not in all_gff_phams:
            print(f"   ❌ {pham} not found in any GFF (naming mismatch or absent).")
        else:
            print(f"   ❌ {pham} found in GFFs but never matched as anchor.")
        continue

    instances = pham_locations[pham]

    out_path = os.path.join(output_dir, f"{pham}_content.tsv")
    rows = []

    for genome, p_start, p_end, p_gid in instances:

        window_start = p_start - WINDOW
        window_end   = p_end + WINDOW

        for g in gene_coords.get(genome, []):

            # exclude the pham gene itself
            if g["gene_id"] == p_gid:
                continue

            if g["end"] < window_start or g["start"] > window_end:
                continue

            # compute distance (edge-to-edge)
            distance = min(
                abs(g["start"] - p_end),
                abs(g["end"] - p_start)
            )

            rows.append([
                genome,
                pham,
                p_gid,
                p_start,
                p_end,
                g["gene_id"],
                g["start"],
                g["end"],
                g["strand"],
                g["pham"],
                distance
            ])

    df = pd.DataFrame(rows, columns=[
        "genome",
        "pham",
        "pham_gene_id",
        "pham_start",
        "pham_end",
        "gene_id",
        "gene_start",
        "gene_end",
        "gene_strand",
        "gene_pham",
        "distance"
    ])

    df.to_csv(out_path, sep="\t", index=False)
    print(f"   → Wrote {len(df)} neighbouring genes to {out_path}")

print("\n🎉 DONE — content extraction complete\n")
