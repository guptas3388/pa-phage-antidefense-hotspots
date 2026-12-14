#!/usr/bin/env python3
# Makes the LoVis4u locus diagrams for one anchor pham (Methods 2.2.13).
# Takes +/-2.5 kb around every occurrence of the pham, colours the anchor,
# anti-defense genes, orphan genes and hypothetical proteins, then runs LoVis4u.
#
# Run with:  python 07_visualise_anchor_hotspots.py pham_8

import os
import sys
import pandas as pd
from tqdm import tqdm
import subprocess

# ---------------- CONFIG ---------------- #
GFF_DIR = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/sorted/gff/recreate/gff_updated_outputs_final"

ANNOT_TABLE = (
    "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/"
    "again_all/sorted/network_analysis/within_4kb/"
    "content_analyses_90_2.5kb/analyses/annotated_unique_gene_ids_with_dbAPIS.tsv"
)

FLANK = 2500
OUT_BASE = "lovis_by_pham"
# ---------------------------------------- #

# ---------------- Colours ---------------- #
ANCHOR_COLOUR       = "#0072B2"   # blue
ANTI_DEFENCE_COLOUR = "#ff7f00"   # orange
ORPHAN_COLOUR       = "#636363"   # dark grey
UNKNOWN_COLOUR      = "#636363"   # dark grey
OTHER_COLOUR        = "#000000"   # black
BACKGROUND_GREY     = "#bdbdbd"   # light grey
# ---------------------------------------- #

# ---------------- Helpers ---------------- #
def parse_attributes(attr):
    d = {}
    for p in attr.split(";"):
        if "=" in p:
            k, v = p.split("=", 1)
            d[k] = v
    return d
# ---------------------------------------- #

# ---------------- Get pham ---------------- #
if len(sys.argv) != 2:
    sys.exit("❌ Usage: 07_visualise_anchor_hotspots.py <pham_id>")

PHAM = sys.argv[1].strip()

if not PHAM.startswith("pham_"):
    sys.exit("❌ Please provide a valid pham (e.g. pham_74)")

phams = {PHAM}

print(f"\n🧬 Selected anchor pham: {PHAM}")

# ---------------- Load annotation table ---------------- #
annot_df = pd.read_csv(ANNOT_TABLE, sep="\t")

ANNOT_LOOKUP = (
    annot_df
    .set_index("gene_id")[["annotation", "notes"]]
    .to_dict("index")
)

print(f"📖 Loaded annotations for {len(ANNOT_LOOKUP)} genes")

# ---------------- Output dirs ---------------- #
out_dir = os.path.join(OUT_BASE, PHAM)
gff_out = os.path.join(out_dir, "gff")

os.makedirs(gff_out, exist_ok=True)

feature_rows = []

# ---------------- Process GFFs ---------------- #
for fname in tqdm(os.listdir(GFF_DIR), desc="Processing genomes"):
    if not fname.endswith(".gff"):
        continue

    genome_path = os.path.join(GFF_DIR, fname)
    cds = []

    # RESET PER GENOME (CRITICAL FIX)
    seen_ids = set()

    with open(genome_path) as f:
        for line in f:
            if line.startswith("#") or "\tCDS\t" not in line:
                continue

            p = line.rstrip().split("\t")
            attrs = parse_attributes(p[8])

            cds.append({
                "start": int(p[3]),
                "end": int(p[4]),
                "id": attrs.get("ID", ""),
                "cluster": attrs.get("cluster", ""),
                "attrs": attrs,
                "line": line
            })

    hits = [g for g in cds if g["cluster"] in phams]
    if not hits:
        continue

    start = max(1, min(g["start"] for g in hits) - FLANK)
    end   = max(g["end"] for g in hits) + FLANK

    out_path = os.path.join(gff_out, fname)

    with open(out_path, "w") as out:
        with open(genome_path) as fin:
            for line in fin:
                if line.startswith("#"):
                    out.write(line)
                    continue

                if "\tCDS\t" not in line:
                    continue

                p = line.rstrip().split("\t")
                s, e = int(p[3]), int(p[4])

                if not (start <= s <= end):
                    continue

                out.write(line)

                attrs = parse_attributes(p[8])
                gene_id = attrs.get("ID", "")
                cluster = attrs.get("cluster", "")

                if gene_id in seen_ids:
                    continue
                seen_ids.add(gene_id)

                is_anchor = cluster in phams
                annot = ANNOT_LOOKUP.get(gene_id)

                # ---------------- Classification ---------------- #
                if is_anchor:
                    name   = PHAM
                    colour = ANCHOR_COLOUR
                    show   = 1

                elif annot:
                    ann   = annot["annotation"]
                    notes = annot["notes"].lower()

                    if notes in {"antidefense", "dbapis"}:
                        name   = ann
                        colour = ANTI_DEFENCE_COLOUR
                        show   = 1

                    elif notes == "orphan_gene":
                        name   = ann
                        colour = ORPHAN_COLOUR
                        show   = 1

                    elif notes == "unknown function":
                        name   = "hypothetical protein"
                        colour = UNKNOWN_COLOUR
                        show   = 1

                    else:
                        name   = ann
                        colour = OTHER_COLOUR
                        show   = 1

                else:
                    name   = "."
                    colour = BACKGROUND_GREY
                    show   = 0

                feature_rows.append({
                    "feature_id": gene_id,
                    "name": name,
                    "fill_colour": colour,
                    "show_label": show
                })

# ---------------- Write feature annotation file ---------------- #
faf = os.path.join(out_dir, f"feature_annotation_{PHAM}.tsv")

pd.DataFrame(feature_rows).drop_duplicates().to_csv(
    faf, sep="\t", index=False
)

print(f"📝 Wrote feature annotation: {faf}")

# ---------------- Run LoVis4u ---------------- #
print("\n🚀 Running LoVis4u...")
os.chdir(out_dir)

cmd = [
    "lovis4u",
    "-gff", "gff/",
    "-o", "lovis4u_output",
    "-faf", os.path.basename(faf),
    "--mmseqs-off"
]

subprocess.run(cmd, check=True)

print("✅ Done.")
