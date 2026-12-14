#!/usr/bin/env python3
# -----------------------------------------------------------------------------
# 01b - Build unified annotated BED file (anti-defense and orphan focal genes)
# Methods sections 2.2.5, 2.2.10
#
# Parses DefenseFinder .prt files for all phage genomes and writes a single
# annotated BED file. Functional labels are assigned by the hierarchical
# priority scheme: DefenseFinder > dbAPIS > pham. Both orphan and anti-defense
# annotations are loaded in this variant; where a gene carries both, the
# anti-defense label takes precedence (loaded second). See 01a for the
# anti-defense-only run used for initial anchor pham identification.
# For proteins assigned to multiple phams, only the first assignment is kept.
#
# In : DefenseFinder .prt files, orphan_genes_combined.tsv,
#      antidefense_genes_table.tsv, dbAPIS combined_results_unique_cleaned.tsv,
#      pham simplified_headers.tsv
# Out: all_with_annotations.bed
#
# Paths below are absolute and must be edited for a new system.
# -----------------------------------------------------------------------------
import os

# --- CONFIG ---
base_dir = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/defensefinder_results_anti2"

orphan_path = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/sorted/annotations/defensefinder_annotations/orphan_genes_combined.tsv"
antidefense_path = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/sorted/annotations/defensefinder_annotations/antidefense_genes_table.tsv"
dbapis_path = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/sorted/annotations/dbAPIS/combined_results_unique_cleaned.tsv"
pham_path = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/sorted/annotations/phams/simplified_headers.tsv"

output_bed = "all_with_annotations.bed"

# ---------- STEP 1: DefenseFinder orphan + anti-defense annotations ----------
print("Step 1: Loading DefenseFinder orphan and anti-defense annotations...")
id_to_function = {}
all_ids_from_annotations = set()

def load_function_map(path, name_column=1, id_column=2):
    """Load gene_id -> function mapping from TSV."""
    with open(path) as f:
        next(f)  # skip header
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) > id_column:
                gene_id = parts[id_column]
                function = parts[name_column]
                id_to_function[gene_id] = function
                all_ids_from_annotations.add(gene_id)

load_function_map(orphan_path)
load_function_map(antidefense_path)   # loaded second: takes precedence on conflict
print(f"   Loaded {len(id_to_function)} DefenseFinder annotations.")

# ---------- STEP 2: Load dbAPIS ----------
print("Step 2: Loading dbAPIS annotations...")
dbapis_map = {}
with open(dbapis_path) as f:
    next(f)
    for line in f:
        gene_id, apis_family = line.strip().split('\t')[:2]
        dbapis_map[gene_id] = apis_family
print(f"   Loaded {len(dbapis_map)} dbAPIS annotations.")

# ---------- STEP 3: Load pham annotations (FIRST occurrence kept) ----------
print("Step 3: Loading pham annotations (first assignment only)...")
pham_map = {}
with open(pham_path) as f:
    next(f)
    for line in f:
        pham, seq_id = line.strip().split("\t")
        if seq_id not in pham_map:
            pham_map[seq_id] = pham
print(f"   Loaded {len(pham_map)} primary pham assignments.")

# ---------- STEP 4: Parse .prt files -> BED output ----------
print("Step 4: Parsing .prt files and writing annotated BED...")

matched_ids = set()
prt_files = 0
skipped_files = 0
orf_count = 0
folders_with_no_prt = []

with open(output_bed, "w") as bed_out:
    for folder in os.listdir(base_dir):
        folder_path = os.path.join(base_dir, folder)
        if not os.path.isdir(folder_path):
            continue

        processed_in_folder = 0

        for file in os.listdir(folder_path):
            if file.endswith(".prt") and not file.endswith("_defensefinder.prt"):
                prt_files += 1
                processed_in_folder += 1
                genome_name = file.replace(".prt", "")
                prt_path = os.path.join(folder_path, file)

                with open(prt_path) as f:
                    for line in f:
                        if line.startswith(">"):
                            orf_count += 1
                            parts = line.strip().split(" # ")
                            gene_id = parts[0].replace(">", "")
                            start = int(parts[1]) - 1  # BED is 0-based
                            end = int(parts[2])
                            strand = "+" if parts[3] == "1" else "-"

                            # PRIORITY: DefenseFinder > dbAPIS > pham (first pham)
                            function = None
                            if gene_id in id_to_function:
                                function = id_to_function[gene_id]
                                matched_ids.add(gene_id)
                            elif gene_id in dbapis_map:
                                function = dbapis_map[gene_id]
                            elif gene_id in pham_map:
                                function = pham_map[gene_id]

                            bed_name = f"ID={gene_id}"
                            if function:
                                bed_name += f";function={function}"

                            bed_out.write(
                                f"{genome_name}\t{start}\t{end}\t{bed_name}\t0\t{strand}\n"
                            )

            elif file.endswith("_defensefinder.prt"):
                skipped_files += 1

        if processed_in_folder == 0:
            folders_with_no_prt.append(folder_path)

print(f"   Processed {prt_files} PRT files, {orf_count} ORFs written.")
print(f"   Skipped {skipped_files} *_defensefinder.prt files.")

if folders_with_no_prt:
    print("\nFolders with NO .prt files:")
    for f in folders_with_no_prt:
        print(" -", f)

# ---------- Final Report ----------
unmatched_ids = all_ids_from_annotations - matched_ids

print(f"\nBED saved to: {output_bed}")
print(f"Total DefenseFinder annotations: {len(all_ids_from_annotations)}")
print(f"DefenseFinder IDs matched in BED: {len(matched_ids)}")
print(f"DefenseFinder IDs NOT found in BED: {len(unmatched_ids)}")

if unmatched_ids:
    print("\nMissing DefenseFinder IDs (first 10):")
    for i, uid in enumerate(sorted(unmatched_ids)):
        print("-", uid)
        if i == 9:
            break
