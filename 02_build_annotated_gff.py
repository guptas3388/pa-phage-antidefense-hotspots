#!/usr/bin/env python3
# -----------------------------------------------------------------------------
# 02 - Build per-genome unified annotated GFF3 files
# Methods section 2.2.6
#
# Writes one GFF3 per phage genome from DefenseFinder .prt coordinates, with the
# genome FASTA appended. Functional labels use a hierarchical priority scheme in
# which Pharokka annotations provide the baseline, superseded in order by
# DefenseFinder anti-defense annotations, DefenseFinder orphan gene annotations,
# and dbAPIS assignments. Pham assignments are carried separately as the
# cluster= attribute rather than as a functional label.
#
# Note: genes are renumbered as ID=<genome>_<n>; these IDs are NOT the same as
# the Prodigal gene IDs retained in the BED files (see check_prt_vs_gff_ids.py).
#
# In : DefenseFinder .prt files, genome FASTAs, Pharokka proteins summary,
#      pham simplified_headers.tsv, DefenseFinder orphan + anti-defense tables,
#      dbAPIS combined_results_unique_cleaned.tsv
# Out: gff_updated_outputs_final/<genome>.gff  (+ three .log files)
#
# Paths below are absolute and must be edited for a new system.
# -----------------------------------------------------------------------------
import os
import csv
from collections import defaultdict
import pandas as pd
from tqdm import tqdm

# === INPUTS ===
base_dir = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/defensefinder_results_anti2"
fasta_dir = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/sorted/all_phages_dataset/combined_folder"
pharokka_summary = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/sorted/annotations/pharokka/pharokka1/pharokka_proteins_summary_output.tsv"
cluster_file = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/sorted/annotations/phams/simplified_headers.tsv"

orphan_path = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/sorted/annotations/defensefinder_annotations/orphan_genes_combined.tsv"
antidefense_path = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/sorted/annotations/defensefinder_annotations/antidefense_genes_table.tsv"
apis_path = "/nobackup/beegfs/home/ISAD/sg992/MbyRes/borders/again_all/sorted/annotations/dbAPIS/combined_results_unique_cleaned.tsv"

output_dir = "gff_updated_outputs_final"
os.makedirs(output_dir, exist_ok=True)

# === LOAD PHAROKKA FUNCTION ANNOTATIONS ===
id_to_function = {}
with open(pharokka_summary) as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        func = row["annot"].strip()
        if func.lower() == "unknown function":
            func = "unknown_function"
        func = func.replace(" ", "_").strip()
        id_to_function[row["ID"]] = func

# === LOAD CLUSTER (PHAM) ASSIGNMENTS ===
cluster_map = defaultdict(list)
with open(cluster_file) as f:
    next(f)  # skip header
    for line in f:
        pham, seq_id = line.strip().split("\t")
        cluster_map[seq_id].append(pham)

# === LOAD DEFENSEFINDER & DBAPIS TABLES ===
orphan_df = pd.read_csv(orphan_path, sep="\t")
antidefense_df = pd.read_csv(antidefense_path, sep="\t")
apis_df = pd.read_csv(apis_path, sep="\t")

orphan_dict = dict(zip(orphan_df['hit_id'], orphan_df['orphan_gene']))
antidefense_dict = dict(zip(antidefense_df['hit_id'], antidefense_df['gene_name']))
apis_dict = dict(zip(apis_df['ORF'], apis_df['APIS']))

# === LOG FILES ===
ambiguous_log = open(os.path.join(output_dir, "multiple_phams_per_gene.log"), "w")
ambiguous_log.write("Gene_ID\tPhams\n")

duplicate_log = open(os.path.join(output_dir, "duplicate_gff_names.log"), "w")
duplicate_log.write("Duplicate_Genome_Name\tResolved_GFF_Name\n")

missing_fasta_log = open(os.path.join(output_dir, "missing_fastas.log"), "w")

# === TRACKERS ===
written_files = set()
written_count = 0
skipped_due_to_dup = 0
missing_fasta_count = 0
total_attempted = 0

# === HELPER: SEARCH FASTA IN SUBFOLDERS ===
def find_fasta(base_name, fasta_dir):
    for root, _, files in os.walk(fasta_dir):
        for ext in [".fasta", ".fa", ".fna", ".fna.gz"]:
            candidate = base_name + ext
            if candidate in files:
                return os.path.join(root, candidate)
    return None

# === MAIN LOOP ===
for folder in tqdm(os.listdir(base_dir), desc="Processing genomes"):
    folder_path = os.path.join(base_dir, folder)
    if not os.path.isdir(folder_path):
        continue

    prt_files = [f for f in os.listdir(folder_path) if f.endswith(".prt") and not f.endswith("_defensefinder.prt")]
    if not prt_files:
        print(f"No plain .prt file in: {folder}")
        continue

    for file in prt_files:
        total_attempted += 1

        base_name = file.replace(".prt", "")
        folder_clean = folder.replace(".fna", "").replace(".fasta", "").replace(".fa", "")
        genome_name = folder_clean

        output_gff = os.path.join(output_dir, f"{genome_name}.gff")

        if output_gff in written_files:
            duplicate_log.write(f"{base_name}\t{genome_name}.gff\n")
            skipped_due_to_dup += 1
            continue
        written_files.add(output_gff)

        # === WRITE GFF ===
        with open(output_gff, "w") as out:
            gene_counter = 1
            out.write("##gff-version 3\n")

            prt_path = os.path.join(folder_path, file)
            with open(prt_path, "r") as f_in:
                for line in f_in:
                    if line.startswith(">"):
                        parts = line.strip().split(" # ")
                        gene_id = parts[0].replace(">", "")
                        start = int(parts[1])
                        end = int(parts[2])
                        strand = "+" if parts[3] == "1" else "-"
                        product = parts[4] if len(parts) > 4 else "unknown"

                        if "ID=" in product:
                            product = product.split("ID=")[-1].split(";")[0]

                        # Baseline: Pharokka annotation
                        function = id_to_function.get(gene_id, "unknown_function")

                        # pham cluster (first if multiple)
                        clusters = cluster_map.get(gene_id, ["none"])
                        cluster_val = clusters[0]
                        if len(clusters) > 1:
                            ambiguous_log.write(f"{gene_id}\t{','.join(clusters)}\n")

                        # PRIORITY: antidefense > orphan > dbAPIS > Pharokka
                        if gene_id in antidefense_dict:
                            function = antidefense_dict[gene_id]
                        elif gene_id in orphan_dict:
                            function = orphan_dict[gene_id]
                        elif gene_id in apis_dict:
                            function = apis_dict[gene_id]

                        function = function.replace(" ", "_")

                        out.write(
                            f"{genome_name}\tPyrodigal-gv_0.3.1\tCDS\t{start}\t{end}\t.\t{strand}\t0\t"
                            f"ID={genome_name}_{gene_counter};transl_table=11;"
                            f"locus_tag={genome_name}_{gene_counter};"
                            f"function={function};product={product};cluster={cluster_val}\n"
                        )
                        gene_counter += 1

        # === Append FASTA (search in all subfolders) ===
        fasta_path = find_fasta(base_name, fasta_dir)

        if fasta_path:
            with open(output_gff, "a") as out:
                out.write("##FASTA\n")
                with open(fasta_path, "r") as fasta:
                    for line in fasta:
                        out.write(line)
        else:
            print(f"No FASTA found for: {base_name}")
            missing_fasta_log.write(f"{base_name}\n")
            missing_fasta_count += 1

        written_count += 1

# === CLOSE LOGS & REPORT ===
ambiguous_log.close()
duplicate_log.close()
missing_fasta_log.close()

print("\nGFF generation and annotation complete")
print(f"Total .prt files attempted: {total_attempted}")
print(f"GFFs written: {written_count}")
print(f"Duplicates skipped: {skipped_due_to_dup} (see duplicate log)")
print(f"Missing FASTAs: {missing_fasta_count} (see missing FASTA log)")
print("Ambiguous phams per gene logged.")
