# P. aeruginosa phage anti-defense hotspots

Scripts for the Chapter 2 analysis in my MRes thesis (University of Exeter, 2026).

These scripts identify conserved phage protein families that are recurrently
associated with anti-defense and defense-derived orphan genes across 6,610
*P. aeruginosa* phage genomes. These protein families, termed anchor phams, are
then used as genomic markers to extract and characterise the surrounding
genomic regions.

Anchor phams are protein families occurring within ±4 kb of annotated
anti-defense or orphan genes in at least 90 distinct phage genomes. Compact
hotspots are defined as regions within ±2.5 kb of conserved anchor phams.

Paths at the top of each script are for the Exeter HPC and need changing to run
anywhere else. Versions and parameters for the tools these depend on
(DefenseFinder, Pharokka, PhaMMseqs, dbAPIS, BEDTools, MMseqs2, LoVis4u) are in
the thesis Methods.

## Order to run things

| Script | What it does | Methods |
|---|---|---|
| `01a_build_annotated_bed_AD_only.py` | Unified annotated BED, anti-defense genes as focal features | 2.2.5 |
| `01b_build_annotated_bed_AD_and_OG.py` | Unified annotated BED, anti-defense and orphan genes as focal features | 2.2.5, 2.2.10 |
| `02_build_annotated_gff.py` | Unified annotated GFF files | 2.2.6 |
| `03_remove_focal_focal_pairs.py` | Removes focal–focal pairs from the neighbourhood output | 2.2.7 |
| `04_build_adog_pham_network.py` | Genome-resolved co-occurrence counts per focal gene–pham pair | 2.2.8, 2.2.10 |
| `05_call_anchor_phams_min90genomes.py` | Identifies anchor phams and assigns dominant function | 2.2.8, 2.2.11 |
| `06_extract_hotspot_gene_content.py` | Extracts and characterises anchor-centred genomic regions | 2.2.9, 2.2.12 |
| `07_visualise_anchor_hotspots.py` | Comparative locus diagrams with LoVis4u | 2.2.13 |

Anchor phams were first identified using annotated anti-defense genes as focal
features, then identified again using anti-defense and orphan genes together.
Both runs use the same scripts with different input files.

## Usage

```bash
# anti-defense genes as focal features
python 04_build_adog_pham_network.py filtered_genes_within_4kb_of_antidefense.bed AD_only
python 05_call_anchor_phams_min90genomes.py AD_only_network_genomes.tsv \
       AD_only_pham_gene_functions.tsv anchor_phams_AD_only

# anti-defense and orphan genes as focal features
python 04_build_adog_pham_network.py filtered_genes_within_4kb.bed AD_and_OG
python 05_call_anchor_phams_min90genomes.py AD_and_OG_network_genomes.tsv \
       AD_and_OG_pham_gene_functions.tsv anchor_phams_AD_and_OG

# anchor-centred regions at 4 kb, then compact hotspots at 2.5 kb
python 06_extract_hotspot_gene_content.py anchor_phams_AD_and_OG_by_category.tsv 4000 content_4kb
python 06_extract_hotspot_gene_content.py anchor_phams_AD_and_OG_by_category.tsv 2500 content_2.5kb

# figures
sbatch 07_run_all_phams.sh
```
