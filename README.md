# P. aeruginosa phage anti-defense hotspots

Scripts for the Chapter 2 analysis in my MRes thesis (University of Exeter, 2026).

They find conserved "anchor" protein families that keep turning up next to
anti-defense and orphan genes across 6,610 *P. aeruginosa* phage genomes, and
then pull out the genes sitting around those anchors.

Paths at the top of each script are for the Exeter HPC and need changing to run
anywhere else. Versions and parameters for the tools these depend on
(DefenseFinder, Pharokka, PhaMMseqs, dbAPIS, BEDTools, MMseqs2, LoVis4u) are in
the thesis Methods.

## Order to run things

| Script | What it does | Methods |
|---|---|---|
| `01a_build_annotated_bed_AD_only.py` | Annotated BED, anti-defense genes only | 2.2.5 |
| `01b_build_annotated_bed_AD_and_OG.py` | Annotated BED, orphan genes included | 2.2.5, 2.2.10 |
| `02_build_annotated_gff.py` | Per-genome annotated GFFs | 2.2.6 |
| `03_remove_focal_focal_pairs.py` | Drops focal–focal pairs | 2.2.7 |
| `04_build_adog_pham_network.py` | AD/OG–pham co-occurrence counts | 2.2.8, 2.2.10 |
| `05_call_anchor_phams_min90genomes.py` | Calls anchor phams and their function | 2.2.8, 2.2.11 |
| `06_extract_hotspot_gene_content.py` | Genes around each anchor | 2.2.9, 2.2.12 |
| `07_visualise_anchor_hotspots.py` | LoVis4u locus diagrams | 2.2.13 |

Anchor pham = a pham within 4 kb of a focal gene in at least 90 different
genomes. Hotspot = ±2.5 kb around an anchor.

## Usage

```bash
# anti-defense genes only
python 04_build_adog_pham_network.py filtered_genes_within_4kb_of_antidefense.bed AD_only
python 05_call_anchor_phams_min90genomes.py AD_only_network_genomes.tsv \
       AD_only_pham_gene_functions.tsv anchor_phams_AD_only

# anti-defense and orphan genes
python 04_build_adog_pham_network.py filtered_genes_within_4kb.bed AD_and_OG
python 05_call_anchor_phams_min90genomes.py AD_and_OG_network_genomes.tsv \
       AD_and_OG_pham_gene_functions.tsv anchor_phams_AD_and_OG

# gene content, 4 kb then 2.5 kb
python 06_extract_hotspot_gene_content.py anchor_phams_AD_and_OG_by_category.tsv 4000 content_4kb
python 06_extract_hotspot_gene_content.py anchor_phams_AD_and_OG_by_category.tsv 2500 content_2.5kb

# figures
sbatch 07_run_all_phams.sh
```
