# Scripts — Chapter 2 bioinformatic analysis

Samriddhi Gupta, MRes thesis, University of Exeter, 2026
*Hunting for Novel Anti-Defenses in the Phages of Pseudomonas aeruginosa*

Custom scripts used to identify conserved anti-defense hotspots in
*Pseudomonas aeruginosa* phage genomes and to prioritise candidate
anti-defense genes within them.

Scripts are provided for transparency. Software versions and parameters for all
analysis steps, including the third-party tools these scripts depend on
(DefenseFinder, Pharokka, PhaMMseqs, dbAPIS, BEDTools, MMseqs2, LoVis4u), are
given in the Methods.

File paths at the top of each script are absolute and must be edited for a new
system.

## Pipeline order

| Script | Purpose | Methods |
|---|---|---|
| `01a_build_annotated_bed_AD_only.py` | Unified annotated BED, anti-defense focal genes only | 2.2.5 |
| `01b_build_annotated_bed_AD_and_OG.py` | As 01a, with orphan genes included as focal features | 2.2.5, 2.2.10 |
| `02_build_annotated_gff.py` | Per-genome annotated GFF3 with pham as `cluster=` | 2.2.6 |
| `03_remove_focal_focal_pairs.py` | Remove focal–focal pairs from BEDTools window output | 2.2.7 |
| `04_build_adog_pham_network.py` | Genome-resolved focal gene–pham co-occurrence network | 2.2.8, 2.2.10 |
| `05_call_anchor_phams_min90genomes.py` | Designate anchor phams; assign dominant function | 2.2.8, 2.2.10, 2.2.11 |
| `06_extract_hotspot_gene_content.py` | Gene content and distances within anchor-centred windows | 2.2.9, 2.2.12 |
| `07_visualise_anchor_hotspots.py` | Comparative locus diagrams via LoVis4u | 2.2.13 |
| `07_run_all_phams.sh` | SLURM driver running 07 across the anchor pham set | 2.2.13 |

## Definitions applied

- **Anchor pham** — a protein family occurring within 4 kb of a focal gene in at
  least **90 distinct phage genomes**. Counting is genome-based: a pham
  occurring several times in one genome contributes one genome to the count.
- **Hotspot** — the region within **±2.5 kb** of an anchor pham occurrence.
- **Annotation priority (BED, script 01)** — DefenseFinder → dbAPIS → pham.
- **Annotation priority (GFF, script 02)** — Pharokka baseline, superseded by
  DefenseFinder anti-defense → DefenseFinder orphan → dbAPIS. Pham assignments
  are carried separately as the `cluster=` attribute.

## Running the two analyses

Anchor phams were first defined using annotated anti-defense genes alone
(Methods 2.2.8), then redefined using anti-defense and orphan genes together
(Methods 2.2.10). Both runs use the same scripts with different inputs:

```bash
# Anti-defense focal genes only
python 04_build_adog_pham_network.py filtered_genes_within_4kb_of_antidefense.bed AD_only
python 05_call_anchor_phams_min90genomes.py AD_only_network_genomes.tsv \
       AD_only_pham_gene_functions.tsv anchor_phams_AD_only

# Anti-defense and orphan focal genes
python 04_build_adog_pham_network.py filtered_genes_within_4kb.bed AD_and_OG
python 05_call_anchor_phams_min90genomes.py AD_and_OG_network_genomes.tsv \
       AD_and_OG_pham_gene_functions.tsv anchor_phams_AD_and_OG

# Gene content: +/-4 kb characterisation, then +/-2.5 kb hotspots
python 06_extract_hotspot_gene_content.py anchor_phams_AD_and_OG_by_category.tsv 4000 content_4kb
python 06_extract_hotspot_gene_content.py anchor_phams_AD_and_OG_by_category.tsv 2500 content_2.5kb
```

## Notes on this deposit

- Scripts 04, 05 and 06 were originally maintained as separate near-identical
  copies per analysis and per window size. They are parameterised here so that a
  single copy of each covers every run; the logic is unchanged.
- Earlier copies of script 05 wrote output filenames and console messages
  referring to 89 or 99 genomes. The threshold applied was always 90 distinct
  genomes, as stated in Methods 2.2.8; the labels have been corrected.
- In script 01b both orphan and anti-defense annotation tables are loaded; where
  a gene appears in both, the anti-defense label takes precedence.
