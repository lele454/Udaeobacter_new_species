# Udaeobacter — species delimitation and description under the SeqCode

Scripts for:

> **Forty new species of *Udaeobacter* (Verrucomicrobiota), one of the most abundant genera in soil, described from genomes assembled from metagenomes**
> Leandro Pio de Sousa

These scripts cover the taxonomic layer of the study: designating type genomes,
scoring them against the SeqCode, assembling the protologues, and producing the
figures and supplementary tables. Genome compilation, CheckM2 assessment, skani
clustering and the GToTree/IQ-TREE phylogeny are upstream of this set; their
outputs are the inputs listed below.

Every script prints a usage block when run without arguments, takes its inputs
and outputs as arguments, and writes nothing outside the paths it is given.

## Pipeline

Run in order. Each step's output is named as the next step's input.

| Script | Does | Main inputs | Output |
|---|---|---|---|
| `01_designate_types.py` | Designates a type genome per describable cluster; fetches NCBI metadata | species clusters, existing types | `types.tsv` |
| `09_apply_coordinates.py` | Fills coordinates recovered from parent records | `types.tsv`, `manual_coordinates.tsv` | `types.tsv` (in place) |
| `04_nearest_neighbour_ani.py` | Nearest-neighbour ANI, intra-cluster cohesion, sequencing technology | skani pair list, clusters, types | `neighbours.tsv` |
| `06_tygs_pairs.py` | Pairs needing dDDH, grouped into TYGS submissions | `neighbours.tsv`, clusters, types | `tygs_pairs.tsv` |
| `07_aai_rbh.py` | AAI by reciprocal best hits (DIAMOND) | CheckM2 proteomes | `aai.tsv` |
| `02_distinguishing_modules.py` | Modules uniquely present or absent per type | KEGG module matrix, types | `distinctions.tsv` |
| `08_supplementary_tables.py` | Rebuilds Tables S1–S4 | all of the above | `tables/TableS1..S4.tsv` |
| `03_protologues.py` | Writes the species protologues | types, etymologies, modules, proteomes | `protologues.md` |
| `10_fig_phylogenomics.py` | Figure 1, phylogenomic tree | treefile, clades, type labels | `Fig1.{pdf,svg,png}` |
| `11_fig_16s.py` | Figure 2, 16S rRNA tree | 16S sequences, type labels | `Fig2.{pdf,svg,png}` |
| `05_fig_seqcode_conformity.py` | Figure 3, conformity with the SeqCode | clusters, clades, Table S4, neighbours | `Fig3.png` |

`09_apply_coordinates.py` must run after `01_designate_types.py` and before
anything that reads `types.tsv`: NCBI records no coordinates for some MAGs whose
parent records do carry them, and without this step those coordinates are lost
at the next run of `01`.

## Excluding a species

`03_protologues.py` and `08_supplementary_tables.py` both read `excluded.tsv`:

```
cluster	reason
sp_cluster_041	assembly quality below threshold for description
```

A species listed there is dropped from the protologues, the tables and the
figure labels at once. This exists so that such a decision is one line in one
file rather than an edit in eight places, and so that it leaves a record of why.

## Input files

Produced upstream, outside this repository:

- `species_clusters.tsv` — genome, cluster, GTDB species, completeness, contamination, HQ flag
- `quality_table.tsv`, `quality_report.tsv` — CheckM2 output
- `clades.tsv` — genome, clade, from the phylogenomic tree
- `module_completeness.tsv` — KEGG module completeness per genome
- `16S_vs_DA101.tsv` — BLASTN of recovered 16S against GenBank Y07576, outfmt `qseqid pident length qlen bitscore`
- `skani_pairs.tsv` — `skani triangle --sparse` output, a pair list and not a matrix
- `Genomes_summary_info.tsv` — GToTree per-genome marker statistics
- CheckM2 `protein_files/` — predicted proteomes

Written by hand:

- `etymologies.tsv` — cluster, type genome, clade, epithet, full name, etymology, basis, status
- `manual_coordinates.tsv` — genome, coordinate, collection date, source record, note
- `excluded.tsv` — cluster, reason

## Requirements

Python 3.8 or later. Standard library only, except `matplotlib` and `biopython`
for the three figure scripts.

External tools, on `PATH` or in a conda/micromamba environment:

| Tool | Used by | Version used |
|---|---|---|
| NCBI `datasets` CLI | `01` | — |
| DIAMOND | `07` | v2.2.8 |
| MAFFT | `11` | v7 |
| IQ-TREE | `11` | v3.1.4 |
| barrnap | `11` | 0.9 |

Digital DNA–DNA hybridization was computed on the [TYGS](https://tygs.dsmz.de/)
in user-genome-only mode (GGDC formula d₄); `06_tygs_pairs.py` prepares the
submission but does not run it.

Upstream, not called by these scripts: CheckM2 v1.1.0, skani, GToTree v1.8.10,
FastTreeMP, KofamScan, kegg-pathways-completeness.

## Reproducing the tables

```
python3 scripts/08_supplementary_tables.py --base work/ --pan analysis/
```

Without `--write` this only compares with the tables already present and reports
what would enter and leave each one, keyed by accession or species. That guard
is deliberate: a change in an upstream file should not silently alter a
supplementary table.

## Data

All genomes analysed are public assemblies in INSDC; their accessions are listed
in Table S1 of the paper. No sequence data is redistributed here.

## Citation

Please cite the paper above. If you use a script on its own, a link to this
repository is enough.

## License

<!-- Choose one. MIT is the usual choice for analysis scripts; CC-BY-4.0 if you
     would rather require attribution. Add the LICENSE file to match. -->
