# Udaeobacter — forty new species under the SeqCode

Code behind *"Forty new species of* Udaeobacter *(Verrucomicrobiota), one of the most
abundant genera in soil, described from genomes assembled from metagenomes"*.

The scripts take 211 public assemblies attributed to the genus, re-assess them under a
single quality pipeline, delimit species, designate type genomes, check those genomes
against the SeqCode, annotate their carbohydrate-active enzymes and screen them for
chimerism, and write the manuscript's protologues, supplementary tables and figures.

Nothing here downloads a genome for you and nothing registers a name for you: the
assemblies come from INSDC and the names were registered through the SeqCode Registry.

## Requirements

Python 3.8 or later, plus:

```
pip install -r requirements.txt
```

External tools, with the versions used for the manuscript. Each script calls only what
it needs, and resolves binaries on `PATH` (the two tree scripts also look in
`~/micromamba/envs/*/bin`).

| Tool | Version | Used by |
|---|---|---|
| NCBI Datasets CLI | — | `01`, `17`, `18` |
| skani | 0.2 | run separately; its output feeds `04` |
| CheckM2 | 1.1.0 | run separately; its report feeds `01`, `08` |
| DIAMOND | 2.1.24 | `07`, and inside GUNC |
| GToTree | 1.8.10 | run separately; its alignment feeds the phylogenomic tree |
| IQ-TREE | 3.1.4 | `11`, and the phylogenomic tree |
| MAFFT | 7 | `11` |
| barrnap | 0.9 | `11` |
| HMMER | 3 | `15` |
| dbCAN HMM database | v14 | `15` |
| DeepSig | 1.2 | `16` |
| GUNC | 1.1.1 | `17`, `18` |
| proGenomes reference database | 2.1 | `17`, `18` |

## Paths

No path to a particular machine is written into the code. Four environment variables
place the large files; each has a default under the repository root.

| Variable | What it points at | Default |
|---|---|---|
| `UDAEO_BASE` | project root, holding `tipos40.tsv` and `tabelas/` | the repository root |
| `UDAEO_WORK` | scratch space for databases and intermediates (tens of GB) | `<root>/work` |
| `UDAEO_DATA` | downloaded genomes (`.fna`) and proteomes (`.faa`) | searched under `UDAEO_WORK` |
| `UDAEO_PAN` | primary outputs of the pangenome run that this work builds on | `<root>/primarias` |

Three more point at databases installed outside the repository: `DBCAN_HMM` (the dbCAN
`.txt` HMM file), `GUNC_DB` (the directory holding the proGenomes `.dmnd`) and
`DEEPSIG_HOME`. `UDAEO_CPUS` sets the thread count for `15`, `17` and `18`.

```bash
export UDAEO_WORK=/scratch/udaeobacter
export GUNC_DB=$UDAEO_WORK/gunc_db
python3 scripts/17_gunc.py
```

## Pipeline

Run in this order. Scripts that take arguments print their usage when called without
them; the docstring at the top of each file says what it does and why.

| | Script | Does | Writes |
|---|---|---|---|
| 1 | `01_type_genomes.py` | designates the type genome of every describable cluster and gathers the metadata each protologue needs | `tipos40.tsv` |
| 2 | `09_coordinates.py` | applies manually recovered coordinates over `tipos40.tsv`; **run it after every run of `01`**, which otherwise drops them | `tipos40.tsv` |
| 3 | `02_distinguishing_modules.py` | finds what distinguishes each type functionally, to anchor epithets in genomic difference | distinctions table |
| 4 | `04_neighbour_ani.py` | nearest-neighbour ANI per type and the sequencing technology of each type genome | neighbours table |
| 5 | `06_tygs_pairs.py` | builds the list of pairs needing dDDH and splits it into TYGS submissions | TYGS job lists |
| 6 | `07_aai.py` | reciprocal-best-hit AAI with DIAMOND | AAI table |
| 7 | `15_cazymes.py` | CAZyme annotation of the 40 type proteomes with dbCAN (HMMER) | `tabelas/cazy_hits.tsv`, `tabelas/cazy_por_genoma.tsv` |
| 8 | `16_signal_peptide.py` | signal-peptide prediction (DeepSig, Gram-negative) over the CAZyme-bearing proteins | `tabelas/cazy_secrecao.tsv` |
| 9 | `17_gunc.py` | chimerism screen of the 40 type genomes | `tabelas/gunc_tipos40.tsv` |
| 10 | `18_gunc_five.py` | the same screen restricted to the five types with GToTree marker redundancy above 10% | `tabelas/gunc_cinco.tsv` |
| 11 | `08_supplementary_tables.py` | rebuilds the supplementary tables from the primary sources; without `--write` it only reports differences against the current ones | `tabelas/TableS1`–`S4` |
| 12 | `03_protologues.py` | writes the 40 protologues in the manuscript's format | `texto/protologos.md` |
| 13 | `13_seqcode_registry.py` | collects every field the SeqCode Registry asks for into one file | `texto/seqcode_registry_completo.md` |
| 14 | `12_registry_fields.py` | the same fields laid out block by block, in the order the guided form asks for them | markdown |
| 15 | `14_batch_upload.py` | fills the Registry's batch-upload template (format 2.0) | `.xlsx` |

Figures:

| Script | Figure |
|---|---|
| `10_fig_phylogenomic_tree.py` | Figure 1 — phylogenomic tree of 160 genomes |
| `11_fig_16s_tree.py` | Figure 2 — 16S rRNA tree |
| `19_fig_cazy_heatmap.py` | Figure 3 — CAZy family × genome heatmap |
| `05_fig_conformity.py` | Figure S1 — conformity with the SeqCode, per clade |

`04_neighbour_ani_matrix.py` is kept beside `04_neighbour_ani.py` because it reads a
skani *matrix* where the other reads a skani *pair list*; the pair-list version is the
one the manuscript used.

## Output files and the manuscript's numbering

The table files are named after an earlier numbering. The manuscript numbers its
supplementary tables in order of first citation, which puts conformity before species
details:

| File | Table in the manuscript |
|---|---|
| `TableS1_genomes.tsv` | Table S1 |
| `TableS2_16S_identity.tsv` | Table S2 |
| `TableS4_seqcode_compliance.tsv` | **Table S3** |
| `TableS3_species_details.tsv` | **Table S4** |
| `TableS5_dDDH.tsv` | Table S5 |
| `cazy_hits.tsv` | Table S6 |
| `cazy_por_genoma.tsv` | Table S7 |
| `cazy_secrecao.tsv` | Table S8 |
| `gunc_tipos40.tsv` | Table S9 |

## Counting convention for CAZymes

Family counts in the manuscript's text are dbCAN domain hits: a protein matching several
models of one family is counted once per model. Figure 3 instead counts each protein once
per parent family, which is why its totals are lower. `cazy_hits.tsv` holds the raw hits,
so either convention can be recomputed from it.

## Data

Assemblies and their metadata come from INSDC; accessions are listed in
`TableS1_genomes.tsv`. The names described here are registered in the SeqCode Registry
under register list `r:rwcsxhsc`.

## Notes

File names, command-line options, docstrings and everything the scripts write — tables,
figure labels, protologues — are in English. Inline comments inside the code, and the
names of the intermediate files the pipeline passes between steps (`tipos40.tsv`,
`tabelas/`, `texto/`), are in Portuguese.

## Citation

Please cite the manuscript. Until it appears, cite this repository.
