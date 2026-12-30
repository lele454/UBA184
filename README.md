# Lutacidiplasmatales — comparative genomics of an archaeal order from acid mine drainage

Analysis code for a comparative-genomics and taxonomy study of the archaeal
order *Lutacidiplasmatales* (Thermoplasmatota; GTDB UBA184), based on 234
high-quality genomes in 80 species, comparing the species recovered from acid
mine drainage with those from soil, peat and other habitats.

Every script writes a numbered folder of tab-separated tables. Each number
quoted in the manuscript can be traced to the folder, the script and the run
log that produced it.

## What this repository is, and is not

It is the analysis as it was actually run: scripts that read genomes and
annotations from a local data folder, together with the console log of each
run. It is not a packaged pipeline. There is no workflow manager, the steps
are run by hand in the order below, and several scripts can be interrupted
and resumed.

Script docstrings and most table headers inside the numbered folders are in
Portuguese. The supplementary tables assembled by the last step are in
English.

## Data

Genomes come from GTDB release 232 and from NCBI; they are not redistributed
here. Set `UBA184_DATA` to the folder that holds the numbered output folders:

```bash
export UBA184_DATA=/path/to/UBA184
```

Every script also takes `--base`, which overrides the variable.

Two scripts (`aai_uba184.py`, `tipos_e_apra_uba184.py`) default one input to a
sibling folder, `arqueias_extremofilas/01_sem_nome/type_candidates.tsv`, which
belongs to a different project and will not exist in a fresh clone. Pass that
input explicitly or ignore those defaults.

## Order of the steps

| Output folder | Script | What it does |
|---|---|---|
| `00_censo`–`04_arvore` | `arvore_uba184.py` | Census of the order in GTDB, selection of high-quality genomes, protein prediction, pilot marker set, first tree |
| `05_aai` | `aai_uba184.py` | Average amino acid identity by reciprocal best hits |
| `06_tipos_apra` | `tipos_e_apra_uba184.py` | Candidate type genomes, their raw reads, doubtful absences, AprA tree |
| `07_acidofilia` | `acidofilia_uba184.py` | GenomeSPOT predictions, with a control set of known acidophiles and neutrophiles |
| `08_genomica` | `genomica_uba184.py` | KOfam annotation of all predicted proteins |
| `09_limiar` | `confere_limiar_uba184.py` | Threshold-free re-search of selected KOs |
| `10_arvore_final` | `arvore_final_uba184.py` | Final phylogenomic tree: GToTree, ModelFinder, IQ-TREE, PMSF |
| `11_ani` | `ani_uba184.py` | skani ANI and species delimitation |
| `12_ilhas` | `ilhas_uba184.py` | Test for genomic islands |
| `13_recodificacao` | `recodificacao_uba184.py` | Dayhoff-6 and SR-6 recoded trees |
| `14_juncao` | `juncao_gimliplasma_uba184.py` | Merge of two ANI-identical species, and the gene–habitat association test |
| `15_perfil` | `perfil_metabolico_uba184.py` | Metabolic, respiratory and motility profile |
| `16_confere_perfil` | `confere_perfil_uba184.py` | Re-search of the profile KOs, with a positive control that aborts on failure |
| `17_desempate` | `desempate_perfil_uba184.py` | Uncertain hits resolved against the whole KOfam catalogue |
| `18_sintenia` | `sintenia_uba184.py` | Gene order of the respiratory and sulfur loci, with positive and negative controls |
| `21_ambientes` | `ambientes_sitios_uba184.py` | Genus × habitat cross-tabulation and BioSample site metadata |
| `22_completude` | `completude_uba184.py` | Whether assembly completeness could explain the gene–habitat associations |
| `23_sintenia_heme` | `sintenia_heme_uba184.py` | Clustering of the six heme biosynthesis genes against a prevalence-matched null |
| `24_fragmentacao` | `fragmentacao_heme_uba184.py` | Whether assembly fragmentation explains the heme arrangement |
| `25_particao` | `particao_heme_uba184.py` | Partition of the heme genes across blocks, and the contig-border test |
| `26_clado` | `clado_rearranjo_uba184.py` | The clade carrying the rearrangement, and its support |
| `27_genes_heme` | `genes_heme_uba184.py` | Identity and single-gene trees of the heme proteins |
| `27_genes_heme` | `diagnostico_heme_uba184.py` | Clan test and distribution diagnostics on those trees |
| `20_figuras` | `figures/*.py` | Figures 1 to 3 |
| `28_suplementar` | `suplementar_uba184.py` | Assembles, renames and translates the supplementary tables |

`19` is unused: a phage-density analysis was written and then dropped.

## Figures

| File | Figure |
|---|---|
| `figures/figura1_arvore.py` | Phylogenomic tree collapsed to genus, with habitat composition and support |
| `figures/figura2_heatmap.py` | The 21 robust genes across all 80 species, ordered by habitat |
| `figures/figura3_locus_heme.py` | Gene arrangement of the heme locus, one row per genus in tree order |

Each writes a PDF to `20_figuras/` and a working PNG to
`20_figuras/.conferencia/`, and prints a check for overlapping text, text
below 7 pt and the saved width.

## Software

Python 3.8 or later with `numpy`, `matplotlib` and, for the supplementary
workbook, `openpyxl`. `environment.yml` builds an environment with the
external programs as well:

- GToTree, Prodigal, HMMER (`hmmsearch`) with the KOfam profiles
- DIAMOND, MAFFT, IQ-TREE 3
- skani, CheckM2, GenomeSPOT

The scripts look for these on `PATH`, then in `envs/*/bin` of a conda
installation, and several accept an explicit path (`--mafft`, `--iqtree`,
`--diamond`). Those that call an external program test that it runs before
using it, rather than only that the file exists.

## Logs

`logs/` holds the console output of each run. Absolute paths in them have been
replaced with `$UBA184_DATA`, `$HOME` and `user@host`; no numbers were
changed.

## Controls

Several steps carry a control that stops the script rather than returning a
plausible wrong answer:

- the re-search in `16_confere_perfil` aborts unless it recovers at least 80%
  of the hits already known;
- the synteny tests use a known operon as a positive control and dispersed
  housekeeping genes as a negative one;
- the heme clustering is compared against 1,000 sets of genes matched on
  prevalence, drawn from the data itself;
- `completude_uba184.py` re-runs the association test on high-completeness
  genomes only after reproducing the original result on the full set.
