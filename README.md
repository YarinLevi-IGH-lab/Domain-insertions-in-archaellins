# Domain insertions in archaellins – bioinformatic analyses

Code for the computational analyses in:

> Levi Y, Sofer S, Zaretsky M, Dahan I, Vershinin Z, Zalk R, Dror S, Shahar A, Speciale I, Wagner T, Eichler J,
> Grossman-Haham I. *Domain insertions in archaellins create distinct archaella filament architectures.*
> Nature Communications.

The code identifies candidate archaellins in a local database of all archaeal protein records in NCBI Protein and UniParc (taxonomy ID 2157), using a PSI-BLAST search seeded with an alignment of the N-terminal regions of 18 confirmed archaellins (7,171 hits). After sequence-quality filtering, hits are classified by full-length BLASTP against a set of reference archaeal proteins, yielding 6,943 candidate archaellins. The code builds an approximate maximum-likelihood tree of these sequences and annotates each with its taxonomy, the ecological niche of its source organism and its motility-associated genomic context. For the 430 candidate archaellins predicted to contain inserted domains (identified by inspection of AlphaFold models), it filters the models of the inserted regions by secondary-structure content (389 models), clusters them by sequence and then by structure (61 clusters), and, for the 23 largest clusters, compares the pairwise sequence identities and evolutionary distances of the inserted and canonical regions.

| | |
|---|---|
| Data needed to reproduce the results | Zenodo (see the article's Data availability statement) |
| License | MIT, see [LICENSE.txt](LICENSE.txt) |
| Contact | Iris Grossman-Haham, irisgh@bgu.ac.il |

## Which script made which result

| Paper item | Script(s) |
|---|---|
| Search database, PSI-BLAST (Methods; Supplementary Table 1 = `input/Alignment.aln`) | `03a`, `03c`, `03b` |
| Sequence quality, tandem read-through, BLASTP classification (7,171 → 6,943) | `04`, `04a`, `04b`, `09 --tandem-only`, `17`, `07` |
| Genomic context (±20 kb) and ecological niche | `05`, `06` (`config/niche_rules.yaml`) |
| Alignment and tree (MUSCLE 5.3, FastTree 2.2.0) | `08` |
| Annotation of every leaf | `15`, `09`, `11` |
| Fig. 1b, Supplementary Fig. 3 (unrooted tree, by kingdom / by niche) | `14f` |
| Fig. 1b inset, Fig. 1c, Fig. 1d (pies) | `13` |
| Fig. 2a (tree coloured by structural cluster) | `14d` (cluster colours), `14b` |
| Fig. 2b, Fig. 2c, Supplementary Fig. 7 (inserted vs canonical identity, distance ratio, Mantel) | `18`, `19`, `21`, `31`, `33` (uses functions of `27`) |
| Supplementary Fig. 1 (circular tree, three genomic-context tracks) | `14` |
| Supplementary Fig. 2 (length histogram) | `12b` |
| Supplementary Table 2 (candidate archaellins with an inserted domain) | `29` (taxonomy of the 430) |
| Secondary-structure filter (430 → 389), MMseqs2 → Foldseek clustering (61 clusters) | `scripts/structure_clustering/` |
| AlphaFold model panels coloured by pLDDT (Fig. 2a, Supplementary Figs. 4–5) | `scripts/structure_clustering/alphafold_session_by_plddt.py` (ChimeraX) |

Steps are named `NN_name.py` in `scripts/`; shared code is in `scripts/lib/`.

## What is in this repository

| Folder | Contents |
|---|---|
| `input/` | PSI-BLAST seed alignment of the 18 query archaellins (`Alignment.aln`), FlaH/I/J references, the Walker A motif, the list of 430 archaellins with an inserted domain (`archellins_280plus_table_filtered.xlsx`), the AlphaFold models of the inserted regions (`cut_domains_filtered.zip`), the structural-cluster list used in the paper (`first_seq.xlsx`: MMseqs2 → Foldseek, 61 clusters), an alternative clustering (`first_foldseek.xlsx`, see the note below), and the list of models with duplicated domains |
| `scripts/` | The pipeline steps and `scripts/structure_clustering/` |
| `config/` | `config.yaml` (all parameters and input paths), `niche_rules.yaml`, `curated_exclusions.tsv` |
| `results/` | Result tables (`tables/`), funnel counts (`funnel/`), and the manifest of each step's last run (`manifests/`: parameters, software versions and checksums of every input and output) |

**In the Zenodo data record, not in this repository:**

| Item | Needed for |
|---|---|
| `results/tree/`: the alignment and the tree | Every figure step without re-running step 08 |
| `results/tables/cut_domain_nt_pairs.csv` (step 19) and `cut_domain_profile_homology_pairs.csv` (step 21) | Step 33 without re-running 19 and 21 |

**Note on `input/first_foldseek.xlsx`.** All structural clusters in the paper come from `first_seq.xlsx`
(MMseqs2 first, then Foldseek). `first_foldseek.xlsx` (Foldseek first, then MMseqs2) is not used for any result. It is
kept only because step 31 needs it: the ChimeraX sessions in which the models with duplicated domains were collected
(`g1.cxs`, `g2.cxs`, …) were organised by its clusters, and step 31 checks this before writing the table of duplicated
models that step 33 reads.

`data/interim/` (including the BLAST databases, ~19 GB) and `tools/` are rebuilt by the scripts.

## Requirements

- **Windows** 64-bit. Step 00 downloads Windows builds of the tools.
- **Python 3.11** (3.11.3 used); packages in [env_requirements.txt](env_requirements.txt).
- **Google Chrome** installed (Kaleido 1.x needs it to write the static Plotly figures).
- About **40 GB** free disk.
- An **NCBI API key** (free)

| Program | Version | Used by |
|---|---|---|
| BLAST+ | 2.17.0 | 03b, 04, 04a, 17, 18, 21 |
| MUSCLE | 5.3 | 08, 19 |
| FastTree | 2.2.0 | 08 |
| MMseqs2 | 18-8cc5c | 07, 17; `structure_clustering/` |
| Foldseek | | `structure_clustering/` |
| MDTraj | | `structure_clustering/` |
| UCSF ChimeraX | | `structure_clustering/` (session scripts) |

Step 00 installs BLAST+, MUSCLE, FastTree and MMseqs2. Foldseek, MDTraj and ChimeraX are needed only for
`scripts/structure_clustering/` and are installed separately.

## Setup

Clone this repository, then run in PowerShell from its folder:

```powershell
py -3.11 -m venv env
env\Scripts\python.exe -m pip install -r env_requirements.txt
env\Scripts\python.exe scripts\00_setup_tools.py

# AlphaFold models of the inserted regions -> input\cut_domains_filtered\cut_domains_filtered\*.pdb
Expand-Archive input\cut_domains_filtered.zip -DestinationPath input\cut_domains_filtered

# Data snapshot from the Zenodo data record -> data\raw\  (and results\tree\ if you skip step 08)
Expand-Archive data_raw.zip -DestinationPath data

Copy-Item .env.example .env
notepad .env      # NCBI_EMAIL and NCBI_API_KEY
```

`.env` is in `.gitignore`. The scripts keep the key and the e-mail out of every log and cache file name.

## Running

Every script runs from the project root: `env\Scripts\python.exe scripts\NN_name.py [options]`. Options are in
each script's docstring. Each step checks the manifests of the steps it reads and stops if they are out of date.

**Search and filtering**

```
01_parse_inputs.py --references-only
03a_download_archaea_proteins.py ; 03c_download_uniparc_archaea.py      # only for a NEW snapshot, see below
03b_local_psiblast.py build
03b_local_psiblast.py build --no-uniparc --dbdir data/interim/blastdb_archaea_ncbi_only
03b_local_psiblast.py seed ; 03b_local_psiblast.py search ; 03b_local_psiblast.py tables
04_hit_sequences.py ; 04a_sequence_qc.py ; 04b_annotation_input.py
05_genomic_context.py ; 06_ecology.py
09_tree_annotations.py --tandem-only ; 17_fused_tandem_archaellins.py
07_funnel_filter.py ; 11_archaellin_motility_table.py
```

**Tree, annotation and figures**

```
08_msa_tree.py --tree archaellin
15_cut_domains_id_map.py ; 09_tree_annotations.py --tree archaellin
29_cluster_list_taxa.py
14_supp_archaellin_tree_circular.py ; 12b_length_histogram_supp_figure.py ; 13_niche_pies.py
14d_annotated_tree_circular.py
14d_annotated_tree_circular.py --clustering first_seq --min-cluster-size 4
14b_unrooted_trees.py --clustering first_seq --min-cluster-size 4
14f_unrooted_tree_main.py
```

**Inserted vs canonical regions (Fig. 2b,c; Supplementary Fig. 7)**

```
18_cut_domain_nucleotides.py ; 19_cut_domain_nt_similarity.py ; 19b_cut_domain_nt_aa_by_cluster.py
21_cut_domain_profile_homology.py ; 31_cut_domain_duplications.py
33_cut_domain_vs_backbone_by_cluster.py
```

Step 33 reuses functions of steps 19, 19b and 27 (the Mantel test, Benjamini–Hochberg correction and backbone
identity come from step 27, which is loaded as a module and does not need to be run) and reads the tables of 18, 19,
21 and 31.

### Structural clustering of the inserted regions (`scripts/structure_clustering/`)

Standalone scripts (set the paths at the top of each), run once to make the cluster lists in `input/`:

| Script | What it does |
|---|---|
| `dssp_and_ss_structure_percent.py` | Simplified DSSP (MDTraj); keeps models with ≥ 30% of residues in helix or strand (430 → 389) |
| `run_mmseqs_all_models.py` | Sequences from the model coordinates; MMseqs2 easy-cluster, 30% identity, 80% coverage |
| `run_foldseek_on_mmseqs_reps.py` | Foldseek easy-cluster of the MMseqs2 representatives (sensitivity 9, coverage 35%, TM-score ≥ 0.5), merged back to all 389 models → `input/first_seq.xlsx` |
| `from_tsv_to_exl.py` | Cluster TSV → Excel cluster list (format of `input/first_foldseek.xlsx`) |
| `extract_duplicated_models.py` | Run in ChimeraX: lists the models collected in the duplicated-domain sessions → `input/duplication_models.csv` |
| `alphafold_session_by_plddt.py` | Writes a ChimeraX command file that superimposes the models of a cluster and colours them by pLDDT |

## Reproducing the published numbers

The search database is a fixed snapshot: NCBI Protein, Archaea (taxid 2157), downloaded on 2026-10-19 (08:52 UTC), merged with UniParc release 2026_03. The snapshot itself is not archived; its query, date, release and record counts are recorded in results/manifests/03a_download_archaea_proteins.json, 03c_download_uniparc_archaea.json and 03b_local_psiblast_build__blastdb_archaea.json, and the 6,943 sequences in the tree are listed, with their accessions, in results/tables/tree_leaf_annotations.csv. Steps 03a and 03c download the current records, so hit counts and the tree will differ from those in the paper. Step 07 then stops at the check expected_n_leaves: 6943 in config/config.yaml; to continue with a new snapshot, change or remove that value. The annotation steps (05, 06, taxonomy) likewise download the current records.


## Citation

Please cite the article; see [CITATION.cff](CITATION.cff).

## Contributors

| Part | Author |
|---|---|
| Structural clustering (`scripts/structure_clustering/`) | Yarin Levi |
