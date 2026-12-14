"""Step 21: profile-based (PSI-BLAST) homology of the cut archaellin insertion domains.

Question
--------
Step 19 showed that cut insertion domains of the same Foldseek structural cluster are more similar in sequence than
domains of different clusters, but about a third of the clusters have a median within-cluster amino-acid identity near
the background (~23%). For those clusters pairwise identity cannot tell ancient common ancestry from convergence (the
same fold arising independently). This step tests for shared ancestry with PSI-BLAST position-specific profiles, which
detect homology far below the identity at which pairwise comparisons fail:
  * members linked by significant profile similarity -> homologous (common origin);
  * no detectable link -> convergence remains possible (not proven; absence of a profile link is not evidence of
    independent origin).

Inputs (read-only)
  2026-11-30 re-run on the new cut-domain models: step-18/19 tables are CSV; the models are config
  inputs.cut_domains_dir (USER 2026-12-02: input/cut_domains_filtered/cut_domains_filtered/; each file located through
  the shared lib.cluster_list.match_cut_domain_files and checked to be step 18's pdb_file) and the cluster list config
  inputs.structure_clusters (USER 2026-12-02: input/archellins_280plus_table_filtered.xlsx, one row per protein, read
  with the shared loader lib.cluster_list.load_cluster_list; until 2026-12-02 input/clusters_with_ids_updated.xlsx and
  input/cut_domains/cut_domains_all/). The PSSM cache was deleted with the old results on 2026-12-02. The profile database
  archived_old was removed: its pinned reference manifest (data/interim/cut_domain_rerun_20261115/run3_manifests/) was
  deleted on 2026-11-29, it reproduced only the 2026-11-15 run, and the old hit set is not used by any current result.
  results/tables/cut_domain_nucleotides.csv          step 18, one row per cut domain; status 'ok' used
  results/cut_domain_nt/cut_domains_segments_nt.fasta step 18, codons of the modelled segments (gap codons removed)
  results/cut_domain_nt/cut_domains_span_aa.fasta    step 18, translation of the gap-inclusive span
  results/cut_domain_nt/cut_domains_full_cds_nt.fasta step 18, verified CDS (header: codon_start, cds_len)
  config inputs.cut_domains_dir/*.pdb                AlphaFold models of the cut domains (CA residues of model 1)
  config inputs.structure_clusters                   cluster member order (figure order, as step 19)
  Profile database (2026-11-16 prep, USER decision; option --profile-db, recorded in the manifest and tests table):
    new_hitset (default)  data/interim/hits.tsv + hits_full.fasta, the project's NEW hit set (step 03b PSI-BLAST seeded
                          with input/Alignment.aln; step 04 sequences), minus the set step 07 removes from every tree:
                          lib.common.all_trees_excluded(hits, cfg) (stage exclude_incomplete_sequences: step-04a QC
                          table data/interim/hits_sequence_qc.tsv), protein_acc of the step-17 list
                          data/interim/fused_tandem_archaellins/multi_copy_hits.tsv (stage exclude_multi_copy_helix)
                          and of config/curated_exclusions.tsv (stage exclude_curated_artefacts; '#' lines skipped, as
                          step 07 via lib.common.funnel_stage_excluded); any other enabled all-trees not_in_set stage is
                          applied the same way. Refused (SystemExit, before anything is written) unless: hits.tsv,
                          hits_full.fasta and the QC table exist; every hits.tsv ID has exactly one sequence and every
                          sequence a hits.tsv row; a step manifest records the current hits.tsv as an output and the
                          step-04 manifest made the current hits_full.fasta from it (provenance, recorded with the
                          manifests' sha256); the step-04a QC table belongs to these files (all_trees_excluded's own
                          check); hits_full.fasta and hits.tsv differ from the archived OLD files; the step-17 manifest
                          records the current hits.tsv sha256 and the current multi_copy_hits.tsv; and --accept-hitset
                          gives the sha256 of the current hits_full.fasta (the confirmation that the hit set is final:
                          a provisional hit set passes every data check above). Who accepted it, when and why is
                          recorded verbatim from --acceptance-note in the manifest (params.hitset_acceptance) and the
                          tests table. The comparison with the archived OLD files
                          (data/archive/old_production_search/) is made only if that archive is present (2026-11-30).
  results/tables/cut_domain_nt_pairs.csv, cut_domain_nt_cluster_summary.csv, cut_domain_nt/matrices/
      cut_domain_aa_identity_matrix.tsv (domain order of step 19's Fig 1)            step 19
  results/manifests/18_cut_domain_nucleotides.json, 19_cut_domain_nt_similarity.json   checksummed only

Method (every number is computed here)
  0. Sequences. Domain = the residues of the modelled segments only, concatenated (gap residues left out, because they
     can be canonical archaellin elements that would recruit unrelated archaellins). Derived twice and required to be
     identical: (a) table-11 translation of the segment codons, (b) the step-18 span translation at the segment
     positions; (c) the CA residues of the PDB model must give the same sequence. Full protein = table-11 translation
     of the verified CDS (codon_start and partial-CDS handling as step 18); its span must equal the step-18 span
     translation. Canonical remainder = full protein minus the whole domain span (N-terminal part + C-terminal part,
     concatenated; junction position recorded). Reversed domain = the domain sequence reversed (composition and
     low-complexity structure kept).
  1. Profiles. psiblast (BLAST+ 2.17.0) of each domain against the profile database (above; 2026-11-16 prep: was
     always the old hit set minus the lab-supplement-only hits): 3 iterations,
     -inclusion_ethresh 1e-3, -evalue 0.01, -comp_based_stats 1, -seg no, -dbsize = residues of that database,
     -max_target_seqs above its size, 1 thread per process (processes run in parallel). The PSSM after the last round
     (-save_pssm_after_last_round; per-iteration files with -save_each_pssm because BLAST+ on Windows does not
     truncate a re-written -out_pssm/-out_ascii_pssm file) is the final profile. Recorded per domain: sequences
     reported and included (best HSP E <= 1e-3) per iteration, convergence, mean information per PSSM position.
     A query that includes no sequence gets no PSSM from psiblast; it then gets a query-only PSSM (psiblast with the
     query as its own -subject, one round, PSSM saved after the round; the identical self hit is purged by the PSSM
     engine), flagged pssm_source = query_only.
     PSSM cache (2026-11-15 rerun): a profile is reused when the query sequence, the profile-database FASTA sha256
     and the PSI-BLAST version and parameters are unchanged (key = sha256 over these; cache in
     data/interim/cut_domain_homology/pssm_cache/), so a re-run with new domains builds profiles only for new or
     changed domains; hits and misses are logged. The all-vs-all, drift and control searches are always re-run.
     A different profile database (e.g. new_hitset) has another FASTA sha256, so every profile is rebuilt.
     Drift control: each final PSSM searched (psiblast -in_pssm) against all canonical remainders; a hit with
     E <= 1e-3 means the domain profile also matches canonical archaellin -> drift flag.
  2. All-vs-all. Each domain PSSM (psiblast -in_pssm, 1 round) and each domain sequence (blastp; the non-profile
     baseline) against all domain sequences; -comp_based_stats 1, -seg no, -dbsize fixed to the residues of the
     profile database (E-values on the scale of a search of the whole hit set, the scale of the inclusion threshold;
     identical for every search, so E-values of different searches and both directions are comparable). Best HSP per
     ordered pair (lowest E, then highest bit score). Homology call: E <= 1e-3 in at least one direction (main); also
     both directions and E <= 1e-5; and a drift-robust variant counting only directions whose query profile is not
     drift-flagged.
  3. Negative controls (same thresholds, same -dbsize): real PSSMs vs all reversed domains; PSSMs built from the
     reversed domains exactly as in 1, vs the real domains; blastp equivalents. False-positive rate = hits / ordered
     comparisons (own reverse counted separately), Clopper-Pearson 95% interval.
  4. Analyses: step-19 pair columns joined; per-cluster fraction of within-cluster pairs homologous, single-linkage
     connectivity of the members, median best E; low-identity clusters (step-19 aa_median < 0.30); cluster-level
     graph (clusters joined if any member pair is homologous) -> groups; between-cluster rates overall and by
     taxonomic relation; detection by step-19 aa-identity bin; permutation of cluster labels (seed 20261115, 10,000
     permutations, the same permutations as step 19; p = (k+1)/(N+1); pairs are not independent, so no pair-level
     test is used); per-cluster random same-size sets (as step 19) with Benjamini-Hochberg.

Extending with an HMM layer (HMMER / HH-suite; not implemented): a method is a function that returns, for the ok
domains, a table of best hits per ordered pair (columns qseqid, sseqid, evalue, bitscore, pident, qstart..slen) for
"all_vs_all", "vs_reversed" and "reversed_vs_real" (see run_profile_method / run_blastp_method). Register it in
METHODS (main) with its label; every analysis, table column, control and test loops over METHODS and CALLS.

Outputs
  2026-11-30: result tables are ONE CSV each (lib.common.write_csv; were TSV, the pairs table .tsv.gz); figures SVG +
  PNG only (USER 2026-11-24: no PDF), checked with lib.figure_kit. Pairs whose step-19 aa identity is undefined (no
  overlap in the end-gap-free alignment) are left out of the aa-identity bins (counted in the manifest).
  results/tables/cut_domain_profile_homology_{pairs,domains,clusters,cluster_graph,tests}.csv
  results/cut_domain_homology/pssm_checksums.tsv (one row per final PSSM file: path, bytes, sha256), db_fasta/*.fasta
  data/interim/cut_domain_homology/pssm/<domain_id>.pssm (+ .pssm.txt): the final PSSMs (working files, not results;
      2026-12-10 cleanup, scripts/cleanup_20261210_superseded.py: moved there from results/cut_domain_homology/pssm/;
      their paths and checksums are in pssm_checksums.tsv and the domains table's pssm_file column)
  results/figures/cut_domain_homology/Fig{A,B,C,D}_*.{png,svg} + figure_legends.txt
  results/manifests/21_cut_domain_profile_homology.json, logs/21_cut_domain_profile_homology_<time>.log
Working files: data/interim/cut_domain_homology/ (pssm/, blastdb/, searches/, pssm_reversed/, pssm_cache/); dev/ = scratch.
Development options (2026-11-16 prep): --outdir DIR writes every output (tables/, cut_domain_homology/, figures/,
manifests/ mirroring results/) and the working files (work/) under DIR instead (the PSSM cache stays shared; table
columns that name files give the results/-mirrored path); --check-profile-db runs only the profile-database gates and
exits without writing anything.
No network access. Deterministic: single-threaded BLAST processes, fixed seeds, ordered parallel map, gzip mtime 0,
figure metadata without dates.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib     # 2026-11-15 rerun: PSSM cache keys
import json
import math
import re
import shutil
import struct
import sys
import time
import warnings
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import Bio  # noqa: E402
import matplotlib.font_manager as fm  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from Bio import SeqIO  # noqa: E402
from Bio.Data.CodonTable import unambiguous_dna_by_id  # noqa: E402
from Bio.Data.PDBData import protein_letters_3to1_extended  # noqa: E402
from Bio.Seq import Seq  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import FuncFormatter, MultipleLocator  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
# 2026-11-15 rerun: all_trees_excluded no longer used (see load_hitset); utcnow for the PSSM cache records
from lib.common import (INTERIM, RESULTS, ROOT, get_logger, load_config, read_csv_table, run_tool,  # noqa: E402
                        sha256_file, tool_path, tool_version, utcnow, write_csv, write_step_manifest)
from lib.figure_kit import png_facts, svg_facts  # noqa: E402    2026-11-30
from lib.cluster_list import load_cluster_list, match_cut_domain_files  # noqa: E402    2026-12-02: one loader
# 2026-11-16 prep: profile database new_hitset = hits minus the set step 07 removes from every tree (read-only use)
from lib import common as lc  # noqa: E402
from lib import sequence_qc as sq  # noqa: E402
from lib.common import all_trees_excluded, funnel_stage_excluded  # noqa: E402

STEP = "21_cut_domain_profile_homology"

# --------------------------------------------------------------------------- #
# Parameters
# --------------------------------------------------------------------------- #
SEED = 20261115
N_PERM = 10_000
N_CLUSTER_DRAWS = 10_000
BH_ALPHA = 0.05
GENETIC_CODE = 11
PB_ITERATIONS = 3                 # psiblast -num_iterations (profile building)
PB_INCLUSION = 1e-3               # -inclusion_ethresh
PB_EVALUE = 0.01                  # -evalue (report threshold while building)
COMP_BASED_STATS = 1              # -comp_based_stats, every search
SEG = "no"                        # -seg, every search
MAX_TARGETS_EXTRA = 1000          # -max_target_seqs = database size + this
REPORT_EVALUE = 10.0              # -evalue of the all-vs-all, drift and control searches (HSPs reported up to this E)
E_MAIN = 1e-3                     # homology call (main) and drift flag
E_STRICT = 1e-5                   # stricter call (sensitivity)
CONTROL_THRESHOLDS = (E_MAIN, E_STRICT)
THIN_PROFILE = 10                 # < this many sequences included in the final iteration -> thin profile
DRIFT_CUT_SITE_MARGIN = 20        # drift hit 'near the cut site': spans the remainder junction or ends <= 20 aa from it
LOW_IDENTITY_AA_MEDIAN = 0.30     # step-19 cluster aa_median below this -> low-identity cluster
AA_BIN_EDGES = [0.0, 0.20, 0.25, 0.30, 0.40, math.inf]
AA_BIN_LABELS = ["<20%", "20–25%", "25–30%", "30–40%", "≥40%"]
HEATMAP_CAP = 30.0                # -log10 E capped here in Fig A
N_WORKERS = 8                     # concurrent single-threaded BLAST processes
BLAST_THREADS = 1
REL_CATS = ["same_species", "same_genus", "same_family", "same_order", "same_class", "same_phylum",
            "different_phylum", "unresolved"]          # step-19 tax_relation categories, deepest first
FASTA_WIDTH = 60
BUILD_FIELDS = "qseqid sseqid evalue bitscore pident length qstart qend sstart send qlen slen"
SEARCH_FIELDS = "qseqid sseqid evalue bitscore pident length nident mismatch gapopen qstart qend sstart send qlen slen"
START_CODONS = frozenset(unambiguous_dna_by_id[GENETIC_CODE].start_codons)

# --------------------------------------------------------------------------- #
# Paths
# --------------------------------------------------------------------------- #
IN_TSV = RESULTS / "tables" / "cut_domain_nucleotides.csv"       # 2026-11-30: CSV
IN_SEG_NT = RESULTS / "cut_domain_nt" / "cut_domains_segments_nt.fasta"
IN_SPAN_AA = RESULTS / "cut_domain_nt" / "cut_domains_span_aa.fasta"
IN_FULL_CDS = RESULTS / "cut_domain_nt" / "cut_domains_full_cds_nt.fasta"
# 2026-11-30: models and cluster file from config (were input/cut_domains/ and the old cluster CSV)
IN_PDB_DIR = ROOT / load_config()["inputs"]["cut_domains_dir"]
IN_CSV = ROOT / load_config()["inputs"]["structure_clusters"]
_MODEL_FILES: dict = {}


def model_file(domain_id: str, pdb_file: str) -> Path:
    """2026-12-02: the member's model located through the shared loader (lib.cluster_list.match_cut_domain_files on
    config inputs.structure_clusters / cut_domains_dir); it must be the file step 18 recorded (pdb_file)."""
    if not _MODEL_FILES:
        _MODEL_FILES.update(match_cut_domain_files(load_cluster_list(IN_CSV), IN_PDB_DIR)[0])
    p = _MODEL_FILES[domain_id.lower()]
    assert p.name == pdb_file, (domain_id, p.name, pdb_file, "model file differs from step 18's pdb_file")
    return p
# The archived OLD hit set: only compared with (new_hitset must differ from it), and only when present (2026-11-30)
ARCHIVE_DIR = ROOT / "data" / "archive" / "old_production_search"
IN_HITS_FASTA = ARCHIVE_DIR / "hits_full.fasta"
IN_HITS_TSV = ARCHIVE_DIR / "hits.tsv"
# 2026-11-16 prep (USER decision): profile database new_hitset = the project's hit set minus the set step 07 removes
# from every tree. 2026-11-30: archived_old (reproduction of the 2026-11-15 run) removed, see the module docstring.
PROFILE_DBS = ("new_hitset",)
NEW_HITS_TSV = INTERIM / "hits.tsv"
NEW_HITS_FASTA = INTERIM / "hits_full.fasta"
ARCHIVE_FILES_TSV = ARCHIVE_DIR / "ARCHIVE_FILES.tsv"
STEP04_MANIFEST = RESULTS / "manifests" / "04_hit_sequences.json"     # wrote hits_full.fasta from hits.tsv
STEP23_MANIFEST = RESULTS / "manifests" / "23_pi_alignment_psiblast.json"   # recorded when present (provenance)
# all-trees stages that the USER decision names (config/config.yaml, read-only); others found there are applied too
TREE_STAGES_REQUIRED = ("exclude_incomplete_sequences", "exclude_multi_copy_helix", "exclude_curated_artefacts")
IN_PAIRS19 = RESULTS / "tables" / "cut_domain_nt_pairs.csv"                 # 2026-11-30: CSV
IN_CLUSTER19 = RESULTS / "tables" / "cut_domain_nt_cluster_summary.csv"
IN_ORDER19 = RESULTS / "cut_domain_nt" / "matrices" / "cut_domain_aa_identity_matrix.tsv"
IN_MANIFEST18 = RESULTS / "manifests" / "18_cut_domain_nucleotides.json"
IN_MANIFEST19 = RESULTS / "manifests" / "19_cut_domain_nt_similarity.json"
IN_CONFIG = ROOT / "config" / "config.yaml"

# 2026-11-30: ONE CSV per result table (were .tsv / .tsv.gz)
OUT_PAIRS = RESULTS / "tables" / "cut_domain_profile_homology_pairs.csv"
OUT_DOMAINS = RESULTS / "tables" / "cut_domain_profile_homology_domains.csv"
OUT_CLUSTERS = RESULTS / "tables" / "cut_domain_profile_homology_clusters.csv"
OUT_GRAPH = RESULTS / "tables" / "cut_domain_profile_homology_cluster_graph.csv"
OUT_TESTS = RESULTS / "tables" / "cut_domain_profile_homology_tests.csv"
OUT_DIR = RESULTS / "cut_domain_homology"
OUT_PSSM = INTERIM / "cut_domain_homology" / "pssm"   # 2026-12-10 cleanup: final PSSMs are working files (were
                                                      # results/cut_domain_homology/pssm/); listed in OUT_PSSM_SUMS
OUT_DBFASTA = OUT_DIR / "db_fasta"
OUT_PSSM_SUMS = OUT_DIR / "pssm_checksums.tsv"
OUT_FIG_DIR = RESULTS / "figures" / "cut_domain_homology"
HOM = INTERIM / "cut_domain_homology"
BLASTDB = HOM / "blastdb"
WORK = HOM / "searches"
REV_PSSM = HOM / "pssm_reversed"
PSSM_CACHE = HOM / "pssm_cache"     # 2026-11-15 rerun: reusable profiles, keyed by query + database + parameters

DB_FASTA = {"hitset": OUT_DBFASTA / "hitset_profile_db.fasta",
            "domains": OUT_DBFASTA / "cut_domains_segments_aa.fasta",
            "reversed": OUT_DBFASTA / "cut_domains_segments_aa_reversed.fasta",
            "remainders": OUT_DBFASTA / "canonical_remainders_aa.fasta"}
OUT_ROOT = RESULTS      # 2026-11-16 prep: root of the outputs (--outdir changes it); file columns give results/-paths
OUT_MANIFEST_DIR = RESULTS / "manifests"     # 2026-11-16 prep


def redirect_outputs(base: Path) -> None:
    """2026-11-16 prep, development option --outdir: every output and working file goes under ``base`` (tables/,
    cut_domain_homology/, figures/cut_domain_homology/, manifests/ as under results/; work/ for blastdb, searches and
    reversed PSSMs). The PSSM cache stays shared (data/interim/cut_domain_homology/pssm_cache/)."""
    global OUT_PAIRS, OUT_DOMAINS, OUT_CLUSTERS, OUT_GRAPH, OUT_TESTS, OUT_DIR, OUT_PSSM, OUT_DBFASTA, OUT_PSSM_SUMS
    global OUT_FIG_DIR, BLASTDB, WORK, REV_PSSM, OUT_ROOT, OUT_MANIFEST_DIR
    OUT_ROOT = base
    for name in ("OUT_PAIRS", "OUT_DOMAINS", "OUT_CLUSTERS", "OUT_GRAPH", "OUT_TESTS"):
        globals()[name] = base / "tables" / globals()[name].name
    OUT_DIR = base / "cut_domain_homology"
    OUT_DBFASTA, OUT_PSSM_SUMS = OUT_DIR / "db_fasta", OUT_DIR / "pssm_checksums.tsv"
    OUT_PSSM = base / "work" / "pssm"     # 2026-12-10 cleanup: with the other working files (was cut_domain_homology/pssm)
    OUT_FIG_DIR = base / "figures" / "cut_domain_homology"
    OUT_MANIFEST_DIR = base / "manifests"
    BLASTDB, WORK, REV_PSSM = base / "work" / "blastdb", base / "work" / "searches", base / "work" / "pssm_reversed"
    for k in DB_FASTA:
        DB_FASTA[k] = OUT_DBFASTA / DB_FASTA[k].name


def file_path(p: Path) -> str:
    """2026-12-10 cleanup: project path of a written file for the table columns: results_path for a file under the output
    root; otherwise (the final PSSMs in data/interim/cut_domain_homology/pssm/) the path relative to the project."""
    try:
        return results_path(p)
    except ValueError:
        return p.resolve().relative_to(ROOT.resolve()).as_posix()


def results_path(p: Path) -> str:
    """2026-11-16 prep: path of an output as it is (production) or would be (--outdir mirror) under results/."""
    return (Path("results") / p.relative_to(OUT_ROOT)).as_posix()

# --------------------------------------------------------------------------- #
# Figure style (as scripts/12b_length_histogram_supp_figure.py and step 19)
# --------------------------------------------------------------------------- #
DPI = 600
FONT_PREFERENCE = ["Arial", "Liberation Sans", "DejaVu Sans"]
PT_TICK, PT_LABEL, PT_NOTE = 8, 9, 8
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e1e0d9"
AXIS_PT, GRID_PT, REF_PT = 0.6, 0.5, 0.8
PRIMARY, NEUTRAL = "#2a78d6", "#8a8a85"          # within cluster / profile ; between / blastp
PRIMARY_DARK, NEUTRAL_DARK = "#184f95", "#52514e"
MASK_GRAY = "#dcdbd4"
BAND = "#efeee8"                                  # highlight band (low-identity clusters)
SEQ_BLUE = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]

log = None   # set in main()


# =========================================================================== #
# Small helpers
# =========================================================================== #
def wrap(seq: str) -> str:
    return "\n".join(seq[i:i + FASTA_WIDTH] for i in range(0, len(seq), FASTA_WIDTH))


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def write_fasta(path: Path, records) -> None:
    write_text(path, "".join(f">{h}\n{wrap(s)}\n" for h, s in records))


def read_fasta(path: Path):
    return [(r.id, r.description[len(r.id):].strip(), str(r.seq).upper()) for r in SeqIO.parse(str(path), "fasta")]


def fmt_e(v) -> str:
    """E-values as BLAST prints them (3 significant digits); '' = no HSP (NaN); 'inf' = no HSP in a median."""
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return ""
    if math.isinf(v):
        return "inf"
    return f"{v:.3g}"


def table_text(df: pd.DataFrame, e_cols=()) -> str:
    out = df.copy()
    for c in e_cols:
        out[c] = [fmt_e(float(v)) if v is not None and v == v else "" for v in out[c]]
    return out.to_csv(sep="\t", index=False, float_format="%.6f", na_rep="", lineterminator="\n")


def write_tsv(path: Path, df: pd.DataFrame, e_cols=()) -> None:
    write_text(path, table_text(df, e_cols))


def write_table(path: Path, df: pd.DataFrame, e_cols=()) -> None:
    """2026-11-30: ONE CSV per result table (lib.common.write_csv: UTF-8 with BOM, CRLF, minimal quoting), with the
    same value formatting as the former TSV (E-value columns as BLAST prints them, other floats %.6f, missing values
    empty, booleans True/False). Was write_tsv / write_tsv_gz."""
    out = {}
    for c in df.columns:
        col = df[c]
        if c in e_cols:
            out[c] = [fmt_e(float(v)) if v is not None and v == v else "" for v in col]
        elif pd.api.types.is_float_dtype(col):
            out[c] = [("" if not np.isfinite(v) else f"{v:.6f}") for v in col.to_numpy(dtype=float)]
        else:
            out[c] = ["" if (v is None or v is pd.NA or (isinstance(v, float) and not np.isfinite(v))) else
                      (f"{v:.6f}" if isinstance(v, float) else str(v)) for v in col.tolist()]
    write_csv(pd.DataFrame(out, columns=list(df.columns), dtype=str), path)


def write_tsv_gz(path: Path, df: pd.DataFrame, e_cols=()) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    data = table_text(df, e_cols).encode("utf-8")
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6) as gz:
            gz.write(data)


def describe(x) -> dict:
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if not x.size:
        return {"n": 0}
    return {"n": int(x.size), "mean": float(x.mean()), "median": float(np.median(x)),
            "q25": float(np.percentile(x, 25)), "q75": float(np.percentile(x, 75)), "min": float(x.min()),
            "max": float(x.max())}


def bh_adjust(p) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (as step 19)."""
    p = np.asarray(p, dtype=float)
    m = len(p)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * m / np.arange(1, m + 1)
    q_sorted = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(m)
    q[order] = np.minimum(q_sorted, 1.0)
    return q


def _binom_cdf(k: int, n: int, p: float) -> float:
    """P(X <= k), X ~ Binomial(n, p), summed in log space."""
    if k < 0:
        return 0.0
    if k >= n or p <= 0.0:
        return 1.0
    if p >= 1.0:
        return 0.0
    lp, lq = math.log(p), math.log1p(-p)
    c = math.lgamma(n + 1)
    terms = [c - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq for i in range(k + 1)]
    m = max(terms)
    return min(1.0, math.exp(m) * sum(math.exp(t - m) for t in terms))


def clopper_pearson(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact (Clopper-Pearson) two-sided 1-alpha interval of a binomial proportion, by bisection (no scipy)."""
    def solve(f):
        lo, hi = 0.0, 1.0
        for _ in range(200):
            mid = (lo + hi) / 2
            if f(mid) > 0:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2
    lower = 0.0 if k == 0 else solve(lambda p: alpha / 2 - (1.0 - _binom_cdf(k - 1, n, p)))
    upper = 1.0 if k == n else solve(lambda p: _binom_cdf(k, n, p) - alpha / 2)
    return lower, upper


class UnionFind:
    def __init__(self, items):
        self.parent = {x: x for x in items}

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            if rb < ra:
                ra, rb = rb, ra
            self.parent[rb] = ra

    def groups(self) -> list[list]:
        g = defaultdict(list)
        for x in self.parent:
            g[self.find(x)].append(x)
        return [sorted(v) for v in g.values()]


# =========================================================================== #
# Sequences (step-18 outputs, PDB models)
# =========================================================================== #
STD_AA = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
          "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
          "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O"}


def one_letter(resn: str) -> str:
    """As step 18: standard residues, else Biopython's extended 3->1 table, else X."""
    return STD_AA.get(resn) or protein_letters_3to1_extended.get(resn) or "X"


def read_pdb_ca(path: Path) -> str:
    """CA residues of model 1, first chain, first altloc (as step 18's read_pdb)."""
    ca: dict = {}
    n_model, cur = 0, 1
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            rec = line[:6]
            if rec == "MODEL ":
                n_model += 1
                cur = n_model
            elif rec in ("ATOM  ", "HETATM") and line[12:16] == " CA " and cur == 1:
                key = (line[21], int(line[22:26]), line[26].strip())
                if key not in ca:
                    ca[key] = one_letter(line[17:20].strip())
    chains = list(dict.fromkeys(k[0] for k in ca))
    return "".join(aa for k, aa in ca.items() if chains and k[0] == chains[0])


def translate_part(nt: str, starts_at_1: bool) -> str:
    """Table-11 translation of codon-aligned CDS codons; at protein position 1 a start codon -> M (as step 18)."""
    aa = str(Seq(nt).translate(table=GENETIC_CODE))
    if starts_at_1 and nt[:3] in START_CODONS and aa[:1] != "M":
        aa = "M" + aa[1:]
    return aa


def translate_cds(nt: str, codon_start: int, check: str) -> str:
    """Full protein from a step-18 verified CDS: skip codon_start-1 bases; an incomplete last codon dropped, or padded
    with N when step 18 accepted it translated; one terminal stop removed; a start codon at codon_start 1 -> M unless
    step 18 called the CDS 5'-partial (its rule in match_cds)."""
    lead = codon_start - 1
    core = nt[lead:]
    rem = len(core) % 3
    if rem:
        core = core + "N" * (3 - rem) if "incomplete_last_codon_translated" in check else core[:len(core) - rem]
    aa = str(Seq(core).translate(table=GENETIC_CODE))
    if aa.endswith("*"):
        aa = aa[:-1]
    if "*" in aa:
        raise SystemExit(f"internal stop in a verified CDS ({check})")
    if lead == 0 and "5prime_partial" not in check and core[:3] in START_CODONS:
        aa = "M" + aa[1:]
    return aa


def load_domains():
    """The 'ok' domains in step-18 order with their sequences (verified three ways), full protein and canonical
    remainder; the excluded rows."""
    t = read_csv_table(IN_TSV)          # 2026-11-30: CSV, cluster file read as steps 09 / 18 / 19
    csv_order = [m for c in load_cluster_list(IN_CSV).clusters for m in c["members"]]   # 2026-12-02: shared loader
    assert csv_order == t["domain_id"].tolist(), "step-18 table is not in CSV member order"
    t["csv_pos"] = np.arange(len(t))
    excluded = t[t["status"] != "ok"].copy()
    ok = t[t["status"] == "ok"].copy().reset_index(drop=True)
    seg, span, cds = read_fasta(IN_SEG_NT), read_fasta(IN_SPAN_AA), read_fasta(IN_FULL_CDS)
    for name, recs in (("segments_nt", seg), ("span_aa", span), ("full_cds_nt", cds)):
        assert [r[0] for r in recs] == ok["domain_id"].tolist(), f"{name} FASTA order != ok rows"
    checks = Counter()
    rows = []
    mism_rec = {}      # 2026-11-16 prep: domains with step-18 structure_mismatches
    for k, r in ok.iterrows():
        d = r["domain_id"]
        start, end = int(r["domain_start"]), int(r["domain_end"])
        segs = [tuple(int(x) for x in s.split("-")) for s in r["segments"].split(";")]
        assert all(a <= b for a, b in segs) and all(b < c for (_, b), (c, _) in zip(segs, segs[1:])), d
        assert segs[0][0] == start and segs[-1][1] == end, d
        assert f"segments={r['segments']}" in seg[k][1] and f"span={start}-{end}" in seg[k][1], d
        assert f"span={start}-{end}" in span[k][1] and f"span={start}-{end}" in cds[k][1], d
        m_cs = re.search(r"codon_start=(\d+)", cds[k][1])
        m_len = re.search(r"cds_len=(\d+)", cds[k][1])
        cs = int(m_cs.group(1))
        assert cs == int(r["cds_codon_start"]) and int(m_len.group(1)) == len(cds[k][2]) == int(r["cds_len_nt"]), d
        checks["fasta_headers_match_table"] += 1
        # (a) translation of the segment codons
        seg_nt = seg[k][2]
        assert len(seg_nt) == 3 * sum(b - a + 1 for a, b in segs), d
        aa_a = translate_part(seg_nt, segs[0][0] == 1 and cs == 1)
        # (b) the step-18 span translation at the segment positions
        span_aa = span[k][2]
        assert len(span_aa) == end - start + 1 == int(r["domain_span_len_aa"]), d
        aa_b = "".join(span_aa[a - start:b - start + 1] for a, b in segs)
        assert aa_a == aa_b, (d, "segment translation != span translation at the segment positions")
        checks["segments_nt_translation_eq_span_aa_at_segments"] += 1
        # (c) PDB CA residues
        pdb = model_file(d, r["pdb_file"])          # 2026-12-02: shared loader (lib.cluster_list)
        assert sha256_file(pdb) == r["pdb_sha256"], (d, "PDB checksum differs from step 18")
        aa_c = read_pdb_ca(pdb)
        assert len(aa_c) == int(r["structure_n_residues"]), d
        # 2026-11-16 prep: a domain placed by step 18's numbering fallback (USER decision) differs from its own protein
        # at the position(s) of step 18's column structure_mismatches: there the PDB has the recorded structure residue
        # and the translation the recorded protein residue; everywhere else they are identical. The domain sequence is
        # the translation (own protein). Other domains: identical, as before.
        mism = parse_structure_mismatches(r.get("structure_mismatches", ""))
        if mism:
            seg_pos = [p for a, b in segs for p in range(a, b + 1)]
            diff = [(p, c, t) for p, c, t in zip(seg_pos, aa_c, aa_a) if c != t]
            assert len(aa_c) == len(aa_a) == len(seg_pos) and diff == mism, (d, "PDB vs translation", diff, mism)
            checks["pdb_ca_residues_eq_segments_except_recorded_structure_mismatches"] += 1
            mism_rec[d] = r["structure_mismatches"]
        else:
            assert aa_c == aa_a, (d, "PDB CA residues != segment translation")
            checks["pdb_ca_residues_eq_segments"] += 1
        # full protein and canonical remainder
        full = translate_cds(cds[k][2], cs, r["cds_translation_check"])
        assert len(full) == int(r["full_len_aa"]), (d, len(full), r["full_len_aa"])
        assert full[start - 1:end] == span_aa, (d, "CDS translation span != step-18 span")
        assert "".join(full[a - 1:b] for a, b in segs) == aa_a, d
        checks["full_cds_translation_span_eq_span_aa"] += 1
        in_segs = {p for a, b in segs for p in range(a, b + 1)}
        n_gap = sum(1 for p in range(start, end + 1) if p not in in_segs)
        assert n_gap == int(r["n_gap_residues"] or 0), d
        remainder = full[:start - 1] + full[end:]
        assert len(remainder) == len(full) - (end - start + 1)
        rows.append({"domain_id": d, "cluster_id": int(r["cluster_id"]), "csv_pos": int(r["csv_pos"]),
                     "domain_seq": aa_a, "reversed_seq": aa_a[::-1], "full_seq": full, "remainder_seq": remainder,
                     "remainder_junction": start - 1, "domain_start": start, "domain_end": end,
                     "segments": r["segments"], "n_segments": len(segs), "n_gap_residues": n_gap,
                     "domain_len_aa": len(aa_a), "span_len_aa": end - start + 1, "full_len_aa": len(full),
                     "remainder_len_aa": len(remainder), "cds_translation_check": r["cds_translation_check"],
                     "organism": r["organism"], "phylum": r["phylum"], "order": r["order"], "genus": r["genus"]})
    dom = pd.DataFrame(rows)
    dom.insert(1, "internal_id", [f"dom_{k + 1:04d}" for k in range(len(dom))])
    dom.insert(2, "reversed_id", [f"rev_{k + 1:04d}" for k in range(len(dom))])
    dom.insert(3, "remainder_id", [f"rem_{k + 1:04d}" for k in range(len(dom))])
    letters = Counter("".join(dom["domain_seq"]))
    info = {"checks": dict(checks), "n_table_rows": len(t), "n_ok": len(dom), "n_excluded": len(excluded),
            "domain_residue_letters_nonstandard": {a: c for a, c in letters.items() if a not in "ACDEFGHIKLMNPQRSTVWY"},
            "cds_translation_check": dict(Counter(dom["cds_translation_check"])),
            "domain_len_aa": describe(dom["domain_len_aa"]), "remainder_len_aa": describe(dom["remainder_len_aa"]),
            "n_discontinuous": int((dom["n_segments"] > 1).sum()),
            "n_gap_residues_total": int(dom["n_gap_residues"].sum())}
    if mism_rec:     # 2026-11-16 prep (key absent when no domain has one, as before)
        info["structure_mismatches_step18"] = mism_rec
    return dom, excluded, info


def parse_structure_mismatches(text: str) -> list[tuple[int, str, str]]:
    """2026-11-16 prep: step 18's column structure_mismatches ('position:structure=X:protein=Y', ';'-separated) ->
    [(position, structure residue, protein residue)]; '' -> []."""
    out = []
    for part in [x for x in str(text or "").split(";") if x.strip()]:
        m = re.fullmatch(r"(\d+):structure=([A-Z*]):protein=([A-Z*])", part.strip())
        if not m:
            raise SystemExit(f"step-18 structure_mismatches entry not understood: {part!r}")
        out.append((int(m.group(1)), m.group(2), m.group(3)))
    return out


# 2026-11-30: verify_archived_inputs (sha256 gates of the archived OLD hit set against the frozen 2026-11-15
# manifest) removed with the profile database archived_old.


def figure_order(dom: pd.DataFrame) -> tuple[list[str], dict]:
    """Step 19's order: clusters with >= 2 ok members by cluster id, then singletons; members in CSV order. Checked
    against the header of step 19's matrix (the order of its Fig 1) and the order of its pairs table."""
    size = dom["cluster_id"].map(dom["cluster_id"].value_counts())
    tmp = dom.assign(multi=size >= 2)
    tmp = tmp.sort_values(["multi", "cluster_id", "csv_pos"], ascending=[False, True, True], kind="mergesort")
    order = tmp["domain_id"].tolist()
    with open(IN_ORDER19, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    assert header[0] == "domain_id" and header[1:] == order, "domain order differs from step 19's matrices / Fig 1"
    return order, {"order_source": IN_ORDER19.relative_to(ROOT).as_posix(),
                   "recomputed_order_equals_step19_matrix_header": True}


# 2026-11-30: load_hitset (profile database archived_old: the archived OLD hit set minus the lab-supplement-only
# hits) removed.


# --------------------------------------------------------------------------- #
# 2026-11-16 prep (USER decision): profile database new_hitset = data/interim/hits_full.fasta minus the set step 07
# removes from every tree. Gates: the function refuses (SystemExit, listing every failed check) before anything is
# written unless the new hit set is complete, consistent, new (not the archived one) and the step-17 list belongs to it.
# --------------------------------------------------------------------------- #
def _rel(p) -> str:
    p = Path(p)
    p = p if p.is_absolute() else ROOT / p
    return p.resolve().relative_to(ROOT.resolve()).as_posix()


def _manifest_files(man: Path) -> tuple[dict, dict, dict]:
    """(inputs {path: sha256}, outputs {path: sha256}, record) of a step manifest; paths posix, relative to ROOT."""
    rec = json.loads(man.read_text(encoding="utf-8"))
    norm = lambda q: q.replace("\\", "/")  # noqa: E731
    return ({norm(d["path"]): d.get("sha256") for d in rec.get("inputs", [])},
            {norm(d["path"]): d.get("sha256") for d in rec.get("outputs", [])}, rec)


def load_hitset_new(cfg: dict, accept_sha: str | None = None) -> tuple[list, dict, list]:
    """Profile database new_hitset: (kept [(acc, seq)], info, manifest inputs). See the module docstring.
    ``accept_sha`` (--accept-hitset): the sha256 of data/interim/hits_full.fasta that the user declared final; required,
    because a provisional hit set is internally consistent (all data checks pass) and only the user knows it is final."""
    problems: list[str] = []

    def refuse():
        raise SystemExit("profile database new_hitset REFUSED (nothing was written; the new hit set is absent, "
                         "inconsistent or not final; --profile-db archived_old reproduces the 2026-11-15 run):\n  - "
                         + "\n  - ".join(problems))

    stages = {st.get("name"): st for st in cfg["funnel"]["stages"]}
    for name in TREE_STAGES_REQUIRED:
        st = stages.get(name)
        if not st or not st.get("enabled") or not st.get("all_trees") or st.get("test") != "not_in_set":
            problems.append(f"config funnel stage {name} missing, disabled or not an all-trees not_in_set stage")
    if problems:
        refuse()
    tree_stages = [st for st in cfg["funnel"]["stages"] if st.get("enabled") and st.get("all_trees")
                   and st.get("test") == "not_in_set"]
    annot = {st["name"] for st in lc.annotation_excluded_stages(cfg)}       # handled by all_trees_excluded
    other_stages = [st for st in tree_stages if st["name"] not in annot]
    qc_stage = stages["exclude_incomplete_sequences"]
    if qc_stage["name"] not in annot or not qc_stage.get("qc_file"):
        problems.append("stage exclude_incomplete_sequences is not an annotation stage with a qc_file in config")
        refuse()
    qc_path = sq.table_path(qc_stage)

    # 1. the three hit-set files exist
    for p in (NEW_HITS_TSV, NEW_HITS_FASTA, qc_path):
        if not p.exists():
            problems.append(f"{_rel(p)} not found")
    if problems:
        refuse()
    sha_tsv, sha_fa, sha_qc = sha256_file(NEW_HITS_TSV), sha256_file(NEW_HITS_FASTA), sha256_file(qc_path)

    # 2. hits.tsv and hits_full.fasta agree: every hit ID has exactly one sequence, every sequence a hit row
    hits = pd.read_csv(NEW_HITS_TSV, sep="\t", dtype=str, keep_default_na=False)
    if "protein_acc" not in hits.columns or hits.empty:
        problems.append(f"{_rel(NEW_HITS_TSV)} has no protein_acc column or no rows")
        refuse()
    dup = sorted(set(hits.loc[hits["protein_acc"].duplicated(), "protein_acc"]))
    if dup:
        problems.append(f"{_rel(NEW_HITS_TSV)}: {len(dup)} duplicated protein_acc (e.g. {dup[:5]})")
    recs = [(r.id, str(r.seq).upper()) for r in SeqIO.parse(str(NEW_HITS_FASTA), "fasta")]
    ids = [a for a, _ in recs]
    dup_f = sorted({a for a, c in Counter(ids).items() if c > 1})
    if dup_f:
        problems.append(f"{_rel(NEW_HITS_FASTA)}: {len(dup_f)} duplicated IDs (e.g. {dup_f[:5]})")
    no_seq = sorted(set(hits["protein_acc"]) - set(ids))
    no_row = sorted(set(ids) - set(hits["protein_acc"]))
    if no_seq:
        problems.append(f"{len(no_seq)} of {len(set(hits['protein_acc']))} hit IDs of {_rel(NEW_HITS_TSV)} have no "
                        f"sequence in {_rel(NEW_HITS_FASTA)} (e.g. {no_seq[:5]})")
    if no_row:
        problems.append(f"{len(no_row)} sequences of {_rel(NEW_HITS_FASTA)} have no row in {_rel(NEW_HITS_TSV)} "
                        f"(e.g. {no_row[:5]})")
    empty = sorted(a for a, s in recs if not s)
    if empty:
        problems.append(f"{len(empty)} empty sequences in {_rel(NEW_HITS_FASTA)} (e.g. {empty[:5]})")

    # 3. the NEW hit set, not the archived old one
    # 2026-11-30: only when the archive is present (it is read-only and may be deleted on the user's word)
    arch_sha = {}
    if ARCHIVE_FILES_TSV.exists():
        arch = pd.read_csv(ARCHIVE_FILES_TSV, sep="\t", dtype=str, keep_default_na=False)
        arch_sha = dict(zip(arch["file"], arch["sha256"]))
    old_fa = {arch_sha.get("hits_full.fasta"), sha256_file(IN_HITS_FASTA) if IN_HITS_FASTA.exists() else None}
    old_tsv = {arch_sha.get("hits.tsv"), sha256_file(IN_HITS_TSV) if IN_HITS_TSV.exists() else None}
    old_fa.discard(None)
    old_tsv.discard(None)
    if sha_fa in old_fa:
        problems.append(f"{_rel(NEW_HITS_FASTA)} (sha256 {sha_fa}) is the archived OLD hit set "
                        f"({_rel(IN_HITS_FASTA)})")
    if sha_tsv in old_tsv:
        problems.append(f"{_rel(NEW_HITS_TSV)} (sha256 {sha_tsv}) is the archived OLD hits table")

    # 4. provenance: the step manifests that wrote these files (current sha256), with the manifests' own sha256
    targets = {_rel(NEW_HITS_TSV): sha_tsv, _rel(NEW_HITS_FASTA): sha_fa, _rel(qc_path): sha_qc}
    producers: dict[str, list] = {t: [] for t in targets}
    for man in sorted((RESULTS / "manifests").glob("*.json")):
        try:
            ins, outs, rec = _manifest_files(man)
        except (json.JSONDecodeError, KeyError, TypeError):
            continue
        for t, sha in targets.items():
            if t in outs:
                producers[t].append({"manifest": _rel(man), "manifest_sha256": sha256_file(man),
                                     "run_utc": rec.get("run_utc"), "records_current_file": outs[t] == sha,
                                     "records_current_hits_tsv_as_input": ins.get(_rel(NEW_HITS_TSV)) == sha_tsv})
    for t in targets:
        if not any(p["records_current_file"] for p in producers[t]):
            problems.append(f"no step manifest in results/manifests/ records the current {t} (sha256 {targets[t]}) "
                            f"as an output (provenance unknown, or the file changed after its step): "
                            f"{[p['manifest'] for p in producers[t]] or 'none lists it'}")
    if not STEP04_MANIFEST.exists():
        problems.append(f"{_rel(STEP04_MANIFEST)} not found (it records which hits.tsv hits_full.fasta was made from)")
    else:
        ins4, outs4, _ = _manifest_files(STEP04_MANIFEST)
        if outs4.get(_rel(NEW_HITS_FASTA)) != sha_fa or ins4.get(_rel(NEW_HITS_TSV)) != sha_tsv:
            problems.append(f"{_rel(STEP04_MANIFEST)} does not record the current {_rel(NEW_HITS_FASTA)} as made from "
                            f"the current {_rel(NEW_HITS_TSV)} (recorded output {outs4.get(_rel(NEW_HITS_FASTA))}, "
                            f"input {ins4.get(_rel(NEW_HITS_TSV))}; current {sha_fa}, {sha_tsv})")
    search = {}
    for t in (_rel(NEW_HITS_TSV),):
        for p in producers[t]:
            if p["records_current_file"]:
                prm = json.loads((ROOT / p["manifest"]).read_text(encoding="utf-8")).get("params", {})
                search[p["manifest"]] = {k: prm.get(k) for k in ("seed_alignment", "seed", "master", "db",
                                                                   "iterations", "evalue", "inclusion_ethresh",
                                                                   "blast+") if k in prm}
    step23 = None
    if STEP23_MANIFEST.exists():
        ins23, outs23, rec23 = _manifest_files(STEP23_MANIFEST)
        step23 = {"manifest": _rel(STEP23_MANIFEST), "manifest_sha256": sha256_file(STEP23_MANIFEST),
                  "run_utc": rec23.get("run_utc"),
                  "lists_current_hits_tsv": any(v == sha_tsv for v in {**ins23, **outs23}.values()),
                  "lists_current_hits_full_fasta": any(v == sha_fa for v in {**ins23, **outs23}.values())}

    # 5. the step-04a QC table belongs to exactly these files (explicit), then all_trees_excluded with its own checks
    qc_man_path, qc_man = sq.find_manifest(qc_path)
    if qc_man_path is None:
        problems.append(f"no step-04a manifest lists {_rel(qc_path)}")
    else:
        prm = qc_man.get("params", {})
        if prm.get("hits_sha256") != sha_tsv or prm.get("fasta_sha256") != sha_fa:
            problems.append(f"{_rel(qc_path)} was computed from other files ({_rel(qc_man_path)}: hits "
                            f"{str(prm.get('hits_sha256'))[:12]}, fasta {str(prm.get('fasta_sha256'))[:12]}; current "
                            f"{sha_tsv[:12]}, {sha_fa[:12]})")
    annot_excl = None
    try:     # read-only; run even after a failed check above, so that its own verdict is reported too
        annot_excl = all_trees_excluded(hits, cfg)
    except SystemExit as err:
        problems.append(f"lib.common.all_trees_excluded refused: {err}")

    # 6. the other all-trees stages (exclude_multi_copy_helix: step-17 list, guarded by the step-17 manifest;
    #    exclude_curated_artefacts: config/curated_exclusions.tsv), read as step 07 does (funnel_stage_excluded)
    stage_sets, step_lists = {}, {}
    for st in other_stages:
        n_before = len(problems)
        col = st.get("column", "protein_acc")
        if col not in hits.columns:
            problems.append(f"stage {st['name']}: column {col} not in {_rel(NEW_HITS_TSV)}")
            continue
        if st.get("excluded_file"):
            lst = ROOT / st["excluded_file"]
            if st.get("excluded_file_manifest"):       # a list written by a pipeline step (step 07's check_step_list)
                man = ROOT / st["excluded_file_manifest"]
                if not man.exists():
                    problems.append(f"stage {st['name']}: {_rel(man)} not found (the step that writes "
                                    f"{_rel(lst)} has not been run on the current hit set)")
                    continue
                ins_s, outs_s, rec_s = _manifest_files(man)
                rec_hits = ins_s.get(_rel(NEW_HITS_TSV))
                if rec_hits != sha_tsv:
                    problems.append(f"stage {st['name']}: {_rel(man)} records {_rel(NEW_HITS_TSV)} sha256 {rec_hits}, "
                                    f"current {sha_tsv} (made from another hit set: re-run that step)")
                if not lst.exists():
                    problems.append(f"stage {st['name']}: {_rel(lst)} not found")
                    continue
                if outs_s.get(_rel(lst)) != sha256_file(lst):
                    problems.append(f"stage {st['name']}: {_rel(lst)} differs from the file recorded in {_rel(man)}")
                step_lists[st["name"]] = {"list": _rel(lst), "list_sha256": sha256_file(lst), "manifest": _rel(man),
                                          "manifest_sha256": sha256_file(man), "manifest_run_utc": rec_s.get("run_utc"),
                                          "manifest_hits_tsv_sha256": rec_hits}
            elif not lst.exists():
                problems.append(f"stage {st['name']}: {_rel(lst)} not found")
                continue
        if len(problems) > n_before:     # this stage's own gate failed
            continue
        vals = set(funnel_stage_excluded(st))
        hit_ids = {r_["protein_acc"] for r_ in hits.to_dict("records") if str(r_.get(col, "")).strip() in vals}
        stage_sets[st["name"]] = {"listed": sorted(vals), "ids": sorted(hit_ids),
                                  "file": st.get("excluded_file", ""), "column": col}
    # 6b. the user's confirmation that this hit set is the final one (all checks above also pass on a provisional one)
    if (accept_sha or "").strip().lower() != sha_fa:
        problems.append(f"--accept-hitset {accept_sha or '(not given)'} != sha256 of the current {_rel(NEW_HITS_FASTA)} "
                        f"{sha_fa} ({len(recs):,} sequences, step-04 run "
                        f"{json.loads(STEP04_MANIFEST.read_text(encoding='utf-8')).get('run_utc') if STEP04_MANIFEST.exists() else '?'}): "
                        "pass that sha256 once the user has declared this hit set final")
    if problems:
        refuse()

    # 7. the profile database
    sets = {"all_trees_excluded (stages " + ", ".join(sorted(annot)) + ")": set(annot_excl)}
    sets.update({f"{k} ({v['file'] or 'config list'}, column {v['column']})": set(v["ids"])
                 for k, v in stage_sets.items()})
    excl = set().union(*sets.values())
    kept = [(a, s) for a, s in recs if a not in excl]
    assert len(kept) == len(recs) - len(excl & set(ids))
    if not kept:
        problems.append("no sequence left after the exclusions")
        refuse()
    letters = Counter("".join(s for _, s in kept))
    bad = {a: c for a, c in letters.items() if not a.isalpha()}
    if bad:
        problems.append(f"non-letter characters in the hit set: {bad}")
        refuse()
    info = {"profile_db": "new_hitset", "n_hits_tsv": int(len(hits)), "n_hits_fasta": len(recs),
            "source_fasta": _rel(NEW_HITS_FASTA), "source_fasta_sha256": sha_fa,
            "source_hits_tsv": _rel(NEW_HITS_TSV), "source_hits_tsv_sha256": sha_tsv,
            "sequence_qc_table": _rel(qc_path), "sequence_qc_table_sha256": sha_qc,
            "sequence_qc_manifest": _rel(qc_man_path), "sequence_qc_manifest_sha256": sha256_file(qc_man_path),
            "archived_old_fasta_sha256": sorted(x for x in old_fa if x), "differs_from_archived_old": True,
            "accepted_as_final_by_cli_sha256": sha_fa,
            "provenance": {"producers": producers, "search_params": search, "step23_manifest": step23,
                           "step17_and_other_lists": step_lists},
            "exclusion_rule": "the set step 07 removes from every tree: lib.common.all_trees_excluded(hits, cfg) "
                              f"(stages {sorted(annot)}) plus the protein_acc of the other enabled all-trees "
                              f"not_in_set stages {[st['name'] for st in other_stages]} (lists read with "
                              "lib.common.funnel_stage_excluded, '#' comment lines skipped, as step 07; the step-17 "
                              "list only if the step-17 manifest records the current hits.tsv sha256) (USER decision "
                              "2026-11-16)",
            "exclusion_sets": {k: {"n": len(v), "ids": sorted(v)} for k, v in sets.items()},
            "exclusion_lists_listed": {k: {"n_listed": len(v["listed"]), "n_in_hits": len(v["ids"]),
                                           "listed_not_in_hits": sorted(set(v["listed"]) - set(v["ids"]))}
                                       for k, v in stage_sets.items()},
            "n_excluded": len(excl), "excluded": sorted(excl),
            "n_profile_db": len(kept), "residues_profile_db": sum(len(s) for _, s in kept),
            "nonstandard_letters": {a: c for a, c in letters.items() if a not in "ACDEFGHIKLMNPQRSTVWY"},
            "legend_source": f"the project's PSI-BLAST hit set without the {len(excl):,} proteins removed from every "
                             "tree"}
    inputs = [NEW_HITS_FASTA, NEW_HITS_TSV, qc_path, qc_man_path, STEP04_MANIFEST]
    inputs += [ROOT / p["manifest"] for t in producers for p in producers[t]
               if p["records_current_file"] and ROOT / p["manifest"] not in inputs]
    inputs += [ROOT / v[k] for v in step_lists.values() for k in ("list", "manifest")]
    inputs += [ROOT / st["excluded_file"] for st in other_stages
               if st.get("excluded_file") and not st.get("excluded_file_manifest")]
    if STEP23_MANIFEST.exists():
        inputs.append(STEP23_MANIFEST)
    return kept, info, list(dict.fromkeys(inputs))


# =========================================================================== #
# BLAST helpers
# =========================================================================== #
def make_db(fasta: Path, name: str) -> dict:
    BLASTDB.mkdir(parents=True, exist_ok=True)
    for old in BLASTDB.glob(f"{name}.*"):
        old.unlink()
    run_tool("makeblastdb", ["-in", fasta, "-dbtype", "prot", "-parse_seqids", "-out", name, "-title", name],
             step=STEP, cwd=BLASTDB)
    info = run_tool("blastdbcmd", ["-db", name, "-info"], step=STEP, cwd=BLASTDB).stdout
    m = re.search(r"([\d,]+) sequences; ([\d,]+) total residues", info)
    return {"name": name, "fasta": str(fasta.relative_to(ROOT)), "n_sequences": int(m.group(1).replace(",", "")),
            "residues": int(m.group(2).replace(",", ""))}


def parse_build(path: Path) -> dict:
    """outfmt-7 psiblast output -> per-iteration reported/included subjects, convergence."""
    it, converged, rows, iters = 0, False, [], []
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            if "CONVERGED" in ln.upper():          # 'Search has CONVERGED!' (no leading '#')
                converged = True
                continue
            if ln.startswith("#"):
                m = re.match(r"# Iteration: (\d+)", ln)
                if m:
                    it = int(m.group(1))
                    iters.append(it)
                continue
            if ln.strip():
                p = ln.rstrip("\n").split("\t")
                rows.append((it, p[1], float(p[2])))
    assert iters == list(range(1, len(iters) + 1)), (path, iters)
    best: dict[int, dict[str, float]] = defaultdict(dict)
    for i, s, e in rows:
        best[i][s] = min(e, best[i].get(s, math.inf))
    per_it = []
    for i in iters:
        b = best.get(i, {})
        per_it.append({"iteration": i, "n_reported": len(b), "n_included": sum(1 for e in b.values() if e <= PB_INCLUSION),
                       "included": sorted(s for s, e in b.items() if e <= PB_INCLUSION)})
    return {"iterations_run": len(iters), "converged": converged, "per_iteration": per_it}


def parse_ascii_pssm(path: Path, query: str) -> dict:
    raw = path.read_bytes()
    assert b"\x00" not in raw, f"{path}: NUL bytes (overwritten file)"
    pos, info, wts, res = [], [], [], []
    for ln in raw.decode("ascii").splitlines():
        tok = ln.split()
        if len(tok) == 44 and tok[0].isdigit():
            pos.append(int(tok[0]))
            res.append(tok[1])
            info.append(float(tok[42]))
            wts.append(float(tok[43]))
    assert pos == list(range(1, len(query) + 1)), (path, len(pos), len(query))
    assert "".join(res) == query, (path, "ascii PSSM residues != query")
    return {"pssm_positions": len(pos), "pssm_mean_information": float(np.mean(info)),
            "pssm_mean_relative_weight": float(np.mean(wts))}


def build_profile(job: dict) -> dict:
    """One psiblast profile-building run (job: qid, query, fasta, outdir, dbsize, n_db, reuse, cache_key,
    cache_components)."""
    qid, outdir = job["qid"], job["outdir"]
    out_tsv = outdir / f"{qid}.tsv"
    cached = pssm_cache_restore(job)     # 2026-11-15 rerun: PSSM cache
    if cached is not None:
        return cached
    if not (job["reuse"] and out_tsv.exists()):
        for old in outdir.glob(f"{qid}.*"):
            old.unlink()                               # BLAST+ on Windows does not truncate existing output files
        run_tool("psiblast", ["-query", job["fasta"], "-db", "hitset", "-num_iterations", PB_ITERATIONS,
                              "-inclusion_ethresh", PB_INCLUSION, "-evalue", PB_EVALUE,
                              "-comp_based_stats", COMP_BASED_STATS, "-seg", SEG, "-dbsize", job["dbsize"],
                              "-max_target_seqs", job["n_db"] + MAX_TARGETS_EXTRA, "-num_threads", BLAST_THREADS,
                              "-save_each_pssm", "-save_pssm_after_last_round",
                              "-out_pssm", outdir / f"{qid}.pssm", "-out_ascii_pssm", outdir / f"{qid}.pssm.txt",
                              "-outfmt", "7 " + BUILD_FIELDS, "-out", out_tsv], step=STEP, cwd=BLASTDB)
    res = {"qid": qid, **parse_build(out_tsv)}
    nums = sorted(int(p.name.rsplit(".", 1)[1]) for p in outdir.glob(f"{qid}.pssm.[0-9]*"))
    if nums:
        n = nums[-1]
        assert (outdir / f"{qid}.pssm.txt.{n}").exists(), (qid, n)
        res.update(pssm=outdir / f"{qid}.pssm.{n}", pssm_txt=outdir / f"{qid}.pssm.txt.{n}", pssm_round=n,
                   pssm_source="search")
    else:
        # no sequence included -> query-only PSSM: the query as its own subject, one round, PSSM after the round
        q = f"{qid}.qonly"
        if not (job["reuse"] and (outdir / f"{q}.pssm.1").exists()):
            for old in outdir.glob(f"{q}.*"):
                old.unlink()
            run_tool("psiblast", ["-query", job["fasta"], "-subject", job["fasta"], "-num_iterations", 1,
                                  "-inclusion_ethresh", PB_INCLUSION, "-evalue", PB_EVALUE,
                                  "-comp_based_stats", COMP_BASED_STATS, "-seg", SEG, "-dbsize", job["dbsize"],
                                  "-save_each_pssm", "-save_pssm_after_last_round",
                                  "-out_pssm", outdir / f"{q}.pssm", "-out_ascii_pssm", outdir / f"{q}.pssm.txt",
                                  "-outfmt", "6", "-out", outdir / f"{q}.tsv"], step=STEP, cwd=BLASTDB)
        assert (outdir / f"{q}.pssm.1").exists() and (outdir / f"{q}.pssm.txt.1").exists(), qid
        res.update(pssm=outdir / f"{q}.pssm.1", pssm_txt=outdir / f"{q}.pssm.txt.1", pssm_round=0,
                   pssm_source="query_only")
    res.update(parse_ascii_pssm(res["pssm_txt"], job["query"]))
    res["pssm_cache_store"] = pssm_cache_store(job, res, out_tsv)     # 2026-11-15 rerun: PSSM cache
    res["pssm_cache"] = "miss"
    return res


# --------------------------------------------------------------------------- #
# 2026-11-15 rerun: PSSM cache. Key = sha256 over the query sequence, the profile-database FASTA sha256 and the
# PSI-BLAST version and parameters (pssm_cache_components). An entry holds the outfmt-7 build output (per-iteration
# inclusions), the final PSSM (ASN.1 checkpoint and ASCII) and meta.json. The only query-ID-dependent bytes are the
# query title in the checkpoint and the query column of the build output; on restore they are rewritten to the
# current internal ID (dom_NNNN / rev_NNNN shift when domains are added).
# --------------------------------------------------------------------------- #
def pssm_cache_components(query: str, db_fasta_sha256: str, dbsize: int, n_db: int, blast_version: dict) -> dict:
    return {"query_sha256": hashlib.sha256(query.encode("ascii")).hexdigest(),
            "profile_db_fasta_sha256": db_fasta_sha256,
            "psiblast_version": blast_version["psiblast"], "psiblast_build": blast_version["build"],
            "num_iterations": PB_ITERATIONS, "inclusion_ethresh": PB_INCLUSION, "evalue": PB_EVALUE,
            "comp_based_stats": COMP_BASED_STATS, "seg": SEG, "dbsize": dbsize,
            "max_target_seqs": n_db + MAX_TARGETS_EXTRA, "num_threads": BLAST_THREADS,
            "pssm_files": "-save_each_pssm -save_pssm_after_last_round; highest round kept",
            "query_only_fallback": "-subject <query> -num_iterations 1 when nothing is included"}


def pssm_cache_key(components: dict) -> str:
    return hashlib.sha256(json.dumps(components, sort_keys=True).encode("utf-8")).hexdigest()


def _retitle_build_tsv(data: bytes, old: str, new: str) -> bytes:
    """outfmt-7 build output: '# Query: <id>' lines and the qseqid column rewritten from old to new."""
    if old == new:
        return data
    o, n_, out = old.encode(), new.encode(), []
    for ln in data.split(b"\n"):
        if ln.startswith(b"# Query: " + o) and ln[len(b"# Query: ") + len(o):].strip() == b"":
            ln = b"# Query: " + n_ + ln[len(b"# Query: ") + len(o):]
        elif not ln.startswith(b"#") and ln.split(b"\t", 1)[0] == o:
            ln = n_ + ln[len(o):]
        out.append(ln)
    res = b"\n".join(out)
    assert o not in res, ("query id left in the cached build output", old)
    return res


def _retitle_pssm(data: bytes, old: str, new: str) -> bytes:
    """ASN.1 checkpoint: the query title (the only place of the query ID; the local id is 'Query_1')."""
    if old == new:
        return data
    a, b = f'title "{old}"'.encode(), f'title "{new}"'.encode()
    assert data.count(a) == 1, ("query title not found once in a cached PSSM", old)
    return data.replace(a, b)


def pssm_cache_store(job: dict, res: dict, out_tsv: Path) -> str:
    """Store a freshly built profile; returns 'stored', 'exists' (an identical-query job stored it), 'skipped' (dev
    reuse) or 'failed' (logged; the profile is simply rebuilt next time)."""
    if job["reuse"]:          # development reuse of existing outputs: not cached
        return "skipped"
    entry = PSSM_CACHE / job["cache_key"]
    if (entry / "meta.json").exists():     # stored meanwhile by a job with an identical query (same key)
        return "exists"
    tmp = PSSM_CACHE / f".tmp_{job['cache_key']}_{job['qid']}"
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    files = {"build.tsv": out_tsv, "final.pssm": res["pssm"], "final.pssm.txt": res["pssm_txt"]}
    for name, src in files.items():
        shutil.copyfile(src, tmp / name)
    meta = {"key": job["cache_key"], "key_components": job["cache_components"], "qid": job["qid"],
            "query": job["query"], "pssm_source": res["pssm_source"], "pssm_round": res["pssm_round"],
            "files_sha256": {name: sha256_file(tmp / name) for name in files}, "created_utc": utcnow()}
    (tmp / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    # 2026-11-15 rerun (fix after the first rerun lost 5 of 704 entries silently): on Windows the rename of a folder
    # with just-written files can fail transiently (file briefly locked, e.g. by a scanner); retry, and log a failure
    for attempt in range(8):
        try:
            tmp.rename(entry)
            return "stored"
        except OSError:
            if (entry / "meta.json").exists():     # an identical-key job stored the same entry first
                shutil.rmtree(tmp, ignore_errors=True)
                return "exists"
            time.sleep(0.5 * (attempt + 1))
    shutil.rmtree(tmp, ignore_errors=True)
    if log is not None:
        log.warning("PSSM cache: entry %s for %s could not be stored (rename kept failing); it is rebuilt next run",
                    job["cache_key"][:16], job["qid"])
    return "failed"


def pssm_cache_restore(job: dict) -> dict | None:
    entry = PSSM_CACHE / job["cache_key"]
    if not (entry / "meta.json").exists():
        return None
    meta = json.loads((entry / "meta.json").read_text(encoding="utf-8"))
    if meta["key_components"] != job["cache_components"] or meta["query"] != job["query"]:
        raise SystemExit(f"PSSM cache entry {entry.name}: key components or query differ from this job")
    for name, digest in meta["files_sha256"].items():
        if sha256_file(entry / name) != digest:
            raise SystemExit(f"PSSM cache entry {entry.name}: {name} differs from its recorded sha256")
    qid, outdir, old = job["qid"], job["outdir"], meta["qid"]
    for f in outdir.glob(f"{qid}.*"):
        f.unlink()
    out_tsv = outdir / f"{qid}.tsv"
    out_tsv.write_bytes(_retitle_build_tsv((entry / "build.tsv").read_bytes(), old, qid))
    stem = f"{qid}.pssm" if meta["pssm_source"] == "search" else f"{qid}.qonly.pssm"
    rnd = meta["pssm_round"] if meta["pssm_source"] == "search" else 1
    pssm, pssm_txt = outdir / f"{stem}.{rnd}", outdir / f"{stem}.txt.{rnd}"
    pssm.write_bytes(_retitle_pssm((entry / "final.pssm").read_bytes(), old, qid))
    shutil.copyfile(entry / "final.pssm.txt", pssm_txt)
    res = {"qid": qid, **parse_build(out_tsv), "pssm": pssm, "pssm_txt": pssm_txt, "pssm_round": meta["pssm_round"],
           "pssm_source": meta["pssm_source"]}
    res.update(parse_ascii_pssm(pssm_txt, job["query"]))
    res["pssm_cache"] = "hit"
    return res


def search_pssm(job: dict) -> Path:
    """psiblast -in_pssm <pssm> against a small database, one round (job: pssm, db, out, dbsize, reuse)."""
    out = job["out"]
    if not (job["reuse"] and out.exists()):
        out.unlink(missing_ok=True)
        run_tool("psiblast", ["-in_pssm", job["pssm"], "-db", job["db"], "-num_iterations", 1,
                              "-comp_based_stats", COMP_BASED_STATS, "-seg", SEG, "-dbsize", job["dbsize"],
                              "-evalue", REPORT_EVALUE, "-max_target_seqs", job["n_db"] + MAX_TARGETS_EXTRA,
                              "-num_threads", BLAST_THREADS, "-outfmt", "6 " + SEARCH_FIELDS, "-out", out],
                 step=STEP, cwd=BLASTDB)
    return out


def run_blastp(query: Path, db: str, out: Path, dbsize: int, n_db: int, reuse: bool) -> Path:
    if not (reuse and out.exists()):
        out.unlink(missing_ok=True)
        run_tool("blastp", ["-query", query, "-db", db, "-comp_based_stats", COMP_BASED_STATS, "-seg", SEG,
                            "-dbsize", dbsize, "-evalue", REPORT_EVALUE, "-max_target_seqs", n_db + MAX_TARGETS_EXTRA,
                            "-num_threads", BLAST_THREADS, "-outfmt", "6 " + SEARCH_FIELDS, "-out", out],
                 step=STEP, cwd=BLASTDB)
    return out


def read_hits(path: Path, qid: str | None = None) -> pd.DataFrame:
    cols = SEARCH_FIELDS.split()
    if path.stat().st_size == 0:
        return pd.DataFrame({c: pd.Series(dtype=float if c not in ("qseqid", "sseqid") else object) for c in cols})
    df = pd.read_csv(path, sep="\t", header=None, names=cols, dtype={"qseqid": str, "sseqid": str})
    if qid is not None:
        assert set(df["qseqid"]) <= {qid}, (path, set(df["qseqid"]))
    return df


def best_hits(df: pd.DataFrame) -> pd.DataFrame:
    """Best HSP per ordered (query, subject): lowest E, then highest bit score (then positions, for determinism)."""
    if df.empty:
        return df.assign(n_hsps=pd.Series(dtype=int), qcov=pd.Series(dtype=float), scov=pd.Series(dtype=float))
    df = df.sort_values(["qseqid", "sseqid", "evalue", "bitscore", "qstart", "sstart"],
                        ascending=[True, True, True, False, True, True], kind="mergesort")
    n = df.groupby(["qseqid", "sseqid"], sort=False).size()
    b = df.drop_duplicates(["qseqid", "sseqid"]).copy()
    b["n_hsps"] = [int(n[(q, s)]) for q, s in zip(b["qseqid"], b["sseqid"])]
    b["qcov"] = (b["qend"] - b["qstart"] + 1) / b["qlen"]
    b["scov"] = (b["send"] - b["sstart"] + 1) / b["slen"]
    return b.reset_index(drop=True)


def parallel(func, jobs, workers: int, label: str) -> list:
    t, out = time.time(), []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for k, r in enumerate(ex.map(func, jobs)):
            out.append(r)
            if (k + 1) % 100 == 0 or k + 1 == len(jobs):
                log.info("  %s: %d/%d (%.0f s)", label, k + 1, len(jobs), time.time() - t)
    return out


# =========================================================================== #
# Methods (homology detectors). Each returns best-hit tables keyed by search:
#   all_vs_all        real query (profile or sequence) vs all ok domains
#   vs_reversed       real query vs all reversed domains                (negative control)
#   reversed_vs_real  reversed query, treated identically, vs all ok domains (negative control)
# An HMM layer would add a function with the same return value.
# =========================================================================== #
def run_profile_method(ctx: dict) -> dict:
    dom, reuse, workers = ctx["dom"], ctx["reuse"], ctx["workers"]
    dbsize = ctx["dbsize"]
    sets = {"all_vs_all": ("real", "domains"), "vs_reversed": ("real", "reversed"),
            "drift": ("real", "remainders"), "reversed_vs_real": ("rev", "domains")}
    out = {}
    for key, (kind, db) in sets.items():
        d = WORK / f"inpssm_{key}"
        d.mkdir(parents=True, exist_ok=True)
        jobs = []
        for _, r in dom.iterrows():
            qid = r["internal_id"] if kind == "real" else r["reversed_id"]
            jobs.append({"pssm": ctx["pssm_paths"][kind][qid], "db": db, "out": d / f"{qid}.tsv", "dbsize": dbsize,
                         "n_db": ctx["db_info"][db]["n_sequences"], "reuse": reuse, "qid": qid})
        paths = parallel(search_pssm, jobs, workers, f"psiblast -in_pssm {key}")
        frames = [read_hits(p, j["qid"]) for p, j in zip(paths, jobs)]
        frames = [f for f in frames if not f.empty]
        raw = pd.concat(frames, ignore_index=True) if frames else read_hits(paths[0])
        out[key] = best_hits(raw)
        out[key + "_n_hsps"] = int(len(raw))
    return out


def run_blastp_method(ctx: dict) -> dict:
    reuse, dbsize = ctx["reuse"], ctx["dbsize"]
    d = WORK / "blastp"
    d.mkdir(parents=True, exist_ok=True)
    out = {}
    for key, (q, db) in {"all_vs_all": ("domains", "domains"), "vs_reversed": ("domains", "reversed"),
                         "reversed_vs_real": ("reversed", "domains")}.items():
        p = run_blastp(DB_FASTA[q], db, d / f"blastp_{key}.tsv", dbsize, ctx["db_info"][db]["n_sequences"], reuse)
        raw = read_hits(p)
        out[key] = best_hits(raw)
        out[key + "_n_hsps"] = int(len(raw))
    return out


# =========================================================================== #
# Figures
# =========================================================================== #
def pick_font():
    for fam in FONT_PREFERENCE:
        try:
            return fam, fm.findfont(fm.FontProperties(family=fam), fallback_to_default=False)
        except ValueError:
            log.warning("font %s not available", fam)
    raise RuntimeError(f"none of {FONT_PREFERENCE} available")


def mm_axes(fig, W, H, left, bottom, width, height):
    return fig.add_axes([left / W, bottom / H, width / W, height / H])


def style_axes(ax, grid_axis="y"):
    ax.set_facecolor("white")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(AXIS_PT)
        ax.spines[side].set_color(INK2)
    ax.tick_params(axis="both", which="major", direction="out", length=3.0, width=AXIS_PT, color=INK2,
                   labelsize=PT_TICK, labelcolor=INK, pad=2.5)
    ax.tick_params(axis="both", which="minor", direction="out", length=1.8, width=AXIS_PT, color=INK2)
    if grid_axis:
        ax.set_axisbelow(True)
        ax.grid(True, axis=grid_axis, color=GRID, linewidth=GRID_PT, zorder=0)


PCT = FuncFormatter(lambda v, _: f"{v:.0f}")


def read_pdf_facts(path):
    raw = path.read_bytes()
    mb = re.search(rb"/MediaBox\s*\[\s*0\s+0\s+([\d.]+)\s+([\d.]+)\s*\]", raw)
    return {"pdf_width_pt": float(mb.group(1)), "pdf_height_pt": float(mb.group(2)),
            "pdf_type3_fonts": len(re.findall(rb"/Type3\b", raw)),
            "pdf_truetype_fontfile2": len(re.findall(rb"/FontFile2\b", raw)),
            "pdf_basefonts": sorted({b.decode() for b in re.findall(rb"/BaseFont\s*/([A-Za-z0-9+_-]+)", raw)})}


def read_png_size(path):
    with open(path, "rb") as fh:
        head = fh.read(24)
    return struct.unpack(">II", head[16:24])


def save_figure(fig, base: str, w_mm: float, h_mm: float) -> dict:
    """2026-11-30: SVG (live text) + PNG (600 dpi) only, as lib.figure_kit.save_outputs (USER 2026-11-24: no PDF);
    checked with lib.figure_kit.svg_facts / png_facts. A PDF of an earlier run with the same name is removed."""
    out = {ext: OUT_FIG_DIR / f"{base}.{ext}" for ext in ("png", "svg")}
    stale = OUT_FIG_DIR / f"{base}.pdf"
    if stale.exists():
        stale.unlink()
    fig.savefig(out["svg"], format="svg", dpi=DPI, metadata={"Date": None, "Title": base})
    px_w, px_h = round(w_mm / 25.4 * DPI), round(h_mm / 25.4 * DPI)
    fig.set_size_inches((px_w + 0.01) / DPI, (px_h + 0.01) / DPI)
    fig.savefig(out["png"], format="png", dpi=DPI)
    plt.close(fig)
    svg, png = svg_facts(out["svg"]), png_facts(out["png"])
    svg_text = out["svg"].read_text(encoding="utf-8")
    W, H = w_mm / 25.4 * 72, h_mm / 25.4 * 72
    ver = {**svg, **png, "svg_text_elements": svg_text.count("<text"),
           "expected_page_size_pt": [round(W, 1), round(H, 1)], "expected_png_size_px": [px_w, px_h]}
    assert abs(svg["svg_width_pt"] - W) < 0.1 and abs(svg["svg_height_pt"] - H) < 0.1, ver
    assert png["png_width_px"] == px_w and png["png_height_px"] == px_h and png["png_dpi"] == DPI, ver
    assert ver["svg_text_elements"] > 0, ver
    return {"files": out, "verification": ver}


def fig_heatmap(S, blocks, label_blocks, singleton_span, W):
    """Fig A: -log10 best E of every pair (better direction), capped; step-19 Fig-1 order."""
    n = len(S)
    Sq, L, B, T = 150.0, 26.0, 20.0, 6.0
    H = B + Sq + T
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    ax = mm_axes(fig, W, H, L, B, Sq, Sq)
    thr = -math.log10(E_MAIN)
    cmap = LinearSegmentedColormap.from_list("seq_blue", SEQ_BLUE, N=256).with_extremes(
        under="white", over=SEQ_BLUE[-1], bad=MASK_GRAY)
    img = np.ma.array(S, mask=~np.isfinite(S))
    im = ax.imshow(img, cmap=cmap, norm=Normalize(vmin=thr, vmax=HEATMAP_CAP), interpolation="nearest",
                   aspect="equal", origin="upper", extent=(-0.5, n - 0.5, n - 0.5, -0.5))
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_linewidth(AXIS_PT)
        ax.spines[s].set_color(INK2)
    ax.set_xticks([])
    ax.set_yticks([])
    edges = sorted({p for (_, s, e) in blocks for p in (s, e) if 0 < p < n})
    for pos in edges:
        ax.axhline(pos - 0.5, color=INK2, linewidth=0.2, zorder=3)
        ax.axvline(pos - 0.5, color=INK2, linewidth=0.2, zorder=3)
    trx = blended_transform_factory(ax.transData, ax.transAxes)
    try_ = blended_transform_factory(ax.transAxes, ax.transData)
    line = dict(arrowstyle="-", color=INK2, lw=0.4, shrinkA=0, shrinkB=0)
    for k, (lab, s, e) in enumerate(label_blocks):
        c = (s + e - 1) / 2.0
        off = 3.0 if k % 2 == 0 else 13.0
        ax.annotate(lab, xy=(c, 0), xycoords=trx, xytext=(0, -off), textcoords="offset points", ha="center",
                    va="top", fontsize=PT_TICK, color=INK, annotation_clip=False, arrowprops=line)
        ax.annotate(lab, xy=(0, c), xycoords=try_, xytext=(-off, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=PT_TICK, color=INK, annotation_clip=False, arrowprops=line)
    s0, e0 = singleton_span
    if e0 > s0:
        c = (s0 + e0 - 1) / 2.0
        ax.annotate("singletons", xy=(c, 0), xycoords=trx, xytext=(0, -3.0), textcoords="offset points", ha="center",
                    va="top", fontsize=PT_TICK, color=INK, annotation_clip=False)
        ax.annotate("singletons", xy=(0, c), xycoords=try_, xytext=(-3.0, 0), textcoords="offset points", ha="right",
                    va="center", rotation=90, fontsize=PT_TICK, color=INK, annotation_clip=False)
    fig.text((L + Sq / 2) / W, 4.0 / H, "Domains ordered by structural cluster", ha="center", va="center",
             fontsize=PT_LABEL, color=INK)
    fig.text(6.0 / W, (B + Sq / 2) / H, "Domains ordered by structural cluster", ha="center", va="center",
             rotation=90, fontsize=PT_LABEL, color=INK)
    cx = L + Sq + 5.0
    cax = mm_axes(fig, W, H, cx, B + Sq - 90.0, 3.5, 90.0)
    cb = fig.colorbar(im, cax=cax, extend="max", extendfrac=0.04)
    cb.outline.set_linewidth(AXIS_PT)
    cb.outline.set_edgecolor(INK2)
    ticks = [thr, 5, 10, 15, 20, 25, HEATMAP_CAP]
    cb.set_ticks(ticks)
    cb.set_ticklabels([f"{v:.0f}" for v in ticks[:-1]] + [f"≥{HEATMAP_CAP:.0f}"])
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=PT_TICK, width=AXIS_PT, length=2.5, color=INK2, labelcolor=INK)
    cb.set_label("Profile E-value of the pair, −log10\n(better of the two directions)", fontsize=PT_LABEL, color=INK,
                 labelpad=4)
    for k, (fc, txt) in enumerate((("white", f"E > {E_MAIN:g}\nor no HSP"), (MASK_GRAY, "self"))):
        y0 = B + Sq - 112.0 - k * 12.0
        kax = mm_axes(fig, W, H, cx, y0, 3.5, 3.5)
        kax.add_patch(plt.Rectangle((0, 0), 1, 1, facecolor=fc, edgecolor=INK2, linewidth=AXIS_PT * 0.6))
        kax.set_xlim(0, 1)
        kax.set_ylim(0, 1)
        kax.axis("off")
        fig.text((cx + 5.0) / W, (y0 + 1.75) / H, txt, ha="left", va="center", fontsize=PT_NOTE, color=INK2,
                 linespacing=1.15)
    return fig, H


def fig_cluster_fractions(cdf, W):
    """Fig B: per cluster (>= 2 domains), % of within-cluster pairs homologous, profile vs blastp."""
    rows = cdf[cdf["n_members_ok"] >= 2].sort_values("cluster_id").reset_index(drop=True)
    n = len(rows)
    row_mm = 3.3
    L, R, Bm, Tm = 26.0, 50.0, 16.0, 14.0
    H = Bm + Tm + row_mm * (n + 0.6)
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    axw = W - L - R
    ax = mm_axes(fig, W, H, L, Bm, axw, H - Bm - Tm)
    style_axes(ax, "x")
    band_tr = blended_transform_factory(fig.transFigure, ax.transData)
    for k, r in rows.iterrows():
        if r["low_identity_cluster"]:
            ax.add_patch(plt.Rectangle(((L - 20.5) / W, k - 0.5), (axw + 20.5 + 34.0) / W, 1.0, transform=band_tr,
                                       facecolor=BAND, edgecolor="none", zorder=0, clip_on=False))
        p, b = 100 * r["frac_profile_any_e3"], 100 * r["frac_blastp_any_e3"]
        ax.plot([b, p], [k, k], color=PRIMARY, linewidth=0.8, zorder=2, solid_capstyle="butt", clip_on=False)
        ax.plot([b], [k], marker="o", markersize=6.6, linestyle="none", markerfacecolor="none",
                markeredgecolor=NEUTRAL_DARK, markeredgewidth=0.8, zorder=4, clip_on=False)
        ax.plot([p], [k], marker="o", markersize=3.8, linestyle="none", markerfacecolor=PRIMARY,
                markeredgecolor=PRIMARY_DARK, markeredgewidth=0.5, zorder=3, clip_on=False)
    ax.set_ylim(n - 0.4, -0.6)
    ax.set_yticks(np.arange(n))
    ax.set_yticklabels([f"{int(r.cluster_id)} (n = {int(r.n_members_ok)})" for r in rows.itertuples()],
                       fontsize=PT_TICK)
    ax.tick_params(axis="y", length=0, pad=3)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(-4, 104)
    ax.spines["bottom"].set_bounds(0, 100)
    ax.xaxis.set_major_locator(MultipleLocator(20))
    ax.xaxis.set_minor_locator(MultipleLocator(10))
    ax.xaxis.set_major_formatter(PCT)
    ax.set_xlabel(f"Within-cluster domain pairs called homologous (%; E ≤ {E_MAIN:g} in either direction)",
                  fontsize=PT_LABEL, color=INK, labelpad=3)
    fig.text(3.0 / W, (Bm + (H - Bm - Tm) / 2) / H, "Structural cluster (number of domains)", rotation=90,
             ha="center", va="center", fontsize=PT_LABEL, color=INK)
    # right-hand columns: step-19 median aa identity, connectivity (profile)
    x1, x2 = L + axw + 6.0, L + axw + 26.0
    ytop = H - Tm + 1.5
    fig.text(x1 / W, ytop / H, "Median aa\nidentity (%)", ha="center", va="bottom", fontsize=PT_NOTE, color=INK2,
             linespacing=1.1)
    fig.text(x2 / W, ytop / H, "Profile graph\ncomponents", ha="center", va="bottom", fontsize=PT_NOTE, color=INK2,
             linespacing=1.1)
    trans = blended_transform_factory(fig.transFigure, ax.transData)
    for k, r in rows.iterrows():
        ax.text(x1 / W, k, f"{100 * r['aa_median_step19']:.0f}", transform=trans, ha="center", va="center",
                fontsize=PT_NOTE, color=INK)
        ax.text(x2 / W, k, f"{int(r['n_components_profile_any_e3'])}", transform=trans, ha="center", va="center",
                fontsize=PT_NOTE, color=INK)
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=3.8, markerfacecolor=PRIMARY,
                      markeredgecolor=PRIMARY_DARK, markeredgewidth=0.5, label="PSI-BLAST profile"),
               Line2D([], [], marker="o", linestyle="none", markersize=6.6, markerfacecolor="none",
                      markeredgecolor=NEUTRAL_DARK, markeredgewidth=0.8, label="blastp (no profile)"),
               Patch(facecolor=BAND, edgecolor="none",
                     label=f"Median within-cluster aa identity < {LOW_IDENTITY_AA_MEDIAN:.0%} (step 19)")]
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(L / W, (H - 1.5) / H), ncol=3,
                     frameon=False, fontsize=PT_NOTE, handlelength=1.4, columnspacing=1.6, borderaxespad=0)
    for t in leg.get_texts():
        t.set_color(INK)
    return fig, H


def fig_identity_bins(bins_df, W):
    """Fig C: % of pairs homologous by step-19 aa-identity bin, within vs between, one panel per method."""
    H = 76.0
    L, R, Bm, Tm, gap = 20.0, 4.0, 20.0, 12.0, 10.0
    pw = (W - L - R - gap) / 2
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    nb = len(AA_BIN_LABELS)
    for p, (method, title) in enumerate((("profile", "PSI-BLAST profile"), ("blastp", "blastp (no profile)"))):
        ax = mm_axes(fig, W, H, L + p * (pw + gap), Bm, pw, H - Bm - Tm)
        style_axes(ax, "y")
        sub = bins_df[bins_df["method"] == method]
        trx = blended_transform_factory(ax.transData, ax.transAxes)
        for k, lab in enumerate(AA_BIN_LABELS):
            for side, rel, col in ((-1, "within", PRIMARY), (1, "between", NEUTRAL)):
                r = sub[(sub["aa_identity_bin"] == lab) & (sub["relation"] == rel)].iloc[0]
                x = k + side * 0.19
                if r["n_pairs"]:
                    v = 100 * r["fraction"]
                    ax.bar(x, v, width=0.34, color=col, linewidth=0, zorder=2)
                    txt = (f"{v:.0f}" if v == 0 or v >= 10 else f"{v:.2f}" if v < 0.1 else f"{v:.1f}")
                    ax.text(x, v + 1.5, txt, ha="center", va="bottom", fontsize=PT_NOTE - 1, color=INK2)
        for k, lab in enumerate(AA_BIN_LABELS):
            for row, rel in enumerate(("within", "between")):
                r = sub[(sub["aa_identity_bin"] == lab) & (sub["relation"] == rel)].iloc[0]
                ax.text(k, -0.14 - 0.08 * row, f"{int(r['n_pairs']):,}", transform=trx, ha="center", va="top",
                        fontsize=PT_NOTE - 1, color=INK2)
        if p == 0:
            for row, rel in enumerate(("within", "between")):
                ax.text(-0.02, -0.14 - 0.08 * row, f"n {rel}", transform=ax.transAxes, ha="right", va="top",
                        fontsize=PT_NOTE - 1, color=INK2)
        ax.set_xlim(-0.6, nb - 0.4)
        ax.set_ylim(0, 112)
        ax.set_yticks([0, 20, 40, 60, 80, 100])
        ax.yaxis.set_major_formatter(PCT)
        ax.spines["left"].set_bounds(0, 100)
        ax.set_xticks(range(nb))
        ax.set_xticklabels(AA_BIN_LABELS, fontsize=PT_TICK)
        ax.tick_params(axis="x", length=0)
        ax.set_title(title, fontsize=PT_LABEL, color=INK, pad=4)
        if p == 0:
            ax.set_ylabel(f"Pairs called homologous (%)", fontsize=PT_LABEL, color=INK, labelpad=4)
    fig.text((L + pw + gap / 2) / W, 3.5 / H, "Pairwise amino-acid identity (step 19)", ha="center", va="center",
             fontsize=PT_LABEL, color=INK)
    handles = [Patch(facecolor=PRIMARY, edgecolor="none", label="Within cluster"),
               Patch(facecolor=NEUTRAL, edgecolor="none", label="Between clusters")]
    leg = fig.legend(handles=handles, loc="upper right", bbox_to_anchor=((W - R) / W, (H - 1.0) / H), ncol=2,
                     frameon=False, fontsize=PT_NOTE, handlelength=1.2, columnspacing=1.5, borderaxespad=0)
    for t in leg.get_texts():
        t.set_color(INK)
    return fig, H


def fig_cluster_groups(groups, gdf, n_ok_cl, low_ids, W):
    """Fig D: one panel per group of >= 2 structural clusters joined by profile homology (main call); nodes =
    clusters (area ~ number of domains), edges = cluster pairs with >= 1 homologous member pair."""
    ncol = 5
    nrow = math.ceil(len(groups) / ncol)
    M, Tm, Bm, ph = 4.0, 16.0, 3.0, 40.0
    pw = (W - 2 * M) / ncol
    H = Tm + nrow * ph + Bm
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    edges = {(int(r.cluster_a), int(r.cluster_b)): r for r in gdf.itertuples()}

    def radius(nd):
        return min(0.27, 0.13 + 0.03 * math.sqrt(nd))

    for gi, g in enumerate(groups):
        row, col = divmod(gi, ncol)
        ax = mm_axes(fig, W, H, M + col * pw, H - Tm - (row + 1) * ph, pw, ph)
        ax.set_xlim(-1.0, 1.0)
        ax.set_ylim(-1.08, 1.05)
        ax.set_aspect("equal")
        ax.axis("off")
        cl_ = g["clusters"]
        k = len(cl_)
        if k == 2:
            pos = {cl_[0]: (-0.5, -0.12), cl_[1]: (0.5, -0.12)}
        else:
            pos = {c: (0.64 * math.cos(math.pi / 2 - 2 * math.pi * i / k),
                       -0.12 + 0.64 * math.sin(math.pi / 2 - 2 * math.pi * i / k)) for i, c in enumerate(cl_)}
        for a in cl_:
            for b in cl_:
                if a < b and (a, b) in edges and edges[(a, b)].n_hom_profile_any_e3 > 0:
                    e = edges[(a, b)]
                    if e.n_hom_blastp_any_e3 > 0:
                        sty = dict(color=INK2, linestyle="-")
                    elif e.n_hom_profile_any_e3_nodrift > 0:
                        sty = dict(color=PRIMARY, linestyle=(0, (3.0, 1.6)))
                    else:
                        sty = dict(color=NEUTRAL, linestyle=(0, (1.0, 1.4)))
                    ax.plot([pos[a][0], pos[b][0]], [pos[a][1], pos[b][1]], linewidth=0.9, zorder=1,
                            solid_capstyle="butt", **sty)
        for c in cl_:
            x, y = pos[c]
            ax.add_patch(plt.Circle((x, y), radius(n_ok_cl[c]), facecolor=MASK_GRAY if c in low_ids else "white",
                                    edgecolor=INK2, linewidth=0.6, zorder=2))
            ax.text(x, y, str(c), ha="center", va="center", fontsize=PT_NOTE - 1, color=INK, zorder=3)
        ax.text(0.0, 1.03, f"Group {g['group']} ({g['n_domains']} domains)", ha="center", va="top",
                fontsize=PT_NOTE - 1, color=INK2)
    handles = [Line2D([], [], color=INK2, linewidth=0.9, label="also linked by blastp"),
               Line2D([], [], color=PRIMARY, linewidth=0.9, linestyle=(0, (3.0, 1.6)), label="profile only"),
               Line2D([], [], color=NEUTRAL, linewidth=0.9, linestyle=(0, (1.0, 1.4)),
                      label="profile only, via drift-flagged profiles only"),
               Line2D([], [], marker="o", linestyle="none", markersize=7, markerfacecolor=MASK_GRAY,
                      markeredgecolor=INK2, markeredgewidth=0.6, label="median aa identity < 30% (step 19)")]
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(M / W, (H - 1.5) / H), ncol=2,
                     frameon=False, fontsize=PT_NOTE, handlelength=2.6, columnspacing=2.0, borderaxespad=0,
                     labelspacing=0.5)
    for t in leg.get_texts():
        t.set_color(INK)
    return fig, H


# =========================================================================== #
# Main
# =========================================================================== #
def main():
    global log
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workers", type=int, default=N_WORKERS, help="concurrent single-threaded BLAST processes")
    ap.add_argument("--reuse-searches", action="store_true",
                    help="development only: reuse existing BLAST outputs instead of re-running the searches")
    # 2026-11-16 prep (USER decision): profile database; development options --outdir and --check-profile-db
    ap.add_argument("--profile-db", choices=PROFILE_DBS, default="new_hitset",
                    help="new_hitset (the only choice since 2026-11-30): data/interim/hits_full.fasta minus the set "
                         "step 07 removes from every tree (refused unless the hit set is complete and consistent)")
    ap.add_argument("--outdir", help="development only: write all outputs (mirroring results/) and working files "
                                     "under this folder inside the project; the PSSM cache stays shared")
    ap.add_argument("--check-profile-db", action="store_true",
                    help="development only: run the profile-database checks, report, and exit (nothing written)")
    ap.add_argument("--accept-hitset", metavar="SHA256",
                    help="new_hitset only (required): sha256 of data/interim/hits_full.fasta, confirming that this hit "
                         "set is final")
    # 2026-11-30: who accepted the hit set as final, when and why (recorded verbatim in the manifest and tests table)
    ap.add_argument("--acceptance-note", metavar="TEXT", default="",
                    help="who declared the hit set final, on which date and why (e.g. whether the user has confirmed "
                         "it); recorded verbatim in params.hitset_acceptance of the manifest")
    args = ap.parse_args()
    warnings.simplefilter("ignore", category=UserWarning)
    log = get_logger(STEP)
    log_file = next((h.baseFilename for h in log.handlers if hasattr(h, "baseFilename")), "")
    log.info("log file: %s", log_file)
    if args.reuse_searches:
        log.warning("DEVELOPMENT RUN: --reuse-searches (existing BLAST outputs are reused)")
    t0 = time.time()
    cfg = load_config()
    fig_width = float(cfg["figures"]["supp_width_mm"])

    # ---------------- profile database (2026-11-16 prep: chosen and gated before anything is written) ----------------
    log.info("profile database: %s", args.profile_db)
    # 2026-11-30: new_hitset only (archived_old removed)
    hitset, hit_info, hit_inputs = load_hitset_new(cfg, args.accept_hitset)
    hit_info["acceptance"] = {"accepted_sha256": args.accept_hitset, "note": args.acceptance_note or "(no note given)"}
    log.info("hit set accepted as final: sha256 %s; note: %s", args.accept_hitset, hit_info["acceptance"]["note"])
    log.info("hit set (%s): %d sequences in %s, %d left out (%s) -> %d (%d residues); source FASTA sha256 %s",
             hit_info["profile_db"], hit_info["n_hits_fasta"], hit_info["source_fasta"], hit_info["n_excluded"],
             hit_info["exclusion_rule"][:90], hit_info["n_profile_db"], hit_info["residues_profile_db"],
             hit_info["source_fasta_sha256"])
    if args.profile_db == "new_hitset":
        for k, v in hit_info["exclusion_sets"].items():
            log.info("  excluded by %s: %d", k, v["n"])
        log.info("  provenance: %s", json.dumps(hit_info["provenance"]["search_params"])[:600])
    if args.check_profile_db:
        log.info("--check-profile-db: profile database %s accepted; nothing written; exit", args.profile_db)
        return
    if args.outdir:
        base = Path(args.outdir)
        base = (base if base.is_absolute() else ROOT / base).resolve()
        if ROOT.resolve() not in base.parents or base == RESULTS.resolve():
            raise SystemExit(f"--outdir must be a folder inside the project and not results/ itself: {base}")
        redirect_outputs(base)
        log.warning("DEVELOPMENT RUN: --outdir %s (outputs mirror results/ there; manifest in %s)",
                    _rel(base), _rel(OUT_MANIFEST_DIR))
    for d in (OUT_PSSM, OUT_DBFASTA, OUT_FIG_DIR, BLASTDB, WORK, REV_PSSM):
        d.mkdir(parents=True, exist_ok=True)

    # ---------------- 0. sequences ----------------
    dom, excluded, seq_info = load_domains()
    log.info("domains: %d ok, %d excluded (%s)", len(dom), len(excluded),
             ", ".join(f"{r.domain_id} [cluster {r.cluster_id}, {r.status}]" for r in excluded.itertuples()))
    log.info("sequence checks: %s", seq_info["checks"])
    order, order_info = figure_order(dom)
    n = len(order)
    fpos = {d: k for k, d in enumerate(order)}
    dom["fig_index"] = dom["domain_id"].map(fpos)
    fig_dom = dom.sort_values("fig_index").reset_index(drop=True)
    cl = fig_dom["cluster_id"].to_numpy()
    iid2fig = {**dict(zip(dom["internal_id"], dom["fig_index"])), **dict(zip(dom["reversed_id"], dom["fig_index"])),
               **dict(zip(dom["remainder_id"], dom["fig_index"]))}

    # 2026-11-16 prep: the hit set is loaded and checked at the start of main (profile database choice)
    seq2hits = defaultdict(list)
    for k, (acc, s) in enumerate(hitset):
        seq2hits[s].append((f"hit_{k + 1:05d}", acc))
    dom["own_protein_in_profile_db"] = [";".join(a for _, a in seq2hits.get(s, [])) for s in dom["full_seq"]]
    own_hit_ids = {r.internal_id: {h for h, _ in seq2hits.get(r.full_seq, [])} for r in dom.itertuples()}
    log.info("own full-length protein (identical sequence) in the profile database: %d/%d domains",
             int((dom["own_protein_in_profile_db"] != "").sum()), len(dom))

    # ---------------- databases ----------------
    write_fasta(DB_FASTA["hitset"], [(f"hit_{k + 1:05d} {acc}", s) for k, (acc, s) in enumerate(hitset)])
    write_fasta(DB_FASTA["domains"], [(f"{r.internal_id} {r.domain_id} cluster={r.cluster_id:03d} "
                                       f"segments={r.segments}", r.domain_seq) for r in dom.itertuples()])
    write_fasta(DB_FASTA["reversed"], [(f"{r.reversed_id} {r.domain_id} cluster={r.cluster_id:03d} reversed",
                                        r.reversed_seq) for r in dom.itertuples()])
    write_fasta(DB_FASTA["remainders"], [(f"{r.remainder_id} {r.domain_id} cluster={r.cluster_id:03d} canonical_"
                                          f"remainder=1-{r.domain_start - 1}+{r.domain_end + 1}-{r.full_len_aa} "
                                          f"junction_after={r.remainder_junction}", r.remainder_seq)
                                         for r in dom.itertuples()])
    db_info = {k: make_db(p, k) for k, p in DB_FASTA.items()}
    assert db_info["hitset"]["n_sequences"] == hit_info["n_profile_db"]
    assert db_info["hitset"]["residues"] == hit_info["residues_profile_db"]
    for k in ("domains", "reversed", "remainders"):
        assert db_info[k]["n_sequences"] == n, (k, db_info[k])
    dbsize = db_info["hitset"]["residues"]
    log.info("databases: %s; fixed -dbsize %d (= residues of the profile database)",
             {k: (v["n_sequences"], v["residues"]) for k, v in db_info.items()}, dbsize)
    ver = run_tool("psiblast", ["-version"], step=STEP).stdout.strip().splitlines()
    blast_version = {"psiblast": ver[0].strip(), "build": ver[1].strip() if len(ver) > 1 else "",
                     "manifest": tool_version("psiblast")}
    log.info("BLAST+: %s", blast_version)

    # ---------------- 1. profiles (real and reversed queries) ----------------
    qdir = WORK / "queries"
    qdir.mkdir(parents=True, exist_ok=True)
    builds = {}
    # 2026-11-15 rerun: PSSM cache, keyed by query sequence + profile-database FASTA sha256 + PSI-BLAST parameters
    PSSM_CACHE.mkdir(parents=True, exist_ok=True)
    hitset_fasta_sha256 = sha256_file(DB_FASTA["hitset"])
    qid2dom = {**dict(zip(dom["internal_id"], dom["domain_id"])), **dict(zip(dom["reversed_id"], dom["domain_id"]))}
    cache_stats = {"cache_dir": PSSM_CACHE.relative_to(ROOT).as_posix(),
                   "key": "sha256 over query sequence sha256, profile-database FASTA sha256, PSI-BLAST version/build "
                          "and profile-building parameters", "profile_db_fasta_sha256": hitset_fasta_sha256}
    for kind, id_col, seq_col in (("real", "internal_id", "domain_seq"), ("rev", "reversed_id", "reversed_seq")):
        outdir = WORK / f"build_{kind}"
        outdir.mkdir(parents=True, exist_ok=True)
        jobs = []
        for r in dom.itertuples():
            qid, q = getattr(r, id_col), getattr(r, seq_col)
            fa = qdir / f"{qid}.fasta"
            write_fasta(fa, [(qid, q)])
            comp = pssm_cache_components(q, hitset_fasta_sha256, dbsize, db_info["hitset"]["n_sequences"],
                                         blast_version)     # 2026-11-15 rerun
            jobs.append({"qid": qid, "query": q, "fasta": fa, "outdir": outdir, "dbsize": dbsize,
                         "n_db": db_info["hitset"]["n_sequences"], "reuse": args.reuse_searches,
                         "cache_components": comp, "cache_key": pssm_cache_key(comp)})
        t1 = time.time()
        res = parallel(build_profile, jobs, args.workers, f"profile building ({kind})")
        builds[kind] = {r["qid"]: r for r in res}
        log.info("profile building (%s) done in %.0f s", kind, time.time() - t1)
        # 2026-11-15 rerun: PSSM cache hits and misses
        built = [qid2dom[r["qid"]] for r in res if r["pssm_cache"] == "miss"]
        not_stored = [qid2dom[r["qid"]] for r in res if r.get("pssm_cache_store") == "failed"]
        cache_stats[kind] = {"hits": len(res) - len(built), "misses": len(built), "built_for": built,
                             "store_failed": not_stored}
        log.info("PSSM cache (%s): %d hits (reused), %d misses (built): %s; store failures: %d", kind,
                 len(res) - len(built), len(built), ", ".join(built) if built else "none", len(not_stored))
    # final PSSMs: real -> data/interim/cut_domain_homology/pssm/<domain_id>.pssm(.txt) (2026-12-10; was
    # results/cut_domain_homology/pssm/); reversed -> interim
    pssm_paths = {"real": {}, "rev": {}}
    sums = []
    for r in dom.itertuples():
        for kind, qid, dest_dir, stem in (("real", r.internal_id, OUT_PSSM, r.domain_id),
                                          ("rev", r.reversed_id, REV_PSSM, f"{r.domain_id}_reversed")):
            b = builds[kind][qid]
            dst, dst_txt = dest_dir / f"{stem}.pssm", dest_dir / f"{stem}.pssm.txt"
            shutil.copyfile(b["pssm"], dst)
            shutil.copyfile(b["pssm_txt"], dst_txt)
            pssm_paths[kind][qid] = dst
            if kind == "real":
                for p, what in ((dst, "checkpoint (ASN.1)"), (dst_txt, "ascii")):
                    # 2026-11-16 prep: results/-path (mirrored under --outdir; was p.relative_to(ROOT), same value)
                    sums.append({"domain_id": r.domain_id, "file": file_path(p), "kind": what,
                                 "bytes": p.stat().st_size, "sha256": sha256_file(p)})
    write_tsv(OUT_PSSM_SUMS, pd.DataFrame(sums))

    # ---------------- 2./3. searches ----------------
    ctx = {"dom": dom, "reuse": args.reuse_searches, "workers": args.workers, "dbsize": dbsize, "db_info": db_info,
           "pssm_paths": pssm_paths}
    t1 = time.time()
    METHODS = {"profile": {"label": "PSI-BLAST profile (psiblast -in_pssm)", "run": run_profile_method},
               "blastp": {"label": "blastp (single sequence, no profile)", "run": run_blastp_method}}
    res_m = {m: spec["run"](ctx) for m, spec in METHODS.items()}
    search_seconds = round(time.time() - t1, 1)
    log.info("searches done in %.0f s; HSPs: %s", search_seconds,
             {m: {k: v for k, v in r.items() if k.endswith("_n_hsps")} for m, r in res_m.items()})

    # ordered best-hit matrices (rows = query, columns = subject; figure order)
    def matrices(best: pd.DataFrame):
        M = {k: np.full((n, n), np.nan) for k in ("evalue", "bitscore", "pident", "qcov", "scov")}
        if best.empty:
            return M
        qi = best["qseqid"].map(iid2fig).to_numpy()
        si = best["sseqid"].map(iid2fig).to_numpy()
        assert not np.isnan(qi.astype(float)).any() and not np.isnan(si.astype(float)).any()
        for k in M:
            M[k][qi.astype(int), si.astype(int)] = best[k].to_numpy(dtype=float)
        return M

    MX = {m: {key: matrices(r[key]) for key in ("all_vs_all", "vs_reversed", "reversed_vs_real")}
          for m, r in res_m.items()}
    E = {}
    self_e = {}
    for m in METHODS:
        e = MX[m]["all_vs_all"]["evalue"].copy()
        self_e[m] = np.diag(e).copy()
        e[np.isnan(e)] = np.inf
        np.fill_diagonal(e, np.inf)
        E[m] = e
    n_self = {m: int(np.sum(self_e[m] <= E_MAIN)) for m in METHODS}
    log.info("self hits (query finds its own domain, E <= %g): %s of %d", E_MAIN, n_self, n)

    # ---------------- per-domain profile summary and drift ----------------
    fig_iid = fig_dom["internal_id"].tolist()
    drift_best = res_m["profile"]["drift"]
    drift_sig = drift_best[drift_best["evalue"] <= E_MAIN].copy()
    junction = dict(zip(dom["remainder_id"], dom["remainder_junction"]))
    rem2dom = dict(zip(dom["remainder_id"], dom["domain_id"]))
    iid2rem = dict(zip(dom["internal_id"], dom["remainder_id"]))

    def region(row):
        j = junction[row["sseqid"]]
        return "N" if row["send"] <= j else "C" if row["sstart"] > j else "junction"

    def junction_distance(row):
        """Residues between the HSP and the cut site of the subject's remainder (0 = the HSP spans it)."""
        j = junction[row["sseqid"]]
        return j - row["send"] if row["send"] <= j else row["sstart"] - (j + 1) if row["sstart"] > j else 0

    drift_sig["region"] = [region(r) for _, r in drift_sig.iterrows()] if len(drift_sig) else []
    drift_sig["junction_distance"] = [junction_distance(r) for _, r in drift_sig.iterrows()] if len(drift_sig) else []
    drift_sig["subject_cluster"] = drift_sig["sseqid"].map(dict(zip(dom["remainder_id"], dom["cluster_id"])))
    drift_by_q = {q: g.sort_values(["evalue", "sseqid"], kind="mergesort") for q, g in drift_sig.groupby("qseqid")}
    dom_rows = []
    for r in dom.itertuples():
        b, br = builds["real"][r.internal_id], builds["rev"][r.reversed_id]
        row = {"domain_id": r.domain_id, "internal_id": r.internal_id, "cluster_id": r.cluster_id,
               "figure_order": r.fig_index + 1, "domain_len_aa": r.domain_len_aa, "span_len_aa": r.span_len_aa,
               "n_segments": r.n_segments, "n_gap_residues": r.n_gap_residues, "full_len_aa": r.full_len_aa,
               "remainder_len_aa": r.remainder_len_aa, "own_protein_in_profile_db": r.own_protein_in_profile_db,
               "iterations_run": b["iterations_run"], "converged": b["converged"]}
        per = {p["iteration"]: p for p in b["per_iteration"]}
        for i in range(1, PB_ITERATIONS + 1):
            row[f"n_reported_iter{i}"] = per[i]["n_reported"] if i in per else None
            row[f"n_included_iter{i}"] = per[i]["n_included"] if i in per else None
        fin = b["per_iteration"][-1]
        row["n_included_final"] = fin["n_included"]
        row["own_protein_included_iter1"] = bool(own_hit_ids[r.internal_id] & set(b["per_iteration"][0]["included"]))
        row["thin_profile"] = fin["n_included"] < THIN_PROFILE
        row["pssm_source"] = b["pssm_source"]
        row["pssm_round"] = b["pssm_round"]
        row["pssm_mean_information"] = b["pssm_mean_information"]
        row["pssm_mean_relative_weight"] = b["pssm_mean_relative_weight"]
        row["pssm_file"] = file_path(pssm_paths["real"][r.internal_id])   # 2026-12-10: file_path (was results_path)
        row["profile_self_hit_evalue"] = self_e["profile"][r.fig_index]
        row["blastp_self_hit_evalue"] = self_e["blastp"][r.fig_index]
        g = drift_by_q.get(r.internal_id)
        own_rem = iid2rem[r.internal_id]
        if g is not None:
            row["drift_n_remainder_hits"] = int(len(g))
            row["drift_own_remainder_hit"] = bool((g["sseqid"] == own_rem).any())
            row["drift_n_other_remainder_hits"] = int((g["sseqid"] != own_rem).sum())
            row["drift_best_evalue"] = float(g["evalue"].min())
            row["drift_n_remainder_clusters"] = int(g["subject_cluster"].nunique())
            row["drift_n_hits_near_cut_site"] = int((g["junction_distance"] <= DRIFT_CUT_SITE_MARGIN).sum())
            row["drift_n_hits_away_from_cut_site"] = int((g["junction_distance"] > DRIFT_CUT_SITE_MARGIN).sum())
            row["drift_regions"] = ";".join(f"{k}:{v}" for k, v in sorted(Counter(g["region"]).items()))
            row["drift_hits"] = ";".join(f"{rem2dom[s]}({rg},{dist},{fmt_e(e)})" for s, rg, dist, e in
                                         zip(g["sseqid"], g["region"], g["junction_distance"], g["evalue"]))
        else:
            row.update(drift_n_remainder_hits=0, drift_own_remainder_hit=False, drift_n_other_remainder_hits=0,
                       drift_best_evalue=np.nan, drift_n_remainder_clusters=0, drift_n_hits_near_cut_site=0,
                       drift_n_hits_away_from_cut_site=0, drift_regions="", drift_hits="")
        row["drift_flag"] = row["drift_n_remainder_hits"] > 0
        row["drift_class"] = ("none" if not row["drift_flag"] else
                              "away_from_cut_site" if row["drift_n_hits_away_from_cut_site"] else "near_cut_site_only")
        if b["pssm_source"] == "search":
            assert b["pssm_round"] == b["iterations_run"], (r.domain_id, b["pssm_round"], b["iterations_run"])
        row["rev_iterations_run"] = br["iterations_run"]
        row["rev_n_reported_iter1"] = br["per_iteration"][0]["n_reported"]
        row["rev_n_included_final"] = br["per_iteration"][-1]["n_included"]
        row["rev_pssm_source"] = br["pssm_source"]
        dom_rows.append(row)
    ddf = pd.DataFrame(dom_rows)
    drift = ddf.set_index("domain_id")["drift_flag"]
    drift_fig = fig_dom["domain_id"].map(drift).to_numpy(dtype=bool)
    log.info("profiles: thin (< %d included in the final iteration) %d; query-only PSSM %d; converged %d; drift %d "
             "(own remainder only %d; classes %s)", THIN_PROFILE, int(ddf["thin_profile"].sum()),
             int((ddf["pssm_source"] == "query_only").sum()), int(ddf["converged"].sum()), int(ddf["drift_flag"].sum()),
             int((ddf["drift_flag"] & (ddf["drift_n_other_remainder_hits"] == 0)).sum()),
             dict(Counter(ddf["drift_class"])))

    # ---------------- pairs ----------------
    I, J = np.triu_indices(n, 1)
    n_pairs = len(I)
    same = cl[I] == cl[J]
    p19 = read_csv_table(IN_PAIRS19)       # 2026-11-30: CSV, all text; numeric columns converted below
    for col in ("aa_identity", "nt_identity_codon", "aa_coverage_shorter"):
        p19[col] = pd.to_numeric(p19[col].replace("", np.nan), errors="raise")
    assert len(p19) == n_pairs
    assert p19["domain_id_1"].tolist() == [order[i] for i in I] and p19["domain_id_2"].tolist() == [order[j] for j in J], \
        "step-19 pair order differs"
    s19 = p19["same_cluster"].astype(str).str.lower().map({"true": True, "false": False}).to_numpy(dtype=bool)
    assert (s19 == same).all()
    aa_id = p19["aa_identity"].to_numpy(dtype=float)
    rel = p19["tax_relation"].to_numpy(dtype=object)
    assert set(rel) <= set(REL_CATS), set(rel) - set(REL_CATS)
    pairs = pd.DataFrame({"domain_id_1": [order[i] for i in I], "domain_id_2": [order[j] for j in J],
                          "cluster_id_1": cl[I], "cluster_id_2": cl[J], "same_cluster": same,
                          "tax_relation": rel, "aa_identity": aa_id,
                          "nt_identity_codon": p19["nt_identity_codon"].to_numpy(dtype=float),
                          "aa_coverage_shorter": p19["aa_coverage_shorter"].to_numpy(dtype=float),
                          "domain_len_1": fig_dom["domain_len_aa"].to_numpy()[I],
                          "domain_len_2": fig_dom["domain_len_aa"].to_numpy()[J]})
    e_cols = []
    best_e = {}
    for m in METHODS:
        A = MX[m]["all_vs_all"]
        for tag, (a, b) in (("1to2", (I, J)), ("2to1", (J, I))):
            pairs[f"{m}_evalue_{tag}"] = A["evalue"][a, b]
            pairs[f"{m}_bitscore_{tag}"] = A["bitscore"][a, b]
            pairs[f"{m}_pident_{tag}"] = A["pident"][a, b]
            pairs[f"{m}_qcov_{tag}"] = A["qcov"][a, b]
            pairs[f"{m}_scov_{tag}"] = A["scov"][a, b]
            e_cols.append(f"{m}_evalue_{tag}")
        be = np.minimum(E[m][I, J], E[m][J, I])
        best_e[m] = be
        pairs[f"{m}_best_evalue"] = np.where(np.isfinite(be), be, np.nan)
        e_cols.append(f"{m}_best_evalue")
    # homology calls (pair level)
    e12 = {m: E[m][I, J] for m in METHODS}
    e21 = {m: E[m][J, I] for m in METHODS}
    CALLS = {}
    for m in METHODS:
        CALLS[f"{m}_any_e3"] = (e12[m] <= E_MAIN) | (e21[m] <= E_MAIN)
        CALLS[f"{m}_both_e3"] = (e12[m] <= E_MAIN) & (e21[m] <= E_MAIN)
        CALLS[f"{m}_any_e5"] = (e12[m] <= E_STRICT) | (e21[m] <= E_STRICT)
    CALLS["profile_any_e3_nodrift"] = (((e12["profile"] <= E_MAIN) & ~drift_fig[I])
                                       | ((e21["profile"] <= E_MAIN) & ~drift_fig[J]))
    CALLS["profile_only_e3"] = CALLS["profile_any_e3"] & ~CALLS["blastp_any_e3"]
    CALL_DESC = {
        "profile_any_e3": f"profile E <= {E_MAIN:g} in at least one direction (MAIN)",
        "profile_both_e3": f"profile E <= {E_MAIN:g} in both directions",
        "profile_any_e5": f"profile E <= {E_STRICT:g} in at least one direction",
        "profile_any_e3_nodrift": f"profile E <= {E_MAIN:g} in a direction whose query profile is not drift-flagged",
        "profile_only_e3": f"profile_any_e3 and not blastp_any_e3 (gain from profiles)",
        "blastp_any_e3": f"blastp E <= {E_MAIN:g} in at least one direction",
        "blastp_both_e3": f"blastp E <= {E_MAIN:g} in both directions",
        "blastp_any_e5": f"blastp E <= {E_STRICT:g} in at least one direction"}
    for c in CALL_DESC:
        pairs[f"homologous_{c}"] = CALLS[c]
    call_list = list(CALL_DESC)
    graph_calls = ["profile_any_e3", "profile_both_e3", "profile_any_e5", "profile_any_e3_nodrift", "blastp_any_e3"]
    log.info("pair calls: %s", {c: {"within": int((CALLS[c] & same).sum()), "between": int((CALLS[c] & ~same).sum())}
                                 for c in call_list})

    # symmetric call matrices
    HM = {}
    for c in call_list:
        h = np.zeros((n, n), dtype=bool)
        h[I, J] = CALLS[c]
        h[J, I] = CALLS[c]
        HM[c] = h

    # ---------------- per-domain partner counts ----------------
    same_mat = cl[:, None] == cl[None, :]
    np.fill_diagonal(same_mat, False)
    other_mat = cl[:, None] != cl[None, :]
    part = {}
    for c in ("profile_any_e3", "blastp_any_e3", "profile_any_e3_nodrift"):
        part[c] = ((HM[c] & same_mat).sum(axis=1), (HM[c] & other_mat).sum(axis=1))
    idx_of =ddf["domain_id"].map(fpos).to_numpy()
    n_ok_cl = Counter(cl.tolist())
    ddf.insert(3, "n_ok_in_cluster", [n_ok_cl[c] for c in ddf["cluster_id"]])
    for c, tag in (("profile_any_e3", "profile"), ("blastp_any_e3", "blastp"),
                   ("profile_any_e3_nodrift", "profile_nodrift")):
        ddf[f"n_homologous_within_{tag}"] = part[c][0][idx_of]
        ddf[f"n_homologous_between_{tag}"] = part[c][1][idx_of]
    ddf["between_partner_clusters_profile"] = [
        ";".join(str(x) for x in sorted({int(cl[j]) for j in np.flatnonzero(HM["profile_any_e3"][i] & other_mat[i])}))
        for i in idx_of]
    # negative-control hits per domain
    for m in METHODS:
        for key, tag in (("vs_reversed", "real_vs_reversed"), ("reversed_vs_real", "reversed_vs_real")):
            e = MX[m][key]["evalue"].copy()
            np.fill_diagonal(e, np.nan)
            ddf[f"ctrl_{m}_{tag}_hits_e3"] = np.nansum(e <= E_MAIN, axis=1)[idx_of].astype(int)

    # ---------------- per cluster ----------------
    c19 = pd.read_csv(IN_CLUSTER19, encoding="utf-8-sig")      # 2026-11-30: CSV
    c19 = c19.set_index("cluster_id")
    multi_ids = sorted(int(c) for c, k in n_ok_cl.items() if k >= 2)
    assert sorted(c19.index.astype(int).tolist()) == multi_ids, "step-19 cluster summary covers other clusters"
    low_ids = sorted(int(c) for c in c19.index if c19.at[c, "aa_median"] < LOW_IDENTITY_AA_MEDIAN)
    log.info("low-identity clusters (step-19 aa_median < %.2f): %s", LOW_IDENTITY_AA_MEDIAN, low_ids)
    all_cids = sorted(n_ok_cl)
    comp_calls = ["profile_any_e3", "profile_both_e3", "profile_any_e3_nodrift", "blastp_any_e3"]
    crow = []
    pm_of = {}
    for cid in all_cids:
        idx = np.flatnonzero(cl == cid)
        k = len(idx)
        row = {"cluster_id": cid, "n_members_ok": k, "n_pairs": k * (k - 1) // 2,
               "low_identity_cluster": cid in low_ids}
        for col in ("aa_median", "nt_codon_median", "nt_direct_median", "dS_median"):
            row[f"{col}_step19"] = float(c19.at[cid, col]) if cid in c19.index else np.nan
        row["deepest_rank_shared_by_all_step19"] = c19.at[cid, "deepest_rank_shared_by_all"] if cid in c19.index else ""
        if k >= 2:
            pm = same & (cl[I] == cid)
            pm_of[cid] = pm
            for c in call_list:
                row[f"n_hom_{c}"] = int(CALLS[c][pm].sum())
                row[f"frac_{c}"] = float(CALLS[c][pm].mean())
            for c in comp_calls:
                uf = UnionFind(idx.tolist())
                for a, b in zip(I[pm & CALLS[c]], J[pm & CALLS[c]]):
                    uf.union(int(a), int(b))
                ncomp = len(uf.groups())
                row[f"n_components_{c}"] = ncomp
                row[f"connected_{c}"] = ncomp == 1
            for m in METHODS:
                row[f"{m}_median_best_evalue"] = float(np.median(best_e[m][pm]))
                row[f"{m}_max_best_evalue"] = float(np.max(best_e[m][pm]))
            low = pm & (aa_id < LOW_IDENTITY_AA_MEDIAN)
            row["n_pairs_aa_lt30"] = int(low.sum())
            row["n_hom_profile_any_e3_aa_lt30"] = int((CALLS["profile_any_e3"] & low).sum())
            row["n_hom_blastp_any_e3_aa_lt30"] = int((CALLS["blastp_any_e3"] & low).sum())
            members = fig_dom.iloc[idx]
            row["n_members_drift_flagged"] = int(members["domain_id"].map(drift).sum())
            row["n_members_thin_profile"] = int(members["domain_id"].map(ddf.set_index("domain_id")["thin_profile"]).sum())
        crow.append(row)
    cdf = pd.DataFrame(crow)

    # per-cluster random same-size sets (as step 19's per-cluster test), statistic = fraction homologous (profile)
    rs_rows = {}
    Hm = HM["profile_any_e3"]
    for cid in multi_ids:
        idx = np.flatnonzero(cl == cid)
        k = len(idx)
        iu, ju = np.triu_indices(k, 1)
        obs = float(Hm[idx[iu], idx[ju]].mean())
        crng = np.random.default_rng([SEED, cid])
        draws = np.argsort(crng.random((N_CLUSTER_DRAWS, n)), axis=1)[:, :k]
        null = Hm[draws[:, iu], draws[:, ju]].mean(axis=1)
        kk = int(np.count_nonzero(null >= obs))
        rs_rows[cid] = {"randomset_null_mean": float(null.mean()), "randomset_null_q975": float(np.percentile(null, 97.5)),
                        "randomset_k_ge_observed": kk, "randomset_p_value": (kk + 1) / (N_CLUSTER_DRAWS + 1)}
    q = bh_adjust([rs_rows[c]["randomset_p_value"] for c in multi_ids])
    for c, qq in zip(multi_ids, q):
        rs_rows[c]["randomset_q_value_bh"] = float(qq)
        rs_rows[c]["randomset_significant_bh"] = bool(qq < BH_ALPHA)
    for col in ("randomset_null_mean", "randomset_null_q975", "randomset_k_ge_observed", "randomset_p_value",
                "randomset_q_value_bh", "randomset_significant_bh"):
        cdf[col] = [rs_rows[c][col] if c in rs_rows else None for c in cdf["cluster_id"]]

    # ---------------- cluster-level graph and groups ----------------
    between = ~same
    a_c = np.minimum(cl[I], cl[J])
    b_c = np.maximum(cl[I], cl[J])
    any_link = between & (CALLS["profile_any_e3"] | CALLS["blastp_any_e3"])     # every other call is a subset
    edge_rows = []
    for (ca, cb) in sorted(set(zip(a_c[any_link].tolist(), b_c[any_link].tolist()))):
        pm = between & (a_c == ca) & (b_c == cb)
        row = {"cluster_a": ca, "cluster_b": cb, "n_members_a": n_ok_cl[ca], "n_members_b": n_ok_cl[cb],
               "n_member_pairs": int(pm.sum())}
        assert row["n_member_pairs"] == n_ok_cl[ca] * n_ok_cl[cb]
        for c in call_list:
            row[f"n_hom_{c}"] = int((CALLS[c] & pm).sum())
            row[f"frac_{c}"] = float(CALLS[c][pm].mean())
        for m in METHODS:
            v = best_e[m][pm]
            row[f"{m}_best_evalue"] = float(v.min())
        hp = pm & CALLS["profile_any_e3"]
        if hp.any():
            sel = np.flatnonzero(hp)
            kbest = sel[np.argmin(best_e["profile"][sel])]
            row["best_pair_profile"] = f"{order[I[kbest]]}|{order[J[kbest]]}"
            ia = {int(x) for x in np.r_[I[sel], J[sel]] if cl[x] == ca}
            ib = {int(x) for x in np.r_[I[sel], J[sel]] if cl[x] == cb}
            row["n_domains_a_linked_profile"] = len(ia)
            row["n_domains_b_linked_profile"] = len(ib)
            row["max_aa_identity_hom_profile"] = float(aa_id[sel].max())
            row["median_aa_identity_hom_profile"] = float(np.median(aa_id[sel]))
            row["tax_relations_hom_profile"] = ";".join(f"{k}:{v}" for k, v in sorted(Counter(rel[sel]).items(),
                                                                                       key=lambda x: REL_CATS.index(x[0])))
            row["n_hom_profile_from_drifted_query_only"] = int(np.sum(hp & ~CALLS["profile_any_e3_nodrift"]))
        else:
            row.update(best_pair_profile="", n_domains_a_linked_profile=0, n_domains_b_linked_profile=0,
                       max_aa_identity_hom_profile=np.nan, median_aa_identity_hom_profile=np.nan,
                       tax_relations_hom_profile="", n_hom_profile_from_drifted_query_only=0)
        row["low_identity_a"] = ca in low_ids
        row["low_identity_b"] = cb in low_ids
        row["edge_support"] = ("profile_and_blastp" if row["n_hom_profile_any_e3"] and row["n_hom_blastp_any_e3"] else
                               "blastp_only" if row["n_hom_blastp_any_e3"] else
                               "profile_only" if row["n_hom_profile_any_e3_nodrift"] else
                               "profile_only_via_drift_flagged_profiles")
        edge_rows.append(row)
    gdf = pd.DataFrame(edge_rows)
    groups_info = {}
    for c in graph_calls:
        uf = UnionFind(all_cids)
        sel = between & CALLS[c]
        for a, b in zip(cl[I[sel]].tolist(), cl[J[sel]].tolist()):
            uf.union(a, b)
        comps = uf.groups()
        comps.sort(key=lambda g: (-len(g), -sum(n_ok_cl[x] for x in g), g[0]))
        gid = {x: k + 1 for k, g in enumerate(comps) for x in g}
        cdf[f"group_{c}"] = cdf["cluster_id"].map(gid)
        cdf[f"group_size_{c}"] = cdf["cluster_id"].map({x: len(g) for g in comps for x in g})
        multi_groups = [g for g in comps if len(g) > 1]
        groups_info[c] = {"n_groups": len(comps), "n_groups_ge2_clusters": len(multi_groups),
                          "n_clusters_in_groups_ge2": sum(len(g) for g in multi_groups),
                          "n_unlinked_clusters": sum(1 for g in comps if len(g) == 1),
                          "groups_ge2": [{"group": gid[g[0]], "clusters": g,
                                          "n_domains": sum(n_ok_cl[x] for x in g),
                                          "low_identity_clusters": [x for x in g if x in low_ids]}
                                         for g in multi_groups]}
    cdf["linked_clusters_profile_any_e3"] = [
        ";".join(str(x) for x in sorted({int(o) for o in np.r_[cl[J[between & CALLS["profile_any_e3"] & (cl[I] == c)]],
                                                               cl[I[between & CALLS["profile_any_e3"] & (cl[J] == c)]]]}))
        for c in cdf["cluster_id"]]
    log.info("cluster groups (profile_any_e3): %d groups with >= 2 clusters, %d clusters in them; edges %d",
             groups_info["profile_any_e3"]["n_groups_ge2_clusters"],
             groups_info["profile_any_e3"]["n_clusters_in_groups_ge2"],
             int((gdf["n_hom_profile_any_e3"] > 0).sum()) if len(gdf) else 0)

    # ---------------- rates: within/between, by taxonomic relation, by identity bin ----------------
    test_rows = []

    def add(**kw):
        test_rows.append(kw)

    for c in call_list:
        for relname, msk in (("within", same), ("between", ~same)):
            k_, n_ = int((CALLS[c] & msk).sum()), int(msk.sum())
            add(test="pair_rate", call=c, stratum="all pairs", group=relname, n=n_, k=k_, fraction=k_ / n_,
                note=CALL_DESC[c])
        for rc in REL_CATS:
            for relname, msk in (("within", same), ("between", ~same)):
                mm = msk & (rel == rc)
                n_ = int(mm.sum())
                if n_:
                    k_ = int((CALLS[c] & mm).sum())
                    add(test="pair_rate_by_tax_relation", call=c, stratum=rc, group=relname, n=n_, k=k_,
                        fraction=k_ / n_)
    bin_idx = np.digitize(aa_id, AA_BIN_EDGES[1:-1], right=False)
    # 2026-11-30: pairs without any overlap in step 19 (aa identity undefined, NaN) belong to no bin (np.digitize would
    # put NaN into the last bin)
    bin_idx[~np.isfinite(aa_id)] = -1
    n_aa_undefined = {"within": int((~np.isfinite(aa_id) & same).sum()), "between": int((~np.isfinite(aa_id) & ~same).sum())}
    bin_rows = []
    for m in METHODS:
        c = f"{m}_any_e3"
        for b, lab in enumerate(AA_BIN_LABELS):
            for relname, msk in (("within", same), ("between", ~same)):
                mm = msk & (bin_idx == b)
                n_ = int(mm.sum())
                k_ = int((CALLS[c] & mm).sum())
                bin_rows.append({"method": m, "call": c, "aa_identity_bin": lab, "relation": relname, "n_pairs": n_,
                                 "n_homologous": k_, "fraction": k_ / n_ if n_ else np.nan})
                add(test="detection_by_aa_identity_bin", call=c, stratum=f"aa_identity {lab}", group=relname, n=n_,
                    k=k_, fraction=k_ / n_ if n_ else np.nan, note="aa_identity from step 19 (gap-inclusive span, "
                                                                    "overlap alignment)")
    bins_df = pd.DataFrame(bin_rows)

    # ---------------- negative controls ----------------
    ctrl = {}
    off = ~np.eye(n, dtype=bool)
    for m in METHODS:
        for key, label in (("vs_reversed", "real query vs reversed domains"),
                           ("reversed_vs_real", "reversed query (built identically) vs real domains")):
            e = MX[m][key]["evalue"]
            for t in CONTROL_THRESHOLDS:
                hit = np.nan_to_num(e, nan=np.inf) <= t
                k_off, n_off = int((hit & off).sum()), int(off.sum())
                k_own = int(np.diag(hit).sum())
                lo, hi = clopper_pearson(k_off, n_off)
                rec = {"n_comparisons": n_off, "n_hits": k_off, "rate": k_off / n_off, "ci95": [lo, hi],
                       "n_queries_with_hit": int((hit & off).any(axis=1).sum()), "own_reverse_hits": k_own,
                       "best_evalue_off_diagonal": float(np.nanmin(np.where(off, e, np.nan)))
                       if np.isfinite(np.where(off, e, np.nan)).any() else None}
                ctrl[(m, key, t)] = rec
                add(test="negative_control", call=f"{m}", stratum=label, group=f"E <= {t:g}", threshold=t,
                    n=n_off, k=k_off, fraction=k_off / n_off, ci95_low=lo, ci95_high=hi,
                    note=f"ordered comparisons excluding the own reverse; queries with >= 1 hit "
                         f"{rec['n_queries_with_hit']}; own-reverse hits {k_own}/{n}")
        for t in CONTROL_THRESHOLDS:
            for relname, msk in (("within", same), ("between", ~same)):
                k_ = int(((e12[m] <= t) & msk).sum() + ((e21[m] <= t) & msk).sum())
                n_ = int(2 * msk.sum())
                add(test="real_ordered_rate", call=m, stratum="real queries vs real domains", group=relname,
                    threshold=t, n=n_, k=k_, fraction=k_ / n_, note="ordered comparisons (both directions of a pair)")
            r_max = max(ctrl[(m, "vs_reversed", t)]["rate"], ctrl[(m, "reversed_vs_real", t)]["rate"])
            r_up = max(ctrl[(m, "vs_reversed", t)]["ci95"][1], ctrl[(m, "reversed_vs_real", t)]["ci95"][1])
            for relname, msk in (("within", same), ("between", ~same)):
                obs_calls = int(((e12[m] <= t) | (e21[m] <= t))[msk].sum())
                npair = int(msk.sum())
                exp_false = float(npair * (1 - (1 - r_max) ** 2))
                exp_up = float(npair * (1 - (1 - r_up) ** 2))
                ctrl[(m, f"expected_false_{relname}", t)] = {"pairs": npair, "observed_calls": obs_calls,
                                                             "expected_false": exp_false,
                                                             "expected_false_upper95": exp_up}
                add(test="expected_false_pair_calls", call=f"{m}_any", stratum="higher of the two control rates",
                    group=relname, threshold=t, n=npair, k=obs_calls, fraction=obs_calls / npair,
                    expected_false=exp_false, expected_false_upper95=exp_up,
                    note="expected false calls = pairs x (1 - (1 - control rate)^2) (two directions per pair); "
                         "upper95 uses the upper Clopper-Pearson bound of the control rate")
    for key in ctrl:
        log.info("control %s: %s", key, {k: v for k, v in ctrl[key].items()})

    # ---------------- permutation tests ----------------
    labels = pd.factorize(cl, sort=True)[0]
    perm_calls = ["profile_any_e3", "profile_both_e3", "profile_any_e5", "profile_any_e3_nodrift", "profile_only_e3",
                  "blastp_any_e3", "blastp_both_e3"]
    strata = {"all pairs": np.ones(n_pairs, dtype=bool),
              f"pairs with aa_identity < {LOW_IDENTITY_AA_MEDIAN:.2f}": aa_id < LOW_IDENTITY_AA_MEDIAN}
    keys = [(c, s) for c in perm_calls for s in strata]
    tot = {(c, s): (int(strata[s].sum()), int((CALLS[c] & strata[s]).sum())) for c, s in keys}

    def perm_stat(lab, detail=False):
        w = np.flatnonzero(lab[I] == lab[J])
        out = {}
        for c, s in keys:
            sm = strata[s][w]
            nw = int(sm.sum())
            kw = int(np.count_nonzero(CALLS[c][w] & sm))
            nt, kt = tot[(c, s)]
            nb, kb = nt - nw, kt - kw
            v = (kw / nw - kb / nb) if nw and nb else float("nan")
            out[(c, s)] = (v, nw, kw, nb, kb) if detail else v
        return out

    obs = perm_stat(labels, detail=True)
    null = {k: np.empty(N_PERM) for k in keys}
    rng = np.random.default_rng(SEED)
    t2 = time.time()
    for b in range(N_PERM):
        s_ = perm_stat(labels[rng.permutation(n)])
        for k in keys:
            null[k][b] = s_[k]
    perm_seconds = round(time.time() - t2, 1)
    log.info("%d permutations in %.0f s", N_PERM, perm_seconds)
    perm_res = {}
    for c, s in keys:
        v, nw, kw, nb, kb = obs[(c, s)]
        x = null[(c, s)]
        fin = np.isfinite(x)
        kk = int(np.count_nonzero(x[fin] >= v))
        nd = int(fin.sum())
        rec = {"n_within": nw, "k_within": kw, "frac_within": kw / nw if nw else np.nan, "n_between": nb,
               "k_between": kb, "frac_between": kb / nb if nb else np.nan, "observed_statistic": v,
               "null_mean": float(x[fin].mean()), "null_q025": float(np.percentile(x[fin], 2.5)),
               "null_q975": float(np.percentile(x[fin], 97.5)), "n_permutations": N_PERM,
               "n_permutations_defined": nd, "k_ge_observed": kk, "p_value": (kk + 1) / (nd + 1)}
        perm_res[f"{c} | {s}"] = rec
        add(test="permutation_within_minus_between", call=c, stratum=s, group="within - between",
            n=nw + nb, k=kw + kb, fraction=(kw + kb) / (nw + nb), frac_within=rec["frac_within"],
            frac_between=rec["frac_between"], observed_statistic=v, null_mean=rec["null_mean"],
            null_q025=rec["null_q025"], null_q975=rec["null_q975"], n_permutations=N_PERM, k_ge_observed=kk,
            p_value=rec["p_value"],
            note="statistic = fraction of within-cluster pairs homologous - fraction of between-cluster pairs; cluster "
                 f"labels permuted over the {n} domains (sizes kept), same permutations as step 19; one-sided; pairs "
                 "are not independent")
    nsig = int(sum(1 for c in multi_ids if rs_rows[c]["randomset_significant_bh"]))
    add(test="per_cluster_random_sets", call="profile_any_e3", stratum="clusters with >= 2 domains",
        group=f"BH q < {BH_ALPHA:g}", n=len(multi_ids), k=nsig, fraction=nsig / len(multi_ids),
        n_permutations=N_CLUSTER_DRAWS,
        note="per cluster: fraction of within-cluster pairs homologous vs 10,000 random same-size sets of the "
             f"{n} domains (numpy default_rng([seed, cluster_id])), one-sided p = (k+1)/(N+1), Benjamini-Hochberg")
    # profile depth / drift summary rows
    add(test="profile_depth", call="profile", stratum="real domains", group=f"< {THIN_PROFILE} included (final)",
        n=n, k=int(ddf["thin_profile"].sum()), fraction=float(ddf["thin_profile"].mean()))
    add(test="profile_depth", call="profile", stratum="reversed domains", group=">= 1 sequence included (final)",
        n=n, k=int((ddf["rev_n_included_final"] > 0).sum()), fraction=float((ddf["rev_n_included_final"] > 0).mean()))
    add(test="drift_control", call="profile", stratum=f"final PSSM vs {n} canonical remainders",
        group=f"E <= {E_MAIN:g} (drift flag)", threshold=E_MAIN, n=n, k=int(ddf["drift_flag"].sum()),
        fraction=float(ddf["drift_flag"].mean()),
        note=f"own remainder only: {int((ddf['drift_flag'] & (ddf['drift_n_other_remainder_hits'] == 0)).sum())}")
    for cls in ("near_cut_site_only", "away_from_cut_site"):
        k_ = int((ddf["drift_class"] == cls).sum())
        add(test="drift_control", call="profile", stratum=f"final PSSM vs {n} canonical remainders",
            group=f"drift class {cls}", threshold=E_MAIN, n=n, k=k_, fraction=k_ / n,
            note=f"near the cut site = HSP spans the remainder junction or ends <= {DRIFT_CUT_SITE_MARGIN} aa from it")
    # 2026-11-16 prep: the profile database (USER decision: choice, size, checksum, -dbsize), as the last row
    add(test="profile_database", call="profile", stratum=hit_info["profile_db"], group=DB_FASTA["hitset"].name,
        n=db_info["hitset"]["n_sequences"],
        note=f"profile database {hit_info['profile_db']}: {db_info['hitset']['n_sequences']:,} sequences, "
             f"{db_info['hitset']['residues']:,} residues; FASTA sha256 {hitset_fasta_sha256}; -dbsize {dbsize} (= its "
             f"residues); source {hit_info['source_fasta']} (sha256 {hit_info['source_fasta_sha256']}, "
             f"{hit_info['n_hits_fasta']:,} sequences) minus {hit_info['n_excluded']:,} excluded: "
             f"{hit_info['exclusion_rule']}; accepted as final (2026-11-30, --acceptance-note): "
             f"{hit_info['acceptance']['note']}")
    tcols = ["test", "call", "stratum", "group", "threshold", "n", "k", "fraction", "ci95_low", "ci95_high",
             "expected_false", "expected_false_upper95", "frac_within", "frac_between", "observed_statistic",
             "null_mean", "null_q025",
             "null_q975", "n_permutations", "k_ge_observed", "p_value", "note"]
    tests = pd.DataFrame(test_rows).reindex(columns=tcols)
    for col in ("n", "k", "n_permutations", "k_ge_observed"):
        tests[col] = tests[col].astype("Int64")

    # ---------------- tables ----------------
    pairs_e = e_cols
    write_table(OUT_PAIRS, pairs, e_cols=pairs_e)          # 2026-11-30: CSV tables
    dcols_e = ["profile_self_hit_evalue", "blastp_self_hit_evalue", "drift_best_evalue"]
    for col in ("n_reported_iter1", "n_reported_iter2", "n_reported_iter3", "n_included_iter1", "n_included_iter2",
                "n_included_iter3"):
        ddf[col] = ddf[col].astype("Int64")
    ddf = ddf.sort_values("figure_order", kind="mergesort").reset_index(drop=True)
    write_table(OUT_DOMAINS, ddf, e_cols=dcols_e)
    for col in [c for c in cdf.columns if c.startswith(("n_hom_", "n_components_", "n_pairs_aa", "n_members_drift",
                                                         "n_members_thin", "randomset_k_"))]:
        cdf[col] = cdf[col].astype("Int64")
    cl_e = [f"{m}_median_best_evalue" for m in METHODS] + [f"{m}_max_best_evalue" for m in METHODS]
    write_table(OUT_CLUSTERS, cdf, e_cols=cl_e)
    write_table(OUT_GRAPH, gdf, e_cols=[f"{m}_best_evalue" for m in METHODS])
    write_table(OUT_TESTS, tests, e_cols=["threshold"])
    log.info("tables written")

    # ---------------- figures ----------------
    font, font_file = pick_font()
    log.info("font used: %s (%s)", font, font_file)
    plt.rcParams.update({"font.family": [font], "font.size": PT_TICK, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "svg.fonttype": "none", "svg.hashsalt": STEP, "axes.unicode_minus": True,
                         "image.composite_image": True})
    blocks, label_blocks = [], []
    for cid in multi_ids:
        pos = np.flatnonzero(cl == cid)
        blocks.append((cid, int(pos[0]), int(pos[-1]) + 1))
        if len(pos) >= 5:
            label_blocks.append((f"{cid}*" if cid in low_ids else str(cid), int(pos[0]), int(pos[-1]) + 1))
    single_start = blocks[-1][2] if blocks else 0
    bm = np.minimum(E["profile"], E["profile"].T)
    with np.errstate(divide="ignore"):
        S = np.where(bm == 0, HEATMAP_CAP, -np.log10(bm))
    S = np.where(np.isfinite(S), np.minimum(S, HEATMAP_CAP), 0.0)
    S[np.eye(n, dtype=bool)] = np.nan
    figs = {}
    fig, h = fig_heatmap(S, blocks, label_blocks, (single_start, n), fig_width)
    figs["FigA_heatmap_profile_evalue"] = save_figure(fig, "FigA_heatmap_profile_evalue", fig_width, h)
    fig, h = fig_cluster_fractions(cdf, fig_width)
    figs["FigB_within_cluster_homology"] = save_figure(fig, "FigB_within_cluster_homology", fig_width, h)
    fig, h = fig_identity_bins(bins_df, fig_width)
    figs["FigC_detection_by_identity"] = save_figure(fig, "FigC_detection_by_identity", fig_width, h)
    fig, h = fig_cluster_groups(groups_info["profile_any_e3"]["groups_ge2"], gdf, n_ok_cl, low_ids, fig_width)
    figs["FigD_cluster_groups"] = save_figure(fig, "FigD_cluster_groups", fig_width, h)
    log.info("figures: %s", ", ".join(figs))

    # ---------------- stats ----------------
    def rec(df):
        return json.loads(df.to_json(orient="records"))

    incl = ddf["n_included_final"]
    depth = {"n_included_final": describe(incl), "n_thin_lt10": int(ddf["thin_profile"].sum()),
             "thin_domains": ddf.loc[ddf["thin_profile"], ["domain_id", "cluster_id", "n_included_final",
                                                          "own_protein_in_profile_db"]].pipe(rec),
             "n_converged": int(ddf["converged"].sum()), "iterations_run": dict(Counter(ddf["iterations_run"])),
             "n_query_only_pssm": int((ddf["pssm_source"] == "query_only").sum()),
             "n_own_protein_in_db": int((ddf["own_protein_in_profile_db"] != "").sum()),
             "n_own_protein_included_iter1": int(ddf["own_protein_included_iter1"].sum()),
             "pssm_mean_information": describe(ddf["pssm_mean_information"]),
             "n_included_final_thin_vs_cluster_size": rec(ddf.groupby("thin_profile")["n_ok_in_cluster"].describe()
                                                          .reset_index()),
             "reversed": {"n_with_included": int((ddf["rev_n_included_final"] > 0).sum()),
                          "n_included_final": describe(ddf["rev_n_included_final"]),
                          "n_query_only_pssm": int((ddf["rev_pssm_source"] == "query_only").sum()),
                          "max_included": int(ddf["rev_n_included_final"].max())},
             "self_hits_e3": n_self}
    drifted = ddf[ddf["drift_flag"]]
    drift_stats = {"n_flagged": int(len(drifted)),
                   "n_own_remainder_only": int((drifted["drift_n_other_remainder_hits"] == 0).sum()),
                   "n_with_other_remainder_hits": int((drifted["drift_n_other_remainder_hits"] > 0).sum()),
                   "classes": dict(Counter(ddf["drift_class"])),
                   "near_cut_site_margin_aa": DRIFT_CUT_SITE_MARGIN,
                   "n_flagged_by_cluster": {str(k): int(v) for k, v in
                                            sorted(Counter(drifted["cluster_id"]).items())},
                   "flagged": rec(drifted[["domain_id", "cluster_id", "n_included_final", "drift_class",
                                           "drift_n_remainder_hits", "drift_n_remainder_clusters",
                                           "drift_n_hits_away_from_cut_site", "drift_own_remainder_hit",
                                           "drift_best_evalue", "drift_regions"]]),
                   "pair_calls_lost_without_drifted_directions": {
                       "within": int((CALLS["profile_any_e3"] & ~CALLS["profile_any_e3_nodrift"] & same).sum()),
                       "between": int((CALLS["profile_any_e3"] & ~CALLS["profile_any_e3_nodrift"] & ~same).sum())}}
    low_block = rec(cdf[cdf["low_identity_cluster"]][[
        "cluster_id", "n_members_ok", "n_pairs", "aa_median_step19", "frac_profile_any_e3", "frac_profile_both_e3",
        "frac_profile_any_e5", "frac_blastp_any_e3", "n_components_profile_any_e3", "connected_profile_any_e3",
        "n_components_blastp_any_e3", "n_pairs_aa_lt30", "n_hom_profile_any_e3_aa_lt30", "n_hom_blastp_any_e3_aa_lt30",
        "randomset_p_value", "randomset_q_value_bh", "group_profile_any_e3", "linked_clusters_profile_any_e3"]])
    multi = cdf[cdf["n_members_ok"] >= 2]
    within_summary = {
        "n_clusters_ge2": int(len(multi)),
        "n_connected_profile": int(multi["connected_profile_any_e3"].sum()),
        "n_connected_blastp": int(multi["connected_blastp_any_e3"].sum()),
        "n_all_pairs_homologous_profile": int((multi["frac_profile_any_e3"] == 1).sum()),
        "n_no_pair_homologous_profile": int((multi["frac_profile_any_e3"] == 0).sum()),
        "frac_profile_any_e3": describe(multi["frac_profile_any_e3"]),
        "frac_blastp_any_e3": describe(multi["frac_blastp_any_e3"]),
        "low_identity": {"n": int(multi["low_identity_cluster"].sum()),
                         "n_connected_profile": int(multi.loc[multi["low_identity_cluster"], "connected_profile_any_e3"].sum()),
                         "n_connected_blastp": int(multi.loc[multi["low_identity_cluster"], "connected_blastp_any_e3"].sum()),
                         "n_any_link_profile": int((multi.loc[multi["low_identity_cluster"], "n_hom_profile_any_e3"] > 0).sum()),
                         "n_no_link_profile": int((multi.loc[multi["low_identity_cluster"], "n_hom_profile_any_e3"] == 0).sum()),
                         "pairs": int(multi.loc[multi["low_identity_cluster"], "n_pairs"].sum()),
                         "pairs_hom_profile": int(multi.loc[multi["low_identity_cluster"], "n_hom_profile_any_e3"].sum()),
                         "pairs_hom_blastp": int(multi.loc[multi["low_identity_cluster"], "n_hom_blastp_any_e3"].sum()),
                         "clusters": low_block}}
    pair_rates = {c: {"within": {"n": int(same.sum()), "k": int((CALLS[c] & same).sum()),
                                 "fraction": float(CALLS[c][same].mean())},
                      "between": {"n": int((~same).sum()), "k": int((CALLS[c] & ~same).sum()),
                                  "fraction": float(CALLS[c][~same].mean())}} for c in call_list}
    stats = {
        "counts": {"n_domains_table": seq_info["n_table_rows"], "n_domains_ok": n, "n_excluded": len(excluded),
                   "excluded": {r.domain_id: {"cluster_id": int(r.cluster_id), "status": r.status}
                                for r in excluded.itertuples()},
                   "n_clusters_with_ok_members": len(all_cids), "n_clusters_ge2": len(multi_ids),
                   "n_singleton_clusters": len(all_cids) - len(multi_ids), "n_pairs": n_pairs,
                   "n_pairs_within": int(same.sum()), "n_pairs_between": int((~same).sum()),
                   "low_identity_clusters": low_ids},
        "sequence_checks": seq_info, "order": order_info, "hit_set": hit_info, "databases": db_info,
        "dbsize": dbsize, "blast_version": blast_version, "profile_depth": depth, "drift": drift_stats,
        "negative_controls": {f"{m} | {k} | E <= {t:g}": v for (m, k, t), v in ctrl.items()},
        "pair_rates": pair_rates, "within_cluster": within_summary,
        "cluster_groups": groups_info,
        "cluster_graph_edges": {c: int((gdf[f"n_hom_{c}"] > 0).sum()) if len(gdf) else 0 for c in call_list},
        "cluster_graph_edge_support": dict(Counter(gdf["edge_support"])) if len(gdf) else {},
        "detection_by_aa_identity_bin": rec(bins_df),
        "permutation_tests": perm_res,
        "per_cluster_random_sets": {"n_clusters": len(multi_ids), "n_significant_bh": nsig,
                                    "significant": [c for c in multi_ids if rs_rows[c]["randomset_significant_bh"]],
                                    "min_p_possible": 1 / (N_CLUSTER_DRAWS + 1)},
        "figures": {k: v["verification"] for k, v in figs.items()},
        "runtime_seconds": {"searches": search_seconds, "permutations": perm_seconds,
                            "total": round(time.time() - t0, 1)},
    }

    legends = build_legends(stats, cdf, bins_df, low_ids)
    p_leg = OUT_FIG_DIR / "figure_legends.txt"
    write_text(p_leg, legends)

    params = {
        "development_reuse_searches": bool(args.reuse_searches),
        # 2026-11-16 prep (USER decision): profile database choice; development output folder
        "profile_db": args.profile_db,
        # 2026-11-30: the confirmation that the hit set is final (who, when, why; verbatim from --acceptance-note)
        "hitset_acceptance": hit_info["acceptance"],
        "development_outdir": _rel(OUT_ROOT) if args.outdir else None,
        "domain_sequence": "segment residues only, concatenated (gap residues left out)",
        "profile_building": {"program": "psiblast",
                             # 2026-11-16 prep: was always "hitset (hits_full.fasta minus the lab-supplement-only hits)"
                             "database": f"hitset ({hit_info['profile_db']}: {hit_info['source_fasta']} minus "
                                         f"{hit_info['n_excluded']} excluded; {hit_info['exclusion_rule']})",
                             "num_iterations": PB_ITERATIONS,
                             "inclusion_ethresh": PB_INCLUSION, "evalue": PB_EVALUE,
                             "comp_based_stats": COMP_BASED_STATS, "seg": SEG, "dbsize": dbsize,
                             "max_target_seqs": db_info["hitset"]["n_sequences"] + MAX_TARGETS_EXTRA,
                             "num_threads": BLAST_THREADS, "pssm": "after the last round (-save_pssm_after_last_round),"
                                                                  " per-iteration files (-save_each_pssm), highest "
                                                                  "round kept",
                             "query_only_fallback": "psiblast -query q -subject q -num_iterations 1 "
                                                    "-save_pssm_after_last_round (no sequence included)",
                             "included": f"best HSP E <= {PB_INCLUSION:g} in that iteration",
                             "thin_profile": f"< {THIN_PROFILE} sequences included in the final iteration"},
        "searches": {"profile": "psiblast -in_pssm <final PSSM> -num_iterations 1", "baseline": "blastp",
                     "comp_based_stats": COMP_BASED_STATS, "seg": SEG, "dbsize": dbsize,
                     "dbsize_reason": "residues of the profile-building database: E-values on the scale of a search of "
                                      "the whole archaellin hit set (the scale of the inclusion threshold 1e-3), and "
                                      "identical for every database and direction, so E-values are comparable; "
                                      f"conservative relative to the real size of the {n}-sequence databases",
                     "report_evalue": REPORT_EVALUE, "max_target_seqs": n + MAX_TARGETS_EXTRA,
                     "best_hsp": "lowest E, then highest bit score, then qstart, sstart",
                     "coverage": "query coverage = (qend-qstart+1)/qlen, subject coverage = (send-sstart+1)/slen "
                                 "of the best HSP"},
        "calls": CALL_DESC, "e_main": E_MAIN, "e_strict": E_STRICT, "drift_evalue": E_MAIN,
        "negative_controls": "reversed domain sequences (not shuffled); real PSSMs and blastp queries vs the reversed "
                             "database; PSSMs built from the reversed sequences exactly as the real ones, and reversed "
                             "blastp queries, vs the real database; Clopper-Pearson 95% intervals",
        "low_identity_rule": f"step-19 cluster aa_median < {LOW_IDENTITY_AA_MEDIAN}",
        "aa_identity_bins": dict(zip(AA_BIN_LABELS, [[a, b] for a, b in zip(AA_BIN_EDGES[:-1], AA_BIN_EDGES[1:])])),
        "seed": SEED, "n_permutations": N_PERM, "n_random_sets_per_cluster": N_CLUSTER_DRAWS, "bh_alpha": BH_ALPHA,
        "permutation": f"cluster labels of the {n} ok domains shuffled (numpy default_rng(seed).permutation, the same "
                       "sequence as step 19), cluster sizes kept; one-sided p = (k+1)/(N+1)",
        "workers": args.workers, "blast_threads_per_process": BLAST_THREADS,
        "blast+": blast_version, "tools": {k: str(tool_path(k).relative_to(ROOT)) for k in
                                           ("psiblast", "blastp", "makeblastdb", "blastdbcmd")},
        "figures": {"width_mm": fig_width, "dpi": DPI, "font_family_used": font, "font_file": font_file,
                    "font_sizes_pt": {"tick_labels": PT_TICK, "axis_labels": PT_LABEL, "annotations": PT_NOTE},
                    "formats": "SVG + PNG (no PDF since 2026-11-30)", "svg_fonttype": "none",
                    "heatmap_cap_neglog10": HEATMAP_CAP,
                    "colors": {"primary": PRIMARY, "neutral": NEUTRAL, "sequential": SEQ_BLUE, "self": MASK_GRAY,
                               "low_identity_band": BAND}},
        "versions": {"python": sys.version.split()[0], "biopython": Bio.__version__, "numpy": np.__version__,
                     "pandas": pd.__version__, "matplotlib": matplotlib.__version__, "scipy": "not installed"},
        "hmm_layer": "not implemented; add a method returning the same best-hit tables (see module docstring)",
    }
    outputs = [OUT_PAIRS, OUT_DOMAINS, OUT_CLUSTERS, OUT_GRAPH, OUT_TESTS, OUT_PSSM_SUMS, *DB_FASTA.values()]
    for v in figs.values():
        outputs += list(v["files"].values())
    outputs.append(p_leg)
    notes = [
        "Pairs are not independent; p-values come from permutations of the cluster labels (no pair-level tests).",
        # 2026-11-15 rerun: the excluded domains are listed from the data (was a fixed sentence about three)
        f"{len(excluded)} step-18 domain(s) without verified nucleotides excluded: "
        + (", ".join(f"{r.domain_id} (cluster {r.cluster_id}, status {r.status})" for r in excluded.itertuples())
           or "none") + ".",
        "PSI-BLAST profile-vs-sequence comparison is less sensitive than HMM-HMM comparison (HH-suite); no profile "
        "link does not show independent origin.",
        "Profiles were built from the archaellin hit set only: domain families that also occur outside archaellins "
        "cannot recruit those homologues here.",
        "PSSM files: per-iteration files (-save_each_pssm) are used because BLAST+ on Windows rewrites -out_pssm / "
        "-out_ascii_pssm in place without truncation (a shorter last write leaves the tail of an earlier one).",
        "Drift control: the canonical remainder (full protein minus the cut span) is not purely canonical in every "
        "protein: where cluster-mates were cut at different boundaries, where a domain is nested inside a larger "
        "insertion, or where a protein carries a second insertion, the remainder still holds insertion-domain "
        f"residues. {drift_stats['classes'].get('near_cut_site_only', 0)} of {drift_stats['n_flagged']} flagged "
        f"profiles hit remainders only at or within {DRIFT_CUT_SITE_MARGIN} aa of the cut site (drift_class "
        "near_cut_site_only); the drift flag is therefore an upper bound for drift into canonical archaellin, and "
        "the call profile_any_e3_nodrift (directions from flagged profiles ignored) is a conservative sensitivity "
        "analysis.",
        "Figures embed no creation date (SVG Date None, svg.hashsalt fixed); SVG + PNG only since 2026-11-30.",
        # 2026-11-30 re-run on the new models
        "2026-11-30: re-run on the new cut-domain models (config inputs.cut_domains_dir) and cluster file (config "
        "inputs.structure_clusters); result tables written as CSV; profile database archived_old removed.",
        f"Hit set accepted as final (--accept-hitset {hit_info['acceptance']['accepted_sha256']}): "
        f"{hit_info['acceptance']['note']}",
        f"Pairs without any overlap in step 19 (aa identity undefined) are in no aa-identity bin: {n_aa_undefined}.",
        # 2026-11-16 prep (USER decision): the profile database
        f"Profile database ({hit_info['profile_db']}): {db_info['hitset']['n_sequences']:,} sequences, "
        f"{db_info['hitset']['residues']:,} residues, FASTA sha256 {hitset_fasta_sha256}, -dbsize {dbsize}; "
        f"{hit_info['source_fasta']} minus {hit_info['n_excluded']:,} proteins ("
        + ("the set step 07 removes from every tree" if hit_info["profile_db"] == "new_hitset" else
           "the lab-supplement-only hits of the archived old hit set; reproduction of the 2026-11-15 run")
        + "). The PSSM cache key contains the profile-database FASTA sha256, so a different database rebuilds every "
          "profile.",
    ]
    if args.outdir:     # 2026-11-16 prep
        notes.append(f"DEVELOPMENT RUN (--outdir {_rel(OUT_ROOT)}): outputs mirror results/ under that folder; file "
                     "columns of the tables give the results/-mirrored path.")
    # 2026-11-16 prep: the hit-set inputs of the chosen profile database (was IN_HITS_FASTA, IN_HITS_TSV)
    inputs = [IN_TSV, IN_SEG_NT, IN_SPAN_AA, IN_FULL_CDS, IN_CSV, *hit_inputs, IN_PAIRS19,
              IN_CLUSTER19, IN_ORDER19, IN_MANIFEST18, IN_MANIFEST19, IN_CONFIG]
    stats["pdb_files_used"] = {"n": n, "folder": str(IN_PDB_DIR.relative_to(ROOT)),
                               "checked": "sha256 of every PDB file used equals step 18's pdb_sha256"}
    stats["hitset_acceptance"] = hit_info["acceptance"]        # 2026-11-30
    stats["pairs_aa_identity_undefined"] = n_aa_undefined     # 2026-11-30
    stats["pssm_cache"] = cache_stats                  # 2026-11-15 rerun (differs between a first and a repeat run)
    # 2026-11-16 prep: profile database summary (details in stats.hit_set)
    stats["profile_database"] = {"choice": hit_info["profile_db"], "fasta": results_path(DB_FASTA["hitset"]),
                                 "fasta_sha256": hitset_fasta_sha256,
                                 "n_sequences": db_info["hitset"]["n_sequences"],
                                 "residues": db_info["hitset"]["residues"], "dbsize": dbsize,
                                 "source_fasta": hit_info["source_fasta"],
                                 "source_fasta_sha256": hit_info["source_fasta_sha256"],
                                 "n_excluded": hit_info["n_excluded"],
                                 "description": "the set step 07 removes from every tree" if hit_info["profile_db"]
                                 == "new_hitset" else "lab-supplement-only hits (archived old hit set)"}
    if args.outdir:     # 2026-11-16 prep: write_step_manifest writes to lib.common.MANIFESTS
        OUT_MANIFEST_DIR.mkdir(parents=True, exist_ok=True)
        lc.MANIFESTS = OUT_MANIFEST_DIR
    write_step_manifest(STEP, params=params, inputs=inputs, outputs=outputs, stats=stats, notes=notes)
    log.info("within-cluster: %s", {k: v for k, v in within_summary.items() if k != "low_identity"})
    log.info("low-identity clusters: %s", {k: v for k, v in within_summary["low_identity"].items() if k != "clusters"})
    for k, v in perm_res.items():
        log.info("permutation %s: within %.4f between %.4f stat %.4f p %.3g", k, v["frac_within"], v["frac_between"],
                 v["observed_statistic"], v["p_value"])
    log.info("done in %.0f s; log %s", time.time() - t0, log_file)


def build_legends(stats, cdf, bins_df, low_ids) -> str:
    c = stats["counts"]
    pr = stats["pair_rates"]
    ws = stats["within_cluster"]
    gi = stats["cluster_groups"]["profile_any_e3"]
    nc = stats["negative_controls"]
    pct = lambda v: f"{100 * v:.1f}%"  # noqa: E731
    low_txt = ", ".join(str(x) for x in low_ids)
    up = max(v["ci95"][1] for k, v in nc.items() if "ci95" in v and f"E <= {E_MAIN:g}" in k)
    # 2026-11-15 rerun: the false-positive sentence follows the data (was written for 0 hits)
    fpc = nc[f"profile | vs_reversed | E <= {E_MAIN:g}"]
    fp_sentence = (
        f"No reversed domain sequence was matched at E ≤ {E_MAIN:g} in {fpc['n_comparisons']:,} "
        f"profile-versus-reversed-sequence comparisons (false-positive rate 0; 95% upper bound {up:.1e} per "
        "comparison)." if fpc["n_hits"] == 0 else
        f"{fpc['n_hits']:,} of {fpc['n_comparisons']:,} profile-versus-reversed-sequence comparisons matched a "
        f"reversed domain sequence at E ≤ {E_MAIN:g} (false-positive rate {fpc['rate']:.1e}; 95% interval "
        f"{fpc['ci95'][0]:.1e}–{fpc['ci95'][1]:.1e} per comparison).")
    method = (
        f"Each PSSM was built from the domain's modelled residues (gap residues of discontinuous domains left out) by "
        f"{PB_ITERATIONS} PSI-BLAST iterations against {stats['hit_set']['n_profile_db']:,} archaellin-like proteins "
        # 2026-11-16 prep: source description from the data (archived_old: unchanged wording)
        f"({stats['hit_set']['legend_source']}; inclusion E ≤ {PB_INCLUSION:g}) and searched against the {c['n_domains_ok']} "
        f"domain sequences; E-values were computed for a fixed database size of {stats['dbsize']:,} residues (the "
        f"profile database), so that E ≤ {E_MAIN:g} corresponds to the inclusion threshold of a search of the whole "
        f"archaellin set.")
    leg = []
    leg.append(
        "Figure A. Profile-based homology of the cut insertion domains.\n"
        f"For every pair of the {c['n_domains_ok']} insertion domains, the better (lower) of the two PSI-BLAST "
        "E-values obtained when the position-specific scoring matrix (PSSM) of one domain was searched against the "
        f"sequence of the other, shown as −log10(E). {method} White, E > {E_MAIN:g} or no alignment; grey diagonal, "
        f"self comparisons; the colour scale is capped at E = 1e-{HEATMAP_CAP:.0f}. Rows and columns are in the order "
        f"of the step-19 identity heatmaps: the {c['n_clusters_ge2']} Foldseek structural clusters with at least two "
        "domains in order of cluster number, then the singleton domains; thin lines mark cluster boundaries; clusters "
        "with at least five domains are labelled (asterisk, median within-cluster amino-acid identity below 30%). "
        + fp_sentence)
    leg.append(
        "Figure B. Homology detected within each structural cluster.\n"
        f"For each of the {ws['n_clusters_ge2']} structural clusters with at least two domains, the percentage of "
        f"within-cluster domain pairs called homologous (E ≤ {E_MAIN:g} in at least one search direction) by "
        "PSI-BLAST profiles (filled blue circles) and by blastp without profiles (open grey rings; a dot inside a ring "
        "means equal values); the line joins the two values. Shaded rows, the clusters whose median within-cluster "
        f"amino-acid identity was below 30% (clusters {low_txt}). Right-hand columns: median within-cluster "
        "amino-acid identity (step 19) and the number of connected components formed by the cluster's domains when "
        "domains are joined by profile homology (single linkage; 1 = all members linked, directly or through other "
        f"members). Over all clusters, {pct(pr['profile_any_e3']['within']['fraction'])} of within-cluster pairs "
        f"were linked by profiles and {pct(pr['blastp_any_e3']['within']['fraction'])} by blastp; "
        f"{ws['n_connected_profile']} of {ws['n_clusters_ge2']} clusters (blastp: {ws['n_connected_blastp']}) formed a "
        "single profile-linked component.")
    leg.append(
        "Figure C. Detection of homology as a function of pairwise identity.\n"
        f"Percentage of domain pairs called homologous (E ≤ {E_MAIN:g} in at least one direction) by PSI-BLAST "
        "profiles (left) and by blastp (right), for pairs of domains in the same structural cluster (blue) and in "
        "different clusters (grey), grouped by their pairwise amino-acid identity (semi-global alignment of the "
        "gap-inclusive domain spans, step 19). Numbers above bars, percentage; below the axis, number of pairs. "
        f"Overall, {pct(pr['profile_any_e3']['between']['fraction'])} of between-cluster pairs were linked by "
        f"profiles and {pct(pr['blastp_any_e3']['between']['fraction'])} by blastp.")
    leg.append(
        "Figure D. Structural clusters joined by profile homology.\n"
        f"Each panel is one of the {gi['n_groups_ge2_clusters']} groups of structural clusters (in total "
        f"{gi['n_clusters_in_groups_ge2']} of {c['n_clusters_with_ok_members']} clusters) that are connected when two "
        f"clusters are joined whenever at least one pair of their domains is homologous by PSI-BLAST profiles "
        f"(E ≤ {E_MAIN:g} in at least one direction; single linkage); the remaining {gi['n_unlinked_clusters']} "
        "clusters have no profile link to another cluster. Circles, structural clusters (number inside; area grows "
        "with the number of domains; grey fill, median within-cluster amino-acid identity below 30%). Lines, cluster "
        "pairs with at least one homologous domain pair: solid, also linked by blastp; dashed, linked by profiles "
        "only; dotted, linked by profiles only and only through profiles flagged by the drift control (profiles that "
        "also match the canonical part of archaellins). Numbers of linked domain pairs and E-values per cluster pair "
        "are given in Supplementary Table cut_domain_profile_homology_cluster_graph.")
    return "\n\n".join(leg) + "\n"


if __name__ == "__main__":
    main()
