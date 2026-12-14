"""Step 18: nucleotide (CDS) sequences of the cut archaellin insertion domains, per structural cluster.

Purpose
-------
The lab predicted full-length archaellins with AlphaFold, cut out the extra (insertion) domain of each by hand and
clustered the cut domains structurally (Foldseek). This step finds the coding sequence of every cut domain, so that a
later step can measure nucleotide similarity within and between the structural clusters. For a discontinuous domain
(residue-number gaps inside the cut domain) the main product is the WHOLE span from its first to its last residue,
gap residues included; the concatenation of the modelled segments only (gap codons removed) is a secondary product.

Inputs (read-only; nothing under input/ is modified or extracted)
  2026-11-30 re-run on the new cut-domain models (USER 2026-11-29: new cluster file and 473 models). The step now takes
  its inputs from config/config.yaml and the current pipeline tables; the archived copies of the old run
  (data/archive/old_production_search/hits.tsv, .../step15/cut_domains_id_map.csv) and their sha256 gates against this
  step's former manifest are no longer read (they only checked that the OLD files were unchanged during the 2026-11-15/16
  transition; the old manifest and the old cluster file are gone).
  config inputs.structure_clusters  (USER 2026-12-02: input/archellins_280plus_table_filtered.xlsx; read with the
                                     shared loader lib.cluster_list.load_cluster_list, as every step) one row per
                                     protein: upi = member ID (UniParc ID, or NCBI accession without version: WP_...,
                                     BHU16904), Cluster_ID; 96 clusters, 430 members. No Representative / Count column:
                                     the 'representative' label of the cluster table = the first member of the cluster
                                     in file order (lib.cluster_list.REPRESENTATIVE_RULE). Until 2026-12-02
                                     input/clusters_with_ids_updated.xlsx (one row per cluster; 117 clusters, 473
                                     members). No Dali / solved-structure columns, so the cluster table has none.
  config inputs.cut_domains_dir     (USER 2026-12-02: input/cut_domains_filtered/cut_domains_filtered/*.pdb) one
                                     cut-domain model per member (file stem = member ID, compared case-insensitively;
                                     matched by lib.cluster_list.match_cut_domain_files); SEQRES = full protein
                                     (normally), ATOM = the cut domain
  config inputs.cut_domains_zip     (input/cut_domains_filtered.zip) zip of the same folder: listing, sizes and CRC32
                                     compared (optional: "zip not present" is recorded when the key or file is absent)
  results/tables/cut_domains_id_map.csv   step 15 (current, re-run 2026-11-29 on the new folder): cross-check only
                                     (UniParc ID and domain coordinates of the same file); a member missing from it is
                                     reported as not_in_step15, never an error
  data/interim/hits.tsv             cross-check only (UniParc -> NCBI accession of step 03b, ncbi_protein_acc_mapped);
                                     the current hit set (members that are not hits are not compared)
  results/tables/structural_cluster_members_on_trees.csv   step 09 (current): the hit (protein_acc of hits.tsv), its
                                     archaellin-tree leaf and status of every member, joined into the domain table
                                     (columns hit_protein_acc, tree_leaf, tree_status, ...); exactly one row per member
                                     and the same cluster number are required
  2026-11-30 (CDS fallback): data/interim/hits_full.fasta (PDB-chain re-basing), results/tables/tree_leaf_annotations.csv
                                     (taxid of each leaf), data/interim/archaellin_records_all.tsv (step 11; read
                                     for one summary count only), and the web services listed under step 10

Network (all cached; a re-run reads the caches and is frozen at the first retrieval)
  rest.uniprot.org  UniParc entry + all cross-references; same cached client, cache key and cache directory as step 15
                    (data/raw/uniprot_cut_domains/, envelopes with the X-UniProt-Release headers), so step 15's
                    responses are reused.
  NCBI E-utilities  through lib.common.eutils / lib.ncbi_helpers (data/raw/ncbi_eutils/, logs/api_calls.jsonl, shared
                    rate limiter): protein FASTA, IPG, nuccore FASTA (one request per CDS: seq_start/seq_stop/strand
                    apply to a whole request, so CDS fetches cannot be batched), protein fasta_cds_na (last resort),
                    protein esummary/GenPept (taxid), taxonomy.

Method (per domain)
  1. PDB: SEQRES and the CA atoms (atom name ' CA ') of model 1 (MODEL records counted; a file without MODEL records
     is one model); first chain; first altloc. Residue names -> one letter: the 20 standard residues, SEC=U, PYL=O,
     others through Biopython's PDBData.protein_letters_3to1_extended (reported as modified), unknown -> X.
     CA residues are split into segments at numbering breaks (next number != previous + 1, or an insertion code).
  2. Full-length protein: UniParc sequence (UPI IDs) or NCBI protein FASTA (the 3 NCBI IDs; the current version is
     what efetch returns). For NCBI IDs the UniParc entry is looked up (search dbid:<acc>, else CRC64 checksum) and
     accepted only if its sequence is identical. seqres_vs_full = identical | seqres_substring_of_full | differs.
  3. Placement in the full sequence (full-length coordinates, 1-based, inclusive), first method that applies:
       numbering         every CA residue equals full[resnum-1] (numbers strictly increasing)
       seqres_x_removed  the full sequence contains X, SEQRES equals it without the X residues (structure
                         predictors skip X) and every residue equals SEQRES[resnum-1]: SEQRES positions are mapped
                         one-to-one onto the full sequence (an X inside the domain becomes a 1-residue gap)
       offset            one offset d for all residues: full[resnum+d-1] equals every residue (candidates from the
                         occurrences of the first segment; if several d work, the smallest |d| is used, a tie ->
                         status ambiguous_placement)
       segment_search    each file segment placed as an exact substring, in order, not overlapping; a unique
                         placement is used; if several, the unique one whose gap lengths equal the file's numbering
                         gaps; else status ambiguous_placement
       numbering_1_mismatch  2026-11-16 prep (USER decision, UPI000012A85C): last resort, used only when none of the
                         exact methods above places the domain and no ambiguous exact placement exists: the residue
                         numbers are full-length positions (numbers strictly increasing, no insertion code) and at
                         most MAX_STRUCTURE_MISMATCHES (= 1) residue differs from full[resnum-1], every other residue
                         identical at its number. The mismatch (protein position, structure residue, protein residue)
                         is recorded in the column structure_mismatches (empty for every other domain) and in the
                         note; nucleotides come from the domain's OWN verified CDS and the span translation is checked
                         against its own protein; the segments check then compares with the own protein and requires
                         the structure to differ exactly at the recorded position(s) (label
                         ok_except_structure_mismatches(n)). If the structure is also exact in the full sequence of
                         another member, the note names it (same detection as below; the status stays ok).
     No placement -> status no_exact_placement (nothing is guessed); if the structure (with its residue
     numbers, or as a substring) is exact in the full sequence of ANOTHER member, the status is
     structure_matches_other_member and the note names it (the file is not re-assigned). Order (2026-11-16 prep):
     exact placement in the own protein, then the 1-mismatch fallback, only then "matches another member"; a
     structure that differs from its own protein at more than 1 numbered residue stays excluded. The final segments
     are the runs of consecutive full-length positions; gaps are the missing positions between them.
  4. NCBI protein accessions of a UniParc entry: its ACTIVE cross-references of RefSeq and INSDC (UniParc database
     names EMBL, EMBLWGS, EMBL_CON, EMBL_TPA, EMBL-CDS, ENA, DDBJ, GenBank), versions appended. Order = the rule of
     step 03b (annotate_uniparc -> hits.tsv ncbi_protein_acc_mapped, used by steps 04b/05/06): only cross-references
     whose organism is archaeal (NCBI taxonomy lineage contains Archaea; all active ones if none is), RefSeq before
     INSDC, WP_ first, then the versioned accession (lexical). For an NCBI ID its own accession comes first.
  5. CDS: IPG (lib.ncbi_helpers.fetch_ipg_rows) for the first accession; if its group has no CDS location, the next
     accession is queried, and so on. The group's CDS rows are ordered by the key of lib.ncbi_helpers.choose_ipg_row
     (steps 05/06: the queried protein, then rows with an assembly, RefSeq, GCF_ over GCA_, nucleotide accession;
     the first one is asserted to equal choose_ipg_row's choice), duplicate locations dropped, and tried in that
     order (cap CANDIDATE_CAP): efetch db=nuccore rettype=fasta seq_start/seq_stop strand (1 = plus, 2 = minus).
     A CDS is accepted only if Seq.translate(table=11, cds=True) equals the full protein exactly (first codon must be
     a table-11 start codon and is translated as M; one terminal stop codon required; no internal stop) -> 'ok'.
     Only if that fails, partial (contig-edge) CDSs are tried: codon_start 1/2/3 (IPG gives the feature span, which
     includes the codon_start offset), an incomplete last codon untranslated or translated when determined, one
     terminal stop optional, no internal stop, a start codon at codon_start 1 -> M; the table-11 translation must
     still equal the protein exactly -> 'ok_partial(...)' naming what is partial. Ambiguous bases are translated by
     Biopython (undetermined codon -> X), so they pass only where the protein has that residue (usually X).
     Last resort: efetch db=protein rettype=fasta_cds_na for the INSDC accessions (cap CDS_NA_CAP), same check.
     A CDS whose translation differs is never accepted.
  6. Domain nucleotides: span = CDS[lead+(start-1)*3 : lead+end*3] (lead = codon_start-1, 0 for complete CDSs);
     its table-11 translation must equal full[start-1:end]
     (when start = 1 an alternative start codon is translated as M). Segments only = the codons of the modelled
     segments, concatenated; its translation must equal the structure's CA sequence (numbering_1_mismatch: equal
     the own protein at the modelled positions, differing from the structure exactly at the recorded mismatch;
     2026-11-16 prep). GC content over A/C/G/T only
     (domain_ambiguous_nt counts other bases). Domain coordinates: 1-based on the CDS as fetched (the sequence in
     cut_domains_full_cds_nt.fasta), and on the nucleotide record (domain_genomic_start < domain_genomic_end, as IPG reports CDSs;
     the strand column gives the orientation; minus strand: genomic end = CDS stop - (start-1)*3).
  7. Taxonomy: taxid = source-feature taxid of the chosen CDS's nucleotide record (efetch nuccore GenBank XML,
     truncated to one base), i.e. the organism whose genome carries the CDS; its NCBI lineage (fetch_taxonomy):
     phylum, class, order, family, genus, species. protein_taxid = taxid of the CDS's protein
     (lib.ncbi_helpers.fetch_protein_taxids), kept for comparison: for RefSeq WP_ proteins NCBI assigns the lowest
     common ancestor of all genomes encoding them (e.g. a family), so it is not used for the lineage. Organism and
     strain from the IPG row.
  8. Cross-check with step 15 (current table): the step-15 row with the same file name, else with the same
     UniParc ID; UniParc ID, domain_start and domain_end are compared (reported in step15_check, not used).
  9. 2026-11-30: tree mapping from step 09 (hit, leaf, status), joined by member ID; not used in any calculation.
  10. 2026-11-30 follow-up (the user did not accept domains without a CDS): CDS fallback for members whose status
      after step 5 is no_ncbi_protein or no_ipg_cds; PDB-chain entries are first re-based onto the hit protein that
      contains the chain (then the IPG route). Routes, in order: BV-BRC feature (PATRIC cross-references), tblastn
      against the nucleotide records linked to the protein (elink protein->nuccore), against the genomes Ensembl
      Bacteria annotated for its taxa, and against the NCBI Datasets genomes of its taxa (<= 10 genomes per taxon).
      Acceptance: full-length gap-free tblastn HSP and match_cds on the extracted gene (same checks as step 5).
      Details in the block 'fallback routes' below; columns protein_rebased_to, cds_fallback, cds_n_identical_loci,
      cds_identical_loci; genomes in data/raw/genomes_cds_fallback/.

Outputs
  2026-11-30: result tables are CSV (project rule, lib.common.write_csv; were TSV); FASTA files unchanged.
  results/tables/cut_domain_nucleotides.csv   one row per domain (cluster order, then Members order); 2026-11-16 prep:
                                              new column structure_mismatches ('position:structure=X:protein=Y',
                                              ';'-separated; empty unless placed by numbering_1_mismatch); 2026-11-30:
                                              member_id_type and the step-09 tree columns
  results/tables/cut_domain_clusters.csv      one row per cluster
  results/cut_domain_nt/cut_domains_span_nt.fasta, cut_domains_span_aa.fasta (main: gap-inclusive span),
      cut_domains_segments_nt.fasta (gap codons removed), cut_domains_full_cds_nt.fasta (CDS incl. stop codon),
      clusters/cluster_<NNN>_span_nt.fasta and _span_aa.fasta (only 'ok' domains are written to these FASTA files);
      2026-11-30: cut_domains_full_protein_aa.fasta = the full-length protein of EVERY placed domain (also those without
      a verified CDS; header gives status and source), read by step 20 for the protein-level insertion sites
  results/manifests/18_cut_domain_nucleotides.json, logs/18_cut_domain_nucleotides_<time>.log
With --ids/--limit (test runs) the tables, FASTAs and a stats JSON go to data/interim/cut_domain_nt/dev/subset/
and no step manifest is written.
"""
from __future__ import annotations

import argparse
import codecs
import gzip
import csv
import hashlib
import io
import json
import re
import statistics
import sys
import time
import zipfile
import zlib
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path
from urllib.parse import parse_qsl, urlsplit

import Bio
import requests
from Bio import Align
from Bio.Data.CodonTable import TranslationError, unambiguous_dna_by_id
from Bio.Data.PDBData import protein_letters_3to1_extended
from Bio.Seq import Seq
from Bio.SeqUtils.CheckSum import crc64

sys.path.insert(0, str(Path(__file__).parent))
from lib import common  # noqa: E402
from lib.common import (INTERIM, RESULTS, ROOT, eutils, get_logger, load_config, read_csv_table,  # noqa: E402
                        sha256_file, utcnow, write_csv, write_step_manifest)
from lib.cluster_list import (REPRESENTATIVE_RULE, load_cluster_list, match_cut_domain_files,  # noqa: E402
                              member_id_type)   # 2026-12-02: one loader for the cluster list and the models
from lib.ncbi_helpers import (choose_ipg_row, fetch_ipg_rows, fetch_protein_fasta, fetch_protein_taxids,  # noqa: E402
                              fetch_taxonomy, parse_fasta)

STEP = "18_cut_domain_nucleotides"

# 2026-11-30 re-run on the new models: inputs from config (was: input/stracture_clusters/clusters_with_ids_updated0911.csv,
# input/cut_domains/, input/cut_domains (4).zip and the archived hits.tsv / step-15 table with their sha256 gates)
_CFG = load_config()
CLUSTER_FILE = ROOT / _CFG["inputs"]["structure_clusters"]
CUT_DIR = ROOT / _CFG["inputs"]["cut_domains_dir"]
# optional; 2026-12-02: no fallback to an old file name (absent key = no zip; was input/cut_domains_all.zip)
ZIP_IN = ROOT / _CFG["inputs"]["cut_domains_zip"] if _CFG["inputs"].get("cut_domains_zip") else ROOT / "input" / "(no zip)"
HITS_TSV = INTERIM / "hits.tsv"                                                       # cross-check only
STEP15_CSV = RESULTS / "tables" / "cut_domains_id_map.csv"                            # cross-check only
STEP15_MANIFEST = RESULTS / "manifests" / "15_cut_domains_id_map.json"
MEMBERS_CSV = RESULTS / "tables" / "structural_cluster_members_on_trees.csv"         # step 09: hit / leaf per member
STEP09_MANIFEST = RESULTS / "manifests" / "09_tree_annotations_archaellin.json"
OUT_TSV = RESULTS / "tables" / "cut_domain_nucleotides.csv"          # 2026-11-30: CSV (was .tsv)
OUT_CLUSTERS = RESULTS / "tables" / "cut_domain_clusters.csv"        # 2026-11-30: CSV (was .tsv)
OUT_FASTA_DIR = RESULTS / "cut_domain_nt"
SUBSET_DIR = INTERIM / "cut_domain_nt" / "dev" / "subset"

# step-09 member table columns joined into the domain table (2026-11-30), renamed
TREE_COLUMNS = {"hit": "hit_protein_acc", "match_basis": "hit_match_basis", "status_archaellin": "tree_status",
                "leaf_archaellin": "tree_leaf", "funnel_removed_at_stage": "funnel_removed_at_stage",
                "not_a_hit_reason": "not_a_hit_reason"}
GENETIC_CODE = 11
CANDIDATE_CAP = 10          # IPG CDS locations tried per protein
CDS_NA_CAP = 5              # INSDC accessions tried with protein fasta_cds_na (last resort)
SEGMENT_SEARCH_CAP = 10000  # order-preserving placements enumerated at most
# 2026-11-16 prep (USER decision): last-resort placement by residue numbering tolerates at most this many residues of
# the structure that differ from the own protein (UPI000012A85C: a sequence version of UPI00004A3075, 1 residue apart)
MAX_STRUCTURE_MISMATCHES = 1
FASTA_WIDTH = 60
START_CODONS = frozenset(unambiguous_dna_by_id[GENETIC_CODE].start_codons)
# diagnostics only (placement failures); same scoring as step 15's compare_fragment
LOCAL_ALIGNER = Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-1, open_gap_score=-4,
                                      extend_gap_score=-1)

UPI_RE = re.compile(r"^UPI[0-9A-F]{10}$")
NCBI_PROT_RE = re.compile(r"^(?:[A-Z]{3}[0-9]{5}(?:[0-9]{2})?|[ANWXY]P_[0-9]+)(?:\.[0-9]+)?$")
REFSEQ_RE = re.compile(r"^[ANWXY]P_[0-9]+")

TSV_COLUMNS = [
    # identity and cluster
    "domain_id", "member_id_type", "protein_id", "protein_rebased_to", "uniparc_id", "cluster_id", "cluster_size",
    "is_cluster_representative",
    # 2026-11-30: tree mapping (step 09, structural_cluster_members_on_trees.csv)
    *TREE_COLUMNS.values(),
    # structure and placement
    "pdb_file", "pdb_sha256", "n_models", "seqres_len", "seqres_vs_full", "full_len_aa", "structure_n_residues",
    "n_segments", "segments", "gaps", "n_gap_residues", "domain_start", "domain_end", "domain_span_len_aa",
    "placement_method", "numbering_offset",
    "structure_mismatches",     # 2026-11-16 prep: 'position:structure=X:protein=Y'; empty unless numbering_1_mismatch
    # CDS
    "ncbi_protein_used", "ipg_query_acc", "ipg_id", "ipg_n_cds", "cds_source", "assembly", "nuc_acc", "cds_start",
    "cds_stop", "strand", "cds_route",
    "cds_fallback", "cds_n_identical_loci", "cds_identical_loci",      # 2026-11-30: fallback routes
    "cds_candidates_tried", "cds_len_nt", "cds_translation_check", "cds_codon_start",
    # domain nucleotides
    "domain_cds_nt_start", "domain_cds_nt_end", "domain_genomic_start", "domain_genomic_end", "domain_span_len_nt",
    "domain_translation_check", "segments_translation_check", "domain_gc", "domain_ambiguous_nt",
    # taxonomy
    "organism", "strain", "taxid", "taxid_source", "protein_taxid", "phylum", "class", "order", "family", "genus",
    "species",
    # cross-check, status
    "step15_check", "status", "note"]
# 2026-11-30: the new cluster file has no 'Dali results' / 'solved stractyrs' columns (dropped here); tree counts added
CLUSTER_COLUMNS = ["cluster_id", "representative", "n_members", "n_with_nt", "n_hits", "n_tree_leaves",
                   "n_distinct_genera", "n_distinct_families"]

log = None   # set in main()


# --------------------------------------------------------------------------- #
# Request bookkeeping: every E-utilities call goes through lib.common._request (cached, logged). The wrapper only
# records which cache file each call used and whether it was already cached; it does not change the call.
# --------------------------------------------------------------------------- #
TRACK: dict[str, dict] = {}
RUN_CALLS = Counter()
HITS_DIFF: dict[str, str] = {}      # first NCBI accession differs from hits.tsv ncbi_protein_acc_mapped
_ORIG_REQUEST = common._request


def _tracked_request(method, service, url, params, ext, cache_tag=None, retries=5):
    public = {k: v for k, v in sorted(params.items()) if k not in common._SECRET_KEYS}
    key = cache_tag or f"{method} {url} {json.dumps(public, sort_keys=True)}"   # same key as common._request
    cpath = common._cache_path(service, key, ext)
    hit = cpath.exists()
    out = _ORIG_REQUEST(method, service, url, params, ext, cache_tag, retries)
    if not cpath.exists():
        raise RuntimeError(f"cache bookkeeping: expected cache file {cpath} after the call")
    rel = cpath.relative_to(ROOT).as_posix()
    label = f"{url.rsplit('/', 1)[-1]} db={params.get('db', '')}" + (f" rettype={params['rettype']}"
                                                                    if params.get("rettype") else "")
    TRACK.setdefault(rel, {"service": service, "label": label})
    RUN_CALLS[f"{service}:{'cached' if hit else 'live'}"] += 1
    return out


common._request = _tracked_request


# --------------------------------------------------------------------------- #
# UniProt REST: copied from scripts/15_cut_domains_id_map.py (uniprot_call, uniparc_search_upis, get_upi_info,
# parse_xref, with the same cache service and key, so step 15's cached responses are reused). Changes: own logger
# and counters; parse_xref does not append a version to an id that already has one; EMBL_TPA counted as INSDC.
# --------------------------------------------------------------------------- #
UNIPROT_BASE = "https://rest.uniprot.org/"
U_SERVICE = "uniprot_cut_domains"
PAGE_SIZE = 500
KEEP_HEADERS = ("X-UniProt-Release", "X-UniProt-Release-Date", "X-API-Deployment-Date", "X-Total-Results")
U_DISTINCT: dict[str, str] = {}       # cache file -> first-retrieval utc (from the envelope)
RELEASES: Counter = Counter()

DB_UNIPROT = {"UniProtKB/Swiss-Prot", "UniProtKB/TrEMBL", "UniProtKB/Swiss-Prot protein isoforms"}
DB_INSDC = {"EMBL", "EMBLWGS", "EMBL_CON", "EMBL_TPA", "EMBL-CDS", "DDBJ", "GenBank", "ENA"}
DB_REFSEQ = {"RefSeq"}


def uniprot_call(path: str, **params) -> dict:
    """GET rest.uniprot.org/<path>; envelope {status, url, utc, headers, next, body}. 200/400/404 are data; 429/5xx
    are retried. Cached under data/raw/uniprot_cut_domains/ (copied from step 15)."""
    url = UNIPROT_BASE + path
    key = f"GET {url} {json.dumps({k: str(v) for k, v in sorted(params.items())})}"
    cpath = common._cache_path(U_SERVICE, key, "json")
    if cpath.exists():
        env = json.loads(cpath.read_text(encoding="utf-8"))
        RUN_CALLS[f"{U_SERVICE}:cached"] += 1
    else:
        last = None
        for attempt in range(6):
            common._OTHER_LIMIT.wait()
            try:
                r = common._SESSION.get(url, params=params, timeout=180)
            except requests.RequestException as err:
                last = err
                time.sleep(min(60, 2 ** attempt * 2))
                continue
            if r.status_code in (429, 500, 502, 503, 504):
                last = f"HTTP {r.status_code}"
                time.sleep(min(60, 2 ** attempt * 2))
                continue
            if r.status_code not in (200, 400, 404):
                raise RuntimeError(f"GET {r.url}: unexpected HTTP {r.status_code}")
            env = {"status": r.status_code, "url": r.url, "utc": utcnow(),
                   "redirected": [h.status_code for h in r.history],
                   "headers": {h: r.headers[h] for h in KEEP_HEADERS if h in r.headers},
                   "next": r.links.get("next", {}).get("url"), "body": r.text}
            cpath.write_text(json.dumps(env, ensure_ascii=False), encoding="utf-8")
            common._append_jsonl(common.LOGS / "api_calls.jsonl", {
                "utc": env["utc"], "service": U_SERVICE, "method": "GET", "url": url, "params": params,
                "final_url": r.url, "status": r.status_code,
                "uniprot_release": env["headers"].get("X-UniProt-Release", ""),
                "cache": str(cpath.relative_to(ROOT)), "sha256": sha256_file(cpath)})
            RUN_CALLS[f"{U_SERVICE}:live"] += 1
            break
        else:
            raise RuntimeError(f"GET {url} {params} failed after retries: {last}")
    rel = cpath.relative_to(ROOT).as_posix()
    if rel not in U_DISTINCT:
        U_DISTINCT[rel] = env["utc"]
        h = env["headers"]
        if h.get("X-UniProt-Release"):
            RELEASES[f"{h['X-UniProt-Release']} ({h.get('X-UniProt-Release-Date', '?')})"] += 1
    return env


def uniparc_search_upis(query: str) -> list[dict]:
    env = uniprot_call("uniparc/search", query=query, fields="upi", size=50)
    if env["status"] != 200:
        return []
    return json.loads(env["body"]).get("results", [])


_UPI_INFO: dict[str, dict] = {}


def get_upi_info(upi: str) -> dict:
    """UniParc entry: sequence and ALL cross-references (paginated)."""
    if upi in _UPI_INFO:
        return _UPI_INFO[upi]
    info = {"upi": upi, "found": False, "seq": "", "xrefs": [], "xrefs_reported": None, "pages": 0}
    env = uniprot_call(f"uniparc/{upi}", fields="upi,sequence,common_taxons")
    if env["status"] == 200:
        j = json.loads(env["body"])
        info.update(found=True, seq=(j.get("sequence") or {}).get("value", ""))
        page = uniprot_call(f"uniparc/{upi}/databases", size=PAGE_SIZE)
        while True:
            if page["status"] != 200:
                raise RuntimeError(f"{upi}/databases: HTTP {page['status']}")
            info["xrefs"] += json.loads(page["body"]).get("results", [])
            info["pages"] += 1
            if info["xrefs_reported"] is None and "X-Total-Results" in page["headers"]:
                info["xrefs_reported"] = int(page["headers"]["X-Total-Results"])
            if not page["next"]:
                break
            sp = urlsplit(page["next"])
            page = uniprot_call(sp.path.lstrip("/"), **dict(parse_qsl(sp.query)))
        if info["xrefs_reported"] is not None and info["xrefs_reported"] != len(info["xrefs"]):
            raise RuntimeError(f"{upi}: {len(info['xrefs'])} cross-references collected, X-Total-Results says "
                               f"{info['xrefs_reported']}")
    _UPI_INFO[upi] = info
    return info


def parse_xref(x: dict) -> dict:
    db = x.get("database", "")
    ver = x.get("version")
    org = x.get("organism") or {}
    kind = ("uniprot" if db in DB_UNIPROT else "insdc" if db in DB_INSDC else "refseq" if db in DB_REFSEQ
            else "other")
    xid = x.get("id", "")
    versioned = f"{xid}.{ver}" if ver and kind in ("insdc", "refseq") and "." not in xid else xid
    return {"db": db, "kind": kind, "id": xid, "versioned": versioned, "active": bool(x.get("active")),
            "taxid": str(org.get("taxonId", "")) if org.get("taxonId") is not None else ""}


# --------------------------------------------------------------------------- #
# 2026-11-30 re-run on the new models: current pipeline tables (cross-checks and the tree mapping). The archived copies
# of the old hits.tsv / step-15 table and their sha256 gates (verify_archived_inputs / verify_archived_step15) were
# removed: they only checked that the OLD files stayed unchanged during the 2026-11-15/16 transition.
# --------------------------------------------------------------------------- #
def manifest_records(man: Path, path: Path) -> dict:
    """Whether a step manifest lists ``path`` as an output with its current sha256 (provenance of a table read here)."""
    rel = path.relative_to(ROOT).as_posix()
    got = sha256_file(path)
    out = {"file": rel, "sha256": got, "manifest": man.relative_to(ROOT).as_posix(), "manifest_present": man.exists()}
    if man.exists():
        rec = json.loads(man.read_text(encoding="utf-8"))
        listed = {o["path"].replace("\\", "/"): o.get("sha256") for o in rec.get("outputs", [])}
        out.update(manifest_run_utc=rec.get("run_utc"), listed_as_output=rel in listed,
                   manifest_records_current_sha256=listed.get(rel) == got)
    return out


def read_tree_members(clusters: list[dict]) -> tuple[dict[str, dict], dict]:
    """Step 09's member table (one row per cluster-file member): hit, leaf and status of every member. Checked: exactly
    one row per member (case-insensitive) and the same cluster number as the cluster file."""
    t = read_csv_table(MEMBERS_CSV)
    need = {"structural_cluster", "member", *TREE_COLUMNS}
    if need - set(t.columns):
        raise SystemExit(f"{MEMBERS_CSV.name}: columns missing {sorted(need - set(t.columns))}")
    by = defaultdict(list)
    for r in t.to_dict("records"):
        by[r["member"].lower()].append(r)
    problems, out = [], {}
    for c in clusters:
        for m in c["members"]:
            rows = by.get(m.lower(), [])
            if len(rows) != 1:
                problems.append(f"{m}: {len(rows)} rows in {MEMBERS_CSV.name}")
                continue
            if int(rows[0]["structural_cluster"]) != c["cluster_id"]:
                problems.append(f"{m}: cluster {rows[0]['structural_cluster']} in {MEMBERS_CSV.name}, {c['cluster_id']} "
                                "in the cluster file")
            out[m] = {new: rows[0][old] for old, new in TREE_COLUMNS.items()}
    extra = sorted(set(by) - {m.lower() for c in clusters for m in c["members"]})
    if extra:
        problems.append(f"{len(extra)} members of {MEMBERS_CSV.name} are not in the cluster file: {extra[:5]}")
    if problems:
        raise SystemExit(f"step-09 member table check failed ({MEMBERS_CSV.relative_to(ROOT).as_posix()}; re-run step "
                         "09 on the current cluster file):\n  " + "\n  ".join(problems))
    info = {"rows": len(t), "members_matched": len(out),
            "tree_status": dict(Counter(v["tree_status"] for v in out.values())),
            "provenance": manifest_records(STEP09_MANIFEST, MEMBERS_CSV)}
    return out, info


# --------------------------------------------------------------------------- #
# Inputs
# --------------------------------------------------------------------------- #
def read_clusters() -> tuple[list[dict], dict, object]:
    """2026-12-02: the cluster list of config inputs.structure_clusters, read and checked by the shared loader
    lib.cluster_list.load_cluster_list (one row per protein: upi + Cluster_ID; member IDs unique case-insensitively;
    counts checked against config inputs.structure_clusters_expected). The list names no representative and no Count:
    'representative' (column of cut_domain_clusters.csv, is_cluster_representative of the domain table) is the FIRST
    MEMBER OF THE CLUSTER IN FILE ORDER (lib.cluster_list.REPRESENTATIVE_RULE; a label only, no analysis uses it).
    Until 2026-12-02: the one-row-per-cluster file (Cluster_ID, Representative, Count, Members) read by
    lib.leaf_annotations.read_struct_clusters (gone)."""
    cl = load_cluster_list(CLUSTER_FILE, _CFG)
    clusters = [{"cluster_id": c["cluster"], "representative": c["representative"], "count": c["n_members"],
                 "members": c["members"]} for c in cl.clusters]
    info = {**{k: v for k, v in cl.facts.items() if k != "n_members_per_cluster"},
            "file": CLUSTER_FILE.relative_to(ROOT).as_posix(), "representative_rule": REPRESENTATIVE_RULE}
    return clusters, info, cl



def inventory_folder(cl) -> tuple[dict[str, dict], dict]:
    """PDB files of the folder, matched to the members by the shared lib.cluster_list.match_cut_domain_files (stops
    unless they are exactly the cluster-list members, one .pdb each, case-insensitive); keyed by the member as listed."""
    by_lower, mfacts = match_cut_domain_files(cl, CUT_DIR)
    members = cl.members
    files = list(by_lower.values())
    out = {}
    for m in members:
        p = by_lower[m.lower()]
        data = p.read_bytes()
        out[m] = {"path": p, "name": p.name, "bytes": len(data),
                  "sha256": hashlib.sha256(data).hexdigest(), "crc32": zlib.crc32(data)}
    listing = "\n".join(f"{f['name']}\t{f['bytes']}\t{f['sha256']}" for f in sorted(out.values(), key=lambda f: f["name"]))
    info = {"n_pdb_files": len(files), "n_csv_members": len(members), "files_equal_csv_members": True,
            "matched_by": "lib.cluster_list.match_cut_domain_files", "match_facts": mfacts,
            "stem_case_differs_from_csv": sorted(m for m, f in out.items() if f["path"].stem != m),
            "folder_listing_sha256": hashlib.sha256(listing.encode()).hexdigest(),
            "folder_listing_format": "sorted lines 'file name<TAB>bytes<TAB>sha256', joined by newline"}
    return out, info


def compare_zip(files: dict[str, dict]) -> dict:
    """Listing/size/CRC32 comparison of the zip with the folder (nothing is extracted)."""
    if not ZIP_IN.exists():     # 2026-11-15 rerun: the zip is optional; its absence is recorded, not an error
        return {"zip": ZIP_IN.name, "zip_present": False, "note": "zip not present"}
    with zipfile.ZipFile(ZIP_IN) as z:
        infos = z.infolist()
    top = sorted({i.filename.split("/")[0] for i in infos})
    prefix = top[0] + "/" if len(top) == 1 else ""
    zmap = {i.filename[len(prefix):]: i for i in infos if not i.is_dir()}
    fmap = {f["name"]: f for f in files.values()}
    return {"zip": ZIP_IN.name, "zip_present": True, "zip_sha256": sha256_file(ZIP_IN), "zip_top_level": top,
            "n_zip_files": len(zmap),
            "n_folder_files": len(fmap), "only_in_zip": sorted(set(zmap) - set(fmap)),
            "only_in_folder": sorted(set(fmap) - set(zmap)),
            "size_differs": sorted(k for k in fmap if k in zmap and zmap[k].file_size != fmap[k]["bytes"]),
            "crc32_differs": sorted(k for k in fmap if k in zmap and zmap[k].CRC != fmap[k]["crc32"])}


# --------------------------------------------------------------------------- #
# PDB reading (adapted from step 15's _read_pdb: model 1 only, MODEL count, modified residues, insertion codes)
# --------------------------------------------------------------------------- #
STD_AA = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
          "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
          "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O"}


def one_letter(resn: str) -> tuple[str, str]:
    """(one-letter code, kind) with kind '' (standard), 'modified' or 'unknown'."""
    if resn in STD_AA:
        return STD_AA[resn], ""
    aa = protein_letters_3to1_extended.get(resn)
    return (aa, "modified") if aa else ("X", "unknown")


def read_pdb(path: Path) -> dict:
    seqres: dict[str, list[str]] = defaultdict(list)
    ca: OrderedDict = OrderedDict()
    n_model_records, cur_model = 0, 1
    nonstd = Counter()
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            rec = line[:6]
            if rec == "SEQRES":
                seqres[line[11]] += line[19:].split()
            elif rec == "MODEL ":
                n_model_records += 1
                cur_model = n_model_records
            elif rec in ("ATOM  ", "HETATM") and line[12:16] == " CA " and cur_model == 1:
                key = (line[21], int(line[22:26]), line[26].strip())
                if key in ca:          # alternate location: first one kept
                    continue
                resn = line[17:20].strip()
                aa, kind = one_letter(resn)
                if kind:
                    nonstd[f"{resn}->{aa} ({kind})"] += 1
                ca[key] = aa
    chains = list(dict.fromkeys(k[0] for k in ca))
    residues = [(k[0], k[1], k[2], aa) for k, aa in ca.items() if chains and k[0] == chains[0]]
    sr_chain = chains[0] if chains else next(iter(seqres), "")
    sr = "".join(one_letter(r)[0] for r in seqres.get(sr_chain, []))
    return {"residues": residues, "chains": chains, "n_models": max(1, n_model_records), "seqres": sr,
            "nonstd": dict(nonstd)}


# --------------------------------------------------------------------------- #
# Placement of the domain in the full-length sequence
# --------------------------------------------------------------------------- #
def runs(values: list[int]) -> list[tuple[int, int]]:
    """Consecutive runs of increasing integers -> [(first, last)]."""
    out = []
    for v in values:
        if out and v == out[-1][1] + 1:
            out[-1] = (out[-1][0], v)
        else:
            out.append((v, v))
    return out


def file_segments(residues: list[tuple]) -> list[list[int]]:
    """Indices of the CA residues split at numbering breaks (number != previous + 1, or an insertion code)."""
    segs: list[list[int]] = []
    for i, (_, num, icode, _) in enumerate(residues):
        if segs and not icode and not residues[i - 1][2] and num == residues[i - 1][1] + 1:
            segs[-1].append(i)
        else:
            segs.append([i])
    return segs


def place_domain(residues: list[tuple], full: str, seqres: str = "") -> dict:
    nums = [r[1] for r in residues]
    seq = "".join(r[3] for r in residues)
    L = len(full)
    segs = file_segments(residues)
    plain = all(not r[2] for r in residues) and all(b > a for a, b in zip(nums, nums[1:]))
    # 2026-11-16 prep: 'mismatches' = [(full-length position, structure residue, protein residue)], numbering fallback
    res = {"status": "", "method": "", "offset": "", "positions": None, "note": [], "mismatches": []}
    # 1. residue numbers are full-length positions
    if plain and all(1 <= n <= L and full[n - 1] == a for n, a in zip(nums, seq)):
        res.update(method="numbering", offset="0", positions=list(nums))
        return res
    # 1b. the full sequence has X residues and SEQRES is the full sequence without them (structure predictors skip
    #     X); the residue numbers are SEQRES positions, mapped one-to-one onto the full sequence
    if plain and "X" in full and seqres and full.replace("X", "") == seqres \
            and all(1 <= n <= len(seqres) and seqres[n - 1] == a for n, a in zip(nums, seq)):
        idx = [i + 1 for i, a in enumerate(full) if a != "X"]
        positions = [idx[n - 1] for n in nums]
        offs = list(dict.fromkeys(p - n for p, n in zip(positions, nums)))
        res.update(method="seqres_x_removed", offset=";".join(str(o) for o in offs), positions=positions)
        xs = [i + 1 for i, a in enumerate(full) if a == "X"]
        res["note"].append(f"the full sequence has X at {','.join(map(str, xs))}; SEQRES is the full sequence without "
                           f"them and the residue numbers are SEQRES positions (mapped onto the full sequence)")
        return res
    # 2. one offset for every residue
    if plain:
        first = seq[segs[0][0]:segs[0][-1] + 1]
        cand = sorted({p + 1 - nums[0] for p in (m.start() for m in re.finditer(f"(?={re.escape(first)})", full))})
        valid = [d for d in cand if all(1 <= n + d <= L and full[n + d - 1] == a for n, a in zip(nums, seq))]
        if valid:
            best = min(abs(d) for d in valid)
            pick = [d for d in valid if abs(d) == best]
            if len(pick) == 1:
                d = pick[0]
                res.update(method="offset", offset=str(d), positions=[n + d for n in nums])
                if len(valid) > 1:
                    res["note"].append(f"offsets {valid} all place the domain exactly; smallest |offset| used")
                return res
            res.update(status="ambiguous_placement")
            res["note"].append(f"offsets {pick} place the domain equally well")
            return res
    # 3. each segment as an exact substring, in order, not overlapping
    seg_seqs = [seq[s[0]:s[-1] + 1] for s in segs]
    placements: list[list[int]] = []
    capped = False

    def dfs(k: int, min_start: int, acc: list[int]):
        nonlocal capped
        if capped:
            return
        if k == len(seg_seqs):
            placements.append(list(acc))
            if len(placements) >= SEGMENT_SEARCH_CAP:
                capped = True
            return
        s = seg_seqs[k]
        p = full.find(s, min_start)
        while p != -1:
            dfs(k + 1, p + len(s), acc + [p])
            p = full.find(s, p + 1)

    dfs(0, 0, [])
    file_gaps = [residues[b[0]][1] - residues[a[-1]][1] - 1 for a, b in zip(segs, segs[1:])]

    def gaps_of(pl):
        return [pl[i + 1] - (pl[i] + len(seg_seqs[i])) for i in range(len(pl) - 1)]

    chosen = None
    if len(placements) == 1:
        chosen = placements[0]
    elif placements and not capped:
        same = [pl for pl in placements if gaps_of(pl) == file_gaps]
        if len(same) == 1:
            chosen = same[0]
            res["note"].append(f"{len(placements)} order-preserving exact placements; the one with the file's gap "
                               f"lengths {file_gaps} used")
    if chosen is not None:
        positions = [p + 1 + j for p, s in zip(chosen, seg_seqs) for j in range(len(s))]
        offs = [chosen[i] + 1 - residues[segs[i][0]][1] for i in range(len(segs))]
        res.update(method="segment_search", offset=";".join(str(o) for o in offs), positions=positions)
        return res
    if placements:
        res.update(status="ambiguous_placement")
        res["note"].append(f"{len(placements)}{'+' if capped else ''} order-preserving exact placements of the "
                           f"{len(segs)} segments")
        return res
    # 4. 2026-11-16 prep (USER decision): last resort, only when no exact placement exists. The residue numbers are
    #    full-length positions and at most MAX_STRUCTURE_MISMATCHES residues differ from the own protein; every other
    #    residue is identical at its number.
    if plain and nums and all(1 <= n <= L for n in nums):
        mism = [(n, a, full[n - 1]) for n, a in zip(nums, seq) if full[n - 1] != a]
        if 0 < len(mism) <= MAX_STRUCTURE_MISMATCHES:
            res.update(method=f"numbering_{len(mism)}_mismatch", offset="0", positions=list(nums), mismatches=mism)
            res["note"].append(
                "no exact placement in the own protein; placed by residue numbering with "
                f"{len(mism)} mismatched residue(s) (at most {MAX_STRUCTURE_MISMATCHES} accepted, USER decision "
                "2026-11-16): " + ", ".join(f"protein position {n} structure {a} / protein {f}" for n, a, f in mism)
                + f"; the other {len(nums) - len(mism)} residues are identical at their numbers; nucleotides from the "
                "own CDS, checked against the own protein")
            return res
    res.update(status="no_exact_placement")
    res["note"].append("the CA sequence is not an exact, order-preserving placement of the file segments in the "
                       "full sequence")
    return res


# --------------------------------------------------------------------------- #
# Translation checks (NCBI table 11)
# --------------------------------------------------------------------------- #
def first_diff(a: str, b: str) -> str:
    i = next((k for k, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
    return f"len {len(a)} vs {len(b)}, first difference at {i + 1}"


def match_cds(nt: str, prot: str) -> dict:
    """Is ``nt`` (a CDS as fetched, 5'->3' of the gene) the coding sequence of ``prot``? Only an exact translation
    match is accepted. Ambiguous bases are translated by Biopython (a codon that is not determined -> X), so they
    pass only where the protein has the same residue (usually X).
      1. complete CDS: Seq.translate(table=11, cds=True) == prot  -> 'ok'
      2. partial CDS (contig-edge genes; the IPG span then includes the codon_start offset and/or an incomplete last
         codon): codon_start 1, 2 or 3 (leading bases skipped); an incomplete last codon either untranslated or
         translated when determined (padded with N); table-11 translation, one terminal stop removed, no internal
         stop; a table-11 start codon at codon_start 1 -> M if the protein starts with M  -> 'ok_partial(...)'
    Returns {ok, label, lead (bases skipped at the 5' end)}."""
    if not nt:
        return {"ok": False, "label": "empty", "lead": 0}
    if len(nt) % 3 == 0:
        try:
            aa = str(Seq(nt).translate(table=GENETIC_CODE, cds=True))
            if aa == prot:
                return {"ok": True, "label": "ok", "lead": 0}
            fail = f"translation_differs({first_diff(aa, prot)})"
        except TranslationError as err:
            fail = f"not_a_complete_cds({err})"
    else:
        fail = f"length_{len(nt)}_not_multiple_of_3"
    for lead in (0, 1, 2):
        core = nt[lead:]
        rem = len(core) % 3
        for tail in (("drop", "pad") if rem else ("none",)):
            fr = core[:len(core) - rem] if tail == "drop" else core + "N" * ((3 - rem) % 3)
            aa = str(Seq(fr).translate(table=GENETIC_CODE))
            stop = aa.endswith("*") and tail != "pad"
            body = aa[:-1] if stop else aa
            if "*" in body:
                continue
            start_m = lead == 0 and fr[:3] in START_CODONS and prot[:1] == "M"
            if start_m:
                body = "M" + body[1:]
            if body != prot:
                continue
            flags = ([] if start_m else [f"5prime_partial(codon_start={lead + 1})"]) + \
                    ([] if stop else ["3prime_partial"]) + \
                    ([f"{rem}_trailing_nt_untranslated"] if tail == "drop" else []) + \
                    (["incomplete_last_codon_translated"] if tail == "pad" else [])
            return {"ok": True, "label": f"ok_partial({','.join(flags)})", "lead": lead}
    return {"ok": False, "label": fail, "lead": 0}


def segments_check_ok(d: dict) -> bool:
    """2026-11-16 prep: segments translation check passed: 'ok', or, for a domain placed by the numbering fallback,
    'ok_except_structure_mismatches(n)' with n = the number of recorded mismatches."""
    c = d.get("segments_translation_check", "")
    return c == "ok" or (bool(d.get("mismatches"))
                         and c == f"ok_except_structure_mismatches({len(d['mismatches'])})")


def translate_part(nt: str, starts_at_1: bool) -> tuple[str, str]:
    """Table-11 translation of a codon-aligned part of a CDS; at protein position 1 a start codon -> M."""
    aa = str(Seq(nt).translate(table=GENETIC_CODE))
    if starts_at_1 and nt[:3] in START_CODONS and aa[:1] != "M":
        return "M" + aa[1:], f"first codon {nt[:3]} is an alternative start codon (translated as M)"
    return aa, ""


# --------------------------------------------------------------------------- #
# NCBI: IPG candidates, CDS fetch
# --------------------------------------------------------------------------- #
def _sv(acc: str) -> str:
    return acc.split(".")[0]


def ordered_ipg_candidates(acc: str, rows: list[dict]) -> list[dict]:
    """CDS rows of an IPG group in the order of lib.ncbi_helpers.choose_ipg_row (same key), duplicates dropped."""
    cds_rows = [r for r in rows if r.get("Nucleotide Accession") and r.get("Start")]

    def key(r):   # identical to the key of choose_ipg_row
        return (_sv(r["Protein"]) != _sv(acc), not r.get("Assembly"), r.get("Source") != "RefSeq",
                not r.get("Assembly", "").startswith("GCF_"), r["Nucleotide Accession"])

    srt = sorted(cds_rows, key=key)
    if srt and srt[0] != choose_ipg_row(acc, rows):
        raise RuntimeError(f"{acc}: candidate order disagrees with choose_ipg_row")
    out, seen = [], set()
    for r in srt:
        loc = (r["Nucleotide Accession"], r["Start"], r["Stop"], r["Strand"])
        if loc not in seen:
            seen.add(loc)
            out.append(r)
    return out


def fetch_nuccore_cds(nuc: str, start: int, stop: int, strand: str) -> tuple[str, str]:
    """(sequence, problem) of nuc:start-stop on the given strand ('+' or '-')."""
    if strand not in ("+", "-"):
        return "", f"strand '{strand}'"
    if start > stop:
        return "", f"start {start} > stop {stop}"
    try:
        text = eutils("efetch.fcgi", ext="fasta", db="nuccore", id=nuc, rettype="fasta", retmode="text",
                      seq_start=start, seq_stop=stop, strand=1 if strand == "+" else 2)
    except RuntimeError as err:
        return "", f"efetch failed: {str(err)[:150]}"
    recs = parse_fasta(text)
    if len(recs) != 1:
        return "", f"efetch returned {len(recs)} FASTA records"
    head, seq = recs[0]
    want = f"{nuc}:{start}-{stop}" if strand == "+" else f"{nuc}:c{stop}-{start}"
    if head.split()[0] != want:
        return "", f"FASTA header '{head.split()[0]}' is not '{want}'"
    if len(seq) != stop - start + 1:
        return "", f"length {len(seq)} != {stop - start + 1}"
    return seq, ""


def fetch_nuccore_taxids(accessions: list[str], batch: int = 100) -> dict[str, dict]:
    """{nuc_acc: {taxid, organism}} from the source feature of the nucleotide records: efetch db=nuccore rettype=gb
    retmode=xml seq_start=1 seq_stop=1 (each record truncated to its first base keeps its source feature), POST
    batches. esummary db=nuccore is not used: it rejects many WGS contig accessions ('Invalid uid')."""
    import xml.etree.ElementTree as ET
    out: dict[str, dict] = {}
    for i in range(0, len(accessions), batch):
        chunk = accessions[i:i + batch]
        root = ET.fromstring(eutils("efetch.fcgi", ext="xml", post=True, db="nuccore", id=",".join(chunk),
                                    rettype="gb", retmode="xml", seq_start=1, seq_stop=1))
        for gb in root.findall("GBSeq"):
            taxid = next((q.findtext("GBQualifier_value").split(":", 1)[1] for q in gb.iter("GBQualifier")
                          if q.findtext("GBQualifier_name") == "db_xref"
                          and (q.findtext("GBQualifier_value") or "").startswith("taxon:")), "")
            out[gb.findtext("GBSeq_accession-version") or ""] = {"taxid": taxid,
                                                                  "organism": gb.findtext("GBSeq_organism") or ""}
    return {a: out[a] for a in accessions if a in out}


LOC_RE = re.compile(r"^(complement\()?<?(\d+)\.\.>?(\d+)\)?$")


def fetch_cds_na(acc: str) -> list[dict]:
    """efetch db=protein rettype=fasta_cds_na: CDS records of a protein accession (last resort)."""
    try:
        text = eutils("efetch.fcgi", ext="fasta", db="protein", id=acc, rettype="fasta_cds_na", retmode="text")
    except RuntimeError as err:
        return [{"problem": f"efetch failed: {str(err)[:150]}"}]
    out = []
    for head, seq in parse_fasta(text):
        nuc = re.match(r"lcl\|(.+?)_cds_", head)
        pid = re.search(r"\[protein_id=([^\]]+)\]", head)
        loc = re.search(r"\[location=([^\]]+)\]", head)
        m = LOC_RE.match(loc.group(1)) if loc else None
        out.append({"nuc": nuc.group(1) if nuc else "", "protein_id": pid.group(1) if pid else "",
                    "location": loc.group(1) if loc else "", "seq": seq,
                    "start": int(m.group(2)) if m else None, "stop": int(m.group(3)) if m else None,
                    "strand": ("-" if m.group(1) else "+") if m else ""})
    return out


# --------------------------------------------------------------------------- #
# Helpers for output
# --------------------------------------------------------------------------- #
def fmt_ranges(rs) -> str:
    return ";".join(f"{a}-{b}" for a, b in rs)


def wrap(seq: str) -> str:
    return "\n".join(seq[i:i + FASTA_WIDTH] for i in range(0, len(seq), FASTA_WIDTH))


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for head, seq in records:
            fh.write(f">{head}\n{wrap(seq)}\n")


def write_table(path: Path, columns: list[str], rows: list[dict]) -> None:
    """2026-11-30: result tables are ONE CSV each (lib.common.write_csv: UTF-8 with BOM, CRLF, minimal quoting); every
    value written as text ('' for None). Was write_tsv (tab-separated)."""
    import pandas as pd
    df = pd.DataFrame([{c: ("" if r.get(c) is None else str(r.get(c))) for c in columns} for r in rows],
                      columns=columns, dtype=str)
    write_csv(df, path)


def summary(values: list[int]) -> dict:
    if not values:
        return {"n": 0}
    return {"n": len(values), "min": min(values), "median": statistics.median(values), "max": max(values),
            "sum": sum(values)}


# --------------------------------------------------------------------------- #
# 2026-11-30 (follow-up; the user did not accept 33 domains without a CDS): fallback routes for members whose protein
# has no CDS location in NCBI IPG (status no_ipg_cds) or no NCBI protein at all (no_ncbi_protein). Their genes exist in
# genomes that the IPG route cannot reach: withdrawn RefSeq records, unannotated GenBank WGS, genomes annotated only by
# EnsemblBacteria or PATRIC. Every network call goes through the project's cached, logged clients (lib.common: eutils,
# http_get; genome FASTA files with fetch_binary below, which stores the bytes under data/raw/genomes_cds_fallback/ and
# logs each first retrieval in logs/api_calls.jsonl, because lib.common's client stores text only).
#   0. PDB-chain entries (UniParc entry with PDB cross-references only): the chain sequence is searched as an exact
#      substring of the current hit set; the domain is re-based onto the containing protein (preference: a leaf of the
#      archaellin tree, then an NCBI protein record, then the longest, then the accession) and that protein's CDS is
#      found by the normal IPG route.
#   1. bvbrc_feature: PATRIC cross-references -> BV-BRC genome_feature (contig, start, end, strand) and its nucleotide
#      sequence (feature_sequence by na_sequence_md5); verified by translation (match_cds) and against the GenBank contig
#      (efetch of the same location must return the same bases).
#   2. tblastn_elink_nuccore: NCBI protein accessions (own, hit, UniParc RefSeq/INSDC cross-references incl. inactive)
#      -> elink protein->nuccore -> those nucleotide records.
#   3. tblastn_ensembl_assembly: the genomes Ensembl Bacteria annotated for the protein's taxa (species list of the
#      current Ensembl Bacteria release), downloaded as GenBank genomic FASTA from the NCBI FTP site.
#   4. tblastn_genbank_assembly: NCBI Datasets genome assemblies of the protein's taxa (GenBank and RefSeq, all
#      versions; a GCA and its paired GCF count once; GenBank FASTA used); only taxa with <= MAX_DATASETS_GENOMES genomes
#      (placeholder taxa such as "Thermoplasmata archaeon" have hundreds of metagenome assemblies).
#   Routes 2-4: local tblastn (BLAST+ under tools/) of the full protein against the records / genome; a locus is
#   accepted only if one HSP covers the whole protein without gaps and with at most one mismatch, and the extracted
#   gene (plus its stop codon) passes match_cds (100% identical translation; an alternative start codon read as M; the
#   usual partial-CDS rules). Identical loci in the same genome (paralogues / repeated contigs) are all recorded, the
#   first by (record accession, start) is used. Sources are tried in the order above and genomes in accession order;
#   the first genome with an accepted locus is used. Taxa come from the UniParc cross-references and the tree-leaf
#   table (step 09).
HITS_FASTA = INTERIM / "hits_full.fasta"
LEAF_CSV = RESULTS / "tables" / "tree_leaf_annotations.csv"
STEP11_TSV = INTERIM / "archaellin_records_all.tsv"     # step 11 (read for a summary count only)
FALLBACK_RAW = common.RAW / "genomes_cds_fallback"
FALLBACK_WORK = INTERIM / "cut_domain_nt" / "cds_fallback"
FALLBACK_STATUSES = ("no_ncbi_protein", "no_ipg_cds")
ENSEMBL_SPECIES_URL = "https://ftp.ensemblgenomes.ebi.ac.uk/pub/bacteria/current/species_EnsemblBacteria.txt"
DATASETS_URL = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{taxid}/dataset_report"
DATASETS_PARAMS = {"filters.assembly_source": "all", "filters.assembly_version": "all_assemblies",
                   "page_size": "1000", "tax_exact_match": "true"}
NCBI_FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/all/"
BVBRC_API = "https://www.bv-brc.org/api/"
MAX_DATASETS_GENOMES = 10        # NCBI Datasets genomes per taxon searched (more: not searched, reported)
MAX_ELINK_NUCCORE = 10           # nucleotide records per protein accession (elink)
MAX_NUCCORE_LEN = 20_000_000     # longest nucleotide record fetched through elink
TBLASTN_EVALUE = 1e-10
TBLASTN_FIELDS = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen"
BINARY_DL: dict = {}             # data/raw path -> envelope (url, first-retrieval utc, bytes, sha256)
COMP = str.maketrans("ACGTNRYKMSWBDHV", "TGCANYRMKSWVHDB")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def fetch_binary(url: str) -> Path:
    """Cached binary GET (genome FASTA .fna.gz) -> data/raw/genomes_cds_fallback/<file name>; the sidecar
    <file>.json keeps the URL, first-retrieval UTC, HTTP status, size and sha256; one line in logs/api_calls.jsonl.
    A cached file is re-checked against its sidecar (URL and sha256)."""
    FALLBACK_RAW.mkdir(parents=True, exist_ok=True)
    name = url.rstrip("/").rsplit("/", 1)[-1]
    path, meta = FALLBACK_RAW / name, FALLBACK_RAW / (name + ".json")
    if path.exists() and meta.exists():
        env = json.loads(meta.read_text(encoding="utf-8"))
        if env["url"] != url or sha256_file(path) != env["sha256"]:
            raise RuntimeError(f"cached {path.name} does not match its record {meta.name}")
        RUN_CALLS["genomes_cds_fallback:cached"] += 1
    else:
        last = None
        for attempt in range(6):
            common._OTHER_LIMIT.wait()
            try:
                r = common._SESSION.get(url, timeout=600)
            except requests.RequestException as err:
                last = err
                time.sleep(min(60, 2 ** attempt * 2))
                continue
            if r.status_code in (429, 500, 502, 503, 504):
                last = f"HTTP {r.status_code}"
                time.sleep(min(60, 2 ** attempt * 2))
                continue
            if r.status_code != 200:
                raise RuntimeError(f"GET {url}: HTTP {r.status_code}")
            tmp = FALLBACK_RAW / (name + ".part")
            tmp.write_bytes(r.content)
            tmp.replace(path)
            env = {"url": url, "utc": utcnow(), "status": r.status_code, "bytes": len(r.content),
                   "sha256": sha256_file(path)}
            meta.write_text(json.dumps(env, indent=1), encoding="utf-8")
            common._append_jsonl(common.LOGS / "api_calls.jsonl", {
                "utc": env["utc"], "service": "genomes_cds_fallback", "method": "GET", "url": url, "params": {},
                "status": r.status_code, "cache": str(path.relative_to(ROOT)), "sha256": env["sha256"]})
            RUN_CALLS["genomes_cds_fallback:live"] += 1
            break
        else:
            raise RuntimeError(f"GET {url} failed after retries: {last}")
    BINARY_DL[path.relative_to(ROOT).as_posix()] = env
    return path


def http_json(service: str, url: str, **params):
    return json.loads(common.http_get(service, url, ext="json", **params))


_ENSEMBL: dict | None = None


def ensembl_assemblies(taxid: str) -> list[str]:
    """Assembly accessions that Ensembl Bacteria annotated for this NCBI taxid (species list of its current release,
    cached at the first retrieval)."""
    global _ENSEMBL
    if _ENSEMBL is None:
        lines = common.http_get("ensembl_genomes", ENSEMBL_SPECIES_URL, ext="txt").splitlines()
        hdr = lines[0].lstrip("#").split("\t")
        ti, ai = hdr.index("taxonomy_id"), hdr.index("assembly_accession")
        _ENSEMBL = defaultdict(set)
        for line in lines[1:]:
            f = line.split("\t")
            if len(f) > max(ti, ai) and f[ai].strip():
                _ENSEMBL[f[ti].strip()].add(f[ai].strip())
    return sorted(_ENSEMBL.get(str(taxid), ()))


def datasets_genomes(taxid: str) -> tuple[list[str], int]:
    """NCBI Datasets assemblies of exactly this taxid (GenBank and RefSeq, all versions); one accession per genome
    (the GCA of a GCA/GCF pair). Returns (accessions, number of assemblies reported)."""
    j = http_json("ncbi_datasets", DATASETS_URL.format(taxid=taxid), **DATASETS_PARAMS)
    accs = set()
    for r in j.get("reports", []):
        a, pa = r.get("accession", ""), r.get("paired_accession", "")
        accs.add(a if a.startswith("GCA_") or not pa.startswith("GCA_") else pa)
    return sorted(accs), int(j.get("total_count", len(j.get("reports", []))))


def genome_fasta_url(asm: str) -> tuple[str, str]:
    """(URL of the genomic FASTA of an assembly on the NCBI FTP site, problem)."""
    m = re.match(r"^(GC[AF])_(\d{3})(\d{3})(\d{3})\.\d+$", asm)
    if not m:
        return "", f"accession {asm} not understood"
    folder = f"{NCBI_FTP}{m.group(1)}/{m.group(2)}/{m.group(3)}/{m.group(4)}/"
    try:
        html = common.http_get("ncbi_ftp_genomes", folder, ext="html")
    except RuntimeError as err:
        return "", f"FTP folder {folder} not available ({str(err)[:80]})"
    names = sorted(set(re.findall(rf'href="({re.escape(asm)}_[^"/]+)/?"', html)))
    if len(names) != 1:
        return "", f"{len(names)} FTP folders for {asm}"
    return f"{folder}{names[0]}/{names[0]}_genomic.fna.gz", ""


def read_fasta_records(text: str) -> dict[str, str]:
    """{first word of the header: sequence} (lib.ncbi_helpers.parse_fasta)."""
    return {h.split()[0]: s for h, s in parse_fasta(text)}


def tblastn_loci(prot: str, records: dict[str, str], label: str, qid: str) -> tuple[list[dict], dict]:
    """Verified full-length loci of `prot` in the nucleotide `records` (tblastn, then match_cds). The BLAST database
    of a genome is built once per label under data/interim/cut_domain_nt/cds_fallback/<label>/ (records renamed
    r00001.. so that BLAST does not parse their IDs)."""
    work = FALLBACK_WORK / re.sub(r"[^A-Za-z0-9_-]", "_", label)
    work.mkdir(parents=True, exist_ok=True)
    names = sorted(records)
    idmap = {f"r{k + 1:05d}": n for k, n in enumerate(names)}
    fa = work / "genome.fna"
    text = "".join(f">{rid}\n{wrap(records[n])}\n" for rid, n in idmap.items())
    if not fa.exists() or fa.read_text(encoding="ascii") != text:
        fa.write_text(text, encoding="ascii", newline="\n")
        for old in work.glob("genome.n*"):
            old.unlink()
    if not list(work.glob("genome.n*")):
        # run inside the folder with relative names (as step 21): makeblastdb fails on some absolute Windows paths
        common.run_tool("makeblastdb", ["-in", fa.name, "-dbtype", "nucl", "-out", "genome"], step=STEP, cwd=work)
    q = work / f"query_{qid}.fasta"
    q.write_text(f">{qid}\n{wrap(prot)}\n", encoding="ascii", newline="\n")
    out = work / f"tblastn_{qid}.tsv"
    common.run_tool("tblastn", ["-query", q.name, "-db", "genome", "-db_gencode", GENETIC_CODE, "-seg", "no",
                                "-comp_based_stats", "0", "-evalue", TBLASTN_EVALUE, "-max_target_seqs", 1000,
                                "-max_hsps", 50, "-num_threads", 4, "-outfmt", f"6 {TBLASTN_FIELDS}",
                                "-out", out.name], step=STEP, cwd=work)
    info = {"n_records": len(records), "residues_nt": sum(len(s) for s in records.values()), "n_hsps": 0,
            "n_full_length_hsps": 0}
    loci = []
    for line in out.read_text(encoding="utf-8").splitlines():
        f = dict(zip(TBLASTN_FIELDS.split(), line.split("\t")))
        info["n_hsps"] += 1
        qs, qe, ln, mm, gp = (int(f[k]) for k in ("qstart", "qend", "length", "mismatch", "gapopen"))
        if not (qs == 1 and qe == len(prot) and ln == len(prot) and gp == 0 and mm <= 1):
            continue
        info["n_full_length_hsps"] += 1
        rec = idmap[f["sseqid"]]
        seq = records[rec]
        ss, se = int(f["sstart"]), int(f["send"])
        tries = []
        if ss < se:     # plus strand: the aligned codons, then (if present) the next codon = the stop codon
            for hi in (min(se + 3, len(seq)), se):
                tries.append(("+", ss, hi, seq[ss - 1:hi]))
        else:           # minus strand: gene from ss down to se, stop codon just before se on the record
            for lo in (max(se - 3, 1), se):
                tries.append(("-", lo, ss, revcomp(seq[lo - 1:ss])))
        for strand, lo, hi, nt in tries:
            mt = match_cds(nt, prot)
            if mt["ok"]:
                loci.append({"nuc": rec, "start": lo, "stop": hi, "strand": strand, "nt": nt, "check": mt["label"],
                             "lead": mt["lead"]})
                break
    uniq = {(x["nuc"], x["start"], x["stop"], x["strand"]): x for x in loci}
    loci = [uniq[k] for k in sorted(uniq)]
    info["n_verified_loci"] = len(loci)
    return loci, info


def rebase_host(chain: str, hit_seqs: list[tuple[str, str]], leaf_accs: set[str]) -> tuple[dict | None, list]:
    """Hit proteins that contain a PDB chain sequence exactly (not the chain itself); the preferred one: a leaf of the
    archaellin tree, then an NCBI protein record (not a UniParc ID), then the longest, then the accession."""
    cands = sorted({(acc, s) for acc, s in hit_seqs if chain in s and s != chain})
    if not cands:
        return None, []
    key = lambda c: (c[0] not in leaf_accs, bool(UPI_RE.match(c[0])), -len(c[1]), c[0])  # noqa: E731
    best = sorted(cands, key=key)[0]
    return ({"host_acc": best[0], "host_seq": best[1], "offset": best[1].find(chain),
             "n_occurrences": best[1].count(chain)},
            [{"acc": a, "length": len(s), "offset": s.find(chain), "tree_leaf": a in leaf_accs} for a, s in cands])


def bvbrc_route(pid: str, full: str) -> tuple[dict | None, str]:
    """BV-BRC feature of a PATRIC ID -> verified CDS (translation and the same bases in the GenBank contig)."""
    from urllib.parse import quote
    sel = "patric_id,genome_id,genome_name,accession,start,end,strand,na_sequence_md5,aa_sequence_md5,product"
    feats = json.loads(common.http_get("bvbrc_api", f"{BVBRC_API}genome_feature/?eq(patric_id,{quote(pid, safe='')})"
                                                    f"&select({sel})&http_accept=application/json", ext="json"))
    if len(feats) != 1:
        return None, f"BV-BRC: {len(feats)} features for {pid}"
    ft = feats[0]
    seqs = json.loads(common.http_get("bvbrc_api", f"{BVBRC_API}feature_sequence/?eq(md5,{ft['na_sequence_md5']})"
                                                   "&select(md5,sequence_type,sequence)&http_accept=application/json",
                                      ext="json"))
    if len(seqs) != 1:
        return None, f"BV-BRC: {len(seqs)} sequences for {pid}"
    nt = seqs[0]["sequence"].upper()
    mt = match_cds(nt, full)
    if not mt["ok"]:
        return None, f"BV-BRC {pid}: translation differs ({mt['label']})"
    gen = json.loads(common.http_get("bvbrc_api", f"{BVBRC_API}genome/?eq(genome_id,{ft['genome_id']})"
                                                  "&select(genome_id,genome_name,assembly_accession,genbank_accessions,"
                                                  "taxon_id)&http_accept=application/json", ext="json"))
    asm = gen[0].get("assembly_accession", "") if gen else ""
    # the same bases on the versioned GenBank record
    summ = json.loads(eutils("esummary.fcgi", ext="json", db="nuccore", id=ft["accession"], retmode="json"))
    uids = summ.get("result", {}).get("uids", [])
    nuc = summ["result"][uids[0]].get("accessionversion", "") if uids else ""
    st, sp, strand = int(ft["start"]), int(ft["end"]), ft["strand"]
    gb, problem = fetch_nuccore_cds(nuc, st, sp, strand) if nuc else ("", "no GenBank record")
    if gb.upper() != nt:
        return None, f"BV-BRC {pid}: GenBank {nuc or ft['accession']}:{st}-{sp} differs ({problem or 'other bases'})"
    return ({"route": "fallback_bvbrc_feature", "nt": nt, "check": mt["label"], "lead": mt["lead"], "nuc": nuc,
             "start": st, "stop": sp, "strand": strand, "protein": "", "ipg_id": "", "ipg_n_cds": "",
             "source": "BV-BRC", "assembly": asm, "organism": ft.get("genome_name", ""), "strain": "",
             "n_loci": 1, "loci": [f"{nuc}:{st}-{sp}({strand})"]},
            f"BV-BRC {pid} (genome {ft['genome_id']}, {asm}): translation identical; same bases in GenBank {nuc}")


def tblastn_route(d: dict, records: dict[str, str], label: str, route: str, source: str, assembly: str,
                  protein: str) -> tuple[dict | None, str]:
    loci, info = tblastn_loci(d["full"], records, label, re.sub(r"[^A-Za-z0-9_]", "_", d["domain_id"]))
    if not loci:
        return None, (f"{label}: no verified full-length locus ({info['n_records']} records, {info['n_hsps']} HSPs, "
                      f"{info['n_full_length_hsps']} full-length)")
    x = loci[0]
    where = [f"{y['nuc']}:{y['start']}-{y['stop']}({y['strand']})" for y in loci]
    return ({"route": route, "nt": x["nt"], "check": x["check"], "lead": x["lead"], "nuc": x["nuc"],
             "start": x["start"], "stop": x["stop"], "strand": x["strand"], "protein": protein, "ipg_id": "",
             "ipg_n_cds": "", "source": source, "assembly": assembly, "organism": "", "strain": "",
             "n_loci": len(loci), "loci": where},
            f"{label}: {len(loci)} verified locus/loci"
            + (f" ({'; '.join(where)}; the first is used)" if len(loci) > 1 else ""))


def nuccore_assembly(uid: str) -> str:
    """Genome assembly accession(s) of a nucleotide record (elink nuccore->assembly, esummary assembly)."""
    j = json.loads(eutils("elink.fcgi", ext="json", dbfrom="nuccore", db="assembly", id=uid, retmode="json"))
    auids = sorted({u for ls in j.get("linksets", [{}])[0].get("linksetdbs", []) for u in ls.get("links", [])}, key=int)
    if not auids:
        return ""
    summ = json.loads(eutils("esummary.fcgi", ext="json", db="assembly", id=",".join(auids), retmode="json"))["result"]
    return ";".join(sorted({summ[u].get("assemblyaccession", "") for u in auids} - {""}))


def cds_fallback(d: dict, leaf_taxid: dict[str, str]) -> tuple[dict | None, list[str]]:
    """Try the fallback routes 1-4 for one member; returns (CDS record or None, what was tried)."""
    tried = []
    xs = [parse_xref(x) for x in get_upi_info(d["uniparc_id"])["xrefs"]] if d.get("uniparc_id") else []
    # 1. BV-BRC
    for pid in sorted({x["id"] for x in xs if x["db"] == "PATRIC"}):
        res, msg = bvbrc_route(pid, d["full"])
        tried.append(msg)
        if res:
            return res, tried
    # 2. elink protein -> nuccore
    accs = []
    if d["kind"] == "ncbi":
        accs.append(d["protein_id"])
    if d.get("hit_protein_acc") and NCBI_PROT_RE.match(d["hit_protein_acc"].upper()):
        accs.append(d["hit_protein_acc"])
    accs += [x["versioned"] for x in sorted(xs, key=lambda x: (not x["active"], x["kind"] != "refseq", x["versioned"]))
             if x["kind"] in ("refseq", "insdc")]
    accs = list(dict.fromkeys(accs))
    for acc in accs:
        j = json.loads(eutils("elink.fcgi", ext="json", dbfrom="protein", db="nuccore", id=acc, retmode="json"))
        uids = sorted({u for ls in j.get("linksets", [{}])[0].get("linksetdbs", []) if ls.get("linkname") == "protein_nuccore"
                       for u in ls.get("links", [])}, key=int)
        if not uids:
            tried.append(f"elink {acc} -> nuccore: none")
            continue
        summ = json.loads(eutils("esummary.fcgi", ext="json", db="nuccore", id=",".join(uids[:MAX_ELINK_NUCCORE]),
                                 retmode="json"))["result"]
        use = [u for u in uids[:MAX_ELINK_NUCCORE] if int(summ[u].get("slen", 0)) <= MAX_NUCCORE_LEN]
        records = {}
        for u in use:
            records.update(read_fasta_records(eutils("efetch.fcgi", ext="fasta", db="nuccore", id=u, rettype="fasta",
                                                     retmode="text")))
        res, msg = tblastn_route(d, records, f"elink_{acc}", "fallback_tblastn_elink_nuccore",
                                 "elink protein->nuccore", "", acc)
        tried.append(f"elink {acc} -> nuccore {','.join(summ[u].get('accessionversion', u) for u in use)}: {msg}")
        if res:
            uid = {summ[u].get("accessionversion", ""): u for u in use}.get(res["nuc"], "")
            res["assembly"] = nuccore_assembly(uid) if uid else ""     # the assembly of the record used
            return res, tried
    # 3./4. genome assemblies of the protein's taxa
    taxa = sorted({x["taxid"] for x in xs if x["taxid"]} | ({leaf_taxid[d["hit_protein_acc"]]}
                                                             if leaf_taxid.get(d.get("hit_protein_acc", "")) else set()),
                  key=int)
    ens_src = any(x["db"] == "EnsemblBacteria" for x in xs)
    plan = []
    for t in taxa:
        for a in ensembl_assemblies(t):
            plan.append(("fallback_tblastn_ensembl_assembly", f"Ensembl Bacteria assembly (taxid {t})", a))
    for t in taxa:
        accs_t, n_rep = datasets_genomes(t)
        if len(accs_t) > MAX_DATASETS_GENOMES:
            tried.append(f"NCBI Datasets taxid {t}: {len(accs_t)} genomes ({n_rep} assemblies) > {MAX_DATASETS_GENOMES}, "
                         "not searched")
            continue
        for a in accs_t:
            plan.append(("fallback_tblastn_genbank_assembly", f"NCBI Datasets assembly (taxid {t})", a))
    if not ens_src:     # Ensembl-listed genomes first only when the protein is an Ensembl Bacteria entry
        plan.sort(key=lambda p: p[0] != "fallback_tblastn_genbank_assembly")
    seen = set()
    for route, source, asm in plan:
        if asm in seen:
            continue
        seen.add(asm)
        url, problem = genome_fasta_url(asm)
        if not url:
            tried.append(f"{asm}: {problem}")
            continue
        records = read_fasta_records(gzip.decompress(fetch_binary(url).read_bytes()).decode("ascii", errors="replace"))
        res, msg = tblastn_route(d, records, asm, route, source, asm, "")
        tried.append(f"{source} {asm}: {msg}")
        if res:
            return res, tried
    if not taxa:
        tried.append("no taxid for a genome search")
    elif not plan:
        tried.append(f"no genome assembly to search for taxid(s) {', '.join(taxa)}")
    return None, tried


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main() -> None:
    global log
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ids", help="comma-separated domain IDs (case-insensitive) to process (test run)")
    ap.add_argument("--limit", type=int, help="process only the first N domains in output order (test run)")
    args = ap.parse_args()
    subset = bool(args.ids or args.limit)
    log = get_logger(STEP)
    log_file = next((h.baseFilename for h in log.handlers if hasattr(h, "baseFilename")), "")
    log.info("log file: %s", log_file)
    t0 = time.time()

    # ---------------- inputs and their consistency ----------------
    # 2026-11-30 re-run: cluster file and folder from config; current step-15 / step-09 tables (no archived inputs)
    clusters, csv_info, clist = read_clusters()       # 2026-12-02: shared loader (lib.cluster_list)
    members = [m for c in clusters for m in c["members"]]
    files, folder_info = inventory_folder(clist)
    zip_cmp = compare_zip(files)
    tree_map, tree_info = read_tree_members(clusters)
    step15_prov = manifest_records(STEP15_MANIFEST, STEP15_CSV)
    log.info("cluster file %s: %d clusters, %d members (ID types %s)", csv_info["file"], csv_info["n_clusters"],
             csv_info["n_members"], csv_info.get("member_id_types"))
    log.info("CHECK files vs cluster-file members: %d PDB files == %d members (case-insensitive) -> OK; stem case "
             "differs from the cluster file for %d", folder_info["n_pdb_files"], folder_info["n_csv_members"],
             len(folder_info["stem_case_differs_from_csv"]))
    log.info("CHECK step-09 member table: one row per member, same cluster -> OK (%d members; tree status %s; "
             "manifest records the current file: %s)", tree_info["members_matched"], tree_info["tree_status"],
             tree_info["provenance"].get("manifest_records_current_sha256"))
    log.info("step-15 table %s: manifest records the current file: %s", STEP15_CSV.name,
             step15_prov.get("manifest_records_current_sha256"))
    if not zip_cmp["zip_present"]:    # 2026-11-15 rerun: zip comparison optional
        log.info("CHECK zip vs folder: zip not present (%s) -> comparison skipped", ZIP_IN.name)
    else:
        zip_ok = not any(zip_cmp[k] for k in ("only_in_zip", "only_in_folder", "size_differs", "crc32_differs"))
        log.info("CHECK zip vs folder: %d zip files, %d folder files; only in zip %d, only in folder %d, size differs "
                 "%d, CRC32 differs %d -> %s", zip_cmp["n_zip_files"], zip_cmp["n_folder_files"],
                 len(zip_cmp["only_in_zip"]), len(zip_cmp["only_in_folder"]), len(zip_cmp["size_differs"]),
                 len(zip_cmp["crc32_differs"]), "identical" if zip_ok else "DIFFERENT")

    # ---------------- domains in output order ----------------
    domains = []
    for c in clusters:
        for m in c["members"]:
            u = m.upper()
            if UPI_RE.match(u):
                kind = "uniparc"
            elif NCBI_PROT_RE.match(u):
                kind = "ncbi"
            else:
                raise SystemExit(f"member {m!r} is neither a UniParc ID nor an NCBI protein accession")
            domains.append({"domain_id": m, "kind": kind, "norm": u, "cluster_id": c["cluster_id"],
                            "cluster_size": len(c["members"]),
                            "is_cluster_representative": "yes" if m == c["representative"] else "no",
                            "member_id_type": member_id_type(m), **tree_map[m],     # 2026-11-30
                            "notes": [], "status": ""})
    if subset:
        if args.ids:
            want = {x.strip().lower() for x in args.ids.split(",") if x.strip()}
            unknown = want - {d["domain_id"].lower() for d in domains}
            if unknown:
                raise SystemExit(f"--ids not in the CSV: {sorted(unknown)}")
            domains = [d for d in domains if d["domain_id"].lower() in want]
        if args.limit:
            domains = domains[:args.limit]
        log.info("TEST RUN on %d domains: %s", len(domains), ", ".join(d["domain_id"] for d in domains))
    log.info("ID types: %s", dict(Counter(d["kind"] for d in domains)))

    # ---------------- PDB files ----------------
    for d in domains:
        f = files[d["domain_id"]]
        p = read_pdb(f["path"])
        d.update(pdb=p, pdb_file=f["name"], pdb_sha256=f["sha256"], n_models=p["n_models"],
                 seqres_len=len(p["seqres"]), structure_n_residues=len(p["residues"]))
        if p["n_models"] > 1:
            d["notes"].append(f"{p['n_models']} MODELs; model 1 used")
        if len(p["chains"]) > 1:
            d["notes"].append(f"model 1 has chains {''.join(p['chains'])}; chain {p['chains'][0]} used")
        if p["nonstd"]:
            d["notes"].append("non-standard residues: " + ", ".join(f"{k} x{v}" for k, v in p["nonstd"].items()))
        if not p["residues"]:
            d["status"] = "no_ca_residues"

    # ---------------- full-length sequences ----------------
    for d in [d for d in domains if d["kind"] == "uniparc"]:
        info = get_upi_info(d["norm"])
        d["protein_id"] = d["norm"]
        d["uniparc_id"] = d["norm"] if info["found"] else ""
        d["full"] = info["seq"]
        if not info["found"]:
            d["status"] = d["status"] or "no_uniparc_entry"
    ncbi_doms = [d for d in domains if d["kind"] == "ncbi"]
    if ncbi_doms:
        prot = fetch_protein_fasta(sorted({_sv(d["norm"]) for d in ncbi_doms}))
        for d in ncbi_doms:
            rec = prot.get(_sv(d["norm"]))
            if not rec:
                d.update(protein_id=d["norm"], uniparc_id="", full="")
                d["status"] = d["status"] or "ncbi_protein_not_found"
                continue
            d.update(protein_id=rec["acc"], full=rec["seq"], ncbi_title=rec["title"])
            acc = _sv(rec["acc"])
            # UniParc entry of the NCBI protein (step 15's lookup), accepted only with the identical sequence
            cand = [r["uniParcId"] for r in uniparc_search_upis(f"dbid:{acc}")]
            ok = [u for u in cand if get_upi_info(u)["seq"] == rec["seq"]
                  and any(x["id"] == acc for x in map(parse_xref, get_upi_info(u)["xrefs"]))]
            how = "dbid"
            if not ok:
                hit = [r["uniParcId"] for r in uniparc_search_upis(f"checksum:{crc64(rec['seq']).replace('CRC-', '')}")]
                ok, how = [u for u in hit if get_upi_info(u)["seq"] == rec["seq"]], "crc64"
            d["uniparc_id"] = ok[0] if ok else ""
            d["notes"].append(f"NCBI protein {rec['acc']} '{rec['title']}'"
                              + (f"; UniParc {ok[0]} (identical sequence, found by {how})" if ok else
                                 "; no UniParc entry with the identical sequence"))
    log.info("full sequences: %d/%d", sum(1 for d in domains if d.get("full")), len(domains))

    # ---------------- 2026-11-30: PDB-chain entries re-based onto the hit protein that contains them ----------------
    hit_seqs = [(h.split()[0], q) for h, q in parse_fasta(HITS_FASTA.read_text(encoding="utf-8"))]
    leaf_tab = read_csv_table(LEAF_CSV)
    leaf_accs = set(leaf_tab["protein_acc"])
    leaf_taxid = dict(zip(leaf_tab["protein_acc"], leaf_tab["taxid"]))
    rebased = {}
    for d in domains:
        if d["kind"] != "uniparc" or not d.get("full") or d["status"]:
            continue
        xs = [parse_xref(x) for x in get_upi_info(d["uniparc_id"])["xrefs"]]
        if not xs or any(x["db"] != "PDB" for x in xs):
            continue
        host, cands = rebase_host(d["full"], hit_seqs, leaf_accs)
        d["rebase_candidates"] = cands
        if host is None:
            d["notes"].append("PDB-chain entry; no hit protein contains the chain sequence")
            continue
        others = ", ".join(f"{c['acc']} ({c['length']} aa, offset {c['offset']}{', tree leaf' if c['tree_leaf'] else ''})"
                           for c in cands if c["acc"] != host["host_acc"])
        d["notes"].append(f"UniParc entry with PDB cross-references only (chain, {len(d['full'])} aa): re-based onto hit "
                          f"protein {host['host_acc']} ({len(host['host_seq'])} aa), which contains the chain sequence "
                          f"exactly at residue {host['offset'] + 1}; coordinates, protein and CDS are those of "
                          f"{host['host_acc']}" + (f"; also contained in {others}" if others else ""))
        d.update(full=host["host_seq"], protein_id=host["host_acc"], protein_rebased_to=host["host_acc"],
                 rebase=host)
        rebased[d["domain_id"]] = {"host": host["host_acc"], "offset": host["offset"], "candidates": cands}
    log.info("PDB-chain entries re-based: %s", {k: v["host"] for k, v in rebased.items()})

    # ---------------- SEQRES and placement ----------------
    for d in domains:
        full, p = d.get("full", ""), d["pdb"]
        d["full_len_aa"] = len(full) if full else ""
        if full:
            sr = p["seqres"]
            d["seqres_vs_full"] = ("identical" if sr == full else "seqres_substring_of_full" if sr and sr in full
                                   else "differs")
            if d["seqres_vs_full"] != "identical":
                d["notes"].append(f"SEQRES ({len(sr)} aa) is {'a substring of' if sr in full else 'not identical to'} "
                                  f"the full sequence ({len(full)} aa)")
        if d["status"]:
            continue
        pl = place_domain(p["residues"], full, p["seqres"])
        d["notes"] += pl["note"]
        if pl["status"]:
            d["status"] = pl["status"]
            continue
        pos = pl["positions"]
        segs = runs(pos)
        gaps = [(a[1] + 1, b[0] - 1) for a, b in zip(segs, segs[1:])]
        d.update(placement_method=pl["method"], numbering_offset=pl["offset"], positions=pos, segs=segs,
                 gap_ranges=gaps, n_segments=len(segs), segments=fmt_ranges(segs), gaps=fmt_ranges(gaps),
                 n_gap_residues=sum(b - a + 1 for a, b in gaps), domain_start=pos[0], domain_end=pos[-1])
        d["domain_span_len_aa"] = pos[-1] - pos[0] + 1
        assert d["domain_span_len_aa"] == len(pos) + d["n_gap_residues"]
        # 2026-11-16 prep: the structure equals the protein at every placed position except the recorded mismatches
        # (none for the exact methods; was: assert full at positions == structure)
        diff = [(i, r[3], full[i - 1]) for i, r in zip(pos, p["residues"]) if full[i - 1] != r[3]]
        assert diff == pl["mismatches"] and len(diff) <= MAX_STRUCTURE_MISMATCHES, (d["domain_id"], diff)
        assert not diff or pl["method"] == f"numbering_{len(diff)}_mismatch", (d["domain_id"], pl["method"])
        d["mismatches"] = diff
        d["structure_mismatches"] = ";".join(f"{i}:structure={a}:protein={f}" for i, a, f in diff)
        n_file_segs = len(file_segments(p["residues"]))
        if pl["method"] != "numbering" and not diff:     # 2026-11-16 prep: the fallback uses full-length numbering
            sr = p["seqres"]
            nums = [r[1] for r in p["residues"]]
            sr_ok = all(1 <= n <= len(sr) and sr[n - 1] == r[3] for n, r in zip(nums, p["residues"]))
            d["notes"].append(f"residue numbers {nums[0]}-{nums[-1]} are not full-length positions "
                              f"(placed by {pl['method']}, offset {pl['offset']}); numbering "
                              f"{'matches' if sr_ok else 'does not match'} the file's SEQRES")
        if n_file_segs != len(segs):
            d["notes"].append(f"{n_file_segs} numbering segments in the file, {len(segs)} in full-length positions")
    # diagnostics for placement failures (nothing is re-assigned): best local alignment with the own protein, and
    # the other members of this run whose full sequence contains the structure exactly.
    # 2026-11-16 prep: domains placed by the 1-mismatch fallback get the same other-member detection, recorded in the
    # note only (their status is not changed: the own protein comes first)
    for d in domains:
        fallback = bool(d.get("mismatches"))
        if d["status"] not in ("no_exact_placement", "ambiguous_placement") and not fallback:
            continue
        res_ = d["pdb"]["residues"]
        seq, nums = "".join(r[3] for r in res_), [r[1] for r in res_]
        if not fallback:
            aln = LOCAL_ALIGNER.align(d["full"], seq)[0]
            ident = sum(1 for (a0, a1), (b0, b1) in zip(*aln.aligned) for k in range(a1 - a0)
                        if d["full"][a0 + k] == seq[b0 + k])
            d["notes"].append(f"best local alignment with the own protein: {ident}/{len(seq)} structure residues "
                              f"identical (full-length positions {aln.aligned[0][0][0] + 1}-{aln.aligned[0][-1][1]})")
        other, other_pos = [], []
        for o in domains:
            f2 = o.get("full", "")
            if o is d or not f2 or f2 == d["full"]:
                continue
            if all(1 <= n <= len(f2) and f2[n - 1] == a for n, a in zip(nums, seq)):
                other.append(f"{o['domain_id']} (cluster {o['cluster_id']}, residue numbers included)")
                other_pos.append(f"{o['domain_id']} (cluster {o['cluster_id']}) positions {nums[0]}-{nums[-1]} "
                                 "(at the file's residue numbers)")
            elif seq in f2:
                other.append(f"{o['domain_id']} (cluster {o['cluster_id']}, at {f2.find(seq) + 1})")
                other_pos.append(f"{o['domain_id']} (cluster {o['cluster_id']}) positions {f2.find(seq) + 1}-"
                                 f"{f2.find(seq) + len(seq)} (as a contiguous substring)")
        if other and fallback:
            d["notes"].append("structure identical to " + "; ".join(other_pos) + " (the file is placed in its own "
                              "protein with the recorded mismatch; not re-assigned)")
        elif other:
            d["status"] = "structure_matches_other_member"
            d["notes"].append("the structure in this file matches exactly the full sequence of member(s) "
                              + "; ".join(other) + " (not re-assigned)")
    log.info("placement: %s; status so far: %s", dict(Counter(d.get("placement_method", "") for d in domains)),
             dict(Counter(d["status"] for d in domains)))

    # ---------------- NCBI protein accessions of each UniParc entry ----------------
    xref_taxids = set()
    for d in domains:
        if d.get("uniparc_id"):
            for x in map(parse_xref, get_upi_info(d["uniparc_id"])["xrefs"]):
                if x["active"] and x["kind"] in ("insdc", "refseq") and x["taxid"]:
                    xref_taxids.add(x["taxid"])
    xtax = fetch_taxonomy(sorted(xref_taxids, key=int)) if xref_taxids else {}
    archaeal = {t for t in xref_taxids if "Archaea" in (xtax.get(t, {}).get("lineage", "")).split("; ")}
    log.info("cross-reference taxids: %d (%d archaeal, %d without taxonomy record)", len(xref_taxids), len(archaeal),
             len(xref_taxids - set(xtax)))
    xref_db_counts = Counter()
    for d in domains:
        accs, pool_kind = [], ""
        if d.get("uniparc_id"):
            xs = [parse_xref(x) for x in get_upi_info(d["uniparc_id"])["xrefs"]]
            xref_db_counts.update(x["db"] for x in xs)
            act = [x for x in xs if x["active"] and x["kind"] in ("insdc", "refseq")]
            arch = [x for x in act if x["taxid"] in archaeal]
            pool = arch or act
            pool_kind = "archaeal" if arch else "all_active" if act else ""
            accs = list(dict.fromkeys(x["versioned"] for x in sorted(
                pool, key=lambda x: (x["kind"] != "refseq", not x["id"].startswith("WP_"), x["versioned"]))))
        if d["kind"] == "ncbi" and d.get("full"):
            accs = [d["protein_id"]] + [a for a in accs if _sv(a) != _sv(d["protein_id"])]
        if d.get("rebase") and NCBI_PROT_RE.match(d["rebase"]["host_acc"].upper()):   # 2026-11-30
            accs = [d["rebase"]["host_acc"]] + [a for a in accs if _sv(a) != _sv(d["rebase"]["host_acc"])]
        d["ncbi_accs"] = accs
        d["n_insdc"] = sum(1 for a in accs if not REFSEQ_RE.match(a))
        d["n_refseq"] = sum(1 for a in accs if REFSEQ_RE.match(a))
        if pool_kind == "all_active":
            d["notes"].append("no archaeal NCBI cross-reference; all active ones used")
        if not accs and not d["status"]:
            d["status"] = "no_ncbi_protein"

    # cross-check: step 03b's UniParc -> NCBI accession (hits.tsv), same rule
    hits_check = Counter()
    if HITS_TSV.exists():    # 2026-11-30: the current data/interim/hits.tsv (members that are not hits: not compared)
        with open(HITS_TSV, encoding="utf-8") as fh:
            mapped = {r["upi"]: r["ncbi_protein_acc_mapped"] for r in csv.DictReader(fh, delimiter="\t")
                      if r.get("upi") and r.get("ncbi_protein_acc_mapped")}
        for d in domains:
            if d["kind"] == "uniparc" and d["uniparc_id"] in mapped and d["ncbi_accs"]:
                same = mapped[d["uniparc_id"]] == d["ncbi_accs"][0]
                hits_check["same" if same else "different"] += 1
                if not same:
                    HITS_DIFF[d["domain_id"]] = f"hits.tsv {mapped[d['uniparc_id']]}, step 18 {d['ncbi_accs'][0]}"
    log.info("first NCBI accession vs hits.tsv ncbi_protein_acc_mapped (same UniParc ID): %s", dict(hits_check))

    # ---------------- IPG ----------------
    # (also for domains whose placement failed: their CDS is still reported)
    todo = [d for d in domains if d.get("full") and d["ncbi_accs"]]
    ipg_rows: dict[str, list[dict]] = {}
    k = 0
    pending = list(todo)
    while pending:
        queries = sorted({d["ncbi_accs"][k] for d in pending})
        got = fetch_ipg_rows(queries)
        ipg_rows.update(got)
        nxt, n_res = [], 0
        for d in pending:
            acc = d["ncbi_accs"][k]
            if any(r.get("Nucleotide Accession") and r.get("Start") for r in got.get(acc, [])):
                d["ipg_query_acc"] = acc
                n_res += 1
                if k:
                    d["notes"].append(f"IPG: no CDS location for {', '.join(d['ncbi_accs'][:k])}; queried {acc}")
            elif k + 1 < len(d["ncbi_accs"]):
                nxt.append(d)
        log.info("IPG pass %d: %d accessions queried, %d proteins resolved, %d go to the next accession", k + 1,
                 len(queries), n_res, len(nxt))
        pending, k = nxt, k + 1

    # ---------------- CDS ----------------
    cds_memo: dict[tuple, dict] = {}
    for i, d in enumerate(todo, 1):
        full = d["full"]
        mk = (full, d.get("ipg_query_acc", ""), tuple(d["ncbi_accs"]))
        if mk not in cds_memo:
            tried, found, skipped = [], None, ""
            q = d.get("ipg_query_acc")
            if q:
                rows = ipg_rows[q]
                cands = ordered_ipg_candidates(q, rows)
                n_cds = sum(1 for r in rows if r.get("Nucleotide Accession"))
                for r in cands[:CANDIDATE_CAP]:
                    st, sp = int(r["Start"]), int(r["Stop"])
                    nt, problem = fetch_nuccore_cds(r["Nucleotide Accession"], st, sp, r["Strand"])
                    mt = match_cds(nt, full) if nt else {"ok": False, "label": problem, "lead": 0}
                    tried.append(f"{r['Nucleotide Accession']}:{st}-{sp}({r['Strand']}) {mt['label']}")
                    if mt["ok"]:
                        found = {"route": "ipg", "row": r, "nt": nt, "check": mt["label"], "lead": mt["lead"],
                                 "nuc": r["Nucleotide Accession"],
                                 "start": st, "stop": sp, "strand": r["Strand"], "protein": r["Protein"],
                                 "ipg_id": r["Id"], "ipg_n_cds": n_cds, "source": r["Source"],
                                 "assembly": r.get("Assembly", ""), "organism": r.get("Organism", ""),
                                 "strain": r.get("Strain", "")}
                        break
                if not found and len(cands) > CANDIDATE_CAP:
                    skipped = f"{len(cands) - CANDIDATE_CAP} further IPG locations not tried (cap {CANDIDATE_CAP})"
            if not found:
                for acc in [a for a in d["ncbi_accs"] if not REFSEQ_RE.match(a)][:CDS_NA_CAP]:
                    for rec in fetch_cds_na(acc):
                        if rec.get("problem"):
                            tried.append(f"fasta_cds_na {acc}: {rec['problem']}")
                            continue
                        if _sv(rec["protein_id"]) != _sv(acc):
                            continue
                        mt = match_cds(rec["seq"], full)
                        tried.append(f"fasta_cds_na {acc} {rec['nuc']} {rec['location']} {mt['label']}")
                        if mt["ok"]:
                            found = {"route": "protein_fasta_cds_na", "nt": rec["seq"], "check": mt["label"],
                                     "lead": mt["lead"],
                                     "nuc": rec["nuc"], "start": rec["start"], "stop": rec["stop"],
                                     "strand": rec["strand"], "protein": rec["protein_id"], "ipg_id": "",
                                     "ipg_n_cds": "", "source": "INSDC", "assembly": "", "organism": "",
                                     "strain": "", "location": rec["location"]}
                            break
                    if found:
                        break
            cds_memo[mk] = {"found": found, "tried": tried, "skipped": skipped}
        res = cds_memo[mk]
        d["cds"] = res["found"]
        d["cds_candidates_tried"] = len(res["tried"])
        if res["found"] is None:
            if not d["status"]:
                d["status"] = "no_verified_cds" if res["tried"] else "no_ipg_cds"
            d["notes"].append("no verified CDS; candidates: " + " | ".join(res["tried"] + [res["skipped"]])
                              if res["tried"] else "no IPG CDS location and no fasta_cds_na record")
        elif len(res["tried"]) > 1:
            d["notes"].append(f"CDS: {len(res['tried']) - 1} earlier candidate(s) rejected: "
                              + " | ".join(res["tried"][:-1]))
        if i % 50 == 0:
            log.info("  CDS %d/%d (%s)", i, len(todo), dict(RUN_CALLS))

    # ---------------- 2026-11-30: CDS fallback (no NCBI protein / no IPG CDS location) ----------------
    fallback = {}
    for d in domains:
        if d["status"] not in FALLBACK_STATUSES or "segs" not in d:
            continue
        before = d["status"]
        res, tried = cds_fallback(d, leaf_taxid)
        d["cds_fallback"] = f"{before}: " + " | ".join(tried)
        fallback[d["domain_id"]] = {"status_before": before, "recovered": bool(res),
                                    "route": res["route"] if res else "", "tried": tried}
        if res:
            d["cds"] = res
            d["cds_candidates_tried"] = len(tried)
            d["cds_n_identical_loci"] = res["n_loci"]
            d["cds_identical_loci"] = ";".join(res["loci"])
            d["status"] = ""
            d["notes"].append(f"CDS found by the fallback route {res['route']} (status of the IPG route: {before})")
        log.info("  fallback %s (%s): %s", d["domain_id"], before, res["route"] if res else "not recovered")
    log.info("CDS fallback: %d of %d recovered: %s", sum(v["recovered"] for v in fallback.values()), len(fallback),
             dict(Counter(v["route"] or "not recovered" for v in fallback.values())))

    # ---------------- domain nucleotides ----------------
    for d in domains:
        c = d.get("cds")
        if not c:
            continue
        nt, full, lead = c["nt"], d["full"], c["lead"]
        d.update(ncbi_protein_used=c["protein"], ipg_id=c["ipg_id"], ipg_n_cds=c["ipg_n_cds"], cds_source=c["source"],
                 assembly=c["assembly"], nuc_acc=c["nuc"], cds_start=c["start"], cds_stop=c["stop"],
                 strand=c["strand"], cds_route=c["route"], cds_len_nt=len(nt), cds_translation_check=c["check"],
                 cds_codon_start=lead + 1, organism=c["organism"], strain=c["strain"])
        if c["route"] == "protein_fasta_cds_na":
            d["notes"].append(f"CDS from protein fasta_cds_na of {c['protein']} (location {c['location']})")
        if c["check"] == "ok" and nt[:3] != "ATG":
            d["notes"].append(f"CDS start codon {nt[:3]}")
        n_amb_cds = sum(1 for b in nt if b not in "ACGT")
        if n_amb_cds:
            d["notes"].append(f"CDS has {n_amb_cds} ambiguous (non-ACGT) bases")
        if d["status"] or "segs" not in d:      # placement failed: CDS reported, no domain nucleotides
            continue
        s, e = d["domain_start"], d["domain_end"]

        def codons(a: int, b: int) -> str:
            """Codons of protein positions a..b; an incomplete last codon of a 3'-partial CDS is padded with N."""
            part = nt[lead + (a - 1) * 3:lead + b * 3]
            return part + "N" * ((b - a + 1) * 3 - len(part))

        # positions on the CDS as fetched (1-based; codon_start offset 'lead' included; clipped to the CDS)
        ds, de = lead + (s - 1) * 3 + 1, min(lead + e * 3, len(nt))
        span = codons(s, e)
        if lead + e * 3 > len(nt):
            d["notes"].append(f"domain ends in the incomplete last codon of a 3'-partial CDS (padded with "
                              f"{lead + e * 3 - len(nt)} N)")
        aa, n1 = translate_part(span, s == 1 and lead == 0)
        expected = full[s - 1:e]
        d["domain_translation_check"] = "ok" if aa == expected else f"differs({first_diff(aa, expected)})"
        seg_nt = "".join(codons(a, b) for a, b in d["segs"])
        seg_aa, _ = translate_part(seg_nt, d["segs"][0][0] == 1 and lead == 0)
        struct = "".join(r[3] for r in d["pdb"]["residues"])
        if d["mismatches"]:
            # 2026-11-16 prep: numbering fallback. The segment codons must translate to the OWN protein at the modelled
            # positions, and differ from the structure exactly at the recorded mismatch position(s)
            own = "".join(full[i - 1] for i in d["positions"])
            vs_struct = [(i, a, b) for i, a, b in zip(d["positions"], struct, seg_aa) if a != b]
            d["segments_translation_check"] = (
                f"ok_except_structure_mismatches({len(d['mismatches'])})"
                if seg_aa == own and vs_struct == d["mismatches"] else f"differs({first_diff(seg_aa, own)})")
        else:
            d["segments_translation_check"] = "ok" if seg_aa == struct else f"differs({first_diff(seg_aa, struct)})"
        if n1:
            d["notes"].append(n1)
        acgt = sum(span.count(b) for b in "ACGT")
        d.update(span_nt=span, span_aa=aa, seg_nt=seg_nt, domain_cds_nt_start=ds, domain_cds_nt_end=de,
                 domain_span_len_nt=len(span), domain_ambiguous_nt=len(span) - acgt,
                 domain_gc=f"{(span.count('G') + span.count('C')) / acgt:.4f}" if acgt else "")
        if len(span) != acgt:
            d["notes"].append(f"domain span has {len(span) - acgt} ambiguous bases (GC computed over A/C/G/T only)")
        if c["start"] and c["stop"] and c["strand"] in ("+", "-") and c["stop"] - c["start"] + 1 == len(nt):
            if c["strand"] == "+":
                gs, ge = c["start"] + ds - 1, c["start"] + de - 1
            else:
                gs, ge = c["stop"] - de + 1, c["stop"] - ds + 1
            d.update(domain_genomic_start=gs, domain_genomic_end=ge)
        else:
            d["notes"].append("domain genomic coordinates not given (CDS location is not a simple range)")
        if d["domain_translation_check"] == "ok" and segments_check_ok(d):     # 2026-11-16 prep: helper
            d["status"] = "ok"
        else:
            d["status"] = "domain_translation_mismatch"

    # ---------------- taxonomy ----------------
    # organism of the chosen CDS = taxid of its nucleotide record (source feature). The protein's own taxid is kept
    # as protein_taxid: for RefSeq WP_ proteins (non-redundant across genomes) NCBI assigns the lowest common
    # ancestor of all genomes that encode it, e.g. a family, so it is not the organism of the chosen CDS.
    prots = sorted({d["ncbi_protein_used"] for d in domains if d.get("ncbi_protein_used")})
    ptax = fetch_protein_taxids(prots) if prots else {}
    nucs = sorted({d["nuc_acc"] for d in domains if d.get("nuc_acc")})
    ntax = fetch_nuccore_taxids(nucs) if nucs else {}
    for d in domains:
        if d.get("cds"):        # 2026-11-30: was d.get("ncbi_protein_used") (fallback CDSs may have no NCBI protein)
            d["protein_taxid"] = ptax.get(d["ncbi_protein_used"], {}).get("taxid", "") if d["ncbi_protein_used"] else ""
            nt_ = ntax.get(d["nuc_acc"], {})
            d["taxid"] = nt_.get("taxid") or d["protein_taxid"]
            d["taxid_source"] = "nucleotide_record" if nt_.get("taxid") else "protein" if d["taxid"] else ""
            if not nt_.get("taxid"):
                d["notes"].append(f"no taxid for {d['nuc_acc']}; protein taxid used" if d["taxid"] else
                                  f"no taxid for {d['nuc_acc']} or {d['ncbi_protein_used'] or 'its protein'}")
            if not d.get("organism"):
                d["organism"] = nt_.get("organism") or ptax.get(d["ncbi_protein_used"], {}).get("organism", "")
            elif nt_.get("organism") and nt_["organism"] != d["organism"]:
                d["organism_differs_from_nucleotide_record"] = True
                d["notes"].append(f"IPG organism '{d['organism']}', nucleotide record organism '{nt_['organism']}'")
    taxids = sorted({d["taxid"] for d in domains if d.get("taxid")} |
                    {d["protein_taxid"] for d in domains if d.get("protein_taxid")}, key=int)
    tax = fetch_taxonomy(taxids) if taxids else {}
    for d in domains:
        if not d.get("taxid"):
            continue
        ranks = tax.get(d["taxid"], {}).get("ranks", {})
        for rk in ("phylum", "class", "order", "family", "genus", "species"):
            d[rk] = ranks.get(rk, "")
        if d["protein_taxid"] and d["protein_taxid"] != d["taxid"]:
            pr = tax.get(d["protein_taxid"], {})
            d["notes"].append(f"protein taxid {d['protein_taxid']} ({pr.get('rank', '?')} {pr.get('name', '?')}) differs "
                              f"from the nucleotide record's taxid {d['taxid']}")

    # ---------------- step-15 cross-check ----------------
    s15_rows = []
    if STEP15_CSV.exists():     # 2026-11-30: the current step-15 table (UTF-8 with BOM, as lib.common.write_csv)
        with open(STEP15_CSV, encoding="utf-8-sig", newline="") as fh:
            s15_rows = list(csv.DictReader(fh))
        if s15_rows and not {"file_name", "structure_file", "uniparc_id", "domain_start", "domain_end"} <= set(s15_rows[0]):
            raise SystemExit(f"{STEP15_CSV.name}: expected columns missing")
    s15_name, s15_upi = defaultdict(list), defaultdict(list)
    for r in s15_rows:
        for nm in (r.get("file_name", ""), *r.get("structure_file", "").split(";")):
            if nm:
                s15_name[Path(nm).stem.lower()].append(r)
        if r.get("uniparc_id"):
            s15_upi[r["uniparc_id"]].append(r)
    def has_domain(r):
        return bool(r.get("structure_file") and r.get("domain_start") and r.get("domain_end"))

    for d in domains:
        # rows of the same file name (step-15 'file_name' or matched structure file), else of the same UniParc ID;
        # the UniParc ID is compared on those rows, the domain on the ones that have step-15 domain coordinates
        by_name = s15_name.get(d["domain_id"].lower(), [])
        by_upi = s15_upi.get(d.get("uniparc_id", ""), []) if d.get("uniparc_id") else []
        uni_rows, how = (by_name, "file_name") if by_name else (by_upi, "uniparc_id")
        dom_rows = [r for r in by_name if has_domain(r)] or [r for r in by_upi if has_domain(r)]
        if not uni_rows:
            d["step15_check"] = d["step15_cat"] = "not_in_step15"
            continue
        mine = d.get("uniparc_id", "")
        uni_ok = any(r["uniparc_id"] == mine for r in uni_rows)
        uni_txt = ("uniparc_id same" if uni_ok else
                   f"uniparc_id differs (15={';'.join(sorted({r['uniparc_id'] or '-' for r in uni_rows}))} "
                   f"18={mine or '-'})")
        if not dom_rows:
            dom_ok, dom_txt = None, "no step-15 domain"
        else:
            here = (str(d.get("domain_start", "")), str(d.get("domain_end", "")))
            dom_ok = any((r["domain_start"], r["domain_end"]) == here for r in dom_rows)
            dom_txt = ("domain same" if dom_ok else
                       f"domain differs (15={';'.join(sorted({r['domain_start'] + '-' + r['domain_end'] for r in dom_rows}))}"
                       f" 18={'-'.join(here) if here[0] else '-'})")
        verdict = "agree" if uni_ok and dom_ok is not False else "disagree"
        d["step15_check"] = f"{verdict}({uni_txt}; {dom_txt}; matched by {how})"
        d["step15_cat"] = (f"{verdict}: uniparc_id {'same' if uni_ok else 'differs'}, domain "
                           f"{'same' if dom_ok else 'differs' if dom_ok is False else 'not in step 15'}")

    # ---------------- final checks ----------------
    problems = []
    for d in domains:
        if d["status"] == "ok":
            if d["cds_translation_check"][:2] != "ok" or d["domain_translation_check"] != "ok" \
                    or not segments_check_ok(d):     # 2026-11-16 prep: helper (fallback label accepted)
                problems.append(f"{d['domain_id']}: 'ok' without passing translation checks")
            # 2026-11-16 prep: structure vs own protein at the placed positions: identical except the recorded mismatch
            diff = [(i, r[3], d["full"][i - 1]) for i, r in zip(d["positions"], d["pdb"]["residues"])
                    if d["full"][i - 1] != r[3]]
            if diff != d["mismatches"] or len(diff) > MAX_STRUCTURE_MISMATCHES:
                problems.append(f"{d['domain_id']}: structure vs own protein differences {diff} != recorded "
                                f"{d['mismatches']}")
            if str(Seq(d["span_nt"]).translate(table=GENETIC_CODE))[1:] != d["full"][d["domain_start"]:d["domain_end"]]:
                problems.append(f"{d['domain_id']}: span translation (re-check) differs")
            if len(d["span_nt"]) != 3 * d["domain_span_len_aa"]:
                problems.append(f"{d['domain_id']}: span length")
        if not d["status"]:
            problems.append(f"{d['domain_id']}: no status")
    if problems:
        raise SystemExit("final checks failed:\n  " + "\n  ".join(problems))
    n_ok = sum(d["status"] == "ok" for d in domains)
    log.info("CHECK every 'ok' row passes the CDS, span and segment translation checks: %d/%d ok rows -> OK",
             n_ok, n_ok)

    # ---------------- outputs ----------------
    out_tsv, out_cl, out_dir = ((SUBSET_DIR / OUT_TSV.name, SUBSET_DIR / OUT_CLUSTERS.name, SUBSET_DIR / "cut_domain_nt")
                                if subset else (OUT_TSV, OUT_CLUSTERS, OUT_FASTA_DIR))
    for d in domains:
        d["note"] = " | ".join(d["notes"])
    write_table(out_tsv, TSV_COLUMNS, domains)
    ok = [d for d in domains if d["status"] == "ok"]

    def head(d, nuc_part, extra=""):
        return (f"{d['domain_id']} cluster={d['cluster_id']:03d} protein={d['protein_id']} "
                f"span={d['domain_start']}-{d['domain_end']} gaps={d['gaps'] or 'none'}{extra} nuc={nuc_part} "
                f"organism={d['organism']}")

    def dom_nuc(d):
        return f"{d['nuc_acc']}:{d.get('domain_genomic_start', '?')}-{d.get('domain_genomic_end', '?')}({d['strand']})"

    def cds_nuc(d):
        return f"{d['nuc_acc']}:{d['cds_start']}-{d['cds_stop']}({d['strand']})"

    fasta_out = {
        "cut_domains_span_nt.fasta": [(head(d, dom_nuc(d)), d["span_nt"]) for d in ok],
        "cut_domains_span_aa.fasta": [(head(d, dom_nuc(d)), d["span_aa"]) for d in ok],
        "cut_domains_segments_nt.fasta": [(head(d, dom_nuc(d), f" segments={d['segments']}"), d["seg_nt"]) for d in ok],
        "cut_domains_full_cds_nt.fasta": [(head(d, cds_nuc(d), f" cds_len={d['cds_len_nt']} codon_start={d['cds_codon_start']}"),
                                           d["cds"]["nt"])
                                          for d in ok]}
    # 2026-11-30: full-length protein of EVERY placed domain (also those without a verified CDS), for the protein-level
    # insertion-site mapping of step 20; header: placement, status and the protein's source
    fasta_out["cut_domains_full_protein_aa.fasta"] = [
        (f"{d['domain_id']} cluster={d['cluster_id']:03d} protein={d['protein_id']} span={d['domain_start']}-"
         f"{d['domain_end']} segments={d['segments']} full_len={len(d['full'])} status={d['status']} "
         f"source={'uniparc' if d['kind'] == 'uniparc' else 'ncbi_protein'}", d["full"])
        for d in domains if d.get("segs")]
    written = []
    for name, recs in fasta_out.items():
        write_fasta(out_dir / name, recs)
        written.append(out_dir / name)
    in_run = {d["cluster_id"] for d in domains}
    cl_rows = []
    for c in clusters:
        if c["cluster_id"] not in in_run:
            continue
        cok = [d for d in ok if d["cluster_id"] == c["cluster_id"]]
        if cok:
            for kind, key in (("nt", "span_nt"), ("aa", "span_aa")):
                p = out_dir / "clusters" / f"cluster_{c['cluster_id']:03d}_span_{kind}.fasta"
                write_fasta(p, [(head(d, dom_nuc(d)), d[key]) for d in cok])
                written.append(p)
        cdom = [d for d in domains if d["cluster_id"] == c["cluster_id"]]
        cl_rows.append({"cluster_id": c["cluster_id"], "representative": c["representative"],
                        "n_members": len(c["members"]), "n_with_nt": len(cok),
                        "n_hits": sum(1 for d in cdom if d.get("hit_protein_acc")),              # 2026-11-30
                        "n_tree_leaves": len({d["tree_leaf"] for d in cdom if d.get("tree_leaf")}),
                        "n_distinct_genera": len({d["genus"] for d in cok if d.get("genus")}),
                        "n_distinct_families": len({d["family"] for d in cok if d.get("family")})})
    write_table(out_cl, CLUSTER_COLUMNS, cl_rows)
    log.info("wrote %s (%d rows), %s (%d rows), %d FASTA files in %s", out_tsv.relative_to(ROOT), len(domains),
             out_cl.relative_to(ROOT), len(cl_rows), len(written), out_dir.relative_to(ROOT))

    # ---------------- statistics ----------------
    stats = collect_stats(domains, clusters, csv_info, folder_info, zip_cmp, hits_check, xref_db_counts, archaeal,
                          xref_taxids)
    # 2026-11-30: provenance of the current tables read (replaces archived_inputs_check)
    stats["inputs"]["step15_table"] = step15_prov
    stats["inputs"]["step09_member_table"] = tree_info
    stats["tree_mapping"] = {"tree_status_all": dict(Counter(d["tree_status"] for d in domains)),
                             "tree_status_ok": dict(Counter(d["tree_status"] for d in domains if d["status"] == "ok")),
                             "ok_with_tree_leaf": sum(1 for d in domains if d["status"] == "ok" and d.get("tree_leaf"))}
    # 2026-11-30: CDS fallback, PDB-chain re-basing, genome downloads; overlap with step 11's leaves without a genomic
    # location (read-only summary: what a step-11 fallback could gain; step 11 is not changed)
    s11 = {}
    if STEP11_TSV.exists():
        with open(STEP11_TSV, encoding="utf-8", newline="") as fh:
            s11 = {r["record_id"]: r.get("window_status", "") for r in csv.DictReader(fh, delimiter="\t")}
    rec_ids = [k for k, v in fallback.items() if v["recovered"]]
    by_id = {d["domain_id"]: d for d in domains}
    no_loc = sorted({by_id[k]["hit_protein_acc"] for k in rec_ids
                     if s11.get(by_id[k]["hit_protein_acc"]) == "no genomic location"})
    stats["cds_fallback"] = {
        "n_members": len(fallback), "n_recovered": len(rec_ids),
        "by_route": dict(Counter(v["route"] for v in fallback.values() if v["recovered"])),
        "by_status_before": {st: {"n": sum(1 for v in fallback.values() if v["status_before"] == st),
                                  "recovered": sum(1 for v in fallback.values() if v["status_before"] == st
                                                   and v["recovered"])} for st in FALLBACK_STATUSES},
        "not_recovered": {k: v["tried"] for k, v in fallback.items() if not v["recovered"]},
        "recovered": {k: {"route": v["route"], "nuc_acc": by_id[k].get("nuc_acc", ""),
                          "assembly": by_id[k].get("assembly", ""),
                          "n_identical_loci": by_id[k].get("cds_n_identical_loci", "")}
                      for k, v in fallback.items() if v["recovered"]},
        "tried": {k: v["tried"] for k, v in fallback.items()},
        "pdb_chain_rebased": rebased,
        "genome_downloads": BINARY_DL,
        "recovered_hits_among_step11_no_genomic_location": {
            "n": len(no_loc), "hits": no_loc,
            "step11_table": STEP11_TSV.relative_to(ROOT).as_posix(),
            "n_step11_no_genomic_location": sum(1 for v in s11.values() if v == "no genomic location")}}
    for line in report_lines(stats):
        log.info("SUMMARY %s", line)
    log.info("requests in this run: %s; runtime %.0f s", dict(RUN_CALLS), time.time() - t0)

    params = {"genetic_code": GENETIC_CODE, "translation": "Bio.Seq.translate(table=11, cds=True) for CDSs; plain "
              "table-11 translation for domain spans (start codon at protein position 1 -> M)",
              "cds_choice_rule": "IPG CDS rows ordered by the key of lib.ncbi_helpers.choose_ipg_row (queried "
              "protein, has assembly, RefSeq source, GCF_ assembly, nucleotide accession), duplicate locations "
              "dropped, tried in order until the translation equals the protein; last resort efetch protein "
              "fasta_cds_na of INSDC accessions",
              "ncbi_accession_order": "active UniParc cross-references (RefSeq, INSDC: " + ", ".join(sorted(DB_INSDC))
              + ") of archaeal organisms (all active if none), RefSeq first, WP_ first, versioned accession; "
              "NCBI IDs: own accession first (step 03b rule)",
              "ipg_candidate_cap": CANDIDATE_CAP, "fasta_cds_na_accession_cap": CDS_NA_CAP,
              # 2026-11-16 prep: seqres_x_removed (2026-11-15, was missing here) and the numbering fallback listed
              "placement_methods": ["numbering", "seqres_x_removed", "offset", "segment_search",
                                    "numbering_1_mismatch (last resort, only without an exact placement)"],
              "max_structure_mismatches": MAX_STRUCTURE_MISMATCHES,
              "segment_search_cap": SEGMENT_SEARCH_CAP,
              "pdb_reading": "CA atoms (' CA ') of model 1, first chain, first altloc; segments split at numbering "
              "breaks or insertion codes", "fasta_line_width": FASTA_WIDTH,
              "cut_domains_folder_listing_sha256": folder_info["folder_listing_sha256"],
              "folder_listing_format": folder_info["folder_listing_format"],
              "caches": ["data/raw/uniprot_cut_domains/", "data/raw/ncbi_eutils/",
                         # 2026-11-30: CDS fallback
                         "data/raw/genomes_cds_fallback/", "data/raw/ncbi_datasets/", "data/raw/ncbi_ftp_genomes/",
                         "data/raw/ensembl_genomes/", "data/raw/bvbrc_api/"],
              "cds_fallback": {"statuses": list(FALLBACK_STATUSES),
                               "routes_in_order": ["PDB-chain re-basing onto the containing hit protein (before the "
                                                   "IPG route)", "fallback_bvbrc_feature",
                                                   "fallback_tblastn_elink_nuccore", "fallback_tblastn_ensembl_assembly",
                                                   "fallback_tblastn_genbank_assembly"],
                               "max_datasets_genomes_per_taxon": MAX_DATASETS_GENOMES,
                               "max_elink_nuccore": MAX_ELINK_NUCCORE, "max_nuccore_len": MAX_NUCCORE_LEN,
                               "tblastn": f"-db_gencode {GENETIC_CODE} -seg no -comp_based_stats 0 -evalue "
                                          f"{TBLASTN_EVALUE:g} -max_target_seqs 1000 -max_hsps 50; outfmt 6 "
                                          f"{TBLASTN_FIELDS}",
                               "acceptance": "one HSP over the whole protein, no gap, <= 1 mismatch; the extracted gene "
                                             "(+ stop codon) passes match_cds (identical table-11 translation, "
                                             "alternative start read as M, partial-CDS rules); identical loci in one "
                                             "genome all recorded, the first by (record, start) used; first genome "
                                             "with an accepted locus used",
                               "ensembl_species_list": ENSEMBL_SPECIES_URL, "datasets": DATASETS_URL,
                               "datasets_params": DATASETS_PARAMS, "bvbrc_api": BVBRC_API,
                               "blast+": common.tool_version("tblastn")},
              "subset": ({"ids": args.ids, "limit": args.limit} if subset else None),
              "versions": {"python": sys.version.split()[0], "biopython": Bio.__version__,
                           "requests": requests.__version__}}
    notes = [f"UniProt release(s) of the responses: {', '.join(sorted(RELEASES)) or 'n/a'}",
             "Network responses are frozen at their first retrieval (caches above); retrieval windows in "
             "stats.requests (from the cached envelopes and logs/api_calls.jsonl).",
             "Only 'ok' domains are written to the FASTA files; every one passed the CDS, span and segment "
             "translation checks.",
             "domain_genomic_start < domain_genomic_end on the nucleotide record; strand gives the orientation.",
             # 2026-11-16 prep
             f"Placement fallback (USER decision 2026-11-16): a structure without an exact placement in its own "
             f"protein is accepted when its residue numbers are full-length positions and at most "
             f"{MAX_STRUCTURE_MISMATCHES} residue differs (placement_method numbering_1_mismatch; the difference is "
             f"in structure_mismatches); {len(stats['structure_mismatches'])} domain(s): "
             + (", ".join(f"{k} ({v['structure_mismatches']})" for k, v in stats["structure_mismatches"].items())
                or "none") + ".",
             # 2026-11-30 re-run on the new models
             f"2026-11-30: re-run on the new cut-domain models ({CUT_DIR.relative_to(ROOT).as_posix()}) and cluster "
             f"file ({CLUSTER_FILE.relative_to(ROOT).as_posix()}), both from config. The step-15 cross-check reads the "
             f"current step-15 table ({STEP15_CSV.relative_to(ROOT).as_posix()}); the UniParc -> NCBI cross-check the "
             f"current {HITS_TSV.relative_to(ROOT).as_posix()}; the tree columns come from step 09's "
             f"{MEMBERS_CSV.relative_to(ROOT).as_posix()}. The archived old-run files are no longer read.",
             "Result tables are CSV since 2026-11-30 (lib.common.write_csv; were TSV).",
             # 2026-11-30 follow-up
             f"CDS fallback (2026-11-30, after the user's objection to domains without a CDS): "
             f"{stats['cds_fallback']['n_recovered']} of {stats['cds_fallback']['n_members']} members without an "
             f"IPG CDS recovered ({stats['cds_fallback']['by_route']}); routes and what was tried per member in "
             "stats.cds_fallback and the column cds_fallback; genomes stored under data/raw/genomes_cds_fallback/ "
             "(URL and first retrieval in a .json beside each file and in logs/api_calls.jsonl).",
             f"PDB-chain entries re-based onto the hit protein containing the chain: "
             + (", ".join(f"{k} -> {v['host']}" for k, v in rebased.items()) or "none") + "."]
    if subset:
        (SUBSET_DIR / "stats.json").write_text(json.dumps({"params": params, "stats": stats, "notes": notes},
                                                          indent=2, ensure_ascii=False, default=str), encoding="utf-8")
        log.info("test run: no step manifest written (stats in %s)", (SUBSET_DIR / "stats.json").relative_to(ROOT))
    else:
        # the zip is listed only when present; 2026-11-30: current hits.tsv, step-15 and step-09 tables
        write_step_manifest(STEP, params=params,
                            inputs=[CLUSTER_FILE] + ([ZIP_IN] if ZIP_IN.exists() else [])
                            + [STEP15_CSV, HITS_TSV, MEMBERS_CSV, HITS_FASTA, LEAF_CSV]
                            + ([STEP11_TSV] if STEP11_TSV.exists() else []),
                            outputs=[out_tsv, out_cl] + written, stats=stats, notes=notes, requests=True)
        log.info("manifest: results/manifests/%s.json", STEP)
    log.info("done in %.0f s", time.time() - t0)


def request_windows() -> dict:
    """Distinct requests used by this step and their first-retrieval time window, per service/endpoint."""
    first: dict[str, str] = {}
    with open(common.LOGS / "api_calls.jsonl", encoding="utf-8") as fh:
        for line in fh:
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            c = rec.get("cache")
            if c:
                c = c.replace("\\", "/")
                if c in TRACK or c in U_DISTINCT:
                    if c not in first or rec["utc"] < first[c]:
                        first[c] = rec["utc"]
    groups: dict[str, list[str]] = defaultdict(list)
    for c, t in sorted(TRACK.items()):
        groups[f"ncbi_eutils {t['label']}"].append(first.get(c, ""))
    for c, utc in sorted(U_DISTINCT.items()):
        groups["uniprot rest (uniparc)"].append(utc)
    out = {}
    for g, times in sorted(groups.items()):
        known = sorted(t for t in times if t)
        out[g] = {"n_distinct_requests": len(times), "first_retrieval_utc_min": known[0] if known else "",
                  "first_retrieval_utc_max": known[-1] if known else "",
                  "n_without_log_record": len(times) - len(known)}
    allt = sorted(v for g in out.values() for v in (g["first_retrieval_utc_min"], g["first_retrieval_utc_max"]) if v)
    return {"by_endpoint": out, "n_distinct_requests_total": sum(g["n_distinct_requests"] for g in out.values()),
            "first_retrieval_window_utc": [allt[0], allt[-1]] if allt else []}


def collect_stats(domains, clusters, csv_info, folder_info, zip_cmp, hits_check, xref_db_counts, archaeal,
                  xref_taxids) -> dict:
    ok = [d for d in domains if d["status"] == "ok"]
    gapped = [d for d in domains if d.get("n_gap_residues")]
    gap_lens = [b - a + 1 for d in gapped for a, b in d["gap_ranges"]]
    exc = [{"domain_id": d["domain_id"], "method": d["placement_method"], "offset": d["numbering_offset"],
            "file_numbers": f"{d['pdb']['residues'][0][1]}-{d['pdb']['residues'][-1][1]}",
            "full_length_span": f"{d['domain_start']}-{d['domain_end']}"}
           for d in domains if d.get("placement_method") not in (None, "numbering")]
    ipg_ok = [d for d in ok if d.get("cds_route") == "ipg"]
    n_cds = [int(d["ipg_n_cds"]) for d in ipg_ok if d.get("ipg_n_cds") != ""]
    s15 = Counter(d["step15_cat"] for d in domains)
    return {
        "inputs": {"csv": csv_info, "folder": folder_info, "zip_vs_folder": zip_cmp},
        "n_domains": len(domains), "n_clusters": len({d["cluster_id"] for d in domains}),
        "id_types": dict(Counter(d["kind"] for d in domains)),
        "status": dict(Counter(d["status"] for d in domains)),
        "failures": [{"domain_id": d["domain_id"], "status": d["status"], "note": d["note"]}
                     for d in domains if d["status"] != "ok"],
        "translation_checks": {"ok_rows": len(ok), "cds_check": dict(Counter(d["cds_translation_check"] for d in ok)),
                               "span_check": dict(Counter(d["domain_translation_check"] for d in ok)),
                               "segments_check": dict(Counter(d["segments_translation_check"] for d in ok)),
                               "all_ok_rows_pass": all(d["cds_translation_check"][:2] == "ok"
                                                       and d["domain_translation_check"] == "ok"
                                                       and segments_check_ok(d) for d in ok)},   # 2026-11-16 prep
        # 2026-11-16 prep: domains placed by the numbering fallback (structure differs from the own protein)
        "structure_mismatches": {d["domain_id"]: {"cluster_id": d["cluster_id"], "status": d["status"],
                                                  "placement_method": d["placement_method"],
                                                  "structure_mismatches": d["structure_mismatches"],
                                                  "domain_start": d["domain_start"], "domain_end": d["domain_end"],
                                                  "note": d["note"]}
                                 for d in domains if d.get("mismatches")},
        "max_structure_mismatches": MAX_STRUCTURE_MISMATCHES,
        "gaps": {"n_domains_with_gaps": len(gapped), "ids": [d["domain_id"] for d in gapped],
                 "n_gaps_per_domain": dict(sorted(Counter(len(d["gap_ranges"]) for d in gapped).items())),
                 "gap_length_aa": summary(gap_lens),
                 "gap_length_aa_distribution": dict(sorted(Counter(gap_lens).items())),
                 "n_gap_residues_per_domain": summary([d["n_gap_residues"] for d in gapped]),
                 "gap_fraction_of_span_max": max((round(d["n_gap_residues"] / d["domain_span_len_aa"], 3)
                                                  for d in gapped), default=0)},
        "domain_span_len_aa": summary([d["domain_span_len_aa"] for d in ok]),
        "placement_method": dict(Counter(d.get("placement_method", "") for d in domains)),
        "numbering_exceptions": exc,
        "structure_matches_other_member": {d["domain_id"]: d["note"] for d in domains
                                           if d["status"] == "structure_matches_other_member"},
        "seqres_vs_full": dict(Counter(d.get("seqres_vs_full", "") for d in domains)),
        "seqres_not_identical": [{"domain_id": d["domain_id"], "seqres_len": d["seqres_len"],
                                  "full_len_aa": d["full_len_aa"], "seqres_vs_full": d["seqres_vs_full"]}
                                 for d in domains if d.get("seqres_vs_full") not in (None, "identical")],
        "n_models": dict(Counter(d["n_models"] for d in domains)),
        "non_standard_residues": {d["domain_id"]: d["pdb"]["nonstd"] for d in domains if d["pdb"]["nonstd"]},
        "ncbi_accessions": {"first_accession_kind": dict(Counter(
                                ("RefSeq_WP" if d["ncbi_accs"][0].startswith("WP_") else "RefSeq_other"
                                 if REFSEQ_RE.match(d["ncbi_accs"][0]) else "INSDC") for d in domains if d["ncbi_accs"])),
                            "no_archaeal_xref_used_all_active": sum("no archaeal NCBI" in d["note"] for d in domains),
                            "vs_hits_tsv_ncbi_protein_acc_mapped": dict(hits_check),
                            "vs_hits_tsv_differences": HITS_DIFF,
                            "xref_taxids": len(xref_taxids), "xref_taxids_archaeal": len(archaeal),
                            "uniparc_xref_databases": dict(xref_db_counts.most_common())},
        "cds": {"route": dict(Counter(d.get("cds_route", "") for d in domains if d.get("cds"))),
                "ipg_query_not_first_accession": [d["domain_id"] for d in domains
                                                  if d.get("ipg_query_acc") and d["ipg_query_acc"] != d["ncbi_accs"][0]],
                "candidates_tried": dict(sorted(Counter(d.get("cds_candidates_tried", 0)
                                                        for d in domains if d.get("cds")).items())),
                "non_first_ipg_candidate": [d["domain_id"] for d in ipg_ok if d["cds_candidates_tried"] > 1],
                "cds_source": dict(Counter(d["cds_source"] for d in ok)),
                "with_assembly": sum(1 for d in ok if d.get("assembly")),
                "assembly_prefix": dict(Counter((d.get("assembly") or "none")[:4] for d in ok)),
                "start_codon": dict(Counter(d["cds"]["nt"][d["cds_codon_start"] - 1:][:3] for d in ok)),
                "codon_start": dict(Counter(d["cds_codon_start"] for d in ok)),
                "partial_cds": {d["domain_id"]: d["cds_translation_check"] for d in ok
                                if d["cds_translation_check"] != "ok"},
                "domains_with_ambiguous_nt_in_span": {d["domain_id"]: d["domain_ambiguous_nt"] for d in ok
                                                      if d.get("domain_ambiguous_nt")},
                "cds_with_ambiguous_nt": sum(1 for d in domains if d.get("cds")
                                             and set(d["cds"]["nt"]) - set("ACGT")),
                "without_genomic_coordinates": [d["domain_id"] for d in ok if not d.get("domain_genomic_start")],
                "ipg_n_cds": summary(n_cds),
                "ipg_n_cds_bins": {"1": sum(n == 1 for n in n_cds), "2-5": sum(2 <= n <= 5 for n in n_cds),
                                   "6-20": sum(6 <= n <= 20 for n in n_cds), ">20": sum(n > 20 for n in n_cds)},
                "domains_sharing_a_cds": {k: v for k, v in Counter(
                    f"{d['nuc_acc']}:{d['cds_start']}-{d['cds_stop']}" for d in ok).items() if v > 1}},
        "domain_gc": summary([round(float(d["domain_gc"]) * 1000) for d in ok]) | {"unit": "per mille"},
        "taxonomy": {"ok_rows": len(ok), **{rk: sum(1 for d in ok if d.get(rk)) for rk in
                                            ("taxid", "phylum", "class", "order", "family", "genus", "species")},
                     "distinct": {rk: len({d[rk] for d in ok if d.get(rk)}) for rk in
                                  ("phylum", "class", "order", "family", "genus", "species")},
                     "taxid_source": dict(Counter(d.get("taxid_source", "") for d in ok)),
                     "ipg_organism_differs_from_nucleotide_record": sum(
                         1 for d in ok if d.get("organism_differs_from_nucleotide_record")),
                     "protein_taxid_differs": sum(1 for d in ok if d.get("protein_taxid")
                                                  and d["protein_taxid"] != d["taxid"]),
                     "protein_taxid_differs_wp": sum(1 for d in ok if d.get("protein_taxid")
                                                     and d["protein_taxid"] != d["taxid"]
                                                     and d["ncbi_protein_used"].startswith("WP_")),
                     "no_phylum": {d["domain_id"]: d["organism"] for d in ok if not d.get("phylum")},
                     "no_species": {d["domain_id"]: d["organism"] for d in ok if not d.get("species")},
                     "phylum_counts": dict(Counter(d.get("phylum") or "(none)" for d in ok).most_common())},
        "clusters": {"n_clusters": len(clusters), "clusters_with_all_members_ok": sum(
            1 for c in clusters if all(any(d["domain_id"] == m and d["status"] == "ok" for d in domains)
                                       for m in c["members"])),
            "singletons": sum(1 for c in clusters if len(c["members"]) == 1)},
        "step15_cross_check": {"counts": dict(s15),
                               "disagreements": {d["domain_id"]: d["step15_check"] for d in domains
                                                 if d["step15_check"].startswith("disagree")}},
        "uniprot_releases": dict(RELEASES),
        "requests": request_windows(),
    }


def report_lines(s: dict) -> list[str]:
    tc, g, c = s["translation_checks"], s["gaps"], s["cds"]
    return [
        f"domains {s['n_domains']} in {s['n_clusters']} clusters; status {s['status']}",
        f"failures: {[(f['domain_id'], f['status']) for f in s['failures']]}",
        f"translation checks on ok rows: all pass = {tc['all_ok_rows_pass']}; CDS {tc['cds_check']}",
        f"gapped domains {g['n_domains_with_gaps']}; gaps/domain {g['n_gaps_per_domain']}; gap length (aa) "
        f"{g['gap_length_aa']}; gap residues/domain {g['n_gap_residues_per_domain']}",
        f"placement {s['placement_method']}; numbering exceptions {len(s['numbering_exceptions'])}: "
        + ", ".join(f"{e['domain_id']} ({e['method']} {e['offset']})" for e in s['numbering_exceptions']),
        # 2026-11-16 prep
        f"structure/protein mismatches accepted (numbering fallback, max {s['max_structure_mismatches']}): "
        + (", ".join(f"{k} [{v['status']}] {v['structure_mismatches']}" for k, v in s["structure_mismatches"].items())
           or "none"),
        f"SEQRES vs full {s['seqres_vs_full']}: " + ", ".join(x["domain_id"] for x in s["seqres_not_identical"]),
        f"CDS routes {c['route']}; candidates tried {c['candidates_tried']}; non-first IPG candidate "
        f"{len(c['non_first_ipg_candidate'])} {c['non_first_ipg_candidate']}; IPG query not first accession "
        f"{len(c['ipg_query_not_first_accession'])}",
        f"ipg_n_cds {c['ipg_n_cds']} bins {c['ipg_n_cds_bins']}; source {c['cds_source']}; start codons "
        f"{c['start_codon']}",
        f"taxonomy coverage { {k: v for k, v in s['taxonomy'].items() if k not in ('phylum_counts', 'no_phylum', 'no_species')} }",
        f"step 15 cross-check {s['step15_cross_check']['counts']}; disagreements "
        f"{len(s['step15_cross_check']['disagreements'])}",
        f"first NCBI accession vs hits.tsv mapping {s['ncbi_accessions']['vs_hits_tsv_ncbi_protein_acc_mapped']}",
        f"UniProt releases {s['uniprot_releases']}; requests {s['requests']['n_distinct_requests_total']} distinct, "
        f"first retrieval {s['requests']['first_retrieval_window_utc']}",
    ]


if __name__ == "__main__":
    main()
