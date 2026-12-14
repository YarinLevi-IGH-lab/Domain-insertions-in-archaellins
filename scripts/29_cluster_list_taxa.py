"""Step 29: NCBI taxonomy for every row of the lab's new cluster list of long archaellins.

USER 2026-12-02: gave input/archellins_280plus_table_filtered.xlsx (Sheet1: one row per protein, 430 rows, every
protein a leaf of the archaellin tree) and asked: "add the taxa for the rows in the new list where possible". 110 rows
have no kingdom and phylum in that table (109 of them also no organism and taxid). This side step keeps every row and
every original value as it is and adds, per row, the taxid used, where it came from, the NCBI organism name, the full
NCBI lineage by rank and as a string, the source of the taxonomy, a note, a flag for rows without lab taxa and a flag
for rows whose lab kingdom / phylum disagrees with NCBI. Nothing downstream reads the output.

Row -> tree leaf
  The row's ID (column upi: a UniParc ID, or an NCBI accession without version) is matched, unversioned and
  case-insensitively, with leaf_id, protein_acc, upi and ncbi_protein_acc_mapped of results/tables/
  tree_leaf_annotations.csv (step 09); fallbacks: step 09's member table (member -> leaf_archaellin) and
  results/tree/archaellin/dedup_map.tsv (dropped -> kept leaf). Exactly one leaf per row, or the step stops; where the
  member table names the row's ID, its leaf must be the same leaf; every leaf must be in leaf_map.tsv.

Taxid sources, in priority order (the first that gives a taxid is used; column taxid_source)
  1. lab_table                       the table's own taxid.
  2. pipeline_leaf_ncbi_protein      the taxid of the tree leaf, when the leaf is an NCBI protein record (leaf
                                     id_source ncbi_snapshot): step 03b took it from that record (NCBI esummary,
                                     GenPept fallback). ..._via_identical_accession: the row names the protein by
                                     another ID of the same sequence (its UniParc ID), so the taxid is the one of the
                                     identical NCBI record that represents the sequence on the tree.
  3. uniparc_xrefs / uniparc_xrefs_lca   for UniParc-only leaves (id_source uniparc): the organism taxids of the
                                     active cross-references of the UniParc entry; one taxid: used; several: their
                                     lowest common ancestor (LCA) in NCBI Taxonomy, with a note. Read from the raw
                                     caches first: data/raw/uniprot (step 03b's uniparc/<UPI>/databases responses, the
                                     data the pipeline used), then data/raw/uniprot_cut_domains (step 15); otherwise
                                     fetched with lib.common.uniprot_get (cached, logged). data/raw/uniparc_archaea
                                     (step 03c's FASTA stream) has no organism information (headers: ID and status)
                                     and is not used.
  4. genome_provenance               last resort: the genome assemblies that hold the identical protein (data/raw/
                                     genomes_cds_fallback, ensembl_genomes, bvbrc_api; step 18). Linking a protein
                                     to those genomes needs step 18's table, which other sessions are re-running, so
                                     this source is a guard: if a row gets no taxid from sources 1-3 the step stops
                                     and lists it (on 2026-12-02 sources 1-3 gave a taxid for all 430 rows).

Lineage
  NCBI Taxonomy efetch (db=taxonomy, XML) through lib.common.eutils with lib.common.cached_id_batches, i.e. the same
  requests as lib.ncbi_helpers.fetch_taxonomy (steps 03b/04), so the records the pipeline used are re-read from the
  cache (frozen at their first retrieval; dates per row in taxonomy_source, ranges in the manifest). LineageEx with the
  taxid of every node is parsed here (needed for the LCA). Rank columns hold NCBI's ranked nodes of the lineage plus
  the taxon itself (no rank / clade / cellular root nodes are skipped); ncbi_superkingdom holds NCBI's 'domain' (the
  2025 name) or 'superkingdom', as the pipeline's hits_meta.tsv column superkingdom; kingdom names are NCBI's
  (Methanobacteriati, Thermoproteati, Nanobdellati, Promethearchaeati). A rank NCBI does not give stays empty; nothing
  is inferred. ncbi_species is left empty when NCBI's species-rank name is a placeholder: no genus in the lineage, or
  the name contains "sp.", "archaeon" or "bacterium" or starts with "uncultured" (e.g. "Thermoplasmata archaeon",
  "Halorubrum sp. Eb13"); the note then says "not resolved below <lowest filled rank>". Merged taxids are followed
  (AkaTaxIds) and noted.

Checks (the step stops if one fails): the input has the expected 17 columns, 430 data rows, no formulas and only
text / integer / decimal cells; each row maps to exactly one tree leaf (member table and leaf map agree); every row
gets a taxid from sources 1-3; every taxid used has an NCBI record; every filled rank equals the rank re-derived from
the NCBI record of the row's taxid and comes with taxid_source and taxonomy_source; the written CSV reads back with
430 rows in the input order and every original cell equal to the xlsx cell (text exactly, numbers by value and text);
the NCBI API key appears in no output or log. Reported, not stopping: lab taxid vs tree-leaf taxid, lab organism vs
NCBI name, lab kingdom / phylum vs NCBI lineage (listed), NCBI ranks vs the tree-leaf table's kingdom / phylum, UniParc
archaeal cross-reference taxids vs hits.tsv archaeal_xref_taxids, inputs changed during the run.

Completed copy of the lab's table (USER 2026-12-06, option A: "generate a completed version of their table")
  results/tables/archaellins_280plus_filtered_completed.csv: original_id (the lab's upi, unchanged), the lab's 17
  columns in their order, then protein_accession, tree_leaf_id (the recommended join key), id_fix, id_note,
  criteria_note, filled_columns, fill_source, lab_join_issue, still_empty_note. Every cell the lab filled is kept;
  only empty cells are filled: length_aa from the tree-leaf sequence; organism, taxid, niche from
  tree_leaf_annotations.csv; kingdom, phylum from this step's NCBI lineage; nuc_acc from step 05's genomic_context.tsv;
  criteria_met ("none" if no criterion) and the motility columns from step 11 (its CSV, or archaellin_records_all.tsv
  for records meeting no criterion, which the CSV does not list - the reason for 108 of the 109 empty rows).
  isoelectric_Point / acidic_AA_Percent are not filled (lab values are of a CUT-domain segment; see the manifest).
  The upi column is corrected (USER 2026-12-06: "If we can fix the ID and keep original_ID for good practices, why
  not?"): canonical upper-case UniParc IDs only; NCBI-accession rows get the UniParc ID of the identical sequence from
  the tree leaf, step 15's ID map, the UniParc snapshot (exact sequence), or, only with --uniparc-lookup, a UniParc
  search dbid:<acc> through lib.common.uniprot_get; otherwise upi stays empty and id_note says why.
  Run options: --offline (every web request must be a cache hit; with --uniparc-lookup the UniParc search / entry
  FASTA may go live). The NCBI Taxonomy batches replayed are those logged up to TAXONOMY_LOG_CUTOFF_UTC (the end of the
  2026-12-02 run), so the taxa table stays byte-identical.

Outputs
  results/tables/archaellins_280plus_filtered_taxa.csv   (UTF-8 with BOM, CRLF; columns in docs/RESULT_TABLES.md)
  results/tables/archaellins_280plus_filtered_completed.csv  (UTF-8 with BOM, CRLF)
  results/manifests/29_cluster_list_taxa.json            (sha256 of the bytes read, sources, API calls, NCBI Taxonomy
                                                          retrieval dates, counts, checks, unresolved rows)
  logs/29_cluster_list_taxa_<time>.log
"""
from __future__ import annotations

import hashlib
import io
import json
import re
import sys
import time
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

import openpyxl
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from lib import common  # noqa: E402  (request counters for the manifest)
from lib.common import (LOGS, MANIFESTS, RESULTS, ROOT, UNIPROT, cached_id_batches, eutils,  # noqa: E402
                        get_logger, load_config, read_csv_table, request_provenance, sha256_file, uniprot_get,
                        utcnow, write_csv, write_step_manifest)

STEP = "29_cluster_list_taxa"
log = get_logger(STEP)
CFG = load_config()

IN_XLSX = ROOT / "input" / "archellins_280plus_table_filtered.xlsx"
SHEET = "Sheet1"
LEAF_TABLE = RESULTS / "tables" / "tree_leaf_annotations.csv"
MEMBERS = RESULTS / "tables" / "structural_cluster_members_on_trees.csv"
LEAF_MAP = RESULTS / "tree" / "archaellin" / "leaf_map.tsv"
DEDUP_MAP = RESULTS / "tree" / "archaellin" / "dedup_map.tsv"
HITS = ROOT / "data" / "interim" / "hits.tsv"
UNIPARC_SNAPSHOT = ROOT / "data" / "raw" / "uniparc_archaea" / "snapshot.json"
API_LOG = LOGS / "api_calls.jsonl"
OUT = RESULTS / "tables" / "archaellins_280plus_filtered_taxa.csv"
# completed copy of the lab's table (USER 2026-12-06, option A)
OUT_COMPLETED = RESULTS / "tables" / "archaellins_280plus_filtered_completed.csv"
STEP11_TABLE = RESULTS / "tables" / "archaellins_FlaH_tandem_chemotaxis.csv"
STEP11_ALL = ROOT / "data" / "interim" / "archaellin_records_all.tsv"
GENOMIC_CONTEXT = RESULTS / "annotation" / "genomic_context.tsv"
TREE_FASTA = ROOT / "data" / "interim" / "tree_set_archaellin.fasta"
CUT_ID_MAP = RESULTS / "tables" / "cut_domains_id_map.csv"
FILL_COLUMNS = ["length_aa", "organism", "taxid", "kingdom", "phylum", "niche", "nuc_acc", "criteria_met",
                "flaI_walkerA_exact", "accessory_operon_genes", "tandem_cluster_size", "che_closest_gene"]
MOTILITY_COLUMNS = ["criteria_met", "flaI_walkerA_exact", "accessory_operon_genes", "tandem_cluster_size",
                    "che_closest_gene"]
NOT_FILLED = ["isoelectric_Point", "acidic_AA_Percent"]
COMPLETED_COLUMNS = ["protein_accession", "tree_leaf_id", "id_fix", "id_note", "criteria_note", "filled_columns",
                     "fill_source", "lab_join_issue", "still_empty_note"]
UNIPARC_PARTS = ROOT / "data" / "raw" / "uniparc_archaea" / "parts"
UPI_RE = re.compile(r"^UPI[0-9A-F]{10}$")
# --offline still lets these UniParc requests through (USER 2026-12-06: UniParc ID lookup of rows named by an NCBI
# accession; lib.common.uniprot_get, cached and logged): the search by cross-reference and the entry's FASTA
LIVE_ALLOWED = [re.compile(r"^https://rest\.uniprot\.org/uniparc/search$"),
                re.compile(r"^https://rest\.uniprot\.org/uniparc/UPI[0-9A-F]{10}\.fasta$")]
CRITERIA_NOTE = {"full window": "full window examined, none found",
                 "contig ends inside window": "contig ends inside window",
                 "no genomic location": "no genomic location (not assessable)"}

EXPECTED_COLUMNS = ["upi", "all_identical_accessions", "Cluster_ID", "length_aa", "organism", "taxid", "kingdom",
                    "phylum", "niche", "nuc_acc", "criteria_met", "flaI_walkerA_exact", "accessory_operon_genes",
                    "tandem_cluster_size", "che_closest_gene", "isoelectric_Point", "acidic_AA_Percent"]
EXPECTED_ROWS = 430
RANKS = ["superkingdom", "kingdom", "phylum", "class", "order", "family", "genus", "species"]
RANK_COLS = [f"ncbi_{r}" for r in RANKS]
NEW_COLUMNS = ["tree_leaf_id", "taxid_used", "taxid_source", "taxid_source_detail", "ncbi_organism", "ncbi_taxid_rank",
               *RANK_COLS, "ncbi_lineage", "lowest_rank_resolved", "taxonomy_source", "taxonomy_note",
               "lab_taxa_missing", "lab_ncbi_disagree"]
SOURCE_ORDER = ["lab_table", "pipeline_leaf_ncbi_protein", "pipeline_leaf_ncbi_protein_via_identical_accession",
                "uniparc_xrefs", "uniparc_xrefs_lca", "genome_provenance"]
SKIP_RANKS = {"no rank", "clade", "cellular root"}
PLACEHOLDER_RE = re.compile(r"\bsp\.(\s|$)|\barchaeon\b|\bbacterium\b|^uncultured\b", re.I)
UNIPARC_XREF_PARAMS = {"format": "json", "size": 500}     # as step 03b (uniparc_xrefs), so its cache is re-read
EFETCH = common.EUTILS + "efetch.fcgi"
# NCBI Taxonomy batches replayed = those logged up to the end of this step's run of 2026-12-02 (its manifest's
# run_utc). Later steps re-sent overlapping 200-id batches (2026-12-02T07:16 / 07:20); cached_id_batches prefers the
# later of two equal batches, which would re-date every record (same lineages) and change the taxa table. Pinned on
# 2026-12-06 so that the taxa table stays as it was.
TAXONOMY_LOG_CUTOFF_UTC = "2026-12-02T07:11:33+00:00"

READ: dict[str, str] = {}          # relative path -> sha256 of the bytes this run read
OFFLINE = "--offline" in sys.argv[1:]   # stop instead of downloading a request that is not in the cache
# live UniParc ID lookup for rows named by an NCBI accession whose UniParc ID no cache gives (USER 2026-12-06);
# without this flag those rows keep an empty upi and id_note says the live search was not run
UNIPARC_LOOKUP = "--uniparc-lookup" in sys.argv[1:]


def block_network() -> None:
    """--offline: every web request must be a cache hit; a live request stops the step."""
    real_get = common._SESSION.get

    def get(url, *a, **k):
        if UNIPARC_LOOKUP and any(r.match(url) for r in LIVE_ALLOWED):
            LIVE_URLS.append(url)
            return real_get(url, *a, **k)
        raise SystemExit(f"--offline: request not in the cache: {url}")

    def refuse(url, *a, **k):
        raise SystemExit(f"--offline: request not in the cache: {url}")
    common._SESSION.get = get
    common._SESSION.post = refuse


LIVE_URLS: list[str] = []


def rel(p: Path) -> str:
    return Path(p).relative_to(ROOT).as_posix()


def snap(path: Path) -> bytes:
    """Read a file once; record the sha256 of exactly these bytes."""
    b = path.read_bytes()
    READ[rel(path)] = hashlib.sha256(b).hexdigest()
    return b


def table(path: Path, sep: str = ",") -> pd.DataFrame:
    return pd.read_csv(io.BytesIO(snap(path)), sep=sep, dtype=str, keep_default_na=False, encoding="utf-8-sig")


def uv(acc) -> str:
    """Accession without version suffix, upper case ('' stays '')."""
    s = "" if acc is None else str(acc).strip()
    return s.split(".")[0].upper() if s else ""


def cell_str(v) -> str:
    """Text written for an xlsx cell: '' (empty), the text itself, an integer, or the shortest repr of a float (which
    reads back to the identical double)."""
    if v is None:
        return ""
    if isinstance(v, bool):
        raise SystemExit(f"unexpected boolean cell {v!r}")
    if isinstance(v, str):
        return v
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        return repr(v)
    raise SystemExit(f"unexpected cell type {type(v).__name__}: {v!r}")


# --------------------------------------------------------------------------- #
# Inputs
# --------------------------------------------------------------------------- #
def read_lab() -> tuple[list[str], list[list]]:
    """Header and typed cell values of Sheet1 (openpyxl; formulas are refused, so the stored values are the data)."""
    wb = openpyxl.load_workbook(io.BytesIO(snap(IN_XLSX)), read_only=False, data_only=False)
    if SHEET not in wb.sheetnames:
        raise SystemExit(f"{rel(IN_XLSX)}: no sheet {SHEET} ({wb.sheetnames})")
    ws = wb[SHEET]
    formulas = [c.coordinate for row in ws.iter_rows() for c in row if c.data_type == "f"]
    if formulas:
        raise SystemExit(f"{rel(IN_XLSX)}: formula cells {formulas[:10]}")
    rows = [list(r) for r in ws.iter_rows(values_only=True)]
    header = [str(h) if h is not None else "" for h in rows[0]]
    data = rows[1:]
    while data and all(v is None for v in data[-1]):
        data.pop()
    if header != EXPECTED_COLUMNS:
        raise SystemExit(f"{rel(IN_XLSX)}: columns {header} != expected {EXPECTED_COLUMNS}")
    if len(data) != EXPECTED_ROWS or any(all(v is None for v in r) for r in data):
        raise SystemExit(f"{rel(IN_XLSX)}: {len(data)} data rows (expected {EXPECTED_ROWS}, no empty rows)")
    for r in data:
        for v in r:
            cell_str(v)                          # stops on an unexpected type
    log.info("%s: %s, %d rows x %d columns; other sheets: %s", rel(IN_XLSX), SHEET, len(data), len(header),
             [s for s in wb.sheetnames if s != SHEET])
    return header, data


def api_log_index() -> dict:
    """Logged retrieval per request, from logs/api_calls.jsonl (other sessions append to it while this runs; an
    unreadable line is skipped): UniParc cross-reference responses of services uniprot (step 03b) and
    uniprot_cut_domains (step 15), and NCBI Taxonomy efetch batches (id string -> cache, utc). A cache file is written
    only when it is missing, so the last log line of a request is the retrieval the file holds."""
    idx = {"uniprot": {}, "uniprot_cut_domains": {}, "taxonomy": {}}
    with open(API_LOG, encoding="utf-8") as fh:
        for line in fh:
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            svc, url, prm = r.get("service"), r.get("url", ""), r.get("params") or {}
            if svc in ("uniprot", "uniprot_cut_domains") and url.startswith(UNIPROT + "uniparc/") \
                    and url.endswith("/databases"):
                if svc == "uniprot" and prm != UNIPARC_XREF_PARAMS:
                    continue
                upi = url[len(UNIPROT + "uniparc/"):-len("/databases")].upper()
                idx[svc][upi] = {"cache": r.get("cache", "").replace("\\", "/"), "utc": r.get("utc", ""),
                                 "release": r.get("uniprot_release", "")}
            elif svc == "ncbi_eutils" and url == EFETCH and prm.get("db") == "taxonomy" \
                    and prm.get("retmode") == "xml":
                idx["taxonomy"][str(prm.get("id", ""))] = {"cache": r.get("cache", "").replace("\\", "/"),
                                                           "utc": r.get("utc", "")}
    return idx


# --------------------------------------------------------------------------- #
# UniParc cross-references (source 3)
# --------------------------------------------------------------------------- #
XREF_LOG: dict[str, dict] = {}     # upi -> where its cross-references were read


def live_count(service: str) -> int:
    return int(common._REQ["live"].get(service, 0))


def uniparc_xrefs(upi: str, idx: dict, allow_live: bool) -> list[dict] | None:
    """Cross-references of a UniParc entry: step 03b's cache (data/raw/uniprot), else step 15's cache
    (data/raw/uniprot_cut_domains), else (allow_live) lib.common.uniprot_get, cached and logged. None = not available
    without a download."""
    upi = upi.upper()
    hit = idx["uniprot"].get(upi)
    if hit and (ROOT / hit["cache"]).is_file():
        before = live_count("uniprot")
        res = json.loads(uniprot_get(f"uniparc/{upi}/databases", ext="json", **UNIPARC_XREF_PARAMS)).get("results", [])
        if live_count("uniprot") != before:
            raise SystemExit(f"{upi}: expected a cache hit for {hit['cache']}")
        XREF_LOG[upi] = {"source": "data/raw/uniprot (step 03b cache)", "cache": hit["cache"], "retrieved_utc": hit["utc"],
                         "live": False}
        return res
    hit = idx["uniprot_cut_domains"].get(upi)
    if hit and (ROOT / hit["cache"]).is_file():
        env = json.loads((ROOT / hit["cache"]).read_text(encoding="utf-8"))
        if env.get("next"):
            raise SystemExit(f"{upi}: cached cross-references in {hit['cache']} have a next page")
        res = json.loads(env["body"]).get("results", [])
        XREF_LOG[upi] = {"source": "data/raw/uniprot_cut_domains (step 15 cache)", "cache": hit["cache"],
                         "retrieved_utc": hit["utc"], "uniprot_release": hit.get("release", ""), "live": False}
        return res
    if not allow_live:
        return None
    before = live_count("uniprot")
    res = json.loads(uniprot_get(f"uniparc/{upi}/databases", ext="json", **UNIPARC_XREF_PARAMS)).get("results", [])
    XREF_LOG[upi] = {"source": "rest.uniprot.org (lib.common.uniprot_get, cached under data/raw/uniprot)",
                     "retrieved_utc": utcnow() if live_count("uniprot") != before else "cache (logged earlier)",
                     "live": live_count("uniprot") != before}
    return res


def xref_taxids(results: list[dict]) -> dict:
    """Active cross-references with an organism -> {taxid: [db:id, ...]}; counts of inactive / organism-less ones."""
    by_tax: dict[str, list[str]] = defaultdict(list)
    n_inactive = n_no_org = 0
    for x in results:
        if not x.get("active"):
            n_inactive += 1
            continue
        org = x.get("organism") or {}
        if not org.get("taxonId"):
            n_no_org += 1
            continue
        by_tax[str(org["taxonId"])].append(f"{x.get('database', '')}:{x.get('id', '')}")
    return {"by_taxid": dict(by_tax), "n_xrefs": len(results), "n_inactive": n_inactive, "n_active_no_organism": n_no_org,
            "maybe_truncated": len(results) >= UNIPARC_XREF_PARAMS["size"]}


# --------------------------------------------------------------------------- #
# NCBI Taxonomy
# --------------------------------------------------------------------------- #
TAX: dict[str, dict] = {}          # taxid (as returned) -> record
AKA: dict[str, str] = {}           # merged (old) taxid -> current taxid
TAX_BATCH: dict[str, str] = {}     # taxid -> id string of the efetch batch its record came from
TAX_CONFLICTS: list[dict] = []     # a taxid returned by two batches with different lineages
TAX_BATCHES: list[dict] = []       # batches requested (id string, replayed / live)


def parse_taxon(tx) -> dict:
    path = [(n.findtext("TaxId") or "", n.findtext("ScientificName") or "", n.findtext("Rank") or "")
            for n in tx.findall("LineageEx/Taxon")]
    tid, name, rank = tx.findtext("TaxId") or "", tx.findtext("ScientificName") or "", tx.findtext("Rank") or ""
    return {"taxid": tid, "name": name, "rank": rank, "lineage": tx.findtext("Lineage") or "",
            "path": path + [(tid, name, rank)], "update_date": tx.findtext("UpdateDate") or "",
            "aka": [a.text for a in tx.findall("AkaTaxIds/TaxId") if a.text]}


def pin_taxonomy_batches() -> int:
    """Load lib.common's list of logged POSTs (used by cached_id_batches) with only the entries logged up to
    TAXONOMY_LOG_CUTOFF_UTC. Returns the number of entries left out."""
    kept, dropped = [], 0
    with open(API_LOG, encoding="utf-8") as fh:
        for line in fh:
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            if rec.get("method") == "POST" and rec.get("params") and rec.get("cache"):
                if rec.get("utc", "") <= TAXONOMY_LOG_CUTOFF_UTC:
                    kept.append(rec)
                else:
                    dropped += 1
    common._LOGGED_POSTS = kept
    return dropped


def fetch_taxa(taxids) -> None:
    """NCBI Taxonomy records (efetch XML) of the taxids not yet loaded; same request parameters as
    lib.ncbi_helpers.fetch_taxonomy, batches replayed from logs/api_calls.jsonl by cached_id_batches. A taxid in
    several batches: the last batch wins (as fetch_taxonomy); a different lineage is recorded as a conflict."""
    want = sorted({str(t) for t in taxids if str(t).strip() and str(t) not in TAX and str(t) not in AKA}, key=int)
    if not want:
        return
    wanted = set(want)
    for chunk in cached_id_batches("efetch.fcgi", want, 200, db="taxonomy", retmode="xml"):
        ids = ",".join(chunk)
        before = live_count("ncbi_eutils")
        text = eutils("efetch.fcgi", ext="xml", post=True, db="taxonomy", id=ids, retmode="xml")
        TAX_BATCHES.append({"n_ids": len(chunk), "live": live_count("ncbi_eutils") != before, "ids": ids})
        root = ET.fromstring(text)
        for tx in root.findall("Taxon"):
            rec = parse_taxon(tx)
            old = TAX.get(rec["taxid"])
            if old and old["lineage"] != rec["lineage"] and wanted & {rec["taxid"], *rec["aka"]}:
                TAX_CONFLICTS.append({"taxid": rec["taxid"], "earlier": old["lineage"], "later": rec["lineage"]})
            TAX[rec["taxid"]] = rec
            TAX_BATCH[rec["taxid"]] = ids
            for a in rec["aka"]:
                AKA[a] = rec["taxid"]


def tax_rec(taxid: str) -> dict | None:
    t = str(taxid)
    return TAX.get(t) or TAX.get(AKA.get(t, ""))


def lca(taxids: list[str]) -> str:
    """Lowest common ancestor (deepest node shared by every lineage path, including the taxa themselves)."""
    paths = [[n[0] for n in tax_rec(t)["path"]] for t in taxids]
    common_prefix = []
    for nodes in zip(*paths):
        if len(set(nodes)) != 1:
            break
        common_prefix.append(nodes[0])
    if not common_prefix:
        raise SystemExit(f"no common ancestor for taxids {taxids}")
    return common_prefix[-1]


def ranks_of(rec: dict) -> dict[str, str]:
    """{rank: name} of the ranked nodes of the lineage plus the taxon itself."""
    out = {}
    for _, name, rank in rec["path"]:
        if rank and rank not in SKIP_RANKS:
            out[rank] = name
    return out


def lineage_columns(rec: dict) -> tuple[dict[str, str], list[str]]:
    """Rank columns from one NCBI record, and the notes (placeholder species, gaps, resolution)."""
    r = ranks_of(rec)
    vals = {"superkingdom": r.get("domain") or r.get("superkingdom") or ""}
    for k in RANKS[1:-1]:
        vals[k] = r.get(k, "")
    notes = []
    sp = r.get("species", "")
    vals["species"] = ""
    if sp:
        if not r.get("genus"):
            notes.append(f"NCBI species-rank name '{sp}' is a placeholder (no genus in the lineage), species left empty")
        elif PLACEHOLDER_RE.search(sp):
            notes.append(f"NCBI species-rank name '{sp}' is a placeholder (no species name), species left empty")
        else:
            vals["species"] = sp
    filled = [k for k in RANKS if vals[k]]
    lowest = filled[-1] if filled else ""
    if lowest and lowest != "species":
        notes.insert(0, f"not resolved below {lowest}")
    if lowest:
        gaps = [k for k in RANKS[:RANKS.index(lowest)] if not vals[k]]
        if gaps:
            notes.append("NCBI lineage has no " + ", ".join(gaps) + " rank")
    return vals, notes


def full_lineage(rec: dict) -> str:
    return f"{rec['lineage']}; {rec['name']}" if rec["lineage"] else rec["name"]


# --------------------------------------------------------------------------- #
# Completed copy of the lab's table (USER 2026-12-06, option A)
# --------------------------------------------------------------------------- #
def read_fasta(b: bytes) -> dict[str, str]:
    seqs, cur = {}, None
    for line in b.decode("utf-8").splitlines():
        if line.startswith(">"):
            cur = line[1:].split()[0]
            if cur in seqs:
                raise SystemExit(f"duplicate FASTA ID {cur}")
            seqs[cur] = []
        elif cur is not None:
            seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def lab_format(col: str, data: list[list], header: list[str]):
    """Writer for a filled cell in the lab's own format: the type of the lab's filled cells of that column (all of
    one type, or the step stops); floats as the lab's float values (Python repr, as cell_str writes the lab's
    cells), integers as integers, text as text."""
    j = header.index(col)
    types = {type(r[j]).__name__ for r in data if r[j] is not None}
    if len(types) != 1:
        raise SystemExit(f"lab column {col}: filled cells of several types {types}")
    t = types.pop()
    if t == "float":
        return lambda v: repr(float(v))
    if t == "int":
        return lambda v: str(int(v))
    return lambda v: str(v)


def pipeline_text(col: str, v: str) -> str:
    """Pipeline value as a number-like text the lab's table uses: flaI_walkerA_exact True/False -> 1/0."""
    if col == "flaI_walkerA_exact" and v:
        if v not in ("True", "False"):
            raise SystemExit(f"flaI_walkerA_exact value {v!r}")
        return "1" if v == "True" else "0"
    return v


def same_value(lab_v, pv: str) -> bool:
    """Lab cell (typed) vs pipeline text: numbers by value, text exactly, empty = empty."""
    if lab_v is None:
        return pv == ""
    if isinstance(lab_v, (int, float)):
        try:
            return pv != "" and float(pv) == float(lab_v)
        except ValueError:
            return False
    return str(lab_v) == pv


def snapshot_upi_by_sequence(seqs: dict[str, str]) -> tuple[dict[str, list[str]], list[str]]:
    """Exact-sequence search of the UniParc snapshot of step 03c (data/raw/uniparc_archaea/parts, Archaea, release in
    snapshot.json): {sequence: [UPI ...]} for the given sequences, reading only the length partitions they fall in.
    A UniParc ID stands for one exact sequence."""
    want = defaultdict(set)
    parts = []
    for f in sorted(UNIPARC_PARTS.glob("len_*.fasta.gz")):
        lo, hi = (int(v) for v in f.name[4:-9].split("_"))
        hit = {s for s in seqs.values() if lo <= len(s) <= hi}
        if hit:
            parts.append(f)
            want[f] |= hit
    found = defaultdict(list)
    for f in parts:
        import gzip
        READ[rel(f)] = sha256_file(f)
        cur, buf = None, []
        with gzip.open(f, "rt", encoding="ascii") as fh:
            for line in fh:
                if line.startswith(">"):
                    if cur and "".join(buf) in want[f]:
                        found["".join(buf)].append(cur)
                    cur, buf = line[1:].split()[0], []
                else:
                    buf.append(line.strip())
        if cur and "".join(buf) in want[f]:
            found["".join(buf)].append(cur)
    return found, [rel(f) for f in parts]


def uniparc_entry_sequence(upi: str) -> str:
    text = uniprot_get(f"uniparc/{upi}.fasta", ext="fasta")
    return "".join(ln.strip() for ln in text.splitlines() if not ln.startswith(">"))


def resolve_ids(rows, leaf, RA, ra, SEQ, CM):
    """Corrected ID per row (USER 2026-12-06): upi = a UniParc ID in canonical upper case, or empty.
    Lab ID a UniParc ID: upper-cased (it must be the UniParc ID of the row's tree leaf). Lab ID an NCBI accession:
    UniParc ID of the identical sequence from, in order, (1) the tree leaf's upi (tree_leaf_annotations.csv),
    (2) step 15's cut_domains_id_map.csv (uniparc_id, or a recorded absence), (3) exact-sequence search of the UniParc
    snapshot (data/raw/uniparc_archaea), (4) UniParc search dbid:<accession> (lib.common.uniprot_get, cached and
    logged), every candidate verified by its sequence (UniParc FASTA) = the tree-leaf sequence."""
    leaf_of_upi = {}
    for lid, u in zip(leaf["leaf_id"], leaf["upi"]):
        if u:
            if leaf_of_upi.get(u.upper(), lid) != lid:
                raise SystemExit(f"UniParc ID {u} on two tree leaves")
            leaf_of_upi[u.upper()] = lid
    out, verified_new, lookup = {}, set(), []
    acc_rows = [x for x in rows if not x["id"].strip().upper().startswith("UPI")]
    snap_hits, snap_parts = snapshot_upi_by_sequence({x["leaf"]: SEQ[x["leaf"]] for x in acc_rows}) if acc_rows \
        else ({}, [])
    cm_by_acc = defaultdict(list)
    for r in CM.itertuples():
        for a in {r.id_in_name, *str(r.ncbi_protein_id_best).split(";"), *str(r.ncbi_insdc_protein_ids).split(";"),
                  *str(r.ncbi_refseq_protein_ids).split(";")} - {""}:
            cm_by_acc[uv(a)].append(r)
    for x in rows:
        lid, raw = x["leaf"], x["id"]
        lf = leaf.loc[lid]
        if raw.strip().upper().startswith("UPI"):
            u = raw.strip().upper()
            if not UPI_RE.match(u) or leaf_of_upi.get(u) != lid:
                raise SystemExit(f"row {x['excel_row']}: {raw} is not the UniParc ID of its tree leaf {lid}")
            out[x["row"]] = {"upi": u, "fix": "case normalised" if u != raw else "", "note": ""}
            continue
        seq = SEQ[lid]
        trail, upi = [], ""
        if lf["upi"]:
            upi = lf["upi"].upper()
            trail.append(f"tree leaf {lid} has UniParc ID {upi}")
        else:
            trail.append(f"tree leaf {lid} has no UniParc ID (tree_leaf_annotations.csv)")
        cms = cm_by_acc.get(uv(raw), [])
        if not upi and cms:
            cu = {r.uniparc_id.upper() for r in cms if r.uniparc_id}
            st = sorted({r.uniprot_status for r in cms})
            if cu:
                upi = sorted(cu)[0] if len(cu) == 1 else ""
                trail.append(f"step 15 ID map: uniparc_id {', '.join(sorted(cu))}")
            else:
                trail.append(f"step 15 ID map ({rel(CUT_ID_MAP)}): status {', '.join(st)} ("
                             + "; ".join(sorted({r.mapping_note.split(' | ')[0] for r in cms})) + ")")
        if not upi and not (cms and any(r.uniprot_status == "no_uniparc_entry" for r in cms)):
            hits = snap_hits.get(seq, [])
            if len(hits) == 1:
                upi = hits[0]
                trail.append(f"identical sequence in the UniParc snapshot ({', '.join(snap_parts)}): {upi}")
            else:
                trail.append(f"no identical sequence in the UniParc snapshot (Archaea, release "
                             f"{json.loads(UNIPARC_SNAPSHOT.read_text(encoding='utf-8')).get('uniprot_release', '')})"
                             if not hits else f"several snapshot entries {hits}")
                if not UNIPARC_LOOKUP:
                    trail.append(f"UniParc search dbid:{raw.strip()} not run (no network in this run; run with "
                                 "--uniparc-lookup)")
                    out[x["row"]] = {"upi": "", "fix": "no UniParc ID; accession kept in protein_accession",
                                     "note": "; ".join(trail)}
                    lookup.append({"excel_row": x["excel_row"], "original_id": raw, "tree_leaf": lid, "upi": "",
                                   "trail": trail, "live_search_run": False})
                    continue
                res = json.loads(uniprot_get("uniparc/search", ext="json", query=f"dbid:{raw.strip()}",
                                             fields="upi", size=50, format="json")).get("results", [])
                cand = sorted({r["uniParcId"].upper() for r in res})
                ok = [c for c in cand if uniparc_entry_sequence(c) == seq]
                if len(ok) == 1:
                    upi = ok[0]
                    trail.append(f"UniParc search dbid:{raw.strip()} (rest.uniprot.org, {utcnow()[:10]}): {upi}, "
                                 "its sequence = the tree-leaf sequence")
                else:
                    trail.append(f"UniParc search dbid:{raw.strip()} (rest.uniprot.org, {utcnow()[:10]}): "
                                 + (f"entries {cand}, none with the identical sequence" if cand else "no entry"))
        if upi:
            if leaf_of_upi.get(upi, lid) != lid:
                raise SystemExit(f"row {x['excel_row']}: {upi} belongs to leaf {leaf_of_upi[upi]}, not {lid}")
            if upi not in leaf_of_upi:
                if upi not in snap_hits.get(seq, []) and uniparc_entry_sequence(upi) != seq:
                    raise SystemExit(f"row {x['excel_row']}: {upi} sequence differs from leaf {lid}")
                verified_new.add(upi)
            out[x["row"]] = {"upi": upi, "fix": f"NCBI accession replaced by UniParc ID {upi}",
                             "note": "; ".join(trail)}
        else:
            out[x["row"]] = {"upi": "", "fix": "no UniParc ID; accession kept in protein_accession",
                             "note": "; ".join(trail)}
        lookup.append({"excel_row": x["excel_row"], "original_id": raw, "tree_leaf": lid, "upi": upi,
                       "trail": trail})
    return out, leaf_of_upi, verified_new, lookup


def complete_lab_table(header: list[str], data: list[list], lab: pd.DataFrame, rows: list[dict],
                       leaf: pd.DataFrame) -> dict:
    """Write OUT_COMPLETED: the lab's 430 rows and 17 columns, each lab cell unchanged, the empty cells of
    FILL_COLUMNS filled from the pipeline, plus COMPLETED_COLUMNS. Returns the stats for the manifest."""
    from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint      # only for the pI / acidic % method check
    import numpy as np

    S11 = table(STEP11_TABLE)
    RA = table(STEP11_ALL, sep="\t")
    GC = table(GENOMIC_CONTEXT, sep="\t")
    SEQ = read_fasta(snap(TREE_FASTA))
    CM = table(CUT_ID_MAP)
    for df, name in ((S11, "record_id"), (RA, "record_id"), (GC, "protein_acc")):
        if not df[name].is_unique:
            raise SystemExit(f"duplicate {name} in a step-11 / step-05 table")
    ra = {uv(r): i for i, r in enumerate(RA["record_id"])}
    if len(ra) != len(RA):
        raise SystemExit(f"{rel(STEP11_ALL)}: record IDs not unique without version")
    s11 = {}
    for i, r in S11.iterrows():
        for k in {uv(r["record_id"]), uv(r["archaellin_tree_leaf"])} - {""}:
            if s11.get(k, i) != i:
                raise SystemExit(f"{rel(STEP11_TABLE)}: {k} names two rows")
            s11[k] = i
    gc = GC.set_index("protein_acc", drop=False)
    # step-11 CSV = the rows of archaellin_records_all.tsv with >= 1 criterion (same values, written as text)
    shared = [c for c in S11.columns if c in RA.columns]
    s11_vs_all = 0
    for i, r in S11.iterrows():
        a = RA.iloc[ra[uv(r["record_id"])]]
        diff = [c for c in shared if r[c] != a[c] and not _num_equal(r[c], a[c])]
        if diff:
            raise SystemExit(f"{r['record_id']}: step-11 CSV and {rel(STEP11_ALL)} differ in {diff}")
        s11_vs_all += 1
    if set(S11["record_id"]) != set(RA.loc[RA["n_criteria_met"].astype(int) > 0, "record_id"]):
        raise SystemExit("step-11 CSV is not the set of records meeting >= 1 criterion")

    fmt = {c: lab_format(c, data, header) for c in FILL_COLUMNS}
    ids, leaf_of_upi, verified_new, id_lookup = resolve_ids(rows, leaf, RA, ra, SEQ, CM)
    joined_without_upi = []
    out_rows, per_col_fill, xcheck, xcheck_rows = [], Counter(), defaultdict(Counter), defaultdict(list)
    lab_empty_pipeline_value = defaultdict(list)
    s11_vs_sources, s11_vs_sources_rows = defaultdict(Counter), defaultdict(list)
    criteria_note_counts, join_issues, still_empty_counts = Counter(), [], Counter()
    for x in rows:
        i, lid = x["row"], x["leaf"]
        lf = leaf.loc[lid]
        rec = RA.iloc[ra[uv(lid)]] if uv(lid) in ra else None
        if rec is None:
            raise SystemExit(f"row {x['excel_row']} {x['id']}: tree leaf {lid} not in {rel(STEP11_ALL)}")
        in_s11 = uv(lid) in s11
        s11row = S11.iloc[s11[uv(lid)]] if in_s11 else None
        key = rec["ncbi_acc_used_for_annotation"]
        if key and lf["annot_key"] and key != lf["annot_key"]:
            raise SystemExit(f"{lid}: step-11 annotation key {key} != leaf table annot_key {lf['annot_key']}")
        g = gc.loc[key] if key in gc.index else None
        seq = SEQ.get(lid)
        if seq is None:
            raise SystemExit(f"tree leaf {lid} not in {rel(TREE_FASTA)}")
        if lf["length_aa"] and int(lf["length_aa"]) != len(seq):
            raise SystemExit(f"{lid}: sequence length {len(seq)} != leaf table length_aa {lf['length_aa']}")
        n_crit = int(rec["n_criteria_met"])
        s11_src = (f"step-11 table {rel(STEP11_TABLE)} row {rec['record_id']}" if in_s11 else
                   f"step-11 record table {rel(STEP11_ALL)} row {rec['record_id']} (meets no criterion, so not in "
                   f"{rel(STEP11_TABLE)})")
        pv = {  # column -> (pipeline value as text, source)
            "length_aa": (str(len(seq)), f"length of the tree-leaf sequence {lid} ({rel(TREE_FASTA)})"),
            "organism": (lf["organism"], f"tree_leaf_annotations.csv organism of leaf {lid}"),
            "taxid": (lf["taxid"], f"tree_leaf_annotations.csv taxid of leaf {lid}"),
            "kingdom": (x["vals"]["kingdom"], f"step-29 NCBI lineage of taxid {x['rec']['taxid']}"),
            "phylum": (x["vals"]["phylum"], f"step-29 NCBI lineage of taxid {x['rec']['taxid']}"),
            "niche": (lf["niche"], f"tree_leaf_annotations.csv niche of leaf {lid}"),
            "nuc_acc": (g["nuc_acc"] if g is not None else "",
                        f"genomic context {rel(GENOMIC_CONTEXT)} row {key}"),
            "criteria_met": (rec["criteria_met"] if n_crit else "none", s11_src),
        }
        for c in MOTILITY_COLUMNS[1:]:
            pv[c] = (pipeline_text(c, rec[c]), s11_src)
        # internal consistency of the sources (stop on a difference)
        if rec["nuc_acc"] != pv["nuc_acc"][0]:
            raise SystemExit(f"{lid}: nuc_acc step 11 {rec['nuc_acc']!r} vs genomic context {pv['nuc_acc'][0]!r}")
        if rec["taxid"] != lf["taxid"] or rec["organism"] != lf["organism"]:
            raise SystemExit(f"{lid}: organism / taxid of step 11 and the leaf table differ")
        if in_s11:
            for c in FILL_COLUMNS:
                sv = pipeline_text(c, s11row[c])
                same = sv == pv[c][0] or _num_equal(sv, pv[c][0])
                if c in ("kingdom", "phylum", "niche"):          # other sources than step 11: reported
                    s11_vs_sources[c]["same" if same else "differs"] += 1
                    if not same:
                        s11_vs_sources_rows[c].append({"leaf": lid, "step11": sv, "source": pv[c][0]})
                elif not same:
                    raise SystemExit(f"{lid}: {c} step-11 CSV {sv!r} vs source {pv[c][0]!r}")

        lab_row = data[i]
        filled, sources, still = [], [], []
        new_cells = {}
        for c in FILL_COLUMNS:
            lv = lab_row[header.index(c)]
            p, src = pv[c]
            if lv is not None:
                if lab.loc[i, "criteria_met"]:      # a row the lab filled: cross-check
                    ok = same_value(lv, p)
                    xcheck[c]["agree" if ok else "differ"] += 1
                    if not ok:
                        xcheck_rows[c].append({"excel_row": x["excel_row"], "upi": x["id"], "lab": lv, "pipeline": p})
                continue
            if p == "":
                continue
            new_cells[c] = fmt[c](p)
            filled.append(c)
            sources.append(f"{c}: {src}")
            per_col_fill[c] += 1
            if lab.loc[i, "criteria_met"]:
                lab_empty_pipeline_value[c].append({"excel_row": x["excel_row"], "upi": x["id"], "pipeline": p})
        # cells still empty in the core columns (and the two not filled) and why
        for c in ["length_aa", "organism", "taxid", "kingdom", "phylum", "niche", "nuc_acc", "criteria_met"]:
            if lab_row[header.index(c)] is None and c not in new_cells:
                if c in ("kingdom", "phylum"):
                    why = (f"NCBI Taxonomy classifies taxid {x['rec']['taxid']} ({x['rec']['name']}) only to "
                           f"{x['vals']['superkingdom'] or 'no rank'} (lineage: {full_lineage(x['rec'])})")
                elif c == "nuc_acc":
                    why = (f"no genomic location (step 05 ipg_status "
                           f"'{g['ipg_status'] if g is not None else 'no row'}')")
                else:
                    why = "no pipeline value"
                still.append(f"{c}: {why}")
                still_empty_counts[c] += 1
        for c in NOT_FILLED:
            if lab_row[header.index(c)] is None:
                still.append(f"{c}: not filled (the lab computed it on a CUT-domain segment; this protein has no "
                             "CUT-domain range in the pipeline, and the lab's values are not reproduced exactly for "
                             "every row that has one; see the step-29 manifest)")
                still_empty_counts[c] += 1
        crit_note = CRITERIA_NOTE[rec["window_status"]] if n_crit == 0 else ""
        if n_crit == 0 and rec["window_status"] not in CRITERIA_NOTE:
            raise SystemExit(f"{lid}: window_status {rec['window_status']!r}")
        criteria_note_counts[crit_note or "(meets >= 1 criterion)"] += 1
        # rows the lab left empty although step 11 lists the record (the lab's join missed it)
        issue = ""
        if in_s11 and not lab.loc[i, "criteria_met"]:
            issue = (f"no UniParc ID; step-11 row keyed {s11row['record_id']}" if not s11row["upi"] else
                     f"step-11 row {s11row['record_id']} has upi {s11row['upi']}, the lab's ID is {x['id']}")
            join_issues.append({"excel_row": x["excel_row"], "upi": x["id"], "issue": issue})
        elif in_s11 and uv(s11row["upi"]) != x["key"]:
            joined_without_upi.append({"excel_row": x["excel_row"], "upi": x["id"],
                                       "step11_record": s11row["record_id"], "step11_upi": s11row["upi"]})
        idf = ids[x["row"]]
        out_rows.append({"original_id": cell_str(lab_row[0]),
                         **{h: cell_str(v) for h, v in zip(header, lab_row)}, **new_cells,
                         "upi": idf["upi"], "protein_accession": rec["ncbi_acc_used_for_annotation"],
                         "tree_leaf_id": lid, "id_fix": idf["fix"], "id_note": idf["note"],
                         "criteria_note": crit_note, "filled_columns": "; ".join(filled),
                         "fill_source": "; ".join(sources), "lab_join_issue": issue,
                         "still_empty_note": "; ".join(still)})
        x["_in_s11"], x["_n_crit"], x["_window"] = in_s11, n_crit, rec["window_status"]
    out = pd.DataFrame(out_rows, columns=["original_id"] + header + COMPLETED_COLUMNS)
    write_csv(out, OUT_COMPLETED)
    log.info("wrote %s: %d rows x %d columns", rel(OUT_COMPLETED), len(out), out.shape[1])

    # ---- checks on the written file
    back = read_csv_table(OUT_COMPLETED)
    if list(back.columns) != ["original_id"] + header + COMPLETED_COLUMNS or len(back) != EXPECTED_ROWS:
        raise SystemExit("completed CSV: wrong columns or row count")
    # original_id = the xlsx upi cell, cell by cell (also proves the row order)
    if back["original_id"].tolist() != [cell_str(r[0]) for r in data] or any(not isinstance(r[0], str) for r in data):
        raise SystemExit("completed CSV: original_id differs from the xlsx upi column")
    # corrected IDs: UniParc IDs only, upper case, unique; each maps back to the row's tree leaf
    up = back.loc[back["upi"] != "", "upi"]
    if not up.map(lambda u: bool(UPI_RE.match(u))).all() or not up.is_unique:
        raise SystemExit("completed CSV: corrected upi not all canonical UniParc IDs or not unique")
    if not back["tree_leaf_id"].is_unique or (back["tree_leaf_id"] == "").any():
        raise SystemExit("completed CSV: tree_leaf_id empty or not unique")
    for i, r in back.iterrows():
        if r["upi"] and leaf_of_upi.get(r["upi"], r["tree_leaf_id"]) != r["tree_leaf_id"]:
            raise SystemExit(f"row {i + 2}: upi {r['upi']} belongs to leaf {leaf_of_upi[r['upi']]}, not {r['tree_leaf_id']}")
        if r["upi"] and r["upi"] not in leaf_of_upi and r["upi"] not in verified_new:
            raise SystemExit(f"row {i + 2}: upi {r['upi']} neither a leaf's UniParc ID nor verified by sequence")
        if (r["upi"] != r["original_id"]) != bool(r["id_fix"]):
            raise SystemExit(f"row {i + 2}: id_fix does not match the ID change")
    bad, n_kept, n_new = [], 0, 0
    for i, row in enumerate(data):
        listed = set(filter(None, back.at[i, "filled_columns"].split("; ")))
        for j, v in enumerate(row):
            s, col = back.iat[i, j + 1], header[j]
            if col == "upi":
                continue                                   # corrected; the lab's value is original_id
            if v is None:
                if s != "" and col not in listed:
                    bad.append((i + 2, col, "filled but not listed"))
                if s == "" and col in listed:
                    bad.append((i + 2, col, "listed but empty"))
                n_new += s != ""
                continue
            n_kept += 1
            ok = ((isinstance(v, str) and s == v)
                  or (isinstance(v, int) and not isinstance(v, bool) and s == str(v) and int(s) == v)
                  or (isinstance(v, float) and s != "" and float(s) == v and s == repr(v)))
            if not ok or col in listed:
                bad.append((i + 2, col, v, s))
        for c in listed:
            if f"{c}: " not in back.at[i, "fill_source"]:
                bad.append((i + 2, c, "no fill_source"))
    if bad:
        raise SystemExit(f"completed CSV: {len(bad)} cell problems, e.g. {bad[:10]}")
    if not back.equals(out):
        raise SystemExit("completed CSV does not read back unchanged")
    if (back["criteria_met"] == "").any():
        raise SystemExit("completed CSV: a row without criteria_met")

    # ---- the lab's isoelectric_Point / acidic_AA_Percent: which sequence, and is it reproducible?
    full_pi = Counter()
    dom = defaultdict(set)
    for r in CM.itertuples():
        if r.uniparc_id and r.domain_start and r.domain_end:
            dom[r.uniparc_id.upper()].add((int(r.domain_start), int(r.domain_end)))
    repro = Counter()
    repro_rows = []
    empty_with_domain = 0
    for x in rows:
        lab_row = data[x["row"]]
        pi_l, ac_l = lab_row[header.index("isoelectric_Point")], lab_row[header.index("acidic_AA_Percent")]
        seq = SEQ[x["leaf"]]
        row_ids = {x["key"], (leaf.loc[x["leaf"]]["upi"] or "").upper()} - {""}
        cand = set().union(*(dom.get(u, set()) for u in row_ids))
        if pi_l is None:
            empty_with_domain += bool(cand)
            continue
        full_pi["full_length_pI_equal" if np.float32(IsoelectricPoint(seq).pi()) == np.float32(pi_l)
                else "full_length_pI_differs"] += 1
        if len(cand) != 1:
            repro["no single CUT-domain range in step 15's map"] += 1
            continue
        a, b = cand.pop()
        d = seq[a - 1:b]
        pi = IsoelectricPoint(d).pi()
        ac = 100 * (d.count("D") + d.count("E")) / len(d)
        ok = np.float32(pi) == np.float32(pi_l) and abs(ac - ac_l) < 1e-9
        repro["reproduced" if ok else "differs"] += 1
        if not ok:
            repro_rows.append({"excel_row": x["excel_row"], "upi": x["id"], "domain": f"{a}-{b}",
                               "lab_pI": pi_l, "pI": round(pi, 6), "lab_acidic": ac_l, "acidic": round(ac, 6)})
    n_lab = sum(1 for x in rows if lab.loc[x["row"], "criteria_met"])
    stats = {
        "output": rel(OUT_COMPLETED),
        "rows": len(out), "lab_rows_filled_by_lab": n_lab,
        "lab_cells_kept_unchanged": n_kept, "cells_filled": n_new,
        "fills_per_column": {c: per_col_fill[c] for c in FILL_COLUMNS},
        "rows_with_fills": int((back["filled_columns"] != "").sum()),
        "criteria_note": dict(criteria_note_counts),
        "rows_meeting_no_criterion_by_window_status": dict(Counter(x["_window"] for x in rows if x["_n_crit"] == 0)),
        "rows_lab_empty_by_reason": {
            "meets no criterion (not in the step-11 table)": sum(1 for x in rows if x["_n_crit"] == 0),
            "in the step-11 table but the lab's upi join missed it": len(join_issues),
            "lab_filled": n_lab},
        "lab_join_issues": join_issues,
        "lab_filled_rows_whose_step11_row_has_no_matching_upi": joined_without_upi,
        "id_fix": dict(Counter(v["fix"] or "(unchanged)" for v in ids.values())),
        "id_lookup": id_lookup,
        "live_requests_allowed_urls": LIVE_URLS,
        "still_empty_cells": dict(still_empty_counts),
        "still_empty_rows": [{"excel_row": x["excel_row"], "upi": x["id"], "note": out.at[x["row"], "still_empty_note"]}
                             for x in rows if any(k in out.at[x["row"], "still_empty_note"]
                                                  for k in ("kingdom:", "phylum:", "nuc_acc:", "niche:", "organism:",
                                                            "taxid:", "length_aa:"))],
        "cross_check_lab_filled_rows": {
            "rule": "for the rows the lab filled (criteria_met not empty), every non-empty lab cell of the fill columns "
                    "vs the pipeline value from the same source as the fills (numbers by value, flaI_walkerA_exact "
                    "True/False = 1/0, text exactly)",
            "per_column": {c: dict(xcheck[c]) for c in FILL_COLUMNS},
            "mismatches": {c: v for c, v in xcheck_rows.items()},
            "lab_empty_but_pipeline_value_filled": {c: v for c, v in lab_empty_pipeline_value.items()}},
        "step11_csv_vs_records_all": {"rows_compared": s11_vs_all, "differ": 0},
        "step11_csv_vs_fill_sources_kingdom_phylum_niche": {c: {**dict(s11_vs_sources[c]),
                                                                "rows": s11_vs_sources_rows[c][:20]}
                                                            for c in ("kingdom", "phylum", "niche")},
        "isoelectric_point_acidic_percent": {
            "filled": False,
            "finding": "the lab's values follow Biopython IsoelectricPoint(seq).pi() (equal as float32) and "
                       "100*(D+E)/length of a protein segment: for most rows the CUT-domain range of step 15's "
                       "cut_domains_id_map.csv (domain_start..domain_end); full-length values do not match in general",
            "full_length_check": dict(full_pi),
            "cut_domain_reproduction_lab_filled_rows": dict(repro),
            "cut_domain_not_reproduced": repro_rows,
            "lab_empty_rows_with_a_cut_domain_range": empty_with_domain,
            "why_not_filled": "none of the lab-empty rows has a CUT-domain range in the pipeline (the segment is "
                              "unknown), and the method is not reproduced exactly for every lab-filled row that has "
                              f"one ({repro['differs']} differ), so no value can be computed the lab's way"},
        "number_format": {c: "integer" if t == "int" else ("decimal" if t == "float" else "text")
                          for c, t in ((c, {type(r[header.index(c)]).__name__ for r in data
                                            if r[header.index(c)] is not None}.pop()) for c in FILL_COLUMNS)},
    }
    return stats


def _num_equal(a: str, b: str) -> bool:
    try:
        return a != "" and b != "" and float(a) == float(b)
    except ValueError:
        return False


# --------------------------------------------------------------------------- #
def main():
    if OFFLINE:
        block_network()
    t0 = time.time()
    run_utc = utcnow()
    n_later_posts = pin_taxonomy_batches()
    log.info("NCBI Taxonomy batches: replaying those logged up to %s (%d later logged POSTs not considered)",
             TAXONOMY_LOG_CUTOFF_UTC, n_later_posts)
    header, data = read_lab()
    lab = pd.DataFrame([[cell_str(v) for v in r] for r in data], columns=header)
    L = table(LEAF_TABLE)
    log.info("read %s once: sha256 %s, %d leaves", rel(LEAF_TABLE), READ[rel(LEAF_TABLE)], len(L))
    M = table(MEMBERS)
    LM = table(LEAF_MAP, sep="\t")
    DM = table(DEDUP_MAP, sep="\t")
    H = table(HITS, sep="\t")
    for col in ("leaf_id", "protein_acc", "upi", "ncbi_protein_acc_mapped", "identical_accessions", "organism", "taxid",
                "kingdom", "phylum", "id_source", "taxonomy_conflict", "taxonomy_note", "taxonomy_evidence"):
        if col not in L.columns:
            raise SystemExit(f"{rel(LEAF_TABLE)}: no column {col}")
    leaf = L.set_index("leaf_id", drop=False)
    hits = H.set_index("protein_acc", drop=False)
    if not (leaf.index.is_unique and hits.index.is_unique):
        raise SystemExit("duplicate leaf_id in the leaf table or protein_acc in hits.tsv")
    leaf_ids_in_map = set(LM["leaf_id"])
    snapshot = json.loads(snap(UNIPARC_SNAPSHOT).decode("utf-8"))

    # ---------------- row -> tree leaf ----------------
    by_id: dict[str, dict[str, set]] = defaultdict(lambda: defaultdict(set))
    for r in L.itertuples():
        for col in ("leaf_id", "protein_acc", "upi", "ncbi_protein_acc_mapped"):
            v = getattr(r, col)
            if v:
                by_id[uv(v)][r.leaf_id].add(col)
    mem_leaf: dict[str, set] = defaultdict(set)
    for r in M.itertuples():
        if r.leaf_archaellin:
            mem_leaf[uv(r.member)].add(r.leaf_archaellin)
    dedup = {uv(r.dropped_protein_acc): r.kept_leaf_id for r in DM.itertuples()} | \
            {uv(r.dropped_leaf_id): r.kept_leaf_id for r in DM.itertuples()}
    rows = []
    checks: dict = {}
    for i, r in lab.iterrows():
        key = uv(r["upi"])
        cands = by_id.get(key, {})
        if len(cands) > 1:
            raise SystemExit(f"row {i + 2} {r['upi']}: matches several leaves {sorted(cands)}")
        if cands:
            lid, cols = next(iter(cands.items()))
            basis = "tree_leaf_annotations " + "/".join(sorted(cols))
        elif len(mem_leaf.get(key, ())) == 1:
            lid, basis = next(iter(mem_leaf[key])), "structural_cluster_members_on_trees member"
        elif key in dedup:
            lid, basis = dedup[key], "dedup_map (identical sequence collapsed into the kept leaf)"
        else:
            lid, basis = "", "not matched"
        if lid and mem_leaf.get(key) and mem_leaf[key] != {lid}:
            raise SystemExit(f"row {i + 2} {r['upi']}: leaf {lid} but the member table says {sorted(mem_leaf[key])}")
        if lid and lid not in leaf_ids_in_map:
            raise SystemExit(f"row {i + 2} {r['upi']}: leaf {lid} not in {rel(LEAF_MAP)}")
        rows.append({"row": i, "excel_row": i + 2, "id": r["upi"], "key": key, "leaf": lid, "match_basis": basis,
                     "in_member_table": bool(mem_leaf.get(key))})
    unmatched = [x["id"] for x in rows if not x["leaf"]]
    if unmatched:
        raise SystemExit(f"rows without a tree leaf: {unmatched}")
    checks["row_to_leaf"] = {"passed": True, "rows": len(rows), "basis": dict(Counter(x["match_basis"] for x in rows)),
                             "also_in_member_table_same_leaf": sum(x["in_member_table"] for x in rows),
                             "distinct_leaves": len({x["leaf"] for x in rows})}
    if len({x["leaf"] for x in rows}) != len(rows):
        dup = [k for k, n in Counter(x["leaf"] for x in rows).items() if n > 1]
        log.warning("several rows map to the same leaf: %s", dup)
    log.info("row -> leaf: %s", checks["row_to_leaf"]["basis"])

    # ---------------- candidate taxids ----------------
    idx = api_log_index()
    for x in rows:
        r, lf = lab.loc[x["row"]], leaf.loc[x["leaf"]]
        x["lab_taxid"] = r["taxid"].strip()
        if x["lab_taxid"] and not x["lab_taxid"].isdigit():
            raise SystemExit(f"row {x['excel_row']}: lab taxid {x['lab_taxid']!r} is not a number")
        x["leaf_taxid"], x["leaf_id_source"] = lf["taxid"], lf["id_source"]
        x["xrefs"] = None
        if lf["id_source"] == "uniparc":
            if not lf["protein_acc"].upper().startswith("UPI"):
                raise SystemExit(f"leaf {x['leaf']}: id_source uniparc but protein_acc {lf['protein_acc']}")
            res = uniparc_xrefs(lf["protein_acc"], idx, allow_live=not x["lab_taxid"])
            if res is not None:
                x["xrefs"] = xref_taxids(res)
        elif lf["id_source"] != "ncbi_snapshot":
            raise SystemExit(f"leaf {x['leaf']}: unknown id_source {lf['id_source']}")
    fetch_taxa({x["lab_taxid"] for x in rows} | {x["leaf_taxid"] for x in rows}
               | {t for x in rows if x["xrefs"] for t in x["xrefs"]["by_taxid"]})

    # hits.tsv archaeal_xref_taxids vs the active archaeal cross-references read here (UniParc leaves)
    xref_check = Counter()
    for x in rows:
        if x["xrefs"] is None:
            continue
        arch = {t for t in x["xrefs"]["by_taxid"]
                if tax_rec(t) and "Archaea" in tax_rec(t)["lineage"].split("; ")}
        x["xrefs"]["non_archaeal"] = sorted(set(x["xrefs"]["by_taxid"]) - arch, key=int)
        h = hits.loc[x["leaf"]] if x["leaf"] in hits.index else None
        exp = set(filter(None, h["archaeal_xref_taxids"].split(";"))) if h is not None else None
        xref_check["equal" if exp == arch else "differs"] += 1
        if exp != arch:
            log.warning("%s: archaeal xref taxids %s, hits.tsv %s", x["leaf"], sorted(arch), sorted(exp or []))

    # ---------------- choose the taxid (priority 1-4) ----------------
    lca_taxids = []
    for x in rows:
        lf = leaf.loc[x["leaf"]]
        if x["lab_taxid"]:
            x["taxid_used"], x["source"] = x["lab_taxid"], "lab_table"
            x["detail"] = "taxid column of the lab table"
        elif x["leaf_id_source"] == "ncbi_snapshot" and x["leaf_taxid"]:
            x["taxid_used"] = x["leaf_taxid"]
            if x["key"] == uv(lf["protein_acc"]):
                x["source"] = "pipeline_leaf_ncbi_protein"
                x["detail"] = (f"tree leaf {x['leaf']} (this protein): taxid of its NCBI protein record "
                               "(step 03b, NCBI esummary / GenPept)")
            else:
                x["source"] = "pipeline_leaf_ncbi_protein_via_identical_accession"
                x["detail"] = (f"resolved through the identical accession {lf['protein_acc']}: the tree leaf that "
                               f"represents this sequence ({x['id']} matched its {x['match_basis'].split(' ', 1)[-1]}); "
                               "taxid of that NCBI protein record (step 03b, NCBI esummary / GenPept)")
        elif x["leaf_id_source"] == "uniparc" and x["xrefs"] and x["xrefs"]["by_taxid"]:
            bt = x["xrefs"]["by_taxid"]
            where = XREF_LOG[lf["protein_acc"].upper()]
            src_txt = f"{where['source']}, retrieved {where['retrieved_utc'][:10]}"
            listing = ", ".join(f"{t} ({len(v)} xref{'s' if len(v) > 1 else ''})"
                                for t, v in sorted(bt.items(), key=lambda kv: (-len(kv[1]), int(kv[0]))))
            if len(bt) == 1:
                x["taxid_used"], x["source"] = next(iter(bt)), "uniparc_xrefs"
                n_act = x["xrefs"]["n_xrefs"] - x["xrefs"]["n_inactive"]
                x["detail"] = (f"UniParc {lf['protein_acc']} (tree leaf, no NCBI-snapshot record): organism of its "
                               f"{n_act} active cross-reference{'s' if n_act != 1 else ''}, taxid {listing}; {src_txt}")
            else:
                x["source"], x["xref_taxids"] = "uniparc_xrefs_lca", sorted(bt, key=int)
                x["detail"] = (f"UniParc {lf['protein_acc']} (tree leaf, no NCBI-snapshot record): its active "
                               f"cross-references name {len(bt)} taxids, {listing}; lowest common ancestor used; "
                               f"{src_txt}")
                missing = [t for t in bt if not tax_rec(t)]
                if missing:
                    raise SystemExit(f"{x['id']}: no NCBI Taxonomy record for xref taxids {missing}")
                x["taxid_used"] = lca(list(bt))
                lca_taxids.append(x["taxid_used"])
        else:
            x["taxid_used"], x["source"], x["detail"] = "", "", ""
    need4 = [x for x in rows if not x["taxid_used"]]
    if need4:
        raise SystemExit("rows without a taxid from sources 1-3 (source 4, genome provenance, would be needed; it "
                         "needs step 18's protein -> genome table): "
                         + "; ".join(f"row {x['excel_row']} {x['id']} (leaf {x['leaf']})" for x in need4))
    fetch_taxa(lca_taxids)

    # ---------------- lineage, notes, flags ----------------
    api_idx_end = api_log_index()["taxonomy"]          # retrieval dates of the batches (incl. any new ones)

    def retrieved(t: str) -> str:
        cur = tax_rec(t)["taxid"]
        b = TAX_BATCH.get(cur, "")
        return (api_idx_end.get(b) or {}).get("utc", "")[:10] or "date not logged"

    no_record = [x["id"] for x in rows if not tax_rec(x["taxid_used"])]
    if no_record:
        raise SystemExit(f"taxids without an NCBI Taxonomy record: {no_record}")
    unresolved_alt = []
    for x in rows:
        r, lf = lab.loc[x["row"]], leaf.loc[x["leaf"]]
        rec = tax_rec(x["taxid_used"])
        vals, notes = lineage_columns(rec)
        x["vals"], x["rec"] = vals, rec
        if rec["taxid"] != x["taxid_used"]:
            notes.append(f"NCBI merged taxid {x['taxid_used']} into {rec['taxid']}")
        if x["source"] == "uniparc_xrefs_lca":
            parts = ", ".join(f"{t} {tax_rec(t)['name']}" for t in x["xref_taxids"])
            notes.append(f"UniParc cross-references disagree on the taxid ({parts}): lowest common ancestor "
                         f"{rec['taxid']} {rec['name']} ({rec['rank']}) used")
            x["tax_source"] = (f"NCBI Taxonomy efetch records of taxids {', '.join(x['xref_taxids'])} "
                               f"(retrieved {', '.join(sorted({retrieved(t) for t in x['xref_taxids']}))}) and of "
                               f"their LCA {rec['taxid']} (retrieved {retrieved(rec['taxid'])})")
        else:
            x["tax_source"] = f"NCBI Taxonomy efetch record of taxid {rec['taxid']} (retrieved {retrieved(rec['taxid'])})"
        if x["leaf_taxid"] and x["leaf_taxid"] != x["taxid_used"]:
            notes.append(f"tree leaf {x['leaf']} has taxid {x['leaf_taxid']} "
                         f"({tax_rec(x['leaf_taxid'])['name'] if tax_rec(x['leaf_taxid']) else 'no NCBI record'})")
        if x["source"] == "lab_table" and r["organism"].strip() and r["organism"].strip() != rec["name"]:
            notes.append(f"lab organism '{r['organism'].strip()}', NCBI name of taxid {rec['taxid']} '{rec['name']}'")
        lab_k, lab_p = r["kingdom"].strip(), r["phylum"].strip()
        diffs = [f"lab {k} '{lv}' but NCBI {k} '{vals[k] or '(none)'}'"
                 for k, lv in (("kingdom", lab_k), ("phylum", lab_p)) if lv and lv != vals[k]]
        x["disagree"] = "yes" if diffs else ("no" if (lab_k or lab_p) else "")
        x["diffs"] = diffs
        notes = diffs + notes
        x["lab_missing"] = "yes" if not (lab_k or lab_p) else "no"
        if x["lab_missing"] == "yes":
            have = [c for c in ("organism", "taxid") if r[c].strip()]
            if have:
                notes.append("lab table has " + " and ".join(have) + " but no kingdom / phylum")
        x["notes"] = notes
        if not vals["kingdom"]:
            unresolved_alt.append(x)

    # rows without a kingdom: what the other sources say (reported in the note; never used, priority order)
    for x in unresolved_alt:
        upi = x["key"] if x["key"].startswith("UPI") else (leaf.loc[x["leaf"]]["upi"] or "").upper()
        alt = []
        if x["leaf_taxid"]:
            alt.append(("tree leaf", x["leaf_taxid"]))
        if upi:
            res = uniparc_xrefs(upi, idx, allow_live=True)
            if res is not None:
                x["alt_xrefs"] = xref_taxids(res)
                alt += [(f"UniParc {upi} cross-reference", t) for t in x["alt_xrefs"]["by_taxid"]]
        fetch_taxa([t for _, t in alt])
        seen, texts = set(), []
        for what, t in alt:
            if (what, t) in seen:
                continue
            seen.add((what, t))
            rr = tax_rec(t)
            if not rr:
                texts.append(f"{what} taxid {t} (no NCBI record)")
                continue
            v, _ = lineage_columns(rr)
            low = [k for k in RANKS if v[k]]
            texts.append(f"{what} taxid {t} {rr['name']} (resolved to {low[-1] if low else 'nothing'})")
        better = [t for _, t in alt if tax_rec(t) and lineage_columns(tax_rec(t))[0]["kingdom"]]
        x["notes"].append("no kingdom in NCBI Taxonomy; other sources: " + ("; ".join(texts) or "none")
                          + (" (a source of lower priority names a kingdom; not used)" if better else
                             " (none names a kingdom)"))
        x["alt_better"] = better

    # ---------------- output table ----------------
    out = lab.copy()
    if set(NEW_COLUMNS) & set(out.columns):
        raise SystemExit(f"new columns collide with the input: {set(NEW_COLUMNS) & set(out.columns)}")
    newvals = []
    for x in rows:
        rec, vals = x["rec"], x["vals"]
        filled = [k for k in RANKS if vals[k]]
        newvals.append({
            "tree_leaf_id": x["leaf"], "taxid_used": x["taxid_used"], "taxid_source": x["source"],
            "taxid_source_detail": x["detail"], "ncbi_organism": rec["name"], "ncbi_taxid_rank": rec["rank"],
            **{f"ncbi_{k}": vals[k] for k in RANKS}, "ncbi_lineage": full_lineage(rec),
            "lowest_rank_resolved": filled[-1] if filled else "", "taxonomy_source": x["tax_source"],
            "taxonomy_note": "; ".join(x["notes"]), "lab_taxa_missing": x["lab_missing"],
            "lab_ncbi_disagree": x["disagree"]})
    out = pd.concat([out, pd.DataFrame(newvals, columns=NEW_COLUMNS)], axis=1)
    write_csv(out, OUT)
    log.info("wrote %s: %d rows x %d columns", rel(OUT), len(out), out.shape[1])

    # ---------------- checks ----------------
    back = read_csv_table(OUT)
    if list(back.columns) != header + NEW_COLUMNS or len(back) != EXPECTED_ROWS:
        raise SystemExit("written CSV: wrong columns or row count")
    if back["upi"].tolist() != [cell_str(r[0]) for r in data]:
        raise SystemExit("written CSV: row order differs from the input")
    bad = []
    for i, row in enumerate(data):
        for j, v in enumerate(row):
            s = back.iat[i, j]
            ok = ((v is None and s == "") or (isinstance(v, str) and s == v)
                  or (isinstance(v, int) and not isinstance(v, bool) and s == str(v) and int(s) == v)
                  or (isinstance(v, float) and s != "" and float(s) == v))
            if not ok:
                bad.append((i + 2, header[j], v, s))
    if bad:
        raise SystemExit(f"{len(bad)} original cells differ in the written CSV: {bad[:10]}")
    if not back[NEW_COLUMNS].equals(out[NEW_COLUMNS]):
        raise SystemExit("written CSV: new columns do not read back unchanged")
    checks["original_cells_unchanged"] = {"passed": True, "rows": len(data), "columns": len(header),
                                          "cells_compared": len(data) * len(header),
                                          "rule": "text exactly; integers as text and value; decimals by value "
                                                  "(Python shortest repr); empty = empty"}
    # every filled rank: from the NCBI record of the row's taxid, with its source
    rank_bad = []
    for x, nv in zip(rows, newvals):
        vals, _ = lineage_columns(tax_rec(nv["taxid_used"]))
        for k in RANKS:
            if nv[f"ncbi_{k}"] != vals[k] or (nv[f"ncbi_{k}"] and not (nv["taxid_source"] and nv["taxonomy_source"]
                                                                        and nv["taxid_used"])):
                rank_bad.append((x["id"], k))
        if nv["taxid_source"] not in SOURCE_ORDER:
            rank_bad.append((x["id"], "taxid_source"))
    if rank_bad:
        raise SystemExit(f"ranks without a matching NCBI record / source: {rank_bad[:10]}")
    checks["each_filled_rank_has_source"] = {
        "passed": True, "filled_rank_cells": int(sum((out[c] != "").sum() for c in RANK_COLS)),
        "rule": "every rank value = the rank re-derived from the NCBI Taxonomy record of taxid_used; taxid_used, "
                "taxid_source and taxonomy_source non-empty for every row with a rank"}
    # lab kingdom / phylum vs NCBI
    compared = [x for x in rows if x["disagree"]]
    disagreements = [{"excel_row": x["excel_row"], "upi": x["id"], "taxid_used": x["taxid_used"], "differences": x["diffs"]}
                     for x in rows if x["disagree"] == "yes"]
    checks["lab_kingdom_phylum_vs_ncbi"] = {
        "rows_compared": len(compared),
        "kingdom_compared": int(sum(1 for x in rows if lab.loc[x["row"], "kingdom"].strip())),
        "phylum_compared": int(sum(1 for x in rows if lab.loc[x["row"], "phylum"].strip())),
        "agree": sum(1 for x in compared if x["disagree"] == "no"), "disagree": len(disagreements),
        "disagreements": disagreements}
    # cross-checks (reported)
    lab_vs_leaf = Counter("no lab taxid" if not x["lab_taxid"] else
                          ("same" if x["lab_taxid"] == x["leaf_taxid"] else "differs") for x in rows)
    org_diff = [{"excel_row": x["excel_row"], "upi": x["id"], "lab_organism": lab.loc[x["row"], "organism"].strip(),
                 "ncbi_name": x["rec"]["name"], "taxid": x["taxid_used"]}
                for x in rows if x["source"] == "lab_table" and lab.loc[x["row"], "organism"].strip()
                and lab.loc[x["row"], "organism"].strip() != x["rec"]["name"]]
    leaf_vs_ncbi = Counter()
    leaf_vs_ncbi_list = []
    for x in rows:
        lf = leaf.loc[x["leaf"]]
        same = lf["kingdom"] == x["vals"]["kingdom"] and lf["phylum"] == x["vals"]["phylum"]
        leaf_vs_ncbi["same" if same else "differs"] += 1
        if not same:
            leaf_vs_ncbi_list.append({"upi": x["id"], "leaf": x["leaf"], "leaf_kingdom_phylum": [lf["kingdom"], lf["phylum"]],
                                      "ncbi": [x["vals"]["kingdom"], x["vals"]["phylum"]], "taxid_source": x["source"]})
    checks["cross_checks"] = {
        "lab_taxid_vs_tree_leaf_taxid": dict(lab_vs_leaf),
        "lab_organism_vs_ncbi_name_of_lab_taxid": {"compared": sum(1 for x in rows if x["source"] == "lab_table"
                                                                   and lab.loc[x["row"], "organism"].strip()),
                                                   "differ": len(org_diff), "rows": org_diff},
        "ncbi_kingdom_phylum_vs_tree_leaf_table": {**dict(leaf_vs_ncbi), "rows": leaf_vs_ncbi_list},
        "taxid_used_vs_tree_leaf_taxid": dict(Counter("same" if x["taxid_used"] == x["leaf_taxid"] else "differs"
                                                      for x in rows)),
        "uniparc_archaeal_xref_taxids_vs_hits_tsv": dict(xref_check),
        "uniparc_rows_with_non_archaeal_xrefs": [x["id"] for x in rows if x["xrefs"] and x["xrefs"]["non_archaeal"]],
        "uniparc_xref_lists_maybe_truncated": [x["id"] for x in rows if x["xrefs"] and x["xrefs"]["maybe_truncated"]],
        "taxonomy_batch_lineage_conflicts": TAX_CONFLICTS,
    }

    # ---------------- completed copy of the lab's table (USER 2026-12-06) ----------------
    completed = complete_lab_table(header, data, lab, rows, leaf)

    # ---------------- counts ----------------
    miss = [i for i, x in enumerate(rows) if x["lab_missing"] == "yes"]

    def rank_counts(ix):
        return {k: int(sum(1 for i in ix if newvals[i][f"ncbi_{k}"])) for k in RANKS}

    stay_unknown = [{"excel_row": x["excel_row"], "upi": x["id"], "tree_leaf": x["leaf"], "taxid_used": x["taxid_used"],
                     "taxid_source": x["source"], "ncbi_organism": x["rec"]["name"], "ncbi_lineage": full_lineage(x["rec"]),
                     "lowest_rank_resolved": newvals[i]["lowest_rank_resolved"],
                     "why": (f"NCBI Taxonomy classifies taxid {x['rec']['taxid']} ({x['rec']['name']}) only to "
                             f"{newvals[i]['lowest_rank_resolved'] or 'no rank'} "
                             f"{x['vals'].get(newvals[i]['lowest_rank_resolved'], '')} "
                             f"(lineage: {x['rec']['lineage'] or 'root'}); "
                             + ("a lower-priority source names a kingdom (not used)" if x.get("alt_better") else
                                "the other sources give the same taxon or none deeper")),
                     "lab_taxa_missing": x["lab_missing"]}
                    for i, x in enumerate(rows) if not x["vals"]["kingdom"]]
    stats = {
        "rows": len(rows),
        "rows_lab_taxa_missing": len(miss),
        "rows_lab_taxa_missing_with_lab_taxid": sum(1 for i in miss if rows[i]["lab_taxid"]),
        "taxid_source": {s: sum(1 for x in rows if x["source"] == s) for s in SOURCE_ORDER},
        "taxid_source_lab_taxa_missing": {s: sum(1 for i in miss if rows[i]["source"] == s) for s in SOURCE_ORDER},
        "filled_by_rank_lab_taxa_missing": rank_counts(miss),
        "filled_by_rank_all_rows": rank_counts(range(len(rows))),
        "lowest_rank_resolved_lab_taxa_missing": dict(Counter(newvals[i]["lowest_rank_resolved"] for i in miss)),
        "lowest_rank_resolved_all_rows": dict(Counter(nv["lowest_rank_resolved"] for nv in newvals)),
        "kingdom_lab_taxa_missing": dict(Counter(newvals[i]["ncbi_kingdom"] or "(none)" for i in miss)),
        "phylum_lab_taxa_missing": dict(Counter(newvals[i]["ncbi_phylum"] or "(none)" for i in miss)),
        "species_placeholder_rows": sum(1 for x in rows if any("placeholder" in n for n in x["notes"])),
        "rows_without_kingdom": stay_unknown,
        "rows_without_phylum": [x["id"] for x in rows if not x["vals"]["phylum"]],
        "lca_rows": [{"upi": x["id"], "xref_taxids": x["xref_taxids"], "lca": x["taxid_used"], "lca_name": x["rec"]["name"],
                      "lca_rank": x["rec"]["rank"], "tree_leaf_taxid": x["leaf_taxid"]}
                     for x in rows if x["source"] == "uniparc_xrefs_lca"],
        "checks": checks,
        "completed_table": completed,
    }

    # ---------------- provenance ----------------
    tax_used = sorted({tax_rec(t)["taxid"] for x in rows for t in [x["taxid_used"], *x.get("xref_taxids", [])]}, key=int)
    api_idx_end = api_log_index()["taxonomy"]          # again: includes batches fetched for the notes
    batch_dates = sorted({(api_idx_end.get(TAX_BATCH[t]) or {}).get("utc", "") for t in tax_used} - {""})
    upd = sorted(TAX[t]["update_date"] for t in tax_used if TAX[t]["update_date"])
    prov = request_provenance()
    xref_src = Counter(v["source"] for v in XREF_LOG.values())
    xref_dates = sorted({v["retrieved_utc"][:10] for v in XREF_LOG.values() if v.get("retrieved_utc")})
    api = {
        "requests_this_run": prov,
        "live_requests_total": int(sum(prov["live_requests"].values())),
        "ncbi_taxonomy_batches": [{k: v for k, v in b.items() if k != "ids"}
                                  | {"logged_retrieval_utc": (api_idx_end.get(b["ids"]) or {}).get("utc", ""),
                                     "cache": (api_idx_end.get(b["ids"]) or {}).get("cache", ""),
                                     "ids_head": b["ids"][:60]}
                                  for b in TAX_BATCHES],
        "ncbi_taxonomy_batches_note": "live = downloaded by this run; a batch whose logged retrieval is on the day of "
                                      "this step's first run (2026-12-02) was downloaded by step 29 itself",
        "uniparc_xrefs_read": {"by_source": dict(xref_src), "retrieval_dates": xref_dates,
                               "live": sorted(u for u, v in XREF_LOG.items() if v.get("live"))},
        "uniprot_release_note": (f"step 03b's xref responses (data/raw/uniprot) carry no release header; the UniParc "
                                 f"snapshot of {snapshot.get('utc_partitioned', '')[:10]} "
                                 f"({rel(UNIPARC_SNAPSHOT)}) records release {snapshot.get('uniprot_release', '')}"),
    }
    ncbi_tax = {"service": "NCBI Taxonomy, E-utilities efetch db=taxonomy retmode=xml (lib.common.eutils)",
                "version": "NCBI Taxonomy has no release number; the records are dated by their first retrieval "
                           "(logs/api_calls.jsonl) and their own UpdateDate",
                "records_used": len(tax_used),
                "first_retrieval_utc_of_batches_used": {"min": batch_dates[0] if batch_dates else "",
                                                        "max": batch_dates[-1] if batch_dates else "",
                                                        "dates": sorted({d[:10] for d in batch_dates})},
                "record_update_date_max": upd[-1] if upd else "", "record_update_date_min": upd[0] if upd else ""}
    changed = {p: s for p, s in READ.items() if sha256_file(ROOT / p) != s}
    notes = ["Taxid priority: lab_table > pipeline leaf (NCBI protein record) > UniParc cross-references (LCA if they "
             "disagree) > genome provenance (guard only; not needed).",
             f"{rel(LEAF_TABLE)} was read once at the start (sha256 {READ[rel(LEAF_TABLE)]}); step 09 may rewrite it "
             "(its taxonomy columns do not change)."]
    if changed:
        notes.append(f"inputs changed while this step ran (output = the versions read, sha256 in params): {sorted(changed)}")
        log.warning("inputs changed during the run: %s", sorted(changed))
    params = {
        "input": rel(IN_XLSX), "sheet": SHEET, "sha256_of_bytes_read": READ,
        "taxid_priority": SOURCE_ORDER,
        "taxid_sources": {
            "lab_table": "the input's taxid column",
            "pipeline_leaf_ncbi_protein": "tree_leaf_annotations.csv taxid of a leaf with id_source ncbi_snapshot "
                                          "(step 03b: NCBI esummary, GenPept fallback); _via_identical_accession when "
                                          "the row's ID is another ID of the same sequence",
            "uniparc_xrefs": "organism taxids of the active cross-references of the UniParc entry (leaf id_source "
                             "uniparc); several taxids -> lowest common ancestor (uniparc_xrefs_lca)",
            "genome_provenance": "guard: the step stops if a row has no taxid from the sources above"},
        "uniparc_xref_request": {"url": UNIPROT + "uniparc/<UPI>/databases", "params": UNIPARC_XREF_PARAMS,
                                 "cache_order": ["data/raw/uniprot (step 03b)", "data/raw/uniprot_cut_domains (step 15)",
                                                 "live via lib.common.uniprot_get"],
                                 "not_used": "data/raw/uniparc_archaea (FASTA headers: ID and status only)"},
        "ncbi_taxonomy": ncbi_tax,
        "rank_columns": {"ncbi_superkingdom": "NCBI 'domain' (2025 name) or 'superkingdom'",
                         "others": "NCBI ranked nodes of LineageEx plus the taxon itself; no rank / clade / cellular "
                                   "root skipped"},
        "species_placeholder_rule": "ncbi_species empty when NCBI's species-rank name has no genus in the lineage or "
                                    f"matches /{PLACEHOLDER_RE.pattern}/i",
        "row_to_leaf": "row ID unversioned, case-insensitive = leaf_id / protein_acc / upi / ncbi_protein_acc_mapped "
                       "of tree_leaf_annotations.csv; fallbacks: member table, dedup_map",
        "output_format": "CSV, UTF-8 with BOM, CRLF (lib.common.write_csv)",
        "completed_table": {
            "output": rel(OUT_COMPLETED),
            "request": "USER 2026-12-06, option A: the lab's table with its empty cells filled from the pipeline",
            "fill_columns": FILL_COLUMNS, "not_filled": NOT_FILLED,
            "sources": {"length_aa": f"length of the tree-leaf sequence ({rel(TREE_FASTA)})",
                        "organism, taxid, niche": "tree_leaf_annotations.csv of the row's tree leaf",
                        "kingdom, phylum": "this step's NCBI lineage of taxid_used",
                        "nuc_acc": f"{rel(GENOMIC_CONTEXT)} (step 05), row of the step-11 annotation accession",
                        "criteria_met and motility columns": f"step 11: {rel(STEP11_TABLE)} if the record is listed, "
                                                             f"else {rel(STEP11_ALL)} (every record); criteria_met "
                                                             "'none' when no criterion is met"},
            "row_to_step11_record": "tree leaf of the row = step-11 record_id / archaellin_tree_leaf, version-insensitive",
            "criteria_note": CRITERIA_NOTE,
            "lab_cells": "kept unchanged (text exactly; decimals written as Python repr, as in the taxa table)",
            "offline": OFFLINE, "uniparc_lookup": UNIPARC_LOOKUP},
        "taxonomy_batch_log_cutoff_utc": TAXONOMY_LOG_CUTOFF_UTC,
        "taxonomy_batch_log_cutoff_reason": "replay the NCBI Taxonomy batches of this step's 2026-12-02 run; later "
                                            "steps logged overlapping batches that cached_id_batches would prefer "
                                            "(same lineages, later retrieval date)",
    }
    inputs = [IN_XLSX, LEAF_TABLE, MEMBERS, LEAF_MAP, DEDUP_MAP, HITS, UNIPARC_SNAPSHOT, STEP11_TABLE, STEP11_ALL,
              GENOMIC_CONTEXT, TREE_FASTA, CUT_ID_MAP]
    stats["api"] = api
    write_step_manifest(STEP, params=params, inputs=inputs, outputs=[OUT, OUT_COMPLETED], stats=stats, notes=notes)

    # the NCBI API key must not appear in any file written by this run
    key = str(CFG["ncbi"].get("api_key") or "")
    log_files = [Path(h.baseFilename) for h in log.handlers if hasattr(h, "baseFilename")]
    if key:
        for p in [OUT, OUT_COMPLETED, MANIFESTS / f"{STEP}.json", *log_files]:
            if key in p.read_text(encoding="utf-8-sig", errors="replace"):
                raise SystemExit(f"the NCBI API key appears in {rel(p)}")
    log.info("API key check: not in the output, manifest or log (%s)", "key set" if key else "no key configured")

    log.info("taxid sources: %s", {k: v for k, v in stats["taxid_source"].items() if v})
    log.info("lab-missing rows (%d): taxid sources %s", len(miss),
             {k: v for k, v in stats["taxid_source_lab_taxa_missing"].items() if v})
    log.info("lab-missing rows filled by rank: %s", stats["filled_by_rank_lab_taxa_missing"])
    log.info("all rows filled by rank: %s", stats["filled_by_rank_all_rows"])
    log.info("lab kingdom/phylum vs NCBI: %d rows compared, %d agree, %d disagree",
             checks["lab_kingdom_phylum_vs_ncbi"]["rows_compared"], checks["lab_kingdom_phylum_vs_ncbi"]["agree"],
             checks["lab_kingdom_phylum_vs_ncbi"]["disagree"])
    for d in disagreements:
        log.info("  disagreement row %s %s: %s", d["excel_row"], d["upi"], "; ".join(d["differences"]))
    for u in stay_unknown:
        log.info("  no kingdom: row %s %s (%s %s): %s", u["excel_row"], u["upi"], u["taxid_source"], u["taxid_used"], u["why"])
    log.info("cross-checks: %s", json.dumps({k: (v if not isinstance(v, dict) or "rows" not in v else
                                                 {kk: vv for kk, vv in v.items() if kk != "rows"})
                                             for k, v in checks["cross_checks"].items()}, default=str))
    log.info("NCBI Taxonomy: %d records, batches first retrieved %s; API live requests %s, cache hits %s",
             len(tax_used), ncbi_tax["first_retrieval_utc_of_batches_used"]["dates"], prov["live_requests"],
             prov["cache_hits"])
    log.info("done in %.0f s (run started %s)", time.time() - t0, run_utc)


if __name__ == "__main__":
    main()
