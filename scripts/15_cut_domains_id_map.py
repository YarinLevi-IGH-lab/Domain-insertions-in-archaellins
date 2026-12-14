"""Step 15: ID map of the user's 'CUT domains names' sheet (UniParc / UniProtKB / NCBI protein IDs).

Read by step 09 (structural-cluster members -> hits: cross-check and the INSDC-named members) and step 25 (cut-domain
files -> hits; it checks this step's manifest). The user's sheet lists structure-file names, not PDB IDs:
UniProtKB accessions (C3MJJ7.pdb), UniParc IDs in mixed case (upi000367febd.pdb, UPI00022D9642.pdb) and a few NCBI
protein accessions in lower case (mij0364300.pdb, mij0364301.pdb, bhu16904.pdb). Every name is mapped, with the live
UniProt REST API (rest.uniprot.org), to its UniParc entry and from there to the UniProtKB accessions (active /
inactive, Swiss-Prot / TrEMBL), the NCBI protein accessions (INSDC = EMBL/ENA/DDBJ/GenBank protein IDs, and RefSeq),
PDB IDs, organism and taxid. The release is read from the X-UniProt-Release response header of every call.

Input:   input/CUT domains names.xlsx (Sheet1: PDB_File_Name, UniParc ID (empty)); only read. It is the list of the
         2026-11-03 folder (369 names) and is kept as the row list of the ID map; since 2026-11-29 most model files are
         not in it and are mapped in the per-file table.
         the structure folder: config inputs.cut_domains_dir (USER 2026-12-02: input/cut_domains_filtered/
         cut_domains_filtered/, the 430 models of the new cluster list, mostly named by UniParc ID, 174 of them in lower
         case; until 2026-12-02 input/cut_domains/cut_domains_all/ with 473 models, until 2026-11-29 input/cut_domains/
         with 353 models (2026-11-15), before that input/cut_domains/cut_domains/ with INTECT/ full-length .cif models);
         config inputs.cut_domains_zip (input/cut_domains_filtered.zip; index only, nothing is extracted) if set and
         present; only read
         config inputs.structure_clusters (USER 2026-12-02: input/archellins_280plus_table_filtered.xlsx, one row per
         protein; read by the shared loader lib.cluster_list): the folder must hold exactly one .pdb per member of the
         list (file stem = member ID, case-insensitive; lib.cluster_list.match_cut_domain_files stops otherwise); the
         per-file table names each file's member and cluster
         data/interim/hits.tsv, data/interim/hits_full.fasta (PSI-BLAST hit set; read-only, sequences are compared
         exactly, via md5, and by accession). USER 2026-11-15 (standalone rebase): the lab list is not read (the former
         columns lab_supplement_only and lab_source_data_rows are gone).
         The outputs of the 2026-11-04 run (old hit set, 2026-11-03 folder) are archived byte-identically in
         data/archive/old_production_search/step15/ (read by the other session's step 18, not by this step).
Network: rest.uniprot.org only (UniProtKB entry, UniParc entry, /uniparc/{upi}/databases with cursor pagination,
         UniParc search dbid:/checksum:). Every response is cached with its headers under
         data/raw/uniprot_cut_domains/ and logged to logs/api_calls.jsonl, so a re-run is frozen at the first
         retrieval. NCBI E-utilities (efetch, protein GenPept) are used only for NCBI accessions that UniParc does
         not know, at <= 1 request/s.

Mapping rules
  UniProtKB accession  entry JSON (active / obsolete: deleted, merged, demerged / secondary accession that
                       redirects to the primary one); UniParc ID from extraAttributes.uniParcId, else from the
                       UniParc search dbid:<acc>; the same search lists every UniParc entry that ever referenced the
                       accession (older sequence versions) -> uniparc_alternative_ids.
  UniParc ID           UniParc entry (sequence, md5, common taxon) + ALL cross-references (/databases, paginated).
  NCBI accession       UniParc search dbid:<acc> (verified against the entry's cross-references); if empty, efetch
                       gives accession.version, organism and sequence, and the UniParc entry with the identical
                       sequence is looked up by CRC64 (checksum:) and verified by exact sequence comparison.
Cross-reference classes (UniParc 'database'): UniProtKB/Swiss-Prot, UniProtKB/TrEMBL (+ isoforms) -> UniProtKB;
  EMBL (UniParc's name for all INSDC protein IDs, also WGS/CON/DDBJ) -> INSDC; RefSeq; PDB. Version suffixes are
  appended (WP_011222137.1). 'active' is UniParc's flag of the cross-reference.

Structure check (each row with a file in the folder; a file is matched to a row by its name, case-insensitively, by
truncated UPI prefix (00279ace4a.pdb = UPI00279ACE4A), by the same resolved UniParc ID (the file is named by an
obsolete accession of the row's UniParc entry), or because the row's UniParc entry is an older sequence version of
the file's accession): CA atoms of MODEL 1 give the structure sequence; it is
searched as an exact substring of the full sequence (UniParc, or efetch for NCBI-only IDs). domain_start/end are the
positions in the full sequence. The PDB files carry the full sequence in SEQRES and the cut domain in ATOM; residue
numbers are positions in the full sequence. 'exact_segments' = discontinuous domain whose every residue equals the
full sequence at its residue number. Files with several MODELs are reported (models 2.. are other proteins).
Project cross-reference: exact sequence match (md5) against hits_full.fasta, plus accession match; ids and
best_ref_class of the matching hits.

Columns of the main table (several IDs are separated by ';'): uniparc_id; uniparc_alternative_ids (other UniParc
entries that ever referenced the accession); uniprot_accession (the accession named in the file, if it is a UniProtKB
accession - the primary one if it was merged -, else the first active, otherwise first inactive UniProtKB cross-reference
of the UniParc entry; Swiss-Prot first); uniprot_status = active | secondary_accession_merged | obsolete_deleted |
obsolete_merged | obsolete_demerged | not_found (named accession) or active | only_inactive_xrefs | no_uniprotkb_xref |
no_uniparc_entry (name is a UPI / NCBI ID); uniprot_accessions_active / _inactive / uniprot_swissprot_active (all from
the UniParc cross-references, UniParc's own active flag); ncbi_protein_id_best = the user's own NCBI accession for
NCBI names, else the first RefSeq (WP_ first), else the first INSDC protein ID; ncbi_refseq_protein_ids,
ncbi_insdc_protein_ids (active; versions appended), ncbi_inactive_protein_ids; pdb_ids (active PDB cross-references);
organism/taxid (UniProtKB entry, else the cross-reference of the named accession, else the most frequent among the
active cross-references); sequence_source (uniparc | ncbi_efetch).

Outputs: results/tables/cut_domains_id_map.csv                  (one row per Excel row, Excel order, UTF-8)
         results/tables/cut_domains_names_with_uniparc.xlsx     (copy of the user's sheet, UniParc ID filled)
         results/tables/cut_domains_folder_files.csv            (one row per file of the folder: zip check, Excel row;
                                                                 since 2026-11-29 also the file's own protein -> project
                                                                 hit: ncbi_protein_id_best, project_hit_ids,
                                                                 project_match_basis, project_protein_class; since
                                                                 2026-12-02 cluster_list_member, structural_cluster)
         results/manifests/15_cut_domains_id_map.json, logs/15_cut_domains_id_map_<time>.log
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
import time
import zipfile
import zlib
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path
from urllib.parse import parse_qsl, urlsplit

import openpyxl
import pandas as pd
import requests
from Bio import Align
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils.CheckSum import crc64

sys.path.insert(0, str(Path(__file__).parent))
from lib import common  # noqa: E402
from lib.cluster_list import load_cluster_list, match_cut_domain_files  # noqa: E402  (2026-12-02: one loader)
from lib.common import INTERIM, RESULTS, ROOT, eutils, get_logger, sha256_file, utcnow, write_step_manifest  # noqa: E402

STEP = "15_cut_domains_id_map"
log = get_logger(STEP)

XLSX_IN = ROOT / "input" / "CUT domains names.xlsx"
# 2026-11-29: the folder and zip come from config inputs.cut_domains_dir / cut_domains_zip (USER 2026-12-02: input/
# cut_domains_filtered/cut_domains_filtered/, 430 .pdb; input/cut_domains_filtered.zip; until 2026-12-02 input/
# cut_domains/cut_domains_all/, 473 .pdb, input/cut_domains_all.zip). Until 2026-11-29: input/cut_domains/cut_domains/
# (2026-11-03) or input/cut_domains/ (2026-11-15, 353 .pdb) and input/cut_domains.zip.
_CFG = common.load_config()
CUT_DIR = ROOT / _CFG["inputs"]["cut_domains_dir"]
# optional; 2026-12-02: no fallback to an old file name (absent key = no zip)
ZIP_IN = ROOT / _CFG["inputs"]["cut_domains_zip"] if _CFG["inputs"].get("cut_domains_zip") else ROOT / "input" / "(no zip)"
CLUSTER_LIST = ROOT / _CFG["inputs"]["structure_clusters"]            # 2026-12-02: file -> member -> cluster
HITS_TSV = INTERIM / "hits.tsv"
HITS_FASTA = INTERIM / "hits_full.fasta"
OUT_CSV = RESULTS / "tables" / "cut_domains_id_map.csv"
OUT_XLSX = RESULTS / "tables" / "cut_domains_names_with_uniparc.xlsx"
OUT_FILES = RESULTS / "tables" / "cut_domains_folder_files.csv"

UNIPROT_BASE = "https://rest.uniprot.org/"
SERVICE = "uniprot_cut_domains"          # cache directory data/raw/<SERVICE>/ (envelopes: status, headers, body)
PAGE_SIZE = 500                          # /uniparc/{upi}/databases page size; the cursor 'next' link is followed
KEEP_HEADERS = ("X-UniProt-Release", "X-UniProt-Release-Date", "X-API-Deployment-Date", "X-Total-Results")
NCBI_MIN_INTERVAL_S = 1.1                # the NCBI pipeline steps share the key; stay below 1 request/s

# --------------------------------------------------------------------------- #
# ID classification
# --------------------------------------------------------------------------- #
UPI_RE = re.compile(r"^UPI[0-9A-F]{10}$")
UNIPROT_RE = re.compile(r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$")
REFSEQ_RE = re.compile(r"^(?:[ANWXY]P)_[0-9]+$")
INSDC_RE = re.compile(r"^[A-Z]{3}[0-9]{5}(?:[0-9]{2})?$")      # protein_id: 3 letters + 5 or 7 digits
HEX10_RE = re.compile(r"^[0-9A-F]{10}$")                       # UPI without its 'UPI' prefix (file names only)
OLDER = "older_uniparc_entry_of_file_accession"
T_UNIPROT, T_UPI, T_INSDC, T_REFSEQ = "uniprotkb_accession", "uniparc_id", "ncbi_insdc_protein", "ncbi_refseq_protein"
ID_TYPES = (T_UNIPROT, T_UPI, T_INSDC, T_REFSEQ)

DB_UNIPROT = {"UniProtKB/Swiss-Prot": "Swiss-Prot", "UniProtKB/TrEMBL": "TrEMBL",
              "UniProtKB/Swiss-Prot protein isoforms": "Swiss-Prot"}
DB_INSDC = {"EMBL", "EMBLWGS", "EMBL_CON", "EMBL-CDS", "DDBJ", "GenBank", "ENA"}
DB_REFSEQ = {"RefSeq"}
DB_PDB = {"PDB"}
DB_ORDER = {"EMBL": 0, "EMBLWGS": 1, "EMBL_CON": 2}


def classify_id(token: str, allow_truncated_upi: bool = False) -> tuple[str, str, bool]:
    """(id_type, normalised id, truncated) of a name stem; '' type if it matches nothing."""
    t = token.strip().upper()
    if UPI_RE.match(t):
        return T_UPI, t, False
    if UNIPROT_RE.match(t):
        return T_UNIPROT, t, False
    if allow_truncated_upi and HEX10_RE.match(t):
        return T_UPI, "UPI" + t, True
    if REFSEQ_RE.match(t):
        return T_REFSEQ, t, False
    if INSDC_RE.match(t):
        return T_INSDC, t, False
    return "", t, False


# --------------------------------------------------------------------------- #
# UniProt REST (cached with headers; same cache/log primitives as lib.common)
# --------------------------------------------------------------------------- #
CALLS = Counter()
DISTINCT_REQUESTS: set = set()
NCBI_ACCESSIONS: list = []
RELEASES: Counter = Counter()
DEPLOYMENTS: Counter = Counter()
CALL_TIMES: list[str] = []


def uniprot_call(path: str, **params) -> dict:
    """GET rest.uniprot.org/<path>; returns the envelope {status, url, utc, headers, next, body}.
    200/400/404 are returned as data; 429/5xx are retried. Cached under data/raw/uniprot_cut_domains/."""
    url = UNIPROT_BASE + path
    key = f"GET {url} {json.dumps({k: str(v) for k, v in sorted(params.items())})}"
    cpath = common._cache_path(SERVICE, key, "json")
    DISTINCT_REQUESTS.add(cpath.name)
    if cpath.exists():
        env = json.loads(cpath.read_text(encoding="utf-8"))
        CALLS["cached"] += 1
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
                "utc": env["utc"], "service": SERVICE, "method": "GET", "url": url, "params": params,
                "final_url": r.url, "status": r.status_code, "uniprot_release": env["headers"].get("X-UniProt-Release", ""),
                "cache": str(cpath.relative_to(ROOT)), "sha256": sha256_file(cpath)})
            CALLS["live"] += 1
            break
        else:
            raise RuntimeError(f"GET {url} {params} failed after retries: {last}")
    rel = env["headers"].get("X-UniProt-Release")
    if rel:
        RELEASES[rel + " (" + env["headers"].get("X-UniProt-Release-Date", "?") + ")"] += 1
        DEPLOYMENTS[env["headers"].get("X-API-Deployment-Date", "?")] += 1
    CALL_TIMES.append(env["utc"])
    return env


def uniparc_search_upis(query: str) -> list[dict]:
    """UniParc search -> [{uniParcId, oldestCrossRefCreated, mostRecentCrossRefUpdated}] (first page, size 50)."""
    env = uniprot_call("uniparc/search", query=query, fields="upi", size=50)
    if env["status"] != 200:
        return []
    return json.loads(env["body"]).get("results", [])


_UPI_INFO: dict[str, dict] = {}


def get_upi_info(upi: str) -> dict:
    """UniParc entry: sequence, md5, crc64, common taxon and ALL cross-references (paginated)."""
    if upi in _UPI_INFO:
        return _UPI_INFO[upi]
    info = {"upi": upi, "found": False, "seq": "", "md5": "", "crc64": "", "common_taxon": "", "xrefs": [],
            "xrefs_reported": None, "pages": 0}
    env = uniprot_call(f"uniparc/{upi}", fields="upi,sequence,common_taxons")
    if env["status"] == 200:
        j = json.loads(env["body"])
        seq = j.get("sequence", {})
        info.update(found=True, seq=seq.get("value", ""))
        info["md5"] = hashlib.md5(info["seq"].encode()).hexdigest().upper()   # (the fields= response carries no md5)
        info["crc64"] = crc64(info["seq"]).replace("CRC-", "")
        ct = j.get("commonTaxons") or []
        info["common_taxon"] = ";".join(f"{c.get('commonTaxon')} ({c.get('commonTaxonId')})" for c in ct[:1])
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
            log.warning("%s: %d cross-references collected, X-Total-Results says %d", upi, len(info["xrefs"]),
                        info["xrefs_reported"])
    _UPI_INFO[upi] = info
    return info


def parse_xref(x: dict) -> dict:
    db = x.get("database", "")
    ver = x.get("version")
    org = x.get("organism") or {}
    kind = ("uniprot" if db in DB_UNIPROT else "insdc" if db in DB_INSDC else "refseq" if db in DB_REFSEQ
            else "pdb" if db in DB_PDB else "other")
    xid = x.get("id", "")
    return {"db": db, "kind": kind, "id": xid, "versioned": f"{xid}.{ver}" if ver and kind in ("insdc", "refseq") else xid,
            "active": bool(x.get("active")), "created": x.get("created", ""),
            "reviewed": DB_UNIPROT.get(db, ""), "organism": org.get("scientificName", ""),
            "taxid": str(org.get("taxonId", "")) if org.get("taxonId") is not None else ""}


def summarise_xrefs(info: dict) -> dict:
    """Group the cross-references of a UniParc entry (deduplicated by versioned id and active flag)."""
    out = {k: OrderedDict() for k in ("up_a", "up_i", "insdc_a", "insdc_i", "ref_a", "ref_i", "pdb_a", "pdb_i")}
    other = Counter()
    xs = [parse_xref(x) for x in info["xrefs"]]
    for x in xs:
        key = {"uniprot": "up", "insdc": "insdc", "refseq": "ref", "pdb": "pdb"}.get(x["kind"])
        if key is None:
            other[x["db"]] += 1
            continue
        tag = key + ("_a" if x["active"] else "_i")
        out[tag].setdefault(x["versioned"] if key != "pdb" else x["id"].upper(), x)
    return {"groups": out, "other_dbs": other, "n_active": sum(x["active"] for x in xs),
            "n_inactive": sum(not x["active"] for x in xs), "xrefs": xs}


def sort_up(items):
    return sorted(items, key=lambda x: (0 if x["reviewed"] == "Swiss-Prot" else 1, x["created"], x["id"]))


def sort_insdc(items):
    return sorted(items, key=lambda x: (DB_ORDER.get(x["db"], 9), x["created"], x["id"]))


def sort_refseq(items):
    return sorted(items, key=lambda x: (0 if x["id"].startswith("WP_") else 1, x["created"], x["id"]))


# --------------------------------------------------------------------------- #
# NCBI efetch fallback (accessions UniParc does not know)
# --------------------------------------------------------------------------- #
def ncbi_genpept(acc: str) -> dict | None:
    NCBI_ACCESSIONS.append(acc)
    time.sleep(NCBI_MIN_INTERVAL_S)
    try:
        text = eutils("efetch.fcgi", ext="gp", db="protein", id=acc, rettype="gp", retmode="text")
    except RuntimeError as err:
        log.warning("efetch %s failed: %s", acc, str(err)[:200])
        return None
    ver = re.search(r"^VERSION\s+(\S+)", text, re.M)
    if not ver or "ORIGIN" not in text:
        log.warning("efetch %s: no GenPept record in the response", acc)
        return None
    org = re.search(r"^\s+ORGANISM\s+(.+)$", text, re.M)
    taxon = re.search(r'/db_xref="taxon:(\d+)"', text)
    defin = re.search(r"^DEFINITION\s+(.+?)\nACCESSION", text, re.M | re.S)
    seq = re.sub(r"[^A-Za-z]", "", text.split("ORIGIN", 1)[1].split("//", 1)[0]).upper()
    return {"versioned": ver.group(1), "organism": org.group(1).strip() if org else "",
            "taxid": taxon.group(1) if taxon else "", "definition": " ".join(defin.group(1).split()) if defin else "",
            "seq": seq}


# --------------------------------------------------------------------------- #
# Resolution of one ID (memoised: Excel rows, folder files and INTECT models share it)
# --------------------------------------------------------------------------- #
_RES: dict[tuple[str, str], dict] = {}
UNIPROT_STATUS_INACTIVE = {"DELETED": "obsolete_deleted", "MERGED": "obsolete_merged", "DEMERGED": "obsolete_demerged"}


def resolve_uniprot_accession(acc: str) -> dict:
    res = {"id_type": T_UNIPROT, "id": acc, "upi": "", "alt_upis": [], "notes": [], "status": "not_found",
           "primary": acc, "reviewed": "", "detail": "", "entry_org": "", "entry_taxid": "", "entry_seq": ""}
    env = uniprot_call(f"uniprotkb/{acc}.json")
    if env["status"] == 200:
        j = json.loads(env["body"])
        et = j.get("entryType", "")
        prim = j.get("primaryAccession", acc)
        upi = (j.get("extraAttributes") or {}).get("uniParcId", "")
        if et.startswith("UniProtKB"):
            res["reviewed"] = "reviewed" if "Swiss-Prot" in et else "unreviewed"
            res["primary"], res["upi"] = prim, upi
            res["entry_org"] = (j.get("organism") or {}).get("scientificName", "")
            res["entry_taxid"] = str((j.get("organism") or {}).get("taxonId", ""))
            res["entry_seq"] = (j.get("sequence") or {}).get("value", "")
            if prim != acc:
                res["status"] = "secondary_accession_merged"
                res["notes"].append(f"{acc} is a secondary accession of {prim} (UniProt redirects)")
            else:
                res["status"] = "active"
        elif et == "Inactive":
            reason = j.get("inactiveReason") or {}
            typ = reason.get("inactiveReasonType", "")
            res["status"] = UNIPROT_STATUS_INACTIVE.get(typ, "obsolete_" + typ.lower())
            res["detail"] = reason.get("deletedReason") or ";".join(reason.get("mergeDemergeTo") or [])
            res["upi"] = upi
            res["notes"].append(f"{acc} is an obsolete UniProtKB accession ({typ.lower()}"
                                + (f": {res['detail']}" if res["detail"] else "") + ")")
        else:
            res["notes"].append(f"unexpected UniProtKB entryType '{et}'")
    else:
        res["notes"].append(f"UniProtKB: HTTP {env['status']} for {acc}")
    # every UniParc entry that references the accession (older sequence versions are separate entries)
    found = uniparc_search_upis(f"dbid:{acc}")
    cand = [r["uniParcId"] for r in found]
    if not res["upi"] and cand:
        if len(cand) == 1:
            res["upi"] = cand[0]
            res["notes"].append(f"UniParc ID found by UniParc search dbid:{acc} (not in the UniProtKB entry)")
        else:
            def active_here(u):
                return any(x["id"] == acc and x["active"] for x in map(parse_xref, get_upi_info(u)["xrefs"]))
            act = [u for u in cand if active_here(u)]
            pick = act[0] if len(act) == 1 else max(found, key=lambda r: r.get("mostRecentCrossRefUpdated", ""))["uniParcId"]
            res["upi"] = pick
            res["notes"].append(f"several UniParc candidates {';'.join(cand)}; chose {pick}"
                                + (" (the one where the accession is active)" if len(act) == 1 else " (most recently updated)"))
    res["alt_upis"] = [u for u in cand if u != res["upi"]]
    if res["alt_upis"]:
        res["notes"].append(f"{acc} is also referenced by older/other UniParc entries {';'.join(res['alt_upis'])}")
    if not res["upi"]:
        res["notes"].append("no UniParc ID found")
    return res


def resolve_upi(upi: str) -> dict:
    res = {"id_type": T_UPI, "id": upi, "upi": "", "alt_upis": [], "notes": []}
    info = get_upi_info(upi)
    if info["found"]:
        res["upi"] = upi
    else:
        res["notes"].append(f"{upi} not found in UniParc (HTTP 404)")
    return res


def resolve_ncbi(id_type: str, acc: str) -> dict:
    res = {"id_type": id_type, "id": acc, "upi": "", "alt_upis": [], "notes": [], "ncbi": None, "ncbi_seq": ""}
    cand = [r["uniParcId"] for r in uniparc_search_upis(f"dbid:{acc}")]
    ok = [u for u in cand if any(x["id"] == acc for x in map(parse_xref, get_upi_info(u)["xrefs"]))]
    if len(ok) >= 1:
        res["upi"] = ok[0]
        res["alt_upis"] = ok[1:]
        if len(ok) > 1:
            res["notes"].append(f"several UniParc entries reference {acc}: {';'.join(ok)}")
        return res
    res["notes"].append(f"UniParc search dbid:{acc} found no entry with this cross-reference")
    gp = ncbi_genpept(acc)
    res["ncbi"] = gp
    if gp is None:
        res["notes"].append(f"NCBI efetch returned no protein record for {acc}")
        return res
    res["ncbi_seq"] = gp["seq"]
    res["notes"].append(f"NCBI efetch: {gp['versioned']} '{gp['definition']}' ({gp['organism']}, taxid {gp['taxid']}), "
                        f"{len(gp['seq'])} aa")
    crc = crc64(gp["seq"]).replace("CRC-", "")
    hit = [r["uniParcId"] for r in uniparc_search_upis(f"checksum:{crc}")]
    same = [u for u in hit if get_upi_info(u)["seq"] == gp["seq"]]
    if same:
        res["upi"] = same[0]
        res["alt_upis"] = same[1:]
        res["notes"].append(f"UniParc entry with the identical sequence found by CRC64 search ({same[0]}); "
                            f"{gp['versioned']} is not among its cross-references")
    else:
        res["notes"].append("no UniParc entry with this accession or with an identical sequence (not in UniParc "
                            "release of this run)")
    return res


def resolve(id_type: str, ident: str) -> dict:
    k = (id_type, ident)
    if k not in _RES:
        _RES[k] = (resolve_uniprot_accession(ident) if id_type == T_UNIPROT else resolve_upi(ident)
                   if id_type == T_UPI else resolve_ncbi(id_type, ident))
    return _RES[k]


# --------------------------------------------------------------------------- #
# Row assembly from a resolution
# --------------------------------------------------------------------------- #
def join(items) -> str:
    return ";".join(dict.fromkeys(str(i) for i in items if str(i)))


def build_fields(res: dict) -> dict:
    """ID columns of one row from the resolution of its name."""
    f = {c: "" for c in ("uniparc_id", "uniparc_alternative_ids", "uniprot_accession", "uniprot_status",
                         "uniprot_status_detail",
                         "uniprot_reviewed", "uniprot_accessions_active", "uniprot_swissprot_active",
                         "uniprot_accessions_inactive", "ncbi_protein_id_best", "ncbi_refseq_protein_ids",
                         "ncbi_insdc_protein_ids", "ncbi_inactive_protein_ids", "pdb_ids", "organism", "taxid",
                         "sequence_length", "sequence_source", "n_xrefs_active",
                         "n_xrefs_inactive")}
    notes = list(res["notes"])
    seq, md5, seq_source = "", "", ""
    upi = res["upi"]
    info = get_upi_info(upi) if upi else None
    ncbi = res.get("ncbi")
    ncbi_named = ""
    if info and info["found"]:
        f["uniparc_id"] = upi
        f["uniparc_alternative_ids"] = join(res["alt_upis"])
        seq, md5, seq_source = info["seq"], info["md5"], "uniparc"
        if res["id_type"] == T_UNIPROT and res.get("entry_seq") and res["entry_seq"] != seq:
            notes.append("UniProtKB entry sequence differs from the UniParc sequence")
        sm = summarise_xrefs(info)
        g = sm["groups"]
        f["n_xrefs_active"], f["n_xrefs_inactive"] = sm["n_active"], sm["n_inactive"]
        up_a, up_i = sort_up(g["up_a"].values()), sort_up(g["up_i"].values())
        if res["id_type"] == T_UNIPROT and res["status"] in ("active", "secondary_accession_merged"):
            up_a.sort(key=lambda x: x["id"] != res["primary"])
        f["uniprot_accessions_active"] = join(x["id"] for x in up_a)
        f["uniprot_swissprot_active"] = join(x["id"] for x in up_a if x["reviewed"] == "Swiss-Prot")
        f["uniprot_accessions_inactive"] = join(x["id"] for x in up_i if x["id"] not in {y["id"] for y in up_a})
        ref_a, ref_i = sort_refseq(g["ref_a"].values()), sort_refseq(g["ref_i"].values())
        ins_a, ins_i = sort_insdc(g["insdc_a"].values()), sort_insdc(g["insdc_i"].values())
        if res["id_type"] in (T_INSDC, T_REFSEQ):   # the user's own accession first
            pool = ref_a if res["id_type"] == T_REFSEQ else ins_a
            pool.sort(key=lambda x: x["id"] != res["id"])
            own_x = [x for x in sm["xrefs"] if x["id"] == res["id"] and x["kind"] in ("insdc", "refseq")]
            if own_x:
                ncbi_named = sorted(own_x, key=lambda x: (not x["active"], x["versioned"]))[0]["versioned"]
                if not own_x[0]["active"] and not any(x["active"] for x in own_x):
                    notes.append(f"{res['id']} is an inactive cross-reference in UniParc")
        f["ncbi_refseq_protein_ids"] = join(x["versioned"] for x in ref_a)
        f["ncbi_insdc_protein_ids"] = join(x["versioned"] for x in ins_a)
        act_ids = {x["versioned"] for x in ref_a + ins_a}
        f["ncbi_inactive_protein_ids"] = join(x["versioned"] for x in ref_i + ins_i if x["versioned"] not in act_ids)
        f["pdb_ids"] = join(g["pdb_a"].keys())
        if g["pdb_i"]:
            notes.append(f"inactive PDB cross-references: {join(g['pdb_i'].keys())}")
        # UniProt accession of the row
        if res["id_type"] == T_UNIPROT:
            f["uniprot_accession"], f["uniprot_status"] = res["primary"], res["status"]
            f["uniprot_status_detail"] = res["detail"]
            f["uniprot_reviewed"] = res["reviewed"]
            if res["status"].startswith("obsolete"):
                match = [x for x in up_i if x["id"] == res["id"]]
                f["uniprot_reviewed"] = ("reviewed" if match and match[0]["reviewed"] == "Swiss-Prot" else
                                         "unreviewed" if match else "")
        else:
            best = (up_a or up_i or [None])[0]
            if best:
                f["uniprot_accession"] = best["id"]
                f["uniprot_status"] = "active" if best["active"] else "only_inactive_xrefs"
                f["uniprot_reviewed"] = "reviewed" if best["reviewed"] == "Swiss-Prot" else "unreviewed"
                if len(up_a) > 1:
                    notes.append(f"{len(up_a)} active UniProtKB accessions share this sequence; first listed is shown")
            else:
                f["uniprot_status"] = "no_uniprotkb_xref"
        # organism
        org, taxid = "", ""
        if res["id_type"] == T_UNIPROT and res["entry_org"]:
            org, taxid = res["entry_org"], res["entry_taxid"]
        else:
            own = [x for x in sm["xrefs"] if x["id"] == res["id"] and x["organism"]] if res["id_type"] != T_UPI else []
            pool = own or [x for x in sm["xrefs"] if x["active"] and x["organism"] and x["db"] not in
                           ("EPO", "JPO", "KIPO", "USPTO")] or [x for x in sm["xrefs"] if x["organism"]]
            if pool:
                c = Counter((x["organism"], x["taxid"]) for x in pool)
                (org, taxid), _ = max(c.items(), key=lambda kv: (kv[1], -min(
                    [i for i, x in enumerate(pool) if (x["organism"], x["taxid"]) == kv[0]])))
                if len({t for _, t in c}) > 1:
                    cnt = Counter({t: 0 for _, t in c})
                    for (_, t), n_ in c.items():
                        cnt[t] += n_
                    notes.append(f"{len(cnt)} distinct taxids among the cross-references "
                                 f"({'; '.join(f'{t}: {n_}' for t, n_ in cnt.most_common())}); the most frequent is shown")
        f["organism"], f["taxid"] = org, taxid
    else:
        f["uniprot_status"] = res.get("status", "no_uniprotkb_xref") if res["id_type"] == T_UNIPROT else "no_uniparc_entry"
        if res["id_type"] == T_UNIPROT:
            f["uniprot_accession"] = res["primary"]
            f["uniprot_reviewed"] = res["reviewed"]
    # NCBI-only records (no UniParc entry with the accession): the efetch record is the source
    if ncbi:
        ncbi_named = ncbi["versioned"]
        f["organism"], f["taxid"] = ncbi["organism"], ncbi["taxid"]
        if not seq:
            seq, md5, seq_source = ncbi["seq"], hashlib.md5(ncbi["seq"].encode()).hexdigest().upper(), "ncbi_efetch"
    if ncbi_named:
        list_col = "ncbi_refseq_protein_ids" if res["id_type"] == T_REFSEQ else "ncbi_insdc_protein_ids"
        f[list_col] = join([ncbi_named] + f[list_col].split(";"))
    f["sequence_length"] = len(seq) if seq else ""
    f["sequence_source"] = seq_source
    # most useful single NCBI id: RefSeq WP_ first, otherwise any RefSeq, otherwise INSDC
    refs = f["ncbi_refseq_protein_ids"].split(";") if f["ncbi_refseq_protein_ids"] else []
    insd = f["ncbi_insdc_protein_ids"].split(";") if f["ncbi_insdc_protein_ids"] else []
    if res["id_type"] in (T_INSDC, T_REFSEQ):
        f["ncbi_protein_id_best"] = ncbi_named or (refs or insd or [""])[0]
    else:
        f["ncbi_protein_id_best"] = (refs or insd or [""])[0]
    return {"fields": f, "seq": seq, "md5": md5, "notes": notes}


# --------------------------------------------------------------------------- #
# Structure files
# --------------------------------------------------------------------------- #
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
       "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O", "MSE": "M"}


_PDB_CACHE: dict[Path, dict] = {}


def read_pdb(path: Path) -> dict:
    if path not in _PDB_CACHE:
        _PDB_CACHE[path] = _read_pdb(path)
    return _PDB_CACHE[path]


def _read_pdb(path: Path) -> dict:
    """Models of a PDB file as CA residue lists [(chain, resSeq, iCode, aa)] and the SEQRES sequences."""
    models: list[OrderedDict] = []
    cur = None
    seqres: dict[str, list[str]] = defaultdict(list)
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            rec = line[:6]
            if rec == "SEQRES":
                seqres[line[11]] += line[19:].split()
            elif rec.startswith("MODEL"):
                cur = OrderedDict()
                models.append(cur)
            elif rec.startswith("ENDMDL"):
                cur = None
            elif rec in ("ATOM  ", "HETATM") and line[12:16].strip() == "CA" and line[17:20] in AA3:
                if cur is None:
                    cur = OrderedDict()
                    models.append(cur)
                key = (line[21], int(line[22:26]), line[26].strip())
                cur.setdefault(key, AA3[line[17:20]])
    return {"models": [[(k[0], k[1], k[2], aa) for k, aa in m.items()] for m in models],
            "seqres": {c: "".join(AA3.get(r, "X") for r in v) for c, v in seqres.items()}}


_CIF_CACHE: dict[Path, str] = {}


def read_cif_ca(path: Path) -> str:
    if path not in _CIF_CACHE:
        _CIF_CACHE[path] = _read_cif_ca(path)
    return _CIF_CACHE[path]


def _read_cif_ca(path: Path) -> str:
    """CA sequence of model 1 / first chain of an mmCIF file (AlphaFold DB / AlphaFold Server models)."""
    d = MMCIF2Dict(str(path))
    atom, comp, asym, seqid = (d["_atom_site.label_atom_id"], d["_atom_site.label_comp_id"],
                               d["_atom_site.label_asym_id"], d["_atom_site.label_seq_id"])
    model = d.get("_atom_site.pdbx_PDB_model_num", ["1"] * len(atom))
    first_asym, seen, seq = None, set(), []
    for a, c, s, sid, m in zip(atom, comp, asym, seqid, model):
        if a != "CA" or m != model[0] or c not in AA3:
            continue
        first_asym = first_asym or s
        if s != first_asym or (s, sid) in seen:
            continue
        seen.add((s, sid))
        seq.append(AA3[c])
    return "".join(seq)


_ALIGNER = Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-1, open_gap_score=-4, extend_gap_score=-1)


def compare_fragment(seq: str, resnums: list[int], full: str) -> dict:
    """Exact-substring check of a structure sequence in the full sequence."""
    out = {"status": "no_reference_sequence", "start": "", "end": "", "numbering_ok": "", "note": ""}
    if not full:
        return out
    if not seq:
        out["status"] = "no_residues"
        return out
    pos = [m.start() for m in re.finditer("(?=" + re.escape(seq) + ")", full)]
    contiguous = all(b - a == 1 for a, b in zip(resnums, resnums[1:]))
    if pos:
        out.update(status="exact_substring", start=pos[0] + 1, end=pos[0] + len(seq))
        if resnums:
            out["numbering_ok"] = "yes" if (resnums[0] == pos[0] + 1 and contiguous) else "no"
        if len(pos) > 1:
            out["note"] = f"sequence occurs {len(pos)} times in the full sequence (first used)"
        return out
    if resnums and all(1 <= n <= len(full) and full[n - 1] == aa for n, aa in zip(resnums, seq)):
        out.update(status="exact_segments", start=min(resnums), end=max(resnums), numbering_ok="yes")
        nseg = 1 + sum(1 for a, b in zip(resnums, resnums[1:]) if b - a != 1)
        out["note"] = (f"discontinuous domain: {nseg} segments, every residue equals the full sequence at its "
                       f"residue number (not a single substring)")
        return out
    out["status"] = "mismatch"
    aln = _ALIGNER.align(full, seq)[0]
    ident = sum(1 for (a0, a1), (b0, b1) in zip(*aln.aligned) for k in range(a1 - a0) if full[a0 + k] == seq[b0 + k])
    out["note"] = (f"structure sequence is not a substring; best local alignment {ident}/{len(seq)} identical, "
                   f"full-sequence positions {aln.aligned[0][0][0] + 1}-{aln.aligned[0][-1][1]}")
    return out


def quick_match(seq: str, resnums: list[int], full: str) -> bool:
    """Structure sequence is an exact substring of `full`, or (discontinuous domain) every residue equals the full
    sequence at its residue number."""
    if not full or not seq:
        return False
    return seq in full or all(1 <= n <= len(full) and full[n - 1] == aa for n, aa in zip(resnums, seq))


def analyse_pdb_file(path: Path, full: str, own_name: str, all_seqs: dict[str, str]) -> dict:
    """Compare a cut-domain PDB file with the full sequence of its protein.
    MODEL 1 is the named protein's. If it does not match, the first model that does is used, and every other model
    is attributed to the Excel row(s) whose full sequence it matches (all_seqs: Excel file name -> full sequence)."""
    pdb = read_pdb(path)
    models = pdb["models"]
    per = []
    for mdl in models:
        c1 = [a for a in mdl if a[0] == mdl[0][0]]
        per.append(("".join(a[3] for a in c1), [a[1] for a in c1], len({a[0] for a in mdl})))
    res = {"n_models": len(models), "model_used": "", "n_residues": "", "notes": [], "models_detail": [],
           "status": "no_residues", "start": "", "end": "", "numbering_ok": ""}
    if not per:
        return res
    chosen = next((k for k, (sq, nm, _) in enumerate(per) if quick_match(sq, nm, full)), 0)
    sq, nums, nch = per[chosen]
    cmp_ = compare_fragment(sq, nums, full)
    res.update(status=cmp_["status"], start=cmp_["start"], end=cmp_["end"], numbering_ok=cmp_["numbering_ok"],
               model_used=chosen + 1, n_residues=len(sq))
    if cmp_["note"]:
        res["notes"].append(cmp_["note"])
    if cmp_["numbering_ok"] == "no":
        res["notes"].append(f"residue numbers in the file ({nums[0]}-{nums[-1]}) differ from the positions in the "
                            f"full sequence ({cmp_['start']}-{cmp_['end']}), e.g. the model was built from a "
                            f"slightly different sequence")
    if nch > 1:
        res["notes"].append(f"model {chosen + 1} has {nch} chains; the first was compared")
    if chosen == 0 and full:
        sr = pdb["seqres"].get(models[0][0][0], "")
        if sr and sr != full:
            res["notes"].append(f"SEQRES of the file ({len(sr)} aa) differs from the full sequence ({len(full)} aa)")
    if len(models) > 1:
        for k, (s2, n2, _) in enumerate(per, 1):
            if k == chosen + 1:
                continue
            owners = [("this row" if nm == own_name else nm) for nm, fs in all_seqs.items() if quick_match(s2, n2, fs)]
            res["models_detail"].append(f"model {k}: " + (", ".join(owners[:3]) if owners else "no Excel row's protein"))
        res["notes"].append(f"file holds {len(models)} MODELs (SEQRES describes model 1); model {chosen + 1} is compared"
                            + ("" if chosen == 0 else "; model 1 does not match this protein")
                            + "; " + "; ".join(res["models_detail"]))
    return res


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
CSV_COLUMNS = [
    "file_name", "id_in_name", "id_type", "uniparc_id", "uniparc_alternative_ids",
    "uniprot_accession", "uniprot_status", "uniprot_status_detail", "uniprot_reviewed", "uniprot_accessions_active",
    "uniprot_swissprot_active", "uniprot_accessions_inactive",
    "ncbi_protein_id_best", "ncbi_refseq_protein_ids", "ncbi_insdc_protein_ids", "ncbi_inactive_protein_ids", "pdb_ids",
    "organism", "taxid", "sequence_length", "sequence_source", "n_xrefs_active",
    "n_xrefs_inactive",
    "structure_file", "structure_file_match", "structure_seq_match", "structure_n_residues", "structure_n_models",
    "structure_model_used", "domain_start", "domain_end", "structure_numbering_ok", "intect_model_file", "intect_model_seq_match",
    "project_hit_ids", "project_match_basis", "project_protein_class", "project_id_source",
    "mapping_note"]


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def md5_of(seq: str) -> str:
    return hashlib.md5(seq.encode()).hexdigest().upper()


def inventory_files() -> tuple[list[dict], dict]:
    """Files of the folder (recursive) and the zip index comparison (nothing is extracted)."""
    files = []
    for p in sorted(CUT_DIR.rglob("*")):
        if p.is_file():
            files.append({"rel": p.relative_to(CUT_DIR).as_posix(), "path": p, "bytes": p.stat().st_size,
                          "crc32": zlib.crc32(p.read_bytes())})
    if not ZIP_IN.exists():   # 2026-11-15: no zip next to the replaced folder
        for f in files:
            f["in_zip"], f["zip_crc_match"] = "", ""
        return files, {"zip_present": False, "zip_top_level": [], "zip_dirs": [], "n_zip_files": 0,
                       "n_folder_files": len(files), "only_in_zip": [], "only_in_folder": [], "size_differs": [],
                       "crc_differs": []}
    with zipfile.ZipFile(ZIP_IN) as z:
        zidx = {i.filename: {"bytes": i.file_size, "crc32": i.CRC} for i in z.infolist() if not i.is_dir()}
        top = {i.filename.split("/")[0] for i in z.infolist()}
        zip_dirs = sorted(i.filename for i in z.infolist() if i.is_dir())
    prefix = next(iter(top)) + "/" if len(top) == 1 else ""
    zmap = {k[len(prefix):] if k.startswith(prefix) else k: v for k, v in zidx.items()}
    fmap = {f["rel"]: f for f in files}
    cmp = {"zip_top_level": sorted(top), "zip_dirs": zip_dirs, "n_zip_files": len(zmap), "n_folder_files": len(fmap),
           "only_in_zip": sorted(set(zmap) - set(fmap)), "only_in_folder": sorted(set(fmap) - set(zmap)),
           "size_differs": sorted(k for k in fmap if k in zmap and fmap[k]["bytes"] != zmap[k]["bytes"]),
           "crc_differs": sorted(k for k in fmap if k in zmap and fmap[k]["crc32"] != zmap[k]["crc32"])}
    for f in files:
        f["in_zip"] = f["rel"] in zmap
        f["zip_crc_match"] = f["rel"] in zmap and zmap[f["rel"]]["crc32"] == f["crc32"]
    return files, cmp


CIF_AF_RE = re.compile(r"^AF-([A-Z0-9]+)-F1-model_v\d+(?: \((\d+)\))?\.cif$", re.I)
CIF_FOLD_RE = re.compile(r"^fold_(upi[0-9a-f]{10})_model_(\d+)\.cif$", re.I)


def file_identity(f: dict) -> None:
    """id_type / normalised id / truncated flag of a structure file from its name."""
    name = Path(f["rel"]).name
    f["kind"] = "intect_cif" if f["rel"].lower().endswith(".cif") else "cut_domain_pdb" if name.lower().endswith(".pdb") else "other"
    f["id_type"], f["id"], f["truncated"], f["dup_suffix"] = "", "", False, False
    if f["kind"] == "cut_domain_pdb":
        f["id_type"], f["id"], f["truncated"] = classify_id(name[:-4], allow_truncated_upi=True)
    elif f["kind"] == "intect_cif":
        m = CIF_AF_RE.match(name) or CIF_FOLD_RE.match(name)
        if m:
            f["id_type"], f["id"], f["truncated"] = classify_id(m.group(1))
            f["dup_suffix"] = bool(CIF_AF_RE.match(name) and m.group(2))


def main() -> None:
    t0 = time.time()
    # ---- Excel ----
    df = pd.read_excel(XLSX_IN, sheet_name="Sheet1", dtype=str, keep_default_na=False)
    assert list(df.columns) == ["PDB_File_Name", "UniParc ID"], df.columns.tolist()
    assert (df["UniParc ID"] == "").all(), "the UniParc ID column is not empty in the input"
    names = df["PDB_File_Name"].tolist()
    assert len(names) == len(set(names)) and all(n.lower().endswith(".pdb") for n in names)
    log.info("read %d rows from %s", len(names), XLSX_IN.name)

    # ---- classify names ----
    rows = []
    for n in names:
        id_type, ident, _ = classify_id(n[:-4])
        if not id_type:
            raise SystemExit(f"name {n!r} matches no known ID pattern")
        rows.append({"file_name": n, "id_in_name": ident, "id_type": id_type})
    log.info("ID types: %s", dict(Counter(r["id_type"] for r in rows)))

    # ---- cluster list (2026-12-02): every member has exactly one model and every model is a member ----
    clist = load_cluster_list(CLUSTER_LIST, _CFG)
    member_file, cl_files = match_cut_domain_files(clist, CUT_DIR)       # stops unless 1 .pdb per member, no others
    log.info("cluster list %s: %d members, %d clusters; models: %s", CLUSTER_LIST.name, clist.facts["n_members"],
             clist.facts["n_clusters"], {k: v for k, v in cl_files.items() if not isinstance(v, list) or v})

    # ---- files ----
    files, zip_cmp = inventory_files()
    for f in files:
        file_identity(f)
        stem = Path(f["rel"]).stem.lower()
        f["cluster_list_member"] = clist.canonical(stem) or ""
        f["structural_cluster"] = clist.cluster(stem) or ""
    log.info("folder: %d files (%s); zip: %d files; only in zip %d, only in folder %d, size differs %d, CRC differs %d",
             len(files), dict(Counter(f["kind"] for f in files)), zip_cmp["n_zip_files"], len(zip_cmp["only_in_zip"]),
             len(zip_cmp["only_in_folder"]), len(zip_cmp["size_differs"]), len(zip_cmp["crc_differs"]))

    # ---- resolve every distinct ID (Excel rows, folder files, INTECT models) ----
    todo = OrderedDict()
    for r in rows:
        todo[(r["id_type"], r["id_in_name"])] = None
    for f in files:
        if f["id_type"]:
            todo[(f["id_type"], f["id"])] = None
    log.info("resolving %d distinct IDs", len(todo))
    for i, (t, ident) in enumerate(todo, 1):
        resolve(t, ident)
        if i % 50 == 0:
            log.info("  %d/%d resolved (%s live / %s cached calls)", i, len(todo), CALLS["live"], CALLS["cached"])
    log.info("API calls: %s", dict(CALLS))

    built = {}
    for k in todo:
        built[k] = build_fields(_RES[k])

    # ---- match files to rows ----
    row_keys = [(r["id_type"], r["id_in_name"]) for r in rows]
    lower_names = defaultdict(list)
    for i, r in enumerate(rows):
        lower_names[r["file_name"].lower()].append(i)
    pdb_files = [f for f in files if f["kind"] == "cut_domain_pdb"]
    cif_files = [f for f in files if f["kind"] == "intect_cif"]
    by_upi = defaultdict(list)           # resolved UPI -> row indices
    for i, k in enumerate(row_keys):
        u = _RES[k]["upi"]
        if u:
            by_upi[u].append(i)
    file_rows = {}                       # rel -> (list of row indices, match type)
    for f in pdb_files:
        name = Path(f["rel"]).name
        if name in names:
            file_rows[f["rel"]] = ([names.index(name)], "exact_name")
        elif name.lower() in lower_names:
            file_rows[f["rel"]] = (lower_names[name.lower()], "case_insensitive_name")
        else:
            truncated_hit = [i for i, k in enumerate(row_keys) if f["truncated"] and k == (f["id_type"], f["id"])]
            if truncated_hit:
                file_rows[f["rel"]] = (truncated_hit, "truncated_upi_prefix")
                continue
            u = _RES[(f["id_type"], f["id"])]["upi"] if f["id_type"] else ""
            if u and u in by_upi:
                file_rows[f["rel"]] = (by_upi[u], "same_uniparc_id")
            elif f["id_type"]:   # the row is an older UniParc entry (sequence version) of the file's accession
                older = [i for a in _RES[(f["id_type"], f["id"])]["alt_upis"] for i in by_upi.get(a, [])]
                if older:
                    file_rows[f["rel"]] = (older, OLDER)
    cif_rows = {}
    for f in cif_files:
        if not f["id_type"]:
            continue
        u = _RES[(f["id_type"], f["id"])]["upi"]
        idx = [i for i, k in enumerate(row_keys) if k == (f["id_type"], f["id"])]
        how = "same_id"
        if not idx and u and u in by_upi:
            idx, how = by_upi[u], "same_uniparc_id"
        if not idx:
            idx = [i for a in _RES[(f["id_type"], f["id"])]["alt_upis"] for i in by_upi.get(a, [])]
            how = OLDER
        if idx:
            cif_rows[f["rel"]] = (idx, how)

    row_files = defaultdict(list)        # row index -> [(rel, how)]
    for rel, (idx, how) in file_rows.items():
        for i in idx:
            row_files[i].append((rel, how))
    rank = {"exact_name": 0, "case_insensitive_name": 0, "same_id": 0, "truncated_upi_prefix": 1,
            "same_uniparc_id": 2, OLDER: 3}
    for lst in row_files.values():   # the best-matching file first: its result fills the single-value columns
        lst.sort(key=lambda x: rank.get(x[1], 9))
    row_cifs = defaultdict(list)
    for rel, (idx, how) in cif_rows.items():
        for i in idx:
            row_cifs[i].append((rel, how))
    for lst in row_cifs.values():
        lst.sort(key=lambda x: rank.get(x[1], 9))

    # ---- project hits (read-only) ----
    hits = pd.read_csv(HITS_TSV, sep="\t", dtype=str, keep_default_na=False)
    hseq = read_fasta(HITS_FASTA)
    assert set(hseq) == set(hits["protein_acc"]), "hits.tsv and hits_full.fasta differ in protein_acc"
    by_md5 = defaultdict(list)
    for acc, s in hseq.items():
        by_md5[md5_of(s)].append(acc)
    hit_by_acc: dict[str, set] = defaultdict(set)         # accession (no version) -> hit protein_acc
    for rec in hits.itertuples():
        for a in [rec.protein_acc, rec.upi, rec.ncbi_protein_acc_mapped, *rec.identical_accessions.split(";")]:
            if a and not a.startswith("...") and a != "":
                hit_by_acc[a.split(".")[0].upper() if not a.upper().startswith("UPI") else a.upper()].add(rec.protein_acc)
    hrec = hits.set_index("protein_acc")
    log.info("hits: %d records, %d distinct sequences", len(hits), len(by_md5))

    def match_hits(fields: dict, full: str) -> tuple[list[str], str, list[str]]:
        """Project hits of one resolved protein: exact sequence (md5 of hits_full.fasta), else accession (its UniParc
        ID, UniProtKB and NCBI IDs against hits.tsv protein_acc / upi / ncbi_protein_acc_mapped / identical_accessions).
        Returns (hit ids, 'sequence' | 'accession_only' | '', notes)."""
        seq_hits = by_md5.get(md5_of(full), []) if full else []
        ids = {fields["uniparc_id"].upper()} if fields["uniparc_id"] else set()
        for col in ("uniprot_accessions_active", "uniprot_accessions_inactive", "ncbi_refseq_protein_ids",
                    "ncbi_insdc_protein_ids", "ncbi_inactive_protein_ids"):
            ids |= {x.split(".")[0].upper() for x in fields[col].split(";") if x}
        acc_hits = sorted(set().union(*(hit_by_acc.get(a, set()) for a in ids)) - set(seq_hits)) if ids else []
        if seq_hits:
            return list(seq_hits), "sequence", ([f"{len(seq_hits)} hit records have this exact sequence"]
                                                if len(seq_hits) > 1 else [])
        if acc_hits:
            return acc_hits, "accession_only", ["an ID of this protein is a project hit accession, but the hit sequence "
                                                "differs"]
        return [], "", ["not in the PSI-BLAST hit set (data/interim/hits.tsv)"]

    # ---- assemble rows ----
    all_seqs = {rows[i]["file_name"]: built[row_keys[i]]["seq"] for i in range(len(rows))}
    pdb_by_rel = {f["rel"]: f for f in pdb_files}
    out_rows, struct_detail = [], {}
    for i, r in enumerate(rows):
        b = built[row_keys[i]]
        row = {c: "" for c in CSV_COLUMNS}
        row.update(r)
        row.update(b["fields"])
        notes = list(b["notes"])
        full, md5 = b["seq"], b["md5"]
        # structure file(s) (several files can map to one row, e.g. two accessions of the same UniParc entry)
        fl = row_files.get(i, [])
        if fl:
            results = []
            for rel, how in fl:
                fx = pdb_by_rel[rel]
                x = analyse_pdb_file(fx["path"], full, r["file_name"], all_seqs)
                if how == OLDER and x["status"] == "mismatch":   # built on the current sequence of the file's accession
                    own = built[(fx["id_type"], fx["id"])]
                    xo = analyse_pdb_file(fx["path"], own["seq"], r["file_name"], all_seqs)
                    if xo["status"] in ("exact_substring", "exact_segments"):
                        x = dict(xo, status="exact_in_other_sequence_version",
                                 notes=xo["notes"] + [f"the structure is an exact substring of the current UniParc sequence "
                                                      f"{own['fields']['uniparc_id']} of {fx['id']}, not of this row's "
                                                      f"sequence (older sequence version of the same accession)"])
                results.append(x)
            r0 = results[0]
            hows = list(dict.fromkeys(h for _, h in fl))
            row["structure_file"] = join(Path(x[0]).name for x in fl)
            row["structure_file_match"] = join(hows)
            row["structure_seq_match"] = join(x["status"] for x in results)
            row["structure_n_residues"], row["structure_n_models"] = r0["n_residues"], r0["n_models"]
            row["structure_model_used"] = r0["model_used"]
            row["domain_start"], row["domain_end"] = r0["start"], r0["end"]
            row["structure_numbering_ok"] = r0["numbering_ok"]
            for (rel, how), x in zip(fl, results):
                label = f"{Path(rel).name}: " if len(fl) > 1 else ""
                notes += [label + n for n in x["notes"]]
                if how != "exact_name":
                    notes.append(f"structure file '{Path(rel).name}' matched to this row by {how}")
            if len(fl) > 1:
                same = all((x["status"], x["start"], x["end"]) == (r0["status"], r0["start"], r0["end"]) for x in results)
                notes.append(f"{len(fl)} structure files for this row ({row['structure_file']}); "
                             + ("identical comparison result" if same else "results differ, see per-file table"))
            for (rel, _), x in zip(fl, results):
                struct_detail[(i, rel)] = x
        else:
            row["structure_seq_match"] = "no_structure_file"
        # INTECT full-length model(s)
        cl = row_cifs.get(i, [])
        if cl:
            row["intect_model_file"] = join(f"INTECT/{Path(x[0]).name}" for x in cl)
            sts = []
            for rel, how in cl:
                cseq = read_cif_ca(next(x for x in cif_files if x["rel"] == rel)["path"])
                st = ("identical_to_full_sequence" if full and cseq == full else
                      "no_reference_sequence" if not full else
                      "substring_of_full_sequence" if cseq in full else "differs")
                sts.append(st)
                label = f"INTECT model {Path(rel).name}"
                if st == "differs":
                    notes.append(f"{label} ({len(cseq)} aa) differs from the full sequence ({len(full)} aa)"
                                 + (" (older sequence version of the file's accession)" if how == OLDER else ""))
                if how != "same_id":
                    notes.append(f"{label} matched to this row by {how}")
            row["intect_model_seq_match"] = ";".join(sts)
        # project hits (2026-11-29: the same rule as the per-file table, function match_hits)
        sel, basis, hnotes = match_hits(row, full)
        row["project_hit_ids"], row["project_match_basis"] = join(sel), basis
        notes += hnotes
        if sel:
            row["project_protein_class"] = join(hrec.loc[a, "best_ref_class"] for a in sel)
            row["project_id_source"] = join(hrec.loc[a, "id_source"] for a in sel)
        # same UniParc entry as other rows
        if row["uniparc_id"]:
            others = [rows[j]["file_name"] for j in by_upi[row["uniparc_id"]] if j != i]
            if others:
                notes.append(f"same UniParc entry as {', '.join(others)}")
        row["mapping_note"] = " | ".join(notes)
        out_rows.append(row)

    # ---- multi-model files (summary for the manifest) ----
    multi = [{"file": Path(rel).name, "row": rows[i]["file_name"], "n_models": d["n_models"],
              "model_used": d["model_used"], "other_models": d["models_detail"]}
             for (i, rel), d in struct_detail.items() if d["n_models"] > 1]

    # ---- per-file table ----
    file_out = []
    for f in files:
        rel = f["rel"]
        res = _RES.get((f["id_type"], f["id"])) if f["id_type"] else None
        full = ""
        fb = built.get((f["id_type"], f["id"])) if f["id_type"] else None
        if fb:
            full = fb["seq"]
        idx, how = (file_rows.get(rel) or cif_rows.get(rel) or ([], ""))
        row = {"relative_path": rel, "cluster_list_member": f["cluster_list_member"],
               "structural_cluster": f["structural_cluster"], "kind": f["kind"], "in_zip": "yes" if f["in_zip"] else "no",
               "zip_crc_match": "yes" if f["zip_crc_match"] else "no", "id_in_name": f["id"],
               "id_type": f["id_type"], "id_truncated_upi": "yes" if f["truncated"] else "",
               "uniparc_id": fb["fields"]["uniparc_id"] if fb else "",
               "uniprot_accession": fb["fields"]["uniprot_accession"] if fb else "",
               "uniprot_status": fb["fields"]["uniprot_status"] if fb else "",
               "excel_rows": join(rows[j]["file_name"] for j in idx), "excel_match": how if idx else "not_in_excel",
               "sequence_length": len(full) if full else "", "structure_seq_match": "", "domain_start": "",
               "domain_end": "", "note": ""}
        if fb:   # 2026-11-29: the file's own protein -> project hit (most new files are not rows of the Excel)
            fh, fbasis, fnotes = match_hits(fb["fields"], full)
            row.update(ncbi_protein_id_best=fb["fields"]["ncbi_protein_id_best"], project_hit_ids=join(fh),
                       project_match_basis=fbasis,
                       project_protein_class=join(hrec.loc[a, "best_ref_class"] for a in fh))
        if f["kind"] == "cut_domain_pdb":
            x = analyse_pdb_file(f["path"], full, rows[idx[0]]["file_name"] if idx else "", all_seqs)
            pnotes = (fb["notes"] if fb else []) + (fnotes if fb else [])
            row.update(structure_seq_match=x["status"], domain_start=x["start"], domain_end=x["end"],
                       note=" | ".join(x["notes"] + pnotes), n_models=x["n_models"], model_used=x["model_used"])
        elif f["kind"] == "intect_cif":
            cseq = read_cif_ca(f["path"])
            row["structure_seq_match"] = ("identical_to_full_sequence" if full and cseq == full else
                                          "no_reference_sequence" if not full else
                                          "substring_of_full_sequence" if cseq in full else "differs")
            if f["dup_suffix"]:
                row["note"] = "name has ' (1)' suffix (duplicate download)"
        file_out.append(row)

    check(rows, out_rows, files, file_rows, cif_rows, file_out, zip_cmp)
    # 2026-12-02: the per-file table names every member once, and its files per cluster = the list's rows per cluster
    per_cluster = Counter(int(r["structural_cluster"]) for r in file_out if r["structural_cluster"] != "")
    listed = sorted(r["cluster_list_member"].lower() for r in file_out if r["cluster_list_member"])
    if per_cluster != Counter(clist.counts) or listed != sorted(m.lower() for m in clist.members):
        raise SystemExit("per-file table: members / files per cluster differ from the cluster list")
    log.info("CHECK cluster list: %d models = %d members in %d clusters; files per cluster = the list's rows per "
             "cluster -> OK", len(listed), clist.facts["n_members"], clist.facts["n_clusters"])

    # ---- write outputs ----
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_CSV, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CSV_COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)
    file_cols = ["relative_path", "cluster_list_member", "structural_cluster", "kind", "in_zip", "zip_crc_match", "id_in_name", "id_type", "id_truncated_upi",
                 "uniparc_id", "uniprot_accession", "uniprot_status", "ncbi_protein_id_best", "excel_rows", "excel_match",
                 "sequence_length", "structure_seq_match", "domain_start", "domain_end", "n_models", "model_used",
                 "project_hit_ids", "project_match_basis", "project_protein_class", "note"]
    with open(OUT_FILES, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=file_cols, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(file_out)
    wb = openpyxl.load_workbook(XLSX_IN)
    ws = wb["Sheet1"]
    assert ws["A1"].value == "PDB_File_Name" and ws["B1"].value == "UniParc ID" and ws.max_row == len(rows) + 1
    for i, row in enumerate(out_rows, start=2):
        assert ws.cell(i, 1).value == row["file_name"]
        ws.cell(i, 2).value = row["uniparc_id"] or None
    ws.column_dimensions["B"].width = 16
    wb.save(OUT_XLSX)
    log.info("wrote %s, %s, %s", OUT_CSV.name, OUT_XLSX.name, OUT_FILES.name)

    # ---- stats / manifest ----
    stats = collect_stats(rows, out_rows, files, file_rows, cif_rows, file_out, zip_cmp, multi, hits)
    stats["cluster_list"] = {**clist.facts, "models": cl_files, "files_per_cluster_equal_list": True}   # 2026-12-02
    stats["api_calls"] = {"distinct_uniprot_requests": len(DISTINCT_REQUESTS), "live_in_this_run": CALLS["live"],
                          "read_from_cache_in_this_run": CALLS["cached"],
                          "ncbi_efetch_accessions": NCBI_ACCESSIONS,
                          "note": "a re-run reads data/raw/uniprot_cut_domains/ (first retrieval, times below)"}
    stats["uniprot_first_retrieval_utc_first_last"] = ([min(CALL_TIMES), max(CALL_TIMES)] if CALL_TIMES else [])
    stats["uniprot_releases_seen"] = dict(RELEASES)
    stats["uniprot_api_deployment_dates_seen"] = dict(DEPLOYMENTS)
    dbs = Counter()
    for inf in _UPI_INFO.values():
        dbs.update(x.get("database", "") for x in inf["xrefs"])
    known = DB_INSDC | DB_REFSEQ | DB_PDB | set(DB_UNIPROT)
    stats["uniparc_xref_databases_all"] = dict(dbs.most_common())
    stats["uniparc_xref_databases_not_classified"] = {k: v for k, v in dbs.items() if k not in known}
    stats["n_uniparc_entries_fetched"] = sum(1 for i in _UPI_INFO.values() if i["found"])
    stats["n_uniparc_xrefs_total"] = sum(len(i["xrefs"]) for i in _UPI_INFO.values())
    stats["max_xrefs_one_entry"] = max((len(i["xrefs"]) for i in _UPI_INFO.values()), default=0)
    stats["n_entries_needing_pagination"] = sum(1 for i in _UPI_INFO.values() if i["pages"] > 1)
    stats["runtime_s"] = round(time.time() - t0, 1)
    tree_hash = hashlib.sha256("\n".join(f"{f['rel']}\t{f['bytes']}\t{f['crc32']:08x}" for f in files).encode()).hexdigest()
    params = {"uniprot_rest": UNIPROT_BASE, "uniparc_databases_page_size": PAGE_SIZE,
              "classification": {"uniprotkb": UNIPROT_RE.pattern, "uniparc": UPI_RE.pattern, "refseq": REFSEQ_RE.pattern,
                                 "insdc_protein": INSDC_RE.pattern, "truncated_upi_file_names": HEX10_RE.pattern},
              "uniparc_database_classes": {"uniprotkb": sorted(DB_UNIPROT), "insdc": sorted(DB_INSDC),
                                           "refseq": sorted(DB_REFSEQ), "pdb": sorted(DB_PDB)},
              "ncbi_efetch": "db=protein rettype=gp, only for NCBI accessions UniParc does not know; min interval "
                             f"{NCBI_MIN_INTERVAL_S} s",
              "structure_sequence": "CA atoms of MODEL 1, first chain; exact substring of the full sequence",
              "project_hit_match": "exact sequence (md5 of hits_full.fasta) then accession (hits.tsv protein_acc, upi, "
                                   "ncbi_protein_acc_mapped, identical_accessions)",
              "cut_domains_dir": CUT_DIR.relative_to(ROOT).as_posix() + " (config inputs.cut_domains_dir)",
              "structure_clusters": CLUSTER_LIST.relative_to(ROOT).as_posix()
              + " (config inputs.structure_clusters; lib.cluster_list.load_cluster_list / match_cut_domain_files)",
              "cut_domains_zip": ZIP_IN.relative_to(ROOT).as_posix() if ZIP_IN.exists() else "absent",
              "cut_domains_folder_listing_sha256": tree_hash, "n_folder_files": len(files),
              "api_cache": "data/raw/uniprot_cut_domains/"}
    release = ", ".join(RELEASES) or "n/a"
    notes = [f"UniProt release(s) of the responses: {release}; query date(s) UTC: "
             f"{(stats['uniprot_first_retrieval_utc_first_last'] or ['?', '?'])[0][:10]} to {(stats['uniprot_first_retrieval_utc_first_last'] or ['?', '?'])[1][:10]}",
             "Mapping is a snapshot of the live UniProt/UniParc service; rerunning reads the cache (data/raw/uniprot_cut_domains/).",
             "Read-only inputs: hits.tsv and hits_full.fasta are not modified; tree membership is deliberately not reported."]
    write_step_manifest(STEP, params=params, inputs=[XLSX_IN] + ([ZIP_IN] if ZIP_IN.exists() else [])
                        + [HITS_TSV, HITS_FASTA, CLUSTER_LIST],
                        outputs=[OUT_CSV, OUT_XLSX, OUT_FILES], stats=stats, notes=notes)
    log.info("done in %.0f s", time.time() - t0)
    log.info("SUMMARY %s", json.dumps({k: stats[k] for k in ("n_rows", "by_id_type", "mapped", "structure",
                                                             "folder_files_project_hits")}, default=str))


def check(rows, out_rows, files, file_rows, cif_rows, file_out, zip_cmp) -> None:
    """Fail loudly if the table is not internally consistent."""
    problems = []
    n = len(rows)
    for o in out_rows:   # the sequence that every comparison uses must be the one UniParc reports (md5)
        if o["sequence_source"] == "uniparc":
            inf = _UPI_INFO[o["uniparc_id"]]
            if not inf["seq"] or o["sequence_length"] != len(inf["seq"]) or not set(inf["seq"]) <= set("ACDEFGHIKLMNPQRSTVWYXBZUOJ"):
                problems.append(f"{o['file_name']}: sequence missing, wrong length or non-amino-acid characters")
    if sum(1 for o in out_rows if o["structure_file"]) + sum(1 for o in out_rows if not o["structure_file"]) != n:
        problems.append("rows with/without file do not add up")
    if sum(Counter(o["structure_seq_match"] for o in out_rows).values()) != n:
        problems.append("structure_seq_match counts do not add up")
    if len(out_rows) != n or [o["file_name"] for o in out_rows] != [r["file_name"] for r in rows]:
        problems.append("row order/count differs from the Excel")
    for o in out_rows:
        if not o["uniparc_id"] and "UniParc" not in o["mapping_note"] and "no UniParc" not in o["mapping_note"]:
            problems.append(f"{o['file_name']}: no UniParc ID and no explanation")
        if o["uniparc_id"] and not UPI_RE.match(o["uniparc_id"]):
            problems.append(f"{o['file_name']}: malformed UniParc ID {o['uniparc_id']}")
        if o["id_type"] == T_UPI and o["uniparc_id"] and o["uniparc_id"] != o["id_in_name"]:
            problems.append(f"{o['file_name']}: UniParc ID differs from the name")
    if sum(Counter(o["id_type"] for o in out_rows).values()) != n or set(o["id_type"] for o in out_rows) - set(ID_TYPES):
        problems.append("id_type counts do not add up")
    if any(not o["uniprot_status"] for o in out_rows):
        problems.append("a row has no uniprot_status")
    n_pdb = sum(f["kind"] == "cut_domain_pdb" for f in files)
    if len(file_rows) > n_pdb:
        problems.append("more matched files than PDB files")
    for r in file_out:   # 2026-11-29: every model file resolves to a protein and says why it is not a hit
        if r["kind"] != "cut_domain_pdb":
            continue
        if not r["id_type"]:
            problems.append(f"{r['relative_path']}: name matches no ID pattern")
        if not r["uniparc_id"] and "UniParc" not in r["note"]:
            problems.append(f"{r['relative_path']}: no UniParc ID and no explanation")
        if bool(r.get("project_hit_ids")) != bool(r.get("project_match_basis")):
            problems.append(f"{r['relative_path']}: project_hit_ids and project_match_basis disagree")
        if not r.get("project_hit_ids") and "not in the PSI-BLAST hit set" not in r["note"]:
            problems.append(f"{r['relative_path']}: no hit and no note")
    if problems:
        raise SystemExit("consistency check failed:\n  " + "\n  ".join(problems))
    log.info("consistency checks passed (%d rows)", n)


def collect_stats(rows, out_rows, files, file_rows, cif_rows, file_out, zip_cmp, multi, hits) -> dict:
    n = len(out_rows)
    c = lambda key: dict(Counter(o[key] for o in out_rows))  # noqa: E731
    has = lambda key: sum(1 for o in out_rows if o[key])      # noqa: E731
    pdb_files = [f for f in files if f["kind"] == "cut_domain_pdb"]
    pdb_out = [r for r in file_out if r["kind"] == "cut_domain_pdb"]
    cif_files = [f for f in files if f["kind"] == "intect_cif"]
    unmatched_pdb =sorted(Path(f["rel"]).name for f in pdb_files if f["rel"] not in file_rows)
    rows_without = [o["file_name"] for o in out_rows if not o["structure_file"]]
    by_upi = defaultdict(list)
    for o in out_rows:
        if o["uniparc_id"]:
            by_upi[o["uniparc_id"]].append(o["file_name"])
    return {
        "n_rows": n,
        "by_id_type": c("id_type"),
        "mapped": {
            "uniparc_id": has("uniparc_id"), "no_uniparc_id": n - has("uniparc_id"),
            "uniprot_accession_any": has("uniprot_accession"),
            "uniprot_with_active_accession": has("uniprot_accessions_active"),
            "uniprot_only_inactive": sum(1 for o in out_rows if o["uniprot_accessions_inactive"] and not o["uniprot_accessions_active"]),
            "ncbi_any": sum(1 for o in out_rows if o["ncbi_insdc_protein_ids"] or o["ncbi_refseq_protein_ids"]),
            "ncbi_insdc": has("ncbi_insdc_protein_ids"), "ncbi_refseq": has("ncbi_refseq_protein_ids"),
            "ncbi_refseq_WP": sum(1 for o in out_rows if any(x.startswith("WP_") for x in o["ncbi_refseq_protein_ids"].split(";"))),
            "pdb_ids": has("pdb_ids"),
            "uniprot_status": c("uniprot_status"), "uniprot_reviewed": c("uniprot_reviewed"),
            "by_id_type_and_status": {t: dict(Counter(o["uniprot_status"] for o in out_rows if o["id_type"] == t))
                                      for t in ID_TYPES},
            "sequence_source": c("sequence_source"),
            "rows_sharing_a_uniparc_id": {u: v for u, v in by_upi.items() if len(v) > 1},
            "n_distinct_uniparc_ids": len(by_upi),
        },
        "structure": {
            "rows_with_file": n - len(rows_without), "rows_without_file": len(rows_without),
            "rows_without_file_names": rows_without,
            "rows_without_file_sharing_uniparc_with_a_row_that_has_one": {
                o["file_name"]: [x for x in by_upi[o["uniparc_id"]] if x != o["file_name"]]
                for o in out_rows if not o["structure_file"] and o["uniparc_id"]
                and any(x["structure_file"] for x in out_rows if x["file_name"] in by_upi[o["uniparc_id"]] and x is not o)},
            "file_match_type": dict(Counter(o["structure_file_match"] for o in out_rows if o["structure_file"])),
            "seq_match": dict(Counter(x for o in out_rows for x in o["structure_seq_match"].split(";"))),
            "seq_match_rows_first_file": dict(Counter(o["structure_seq_match"].split(";")[0] for o in out_rows)),
            "numbering_ok": dict(Counter(o["structure_numbering_ok"] for o in out_rows if o["structure_file"])),
            "pdb_files_in_folder": len(pdb_files), "pdb_files_matched_to_a_row": len(file_rows),
            "pdb_files_not_matched_to_any_row": unmatched_pdb,
            "pdb_files_matched_not_by_exact_name": {Path(r).name: [how, [rows[i]["file_name"] for i in idx]]
                                                    for r, (idx, how) in file_rows.items() if how != "exact_name"},
            "intect_cif_files": len(cif_files), "intect_cif_matched_to_a_row": len(cif_rows),
            "intect_cif_not_matched": sorted(Path(f["rel"]).name for f in cif_files if f["rel"] not in cif_rows),
            "intect_seq_match": dict(Counter(x for o in out_rows if o["intect_model_file"]
                                             for x in o["intect_model_seq_match"].split(";"))),
            "rows_with_both_pdb_and_intect": sum(1 for o in out_rows if o["structure_file"] and o["intect_model_file"]),
            "rows_with_neither_pdb_nor_intect": sum(1 for o in out_rows if not o["structure_file"] and not o["intect_model_file"]),
            "files_claimed_by_several_rows": {Path(r).name: [rows[i]["file_name"] for i in idx]
                                              for r, (idx, how) in file_rows.items() if len(idx) > 1},
            "multi_model_files": multi,
            "pdb_files_by_seq_status": dict(Counter(r["structure_seq_match"] for r in file_out if r["kind"] == "cut_domain_pdb")),
            "folder_file_ids_not_resolvable": [r["relative_path"] for r in file_out if not r["id_type"]],
        },
        "zip_vs_folder": zip_cmp,
        "folder_files_project_hits": {   # 2026-11-29: per file (its own resolved protein), see cut_domains_folder_files.csv
            "pdb_files": len(pdb_out),
            "by_id_type": dict(Counter(r["id_type"] for r in pdb_out)),
            "with_uniparc_id": sum(1 for r in pdb_out if r["uniparc_id"]),
            "without_uniparc_id": [r["relative_path"] for r in pdb_out if not r["uniparc_id"]],
            "in_excel": sum(1 for r in pdb_out if r["excel_match"] != "not_in_excel"),
            "not_in_excel": sum(1 for r in pdb_out if r["excel_match"] == "not_in_excel"),
            "excel_match": dict(Counter(r["excel_match"] for r in pdb_out)),
            "matched_to_a_hit": sum(1 for r in pdb_out if r.get("project_hit_ids")),
            "match_basis": dict(Counter(r.get("project_match_basis") or "none" for r in pdb_out)),
            "protein_class": dict(Counter(r.get("project_protein_class") for r in pdb_out if r.get("project_hit_ids"))),
            "not_a_hit": [f"{r['relative_path']} ({r['uniparc_id'] or 'no UniParc ID'}, {r['sequence_length']} aa)"
                          for r in pdb_out if not r.get("project_hit_ids")],
            "hits_with_several_files": {h: n_ for h, n_ in Counter(h for r in pdb_out for h in
                                                                    (r.get("project_hit_ids") or "").split(";") if h).items()
                                        if n_ > 1},
            "files_with_several_hits": [r["relative_path"] for r in pdb_out if ";" in (r.get("project_hit_ids") or "")],
        },
        "project_hits": {
            "hits_rows": len(hits), "rows_matching_a_hit": has("project_hit_ids"),
            "match_basis": dict(Counter(o["project_match_basis"] for o in out_rows if o["project_hit_ids"])),
            "protein_class": dict(Counter(o["project_protein_class"] for o in out_rows if o["project_hit_ids"])),
            "id_source": dict(Counter(o["project_id_source"] for o in out_rows if o["project_hit_ids"])),
            "not_a_hit": [o["file_name"] for o in out_rows if not o["project_hit_ids"]],
        },
        "rows_with_note_about_uniparc_candidates": [o["file_name"] for o in out_rows if "several UniParc" in o["mapping_note"]],
        "rows_with_alternative_uniparc_ids": [o["file_name"] for o in out_rows if o["uniparc_alternative_ids"]],
    }


if __name__ == "__main__":
    main()
