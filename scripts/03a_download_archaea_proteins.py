"""Step 03a: download all archaeal protein sequences from NCBI Protein (snapshot).

Why: NCBI remote BLAST returns at most 5,000 hits per search, which truncated the
remote PSI-BLAST (1BS round 1). A local database of the archaeal content of
NCBI Protein (the source of nr) removes the cap and allows native PSI-BLAST
iterations.

Method: one esearch (db=protein, term=txid2157[ORGN], usehistory=y) defines the
snapshot; sequences are fetched in FASTA with efetch from the history server in
blocks of 9,999 (efetch silently caps retmax at 9,999 for history requests; each
block's record count is checked) and stored as gzip chunks.
Downloads are resumable (finished chunks are skipped). If the history session
expires, the search is repeated and the new WebEnv is used for the remaining
blocks; the total and unique accession counts are reconciled in the manifest.

Outputs
  data/raw/archaea_protein/snapshot.json       query, Count, WebEnv history, UTC dates
  data/raw/archaea_protein/chunks/chunk_<start>.fasta.gz
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import gzip
import json
import re
import sys
import time
from pathlib import Path

import requests

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import EUTILS, RAW, get_logger, load_config, utcnow, write_step_manifest  # noqa: E402

STEP = "03a_download_archaea_proteins"
log = get_logger(STEP)
cfg = load_config()
OUT = RAW / "archaea_protein"
CHUNKS = OUT / "chunks"
TERM = "txid2157[ORGN]"
BLOCK = 9999   # efetch silently caps retmax at 9,999 for history requests


def ncbi_params(**kw):
    p = {"tool": cfg["ncbi"]["tool"], "email": cfg["ncbi"]["email"], "api_key": cfg["ncbi"]["api_key"]}
    p.update(kw)
    return p


def new_search() -> dict:
    r = requests.get(EUTILS + "esearch.fcgi", params=ncbi_params(db="protein", term=TERM, usehistory="y",
                                                                 retmax=0, retmode="json"), timeout=120)
    r.raise_for_status()
    res = r.json()["esearchresult"]
    return {"webenv": res["webenv"], "query_key": res["querykey"], "count": int(res["count"]), "utc": utcnow()}


def fetch_block(session: dict, start: int, retries: int = 6) -> str:
    for attempt in range(retries):
        try:
            r = requests.post(EUTILS + "efetch.fcgi", data=ncbi_params(
                db="protein", WebEnv=session["webenv"], query_key=session["query_key"],
                retstart=start, retmax=BLOCK, rettype="fasta", retmode="text"), timeout=600)
            if r.status_code == 200 and r.text.startswith(">"):
                return r.text
            raise RuntimeError(f"HTTP {r.status_code}: {r.text[:200]}")
        except (requests.RequestException, RuntimeError) as err:
            log.warning("block %d attempt %d failed: %s", start, attempt + 1, str(err)[:200])
            time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"block {start} failed after {retries} attempts")


def fetch_acc_block(session: dict, start: int, expected: int) -> list[str]:
    for attempt in range(6):
        try:
            r = requests.post(EUTILS + "efetch.fcgi", data=ncbi_params(
                db="protein", WebEnv=session["webenv"], query_key=session["query_key"],
                retstart=start, retmax=BLOCK, rettype="acc", retmode="text"), timeout=300)
            accs = [a.strip() for a in r.text.splitlines() if a.strip()]
            if r.status_code == 200 and len(accs) == expected:
                return accs
            raise RuntimeError(f"HTTP {r.status_code}, {len(accs)} accessions, expected {expected}")
        except (requests.RequestException, RuntimeError) as err:
            log.warning("acc block %d attempt %d: %s", start, attempt + 1, str(err)[:200])
            time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"acc block {start} failed")


def downloaded_accessions() -> set[str]:
    accs = set()
    for f in sorted(CHUNKS.glob("*.fasta.gz")):
        with gzip.open(f, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith(">"):
                    accs.add(_norm(re.split(r"\s", line[1:], 1)[0]))
    return accs


def _norm(seq_id: str) -> str:
    from lib.ncbi_helpers import _normalise_fasta_id
    return _normalise_fasta_id(seq_id)


def reconcile(workers: int) -> None:
    """Make the download exactly match the current result set.

    Records can be removed or added at NCBI while blocks are fetched, which shifts
    block boundaries (duplicated and skipped records). Here the complete current
    accession list is fetched (rettype=acc; the count is required to be identical
    before and after the pass). Accessions not yet downloaded are fetched by ID
    into supplement chunks, and the list is saved, so the database build can
    restrict itself to exactly this snapshot.
    """
    snap_path = OUT / "snapshot.json"
    snap = json.loads(snap_path.read_text())
    for attempt in range(3):
        session = new_search()
        total = session["count"]
        starts = list(range(0, total, BLOCK))
        with cf.ThreadPoolExecutor(max_workers=workers) as ex:
            blocks = list(ex.map(lambda s: fetch_acc_block(session, s, min(BLOCK, total - s)), starts))
        after = new_search()["count"]
        if after == total:
            break
        log.warning("count changed during accession pass (%d -> %d); repeating", total, after)
    else:
        raise RuntimeError("result set kept changing during the accession pass")
    current = [a for b in blocks for a in b]
    acc_file = OUT / "accessions_snapshot.txt.gz"
    with gzip.open(acc_file, "wt", encoding="utf-8") as fh:
        fh.write("\n".join(current) + "\n")
    have = downloaded_accessions()
    cur_set = set(current)
    missing = sorted(cur_set - have)
    extra = have - cur_set
    log.info("current list %d (unique %d); downloaded %d unique; missing %d; no longer listed %d",
             len(current), len(cur_set), len(have), len(missing), len(extra))
    for i in range(0, len(missing), 200):
        chunk = missing[i:i + 200]
        text = ""
        for attempt in range(6):
            r = requests.post(EUTILS + "efetch.fcgi", data=ncbi_params(
                db="protein", id=",".join(chunk), rettype="fasta", retmode="text"), timeout=300)
            text = r.text
            if r.status_code == 200 and text.startswith(">"):
                break
            time.sleep(10 * (attempt + 1))
        with gzip.open(CHUNKS / f"supplement_{i:07d}.fasta.gz", "wt", encoding="utf-8") as fh:
            fh.write(text)
    still = sorted(cur_set - downloaded_accessions())
    snap.update({"reconcile_utc": utcnow(), "count_reconciled": total, "n_listed_unique": len(cur_set),
                 "n_missing_fetched": len(missing) - len(still), "n_still_missing": len(still),
                 "still_missing_examples": still[:20], "n_downloaded_not_listed": len(extra)})
    snap_path.write_text(json.dumps(snap, indent=2))
    log.info("reconciled: fetched %d missing; still missing %d", len(missing) - len(still), len(still))
    write_step_manifest(STEP + "_reconcile", params={"db": "protein", "term": TERM, "block": BLOCK},
                        inputs=[], outputs=[snap_path, acc_file],
                        stats={k: snap[k] for k in ("count_reconciled", "n_listed_unique", "n_missing_fetched",
                                                    "n_still_missing", "n_downloaded_not_listed")})


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workers", type=int, default=3, help="concurrent efetch requests (API key: <=10/s)")
    ap.add_argument("--reconcile", action="store_true", help="fetch current accession list and fill gaps")
    args = ap.parse_args()
    if args.reconcile:
        reconcile(args.workers)
        return
    CHUNKS.mkdir(parents=True, exist_ok=True)
    snap_path = OUT / "snapshot.json"
    snap = json.loads(snap_path.read_text()) if snap_path.exists() else {"term": TERM, "sessions": []}
    session = new_search()
    snap["sessions"].append(session)
    snap.setdefault("count_first_search", session["count"])
    snap_path.write_text(json.dumps(snap, indent=2))
    # The result set can shrink while downloading (records suppressed/removed at NCBI);
    # blocks are fetched against the *current* count, and the change is recorded.
    total = session["count"]
    if total != snap["count_first_search"]:
        log.warning("esearch count changed since snapshot: %d -> %d", snap["count_first_search"], total)
    log.info("esearch %s: %d records (snapshot defined %s)", TERM, session["count"], snap["sessions"][0]["utc"])

    todo = [s for s in range(0, total, BLOCK) if not (CHUNKS / f"chunk_{s:09d}.fasta.gz").exists()]
    log.info("%d of %d blocks to download", len(todo), -(-total // BLOCK))

    def work(start):
        expected = min(BLOCK, total - start)
        for attempt in range(3):
            text = fetch_block(session, start)
            n = text.count("\n>") + 1
            if n == expected:
                break
            log.warning("block %d: %d records, expected %d (attempt %d)", start, n, expected, attempt + 1)
        else:
            raise RuntimeError(f"block {start}: {n} records, expected {expected}")
        tmp = CHUNKS / f"chunk_{start:09d}.fasta.gz.part"
        with gzip.open(tmp, "wt", encoding="utf-8") as fh:
            fh.write(text)
        tmp.rename(CHUNKS / f"chunk_{start:09d}.fasta.gz")
        return start, n

    done = 0
    with cf.ThreadPoolExecutor(max_workers=args.workers) as ex:
        for start, n in ex.map(work, todo):
            done += 1
            if done % 25 == 0 or done == len(todo):
                log.info("downloaded %d/%d blocks", done, len(todo))

    # Reconcile: count records and unique accessions across all chunks.
    n_rec, accs = 0, set()
    for f in sorted(CHUNKS.glob("chunk_*.fasta.gz")):
        with gzip.open(f, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith(">"):
                    n_rec += 1
                    accs.add(re.split(r"\s", line[1:], 1)[0])
    snap["utc_completed"] = utcnow()
    snap["n_records_downloaded"] = n_rec
    snap["n_unique_accessions"] = len(accs)
    snap_path.write_text(json.dumps(snap, indent=2))
    snap["count_last_search"] = total
    snap_path.write_text(json.dumps(snap, indent=2))
    log.info("records %d, unique accessions %d (esearch count first %d, last %d)",
             n_rec, len(accs), snap["count_first_search"], total)
    write_step_manifest(STEP, params={"db": "protein", "term": TERM, "block": BLOCK},
                        inputs=[], outputs=[snap_path],
                        stats={"esearch_count_first": snap["count_first_search"], "esearch_count_last": total, "n_records": n_rec, "n_unique_accessions": len(accs),
                               "n_chunks": len(list(CHUNKS.glob('chunk_*.fasta.gz')))})


if __name__ == "__main__":
    main()
