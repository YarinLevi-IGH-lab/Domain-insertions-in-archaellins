"""Step 03c: download all UniParc sequences cross-referenced to Archaea (taxonomy_id:2157).

Why: NCBI Entrez does not index ENV-division (metagenome-assembled genome) and some
BCT protein records, so the NCBI txid2157 snapshot (03a) lacks e.g. MBD3209211.1.
UniParc includes them (via its EMBL/EMBLWGS cross-references).

Method
------
* Query: UniProt REST ``uniparc/stream?query=taxonomy_id:2157 AND length:[a TO b]``,
  ``format=fasta, compressed=true``. The result set is partitioned by disjoint
  sequence-length ranges (``length`` is a range field), which is a clean partition
  (no overlap, no gaps). Ranges are split recursively until each part has at most
  MAX_PART entries. The partition is checked: the part counts must sum to the
  total count of ``taxonomy_id:2157``.
* Each part is streamed to a temporary file, the FASTA records are counted, and the
  file is kept only if the count equals the part's X-Total-Results; otherwise the
  part is downloaded again. Finished parts are skipped on re-runs (resumable).
* Headers are '>UPI... status=active|inactive'. Both are kept in the raw files;
  the database build (03b) uses active entries only.
* The UniProt release (X-UniProt-Release) and UTC dates are recorded in
  data/raw/uniparc_archaea/snapshot.json; every request URL and count is appended
  to logs/api_calls.jsonl. The GB-sized streams bypass the HTTP cache.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import gzip
import json
import sys
import time
from pathlib import Path

import requests

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import LOGS, RAW, _append_jsonl, get_logger, sha256_file, utcnow, write_step_manifest  # noqa: E402

STEP = "03c_download_uniparc_archaea"
log = get_logger(STEP)
BASE = "https://rest.uniprot.org/uniparc/"
QUERY = "taxonomy_id:2157"
OUT = RAW / "uniparc_archaea"
PARTS = OUT / "parts"
SNAP = OUT / "snapshot.json"
MAX_PART = 1_500_000
MAX_LEN = 100_000  # upper bound of the last length range (longest proteins are ~40k aa)
SESSION = requests.Session()


def count(query: str) -> tuple[int, str]:
    """(X-Total-Results, X-UniProt-Release) for a UniParc query."""
    for attempt in range(6):
        try:
            r = SESSION.get(BASE + "search", params={"query": query, "size": 0}, timeout=120)
            r.raise_for_status()
            n, rel = int(r.headers["X-Total-Results"]), r.headers.get("X-UniProt-Release", "")
            _append_jsonl(LOGS / "api_calls.jsonl", {"utc": utcnow(), "service": "uniparc_count", "method": "GET",
                                                    "url": r.url, "status": r.status_code, "x_total_results": n,
                                                    "uniprot_release": rel})
            return n, rel
        except (requests.RequestException, KeyError) as err:
            log.warning("count %s failed (%s); retrying", query, err)
            time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"count failed: {query}")


def partition(lo: int, hi: int) -> list[dict]:
    """Split length range [lo, hi] until each part has <= MAX_PART entries."""
    q = f"{QUERY} AND length:[{lo} TO {hi}]"
    n, _ = count(q)
    if n <= MAX_PART or lo == hi:
        return [{"lo": lo, "hi": hi, "query": q, "count": n}] if n else []
    mid = (lo + hi) // 2
    return partition(lo, mid) + partition(mid + 1, hi)


def count_fasta_gz(path: Path) -> tuple[int, int]:
    n = n_active = 0
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith(">"):
                n += 1
                n_active += "status=active" in ln
    return n, n_active


def download_part(part: dict) -> dict:
    name = f"len_{part['lo']:06d}_{part['hi']:06d}"
    final, done = PARTS / f"{name}.fasta.gz", PARTS / f"{name}.json"
    if final.exists() and done.exists():
        return json.loads(done.read_text())
    tmp = PARTS / f"{name}.fasta.gz.tmp"
    for attempt in range(1, 6):
        t0, start = time.time(), utcnow()
        try:
            with SESSION.get(BASE + "stream", params={"query": part["query"], "format": "fasta",
                                                      "compressed": "true"}, stream=True, timeout=600) as r:
                r.raise_for_status()
                with open(tmp, "wb") as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk)
                url, release = r.url, r.headers.get("X-UniProt-Release", "")
            n, n_active = count_fasta_gz(tmp)
        except (requests.RequestException, OSError, EOFError) as err:
            log.warning("%s attempt %d failed: %s", name, attempt, err)
            time.sleep(30 * attempt)
            continue
        rec = {"part": name, "query": part["query"], "expected": part["count"], "received": n,
               "n_active": n_active, "n_inactive": n - n_active, "uniprot_release": release,
               "utc_start": start, "utc_end": utcnow(), "seconds": round(time.time() - t0, 1), "url": url}
        _append_jsonl(LOGS / "api_calls.jsonl", {"utc": utcnow(), "service": "uniparc_stream", "method": "GET",
                                                "url": url, "x_total_results": part["count"], "received": n,
                                                "uniprot_release": release})
        if n == part["count"]:
            tmp.replace(final)
            rec["sha256"] = sha256_file(final)
            done.write_text(json.dumps(rec, indent=2))
            log.info("%s: %d records (%d active) in %.0f s", name, n, n_active, rec["seconds"])
            return rec
        log.warning("%s: received %d, expected %d (attempt %d); retrying", name, n, part["count"], attempt)
        time.sleep(30 * attempt)
    raise RuntimeError(f"{name}: could not download a complete part")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workers", type=int, default=4, help="parallel part downloads")
    args = ap.parse_args()
    PARTS.mkdir(parents=True, exist_ok=True)

    snap = json.loads(SNAP.read_text()) if SNAP.exists() else {}
    if "parts" not in snap:
        total, release = count(QUERY)
        parts = partition(1, MAX_LEN)
        n_sum = sum(p["count"] for p in parts)
        if n_sum != total:
            sys.exit(f"length partition does not cover the query: {n_sum} != {total}")
        snap = {"query": QUERY, "partition": "disjoint sequence-length ranges", "total": total,
                "uniprot_release": release, "utc_partitioned": utcnow(), "parts": parts}
        SNAP.write_text(json.dumps(snap, indent=2))
        log.info("UniParc %s: %d entries (release %s) in %d length parts", QUERY, total, release, len(parts))

    with cf.ThreadPoolExecutor(max_workers=args.workers) as ex:
        recs = list(ex.map(download_part, snap["parts"]))

    total_now, release_now = count(QUERY)
    received = sum(r["received"] for r in recs)
    releases = sorted({r["uniprot_release"] for r in recs} | {snap["uniprot_release"], release_now})
    snap.update({"utc_completed": utcnow(), "n_received": received,
                 "n_active": sum(r["n_active"] for r in recs), "n_inactive": sum(r["n_inactive"] for r in recs),
                 "total_at_completion": total_now, "uniprot_releases_seen": releases})
    SNAP.write_text(json.dumps(snap, indent=2))
    if received != snap["total"] or len(releases) > 1:
        log.warning("check: received %d vs total %d; releases %s", received, snap["total"], releases)
    write_step_manifest(STEP, params={"query": QUERY, "endpoint": BASE + "stream", "format": "fasta (gzip)",
                                      "partition": "length ranges, <= %d entries per part" % MAX_PART},
                        inputs=[], outputs=[SNAP] + sorted(PARTS.glob("*.fasta.gz")),
                        stats={k: snap[k] for k in ("total", "n_received", "n_active", "n_inactive",
                                                    "uniprot_releases_seen", "utc_partitioned", "utc_completed")})
    log.info("done: %d records (%d active, %d inactive), release(s) %s",
             received, snap["n_active"], snap["n_inactive"], releases)


if __name__ == "__main__":
    main()
