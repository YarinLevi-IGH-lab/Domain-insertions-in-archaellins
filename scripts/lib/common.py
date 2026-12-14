"""Shared utilities: config, logging, provenance, cached API clients, tool runner.

Provenance model
----------------
* Every remote request goes through ``cached_get``/``cached_post``. The raw
  response is stored under data/raw/<service>/... and one JSON line is appended
  to logs/api_calls.jsonl (UTC timestamp, URL, params with secrets removed,
  HTTP status, cache path, sha256). Re-runs read the cache, so results are
  frozen at the date of first retrieval unless the cache is deleted.
* Every external program call goes through ``run_tool`` and is logged to
  logs/commands.jsonl together with the tool version from tools/tools_manifest.json.
* Each pipeline step ends with ``write_step_manifest`` (results/manifests/<step>.json):
  parameters, inputs/outputs with sha256 and row counts, and run date. The
  methods/legend generator reads these manifests.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import logging
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import requests
import yaml

ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = ROOT / "config" / "config.yaml"
RAW = ROOT / "data" / "raw"
INTERIM = ROOT / "data" / "interim"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
TOOLS = ROOT / "tools"
MANIFESTS = RESULTS / "manifests"

for _d in (RAW, INTERIM, RESULTS, LOGS, MANIFESTS):
    _d.mkdir(parents=True, exist_ok=True)

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UNIPROT = "https://rest.uniprot.org/"


def utcnow() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def _load_dotenv() -> None:
    """Read KEY=VALUE lines from <project>/.env (credentials; never logged)."""
    env_file = ROOT / ".env"
    if env_file.exists():
        for line in env_file.read_text(encoding="utf-8").splitlines():
            if "=" in line and not line.lstrip().startswith("#"):
                k, v = line.split("=", 1)
                os.environ.setdefault(k.strip(), v.strip())


def load_config() -> dict:
    _load_dotenv()
    with open(CONFIG_PATH, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    cfg["ncbi"]["email"] = os.environ.get("NCBI_EMAIL", cfg["ncbi"].get("email", ""))
    cfg["ncbi"]["api_key"] = os.environ.get("NCBI_API_KEY", cfg["ncbi"].get("api_key", ""))
    return cfg


def get_logger(step: str) -> logging.Logger:
    logger = logging.getLogger(step)
    if logger.handlers:
        return logger
    logger.setLevel(logging.INFO)
    fmt = logging.Formatter("%(asctime)s %(levelname)s [%(name)s] %(message)s")
    stamp = dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    fh = logging.FileHandler(LOGS / f"{step}_{stamp}.log", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)
    return logger


def write_csv(df, path: Path) -> Path:
    """Write a result table (USER 2026-11-24: "why keeping tsv and xlsx and not just one csv?"): ONE .csv per table,
    comma-separated, UTF-8 with BOM (Excel shows accents and Greek letters), one header row, standard (minimal) CSV
    quoting, CRLF line ends (RFC 4180), no index. Values are written as they are in ``df`` (strings stay strings).
    Column definitions live in docs/RESULT_TABLES.md. Internal tables under data/interim/ stay TSV."""
    path = Path(path)
    if path.suffix != ".csv":
        raise ValueError(f"result tables are .csv: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, encoding="utf-8-sig", lineterminator="\r\n", quoting=csv.QUOTE_MINIMAL)
    return path


def read_csv_table(path: Path, **kw):
    """Read a result table written by write_csv: every value a string ('' for empty), so accessions with leading
    zeros, E-notation-like IDs and long sequences come back unchanged."""
    import pandas as pd
    return pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig", **kw)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _append_jsonl(path: Path, rec: dict) -> None:
    with _LOCK:
        with open(path, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec, ensure_ascii=False) + "\n")


_LOCK = threading.Lock()
_SECRET_KEYS = {"api_key", "email"}


# --------------------------------------------------------------------------- #
# Rate-limited, cached HTTP
# --------------------------------------------------------------------------- #
class _RateLimiter:
    def __init__(self, per_second: float):
        self.min_interval = 1.0 / per_second
        self.last = 0.0
        self.lock = threading.Lock()

    def wait(self):
        with self.lock:
            delta = time.monotonic() - self.last
            if delta < self.min_interval:
                time.sleep(self.min_interval - delta)
            self.last = time.monotonic()


_cfg = load_config()
_NCBI_LIMIT = _RateLimiter(
    _cfg["ncbi"]["rate_limit_with_key"] if _cfg["ncbi"]["api_key"] else _cfg["ncbi"]["rate_limit_no_key"]
)
_OTHER_LIMIT = _RateLimiter(5)
_SESSION = requests.Session()


def _cache_path(service: str, key: str, ext: str) -> Path:
    digest = hashlib.sha256(key.encode()).hexdigest()[:24]
    sub = RAW / service / digest[:2]
    sub.mkdir(parents=True, exist_ok=True)
    return sub / f"{digest}.{ext}"


# Requests of this process (cache hits vs live downloads), for request_provenance() (added 2026-11-16, rebase:
# the manifests record which data came from the cache, with dates, and which were fetched fresh).
_REQ: dict = {"live": {}, "cache_hits": {}, "hit_paths": {}, "id_batches": {"replayed": 0, "new": 0}}


def _count(kind: str, service: str, cpath: Path | None = None) -> None:
    with _LOCK:
        _REQ[kind][service] = _REQ[kind].get(service, 0) + 1
        if cpath is not None:
            _REQ["hit_paths"].setdefault(service, set()).add(str(cpath.relative_to(ROOT)))


def _request(method: str, service: str, url: str, params: dict, ext: str,
             cache_tag: str | None = None, retries: int = 5) -> str:
    public = {k: v for k, v in sorted(params.items()) if k not in _SECRET_KEYS}
    key = cache_tag or f"{method} {url} {json.dumps(public, sort_keys=True)}"
    cpath = _cache_path(service, key, ext)
    if cpath.exists():
        _count("cache_hits", service, cpath)
        return cpath.read_text(encoding="utf-8")
    _count("live", service)
    limiter = _NCBI_LIMIT if service.startswith("ncbi") else _OTHER_LIMIT
    last_err = None
    for attempt in range(retries):
        limiter.wait()
        try:
            if method == "GET":
                r = _SESSION.get(url, params=params, timeout=180)
            else:
                r = _SESSION.post(url, data=params, timeout=300)
            if r.status_code in (429, 500, 502, 503, 504):
                raise requests.HTTPError(f"HTTP {r.status_code}")
            r.raise_for_status()
            text = r.text
            cpath.write_text(text, encoding="utf-8")
            _append_jsonl(LOGS / "api_calls.jsonl", {
                "utc": utcnow(), "service": service, "method": method, "url": url,
                "params": public, "status": r.status_code,
                "cache": str(cpath.relative_to(ROOT)), "sha256": sha256_file(cpath),
            })
            return text
        except (requests.RequestException, requests.HTTPError) as err:
            last_err = err
            time.sleep(min(60, 2 ** attempt * 2))
    raise RuntimeError(f"{method} {url} failed after {retries} attempts: {last_err}")


def eutils(endpoint: str, ext: str = "txt", post: bool = False, **params) -> str:
    """Call an NCBI E-utility (e.g. 'efetch.fcgi'), cached and logged."""
    cfg = _cfg["ncbi"]
    params = {k: v for k, v in params.items() if v is not None}
    params["tool"] = cfg["tool"]
    if cfg["email"]:
        params["email"] = cfg["email"]
    if cfg["api_key"]:
        params["api_key"] = cfg["api_key"]
    return _request("POST" if post else "GET", "ncbi_eutils", EUTILS + endpoint, params, ext)


_LOGGED_POSTS: list[dict] | None = None


def cached_id_batches(endpoint: str, ids, batch: int, list_param: str = "id", parse=None,
                      **params) -> list[list[str]]:
    """Split ``ids`` into batches for ``eutils(endpoint, post=True, <list_param>=<batch>, **params)``.

    The cache is keyed by the exact request. When an id list changes (e.g. a few accessions are removed),
    every later fixed-size batch shifts, misses the cache and would be downloaded again, so the results
    would silently stop being frozen at the first retrieval. Therefore the ids that earlier logged POSTs
    with the same endpoint and parameters already contained (logs/api_calls.jsonl, cached response still
    present) are re-requested in exactly those requests, which are cache hits. The requests are chosen
    greedily by the number of needed ids they cover (ties: the later one), so a run on a changed list
    reuses the batches of the previous run on the most similar list. Callers ignore the extra ids such a
    batch returns. The remaining ids are batched in order, as before.
    ``parse`` turns a logged ``list_param`` value back into ids (default: list or comma-separated string).
    """
    global _LOGGED_POSTS
    if _LOGGED_POSTS is None:
        _LOGGED_POSTS = []
        if (LOGS / "api_calls.jsonl").exists():
            with open(LOGS / "api_calls.jsonl", encoding="utf-8") as fh:
                for line in fh:
                    rec = json.loads(line)
                    if rec.get("method") == "POST" and rec.get("params") and rec.get("cache"):
                        _LOGGED_POSTS.append(rec)
    parse = parse or (lambda v: list(v) if isinstance(v, list) else str(v).split(","))
    want = {k: str(v) for k, v in params.items() if v is not None}
    logged = [parse(r["params"][list_param]) for r in _LOGGED_POSTS
              if r["url"] == EUTILS + endpoint and list_param in r["params"]
              and {k: str(v) for k, v in r["params"].items() if k not in (list_param, "tool")} == want
              and (ROOT / r["cache"]).is_file()]
    ids = list(dict.fromkeys(ids))
    sets = [set(b) for b in logged]
    need = set(ids) & set().union(*sets)
    cand = {i for i, s in enumerate(sets) if not s.isdisjoint(need)}
    chosen = []
    while need:
        best = max(cand, key=lambda i: (len(sets[i] & need), i))
        chosen.append(best)
        need -= sets[best]
        cand.discard(best)
    covered = set().union(*(sets[i] for i in chosen))
    new = [x for x in ids if x not in covered]
    with _LOCK:
        _REQ["id_batches"]["replayed"] += len(chosen)
        _REQ["id_batches"]["new"] += -(-len(new) // batch) if new else 0
    return [logged[i] for i in sorted(chosen)] + [new[i:i + batch] for i in range(0, len(new), batch)]


def request_provenance() -> dict:
    """Web requests made by this process: live downloads and cache hits per service; for the cache hits the UTC
    range of their first retrieval (logs/api_calls.jsonl); batches replayed by cached_id_batches (old logged batches,
    re-sent so that already-retrieved ids are served from the cache) and new batches. Requests of steps with their own
    cache code (15, 16, 03c streams) are counted by those steps."""
    first = {}
    if any(_REQ["hit_paths"].values()) and (LOGS / "api_calls.jsonl").exists():
        want = set().union(*_REQ["hit_paths"].values())
        with open(LOGS / "api_calls.jsonl", encoding="utf-8") as fh:
            for line in fh:
                rec = json.loads(line)
                c = str(rec.get("cache", "")).replace("/", os.sep)
                if c in want and c not in first:
                    first[c] = rec.get("utc", "")
    dates = {}
    for svc, paths in _REQ["hit_paths"].items():
        ds = sorted(first[p] for p in paths if first.get(p))
        dates[svc] = {"n_distinct_cached_responses": len(paths), "n_with_logged_first_retrieval": len(ds),
                      "first_retrieval_utc_min": ds[0] if ds else "", "first_retrieval_utc_max": ds[-1] if ds else "",
                      "first_retrieval_by_date": {d: sum(1 for x in ds if x[:10] == d) for d in sorted({x[:10] for x in ds})}}
    return {"live_requests": dict(_REQ["live"]), "cache_hits": dict(_REQ["cache_hits"]), "cached_responses": dates,
            "cached_id_batches": dict(_REQ["id_batches"])}


def nterm_region_length(cfg: dict) -> int:
    """Length of the N-terminal region (class III signal peptide + alpha1 helix) used throughout the pipeline = the
    length of the PSI-BLAST seed's master sequence (data/interim/seeds/<seed>.seed_info.json, master_length, written
    by 03b seed; 67 aa for UPI00049A3B6C). USER 2026-11-16: one source; config nterm_region.expected_length_aa is a
    check only (the step stops if the seed's master differs). Used by 03b (helix coverage), 04a/lib.sequence_qc
    (minimum QC region, query length), 05 (N-terminal archaellin test), 07 (definitions), 11, 14, 17 and 24."""
    info = INTERIM / "seeds" / f"{cfg['psiblast']['seed']['name']}.seed_info.json"
    if not info.exists():
        raise SystemExit(f"{info.relative_to(ROOT)} not found: run scripts/03b_local_psiblast.py seed first")
    n = int(json.loads(info.read_text(encoding="utf-8"))["master_length"])
    exp = (cfg.get("nterm_region") or {}).get("expected_length_aa")
    if exp is not None and int(exp) != n:
        raise SystemExit(f"seed master length {n} != config nterm_region.expected_length_aa {exp}")
    return n


def funnel_stage_excluded(st: dict) -> list[str]:
    """Values a `not_in_set` funnel stage excludes: its `excluded` list plus, if the stage has `excluded_file`
    (a TSV, path relative to the project root), that file's column `excluded_file_column` (default protein_acc).
    USER 2026-11-15: config/curated_exclusions.tsv, the curated list of protein-record artefacts (empty since the
    standalone rebase: a header-only file excludes nothing; lines starting with '#' are comments)."""
    vals = [str(v).strip() for v in (st.get("excluded") or [])]
    if st.get("excluded_file"):
        col = st.get("excluded_file_column", "protein_acc")
        with open(ROOT / st["excluded_file"], encoding="utf-8", newline="") as fh:
            rd = csv.DictReader((ln for ln in fh if not ln.lstrip().startswith("#")), delimiter="\t")
            rows = list(rd)
            header = rd.fieldnames or []
        if col not in header:
            raise SystemExit(f"funnel stage {st.get('name')}: {st['excluded_file']} has no column {col}")
        vals += [r[col].strip() for r in rows if (r[col] or "").strip()]
    return list(dict.fromkeys(vals))


def annotation_excluded_stages(cfg: dict) -> list[dict]:
    """Enabled all-trees `not_in_set` stages flagged `exclude_from_annotation: true` (default false).

    Only these stages also remove hits from the annotation side of the pipeline: the annotation input (04b),
    step 05's N-terminal archaellin database and hit evidence, and the hit set of step 09's tandem table.
    USER 2026-11-03: exclude_lab_supplement (sequences in the search database only because they were lab
    proteins). USER 2026-11-15: exclude_incomplete_sequences (the sequence-quality filter on the PSI-BLAST output,
    X / truncated N-terminus; its column is computed from the step-04a QC table, `qc_file`). USER 2026-11-15:
    exclude_curated_artefacts is NOT flagged: those genes exist in their genomes and only their protein records are
    artefacts, so their genomic context and their role as neighbour archaellins in other proteins' tandem calls stay
    valid; they are removed from the trees only."""
    return [st for st in cfg["funnel"]["stages"] if st.get("enabled") and st.get("all_trees")
            and st.get("test") == "not_in_set" and st.get("exclude_from_annotation", False) is True]


def annotation_exclusion_files(cfg: dict) -> list[Path]:
    """Files read by all_trees_excluded (for step manifests): `excluded_file` and `qc_file` of the stages."""
    return [ROOT / st[k] for st in annotation_excluded_stages(cfg) for k in ("excluded_file", "qc_file") if st.get(k)]


def all_trees_excluded(hits, cfg: dict, ignore_stages=()) -> set[str]:
    """protein_acc of the hits that step 07 removes from every tree AND that are left out of the annotation side
    (annotation_excluded_stages): the lab-supplement hits (USER 2026-11-01/03) and the hits failing the sequence-quality
    filter (exclude_incomplete_sequences, USER 2026-11-15; values from the step-04a QC table, which is refused if it
    does not belong to these hits or to the current hits table / rules: lib.sequence_qc.load_checked). Steps 04b and 05
    leave them out of the annotation input and the archaellin references; steps 17 and 24 leave them out of their scan
    sets. Hits removed from the trees only (exclude_curated_artefacts, USER 2026-11-15) are NOT returned.
    ``hits``: rows of data/interim/hits.tsv (DataFrame or list of dicts). ``ignore_stages``: stage names left out (step
    04a computes the QC table itself, so it ignores the QC stage)."""
    rows = hits.to_dict("records") if hasattr(hits, "to_dict") else hits
    out = set()
    for st in annotation_excluded_stages(cfg):
        if st["name"] in ignore_stages:
            continue
        excl = set(funnel_stage_excluded(st))
        if st.get("qc_file"):
            from lib.sequence_qc import stage_values  # lazy: lib.sequence_qc imports this module
            out |= {a for a, v in stage_values(rows, st).items() if v in excl}
        else:
            out |= {r["protein_acc"] for r in rows if str(r.get(st["column"], "")).strip() in excl}
    return out


def uniprot_get(path: str, ext: str = "txt", **params) -> str:
    """GET from rest.uniprot.org (path like 'uniprotkb/Q5V881.fasta'), cached and logged."""
    return _request("GET", "uniprot", UNIPROT + path, params, ext)


def http_get(service: str, url: str, ext: str = "txt", **params) -> str:
    return _request("GET", service, url, params, ext)


# --------------------------------------------------------------------------- #
# External tools
# --------------------------------------------------------------------------- #
def tool_path(name: str) -> Path:
    manifest = json.loads((TOOLS / "tools_manifest.json").read_text())
    if name in manifest:
        return ROOT / manifest[name]["path"]
    # BLAST+ suite members live next to psiblast
    blast_bin = ROOT / manifest["blast+"]["path"]
    return blast_bin.parent / f"{name}.exe"


def tool_version(name: str) -> str:
    manifest = json.loads((TOOLS / "tools_manifest.json").read_text())
    key = name if name in manifest else "blast+"
    return manifest[key]["version"]


def run_tool(name: str, args: list, step: str, cwd: Path | None = None,
             logger: logging.Logger | None = None,
             timeout: float | None = None) -> subprocess.CompletedProcess:
    """Run a tool from tools/; ``timeout`` (s) kills it and raises RuntimeError (logged, returncode -9)."""
    exe = tool_path(name)
    cmd = [str(exe), *[str(a) for a in args]]
    start = utcnow()
    t0 = time.time()
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, cwd=cwd, timeout=timeout)
    except subprocess.TimeoutExpired as err:
        proc = subprocess.CompletedProcess(cmd, -9, err.stdout or "", f"timeout after {timeout} s")
        if isinstance(proc.stdout, bytes):
            proc.stdout = proc.stdout.decode(errors="replace")
    rec = {
        "utc_start": start, "seconds": round(time.time() - t0, 1), "step": step,
        "tool": name, "version": tool_version(name),
        "cmd": " ".join(f'"{c}"' if " " in c else c for c in cmd),
        "returncode": proc.returncode, "stderr_tail": proc.stderr[-2000:],
    }
    _append_jsonl(LOGS / "commands.jsonl", rec)
    if logger:
        logger.info("ran %s (rc=%s, %.0fs)", name, proc.returncode, rec["seconds"])
    if proc.returncode != 0:
        raise RuntimeError(f"{name} failed (rc={proc.returncode}): {proc.stderr[-2000:]}")
    return proc


# --------------------------------------------------------------------------- #
# Step manifests
# --------------------------------------------------------------------------- #
def _describe(path: Path) -> dict:
    path = Path(path)
    d = {"path": str(path.relative_to(ROOT)) if path.is_absolute() else str(path)}
    if path.is_file():
        d["sha256"] = sha256_file(path)
        d["bytes"] = path.stat().st_size
        if path.suffix in {".tsv", ".csv", ".txt"}:
            with open(path, encoding="utf-8", errors="replace") as fh:
                d["lines"] = sum(1 for _ in fh)
        if path.suffix in {".fasta", ".faa", ".fa", ".afa"}:
            with open(path, encoding="utf-8", errors="replace") as fh:
                d["n_sequences"] = sum(1 for ln in fh if ln.startswith(">"))
    return d


def write_step_manifest(step: str, params: dict, inputs: list, outputs: list,
                        stats: dict | None = None, notes: list | None = None, requests: bool = False) -> Path:
    """``requests=True`` (production steps that call web services, 2026-11-16) adds ``api_requests`` =
    request_provenance(): cache hits (with first-retrieval dates) versus live downloads."""
    rec = {
        "step": step,
        "run_utc": utcnow(),
        "python": sys.version.split()[0],
        "params": params,
        "inputs": [_describe(Path(p)) for p in inputs],
        "outputs": [_describe(Path(p)) for p in outputs],
        "stats": stats or {},
        "notes": notes or [],
    }
    if requests:
        rec["api_requests"] = request_provenance()
    out = MANIFESTS / f"{step}.json"
    out.write_text(json.dumps(rec, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    return out
