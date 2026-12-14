"""Sequence quality of the PSI-BLAST hits: X (non-standard letters) and truncated N-termini (non-Met starts).

USER 2026-11-15 (answering the step-24 review):
  * "Strict: intact N-terminus": exclude from all trees any hit with a non-standard letter (X etc.) in the signal-peptide
    + helix region, an X run >= 5, >= 5% X, or an N-terminus missing >= 3 aa (the user wants an intact signal peptide;
    this replaced step 24's 12-aa cut-off);
  * "the X and no start MET should be an additional data filter on the output of the PSI blast": the rule is a funnel
    stage applied directly to the hit table, before helix coverage, class and locus, and the removed hits also leave
    the annotation side (04b/05/09/17; `exclude_from_annotation: true`).
The rule is RULE-BASED: step 04a computes the metrics for whatever hits table is current, the thresholds are in
config (funnel stage with `qc_file`, key `qc_rules`), and every reader re-evaluates the rule from the metrics.

Users of this module
  * step 04a (scripts/04a_sequence_qc.py): metrics_table() writes the per-hit QC table for ALL hits;
  * step 07 (the stage with `qc_file`) and lib.common.all_trees_excluded (04b, 05, 09, 17, 24): checked_calls() reads
    the table, refuses it if it does not belong to the current hits table / sequences / rules, and re-evaluates;
  * step 24 (review): reads the table.

Metrics (per hit; all letters that are not one of the 20 standard amino acids count as non-standard)
  * n_nonstandard, nonstandard_letters, n_x, max_x_run (longest run of X), x_fraction (X / length);
  * signal-peptide + helix region = residues 1..R, located with the best included HSP of the PSI-BLAST itself (the
    search query IS the signal peptide + alpha1 region, NTERM residues): R = min(length, max(NTERM, send + max(0, NTERM
    - qend), region start + NTERM - 1)), region start = sstart - (qstart - 1) (extrapolated to both ends of the query).
    Residues before a late region start (an N-terminal extension) belong to the region. nonstandard_in_nterm_region
    counts the non-standard letters in 1..R;
  * missing N-terminus (non-Met starts only): blastp of the first `query_aa` residues against the hits of the same
    best_ref_class that start with M, contain no non-standard letter and whose search HSP starts within the first
    `relative_max_hsp_start` residues ("relatives"; hits removed by earlier annotation-excluded stages, i.e. the
    lab-supplement hits, are not relatives); offset = sstart - qstart of the best HSP by bit score (= residues the
    relative has before the residue aligned to the protein's first residue); missing_nterm_estimate = max(0, offset).
    A negative offset = the protein extends upstream of its relative's start Met ("upstream extension").

Rule (config qc_rules; evaluate()); hits identical to a published reference structure (data/interim/
reference_structures.tsv; column reference_structure) are exempt if exempt_reference_structures (USER: the published
reference structures stay; e.g. the PDB construct 7OFQ_A is the mature protein without its signal peptide):
  exclude if nonstandard_in_nterm_region > max_nonstandard_in_nterm_region, OR max_x_run >= x_run_exclude, OR
  x_fraction >= x_fraction_exclude, OR (non-Met start AND (offset >= nterm_missing_exclude OR no estimate [if
  nterm_no_estimate = exclude] OR (offset < 0 AND the best relative's HSP starts after its residue
  upstream_max_relative_start, i.e. its start Met / the start of its signal peptide is not aligned))).
"""
from __future__ import annotations

import json
import math
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

import lib.common as lc

STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
QC_STEP = "04a_sequence_qc"
CALL_PASS, CALL_EXCLUDE = "pass", "exclude"
RULE_KEYS = ("max_nonstandard_in_nterm_region", "x_run_exclude", "x_fraction_exclude", "nterm_missing_exclude",
             "nterm_no_estimate", "upstream_max_relative_start", "exempt_reference_structures")
RULE_CODES = {  # code -> plain-language reason (order = report order)
    "nonstandard_in_nterm_region": "non-standard letter (X) in the signal-peptide + helix region",
    "x_run": "X run of >= {x_run_exclude}",
    "x_fraction": ">= {x_fraction_exclude:.0%} X",
    "nterm_missing": "non-Met start, >= {nterm_missing_exclude} aa missing at the N-terminus",
    "nterm_no_estimate": "non-Met start, missing length not estimable (no M-starting relative)",
    "nterm_upstream_unaligned": "non-Met start extending upstream of its relative, relative's start not aligned",
}
EDGE_GROUPS = ["starts with Met", "non-Met: missing < {t} aa", "non-Met: missing >= {t} aa",
               "non-Met: upstream extension, relative's start aligned",
               "non-Met: upstream extension, relative's start not aligned", "non-Met: no estimate"]
BLAST_FIELDS = "qseqid sseqid evalue bitscore pident length nident qstart qend sstart send qlen slen"


# --------------------------------------------------------------------------- #
# Config
# --------------------------------------------------------------------------- #
def qc_stages(cfg: dict, enabled_only: bool = True) -> list[dict]:
    """Funnel stages that read the per-hit QC table (`qc_file`)."""
    return [st for st in cfg["funnel"]["stages"] if st.get("qc_file") and (st.get("enabled") or not enabled_only)]


def rules_of(st: dict) -> dict:
    r = dict(st.get("qc_rules") or {})
    missing = [k for k in RULE_KEYS if k not in r]
    unknown = [k for k in r if k not in RULE_KEYS]
    if missing or unknown:
        raise SystemExit(f"funnel stage {st.get('name')}: qc_rules missing {missing} / unknown {unknown}")
    if r["nterm_no_estimate"] not in ("exclude", "keep"):
        raise SystemExit(f"funnel stage {st.get('name')}: qc_rules.nterm_no_estimate must be exclude or keep")
    return r


def estimation_params(cfg: dict) -> dict:
    p = {"query_aa": 80, "evalue": 1e-3, "relative_max_hsp_start": 20, "relative_max_sstart": 100, "top_n": 5}
    p.update(cfg.get("sequence_qc", {}) or {})
    return p


def nterm_len(cfg: dict) -> int:
    """Minimum signal-peptide + helix region = lib.common.nterm_region_length (the seed's master length; 2026-11-16)."""
    return lc.nterm_region_length(cfg)


def query_len(cfg: dict) -> int:
    """Length of the search query = the seed's master sequence (lib.common.nterm_region_length; 67 aa for the PI seed).
    Used to extrapolate a search HSP to the end of the query."""
    return lc.nterm_region_length(cfg)


# --------------------------------------------------------------------------- #
# Metrics
# --------------------------------------------------------------------------- #
def ranges(pos: list[int]) -> str:
    """1-based positions -> '12;40-42'."""
    out, i = [], 0
    while i < len(pos):
        j = i
        while j + 1 < len(pos) and pos[j + 1] == pos[j] + 1:
            j += 1
        out.append(str(pos[i]) if i == j else f"{pos[i]}-{pos[j]}")
        i = j + 1
    return ";".join(out)


def is_complete(seq: str) -> bool:
    """Starts with M and contains only the 20 standard amino acids (USER 2026-11-15: representative preference)."""
    return bool(seq) and seq[0] == "M" and set(seq) <= STANDARD


def letter_metrics(seq: str, region_end: int) -> dict:
    pos = [i + 1 for i, c in enumerate(seq) if c not in STANDARD]
    letters: dict[str, int] = {}
    for p in pos:
        letters[seq[p - 1]] = letters.get(seq[p - 1], 0) + 1
    runs = [len(m.group()) for m in re.finditer(r"X+", seq)]
    n_x = letters.get("X", 0)
    return {"n_nonstandard": len(pos), "nonstandard_letters": ";".join(f"{k}:{v}" for k, v in sorted(letters.items())),
            "n_x": n_x, "max_x_run": max(runs, default=0), "x_fraction": round(n_x / len(seq), 4) if seq else 0.0,
            "nonstandard_positions": ranges(pos), "nonstandard_in_nterm_region": sum(p <= region_end for p in pos)}


def best_search_hsps(long_path: Path, accs: set[str]) -> pd.DataFrame:
    """Best included HSP per hit in the PSI-BLAST long table (as in step 03b: lowest E, then highest bit score; ties:
    subset, iteration). Columns: protein_acc, hsp_subset, hsp_iteration, hsp_evalue, hsp_qstart/qend/sstart/send."""
    cols = ["subset", "iteration", "sacc", "evalue", "bitscore", "qstart", "qend", "sstart", "send", "included"]
    L = pd.read_csv(long_path, sep="\t", dtype=str, keep_default_na=False, usecols=cols)
    L = L[(L["included"] == "True") & L["sacc"].isin(accs)].copy()
    for c in ("evalue", "bitscore"):
        L[c] = L[c].astype(float)
    for c in ("iteration", "qstart", "qend", "sstart", "send"):
        L[c] = L[c].astype(int)
    L = L.sort_values(["sacc", "evalue", "bitscore", "subset", "iteration"], ascending=[True, True, False, True, True])
    b = L.drop_duplicates("sacc", keep="first")
    return pd.DataFrame({"protein_acc": b["sacc"].values, "hsp_subset": b["subset"].values,
                         "hsp_iteration": b["iteration"].values, "hsp_evalue": b["evalue"].values,
                         "hsp_qstart": b["qstart"].values, "hsp_qend": b["qend"].values,
                         "hsp_sstart": b["sstart"].values, "hsp_send": b["send"].values})


def region_end(length: int, hsp: dict | None, nterm: int, qlen: int | None = None) -> tuple[int, str]:
    """R = min(length, max(NTERM, send + max(0, QLEN - qend), region start + NTERM - 1)), region start = sstart -
    (qstart - 1): the end of the search query's alignment, extrapolated to the end of the query (QLEN = query_len, the
    master length; default NTERM), and at least NTERM residues from the (extrapolated) start of the region (as step 24
    did with the step-17 helix copy)."""
    if not hsp:
        return min(nterm, length), f"first {nterm} aa (no included search HSP)"
    end = int(hsp["hsp_send"]) + max(0, (qlen or nterm) - int(hsp["hsp_qend"]))
    start = int(hsp["hsp_sstart"]) - (int(hsp["hsp_qstart"]) - 1)
    return (min(length, max(nterm, end, start + nterm - 1)),
            f"first {nterm} aa and the search's signal-peptide + helix region (best included HSP)")


# --------------------------------------------------------------------------- #
# Missing N-terminus of non-Met hits (blastp against M-starting relatives of the same class)
# --------------------------------------------------------------------------- #
def _rel_to(p: Path, base: Path) -> str:
    """BLAST+ 2.17 on Windows refuses absolute DB paths: tools run in the DB folder with relative paths."""
    return os.path.relpath(Path(p).resolve(), base.resolve())


def _write_fasta(path: Path, items) -> None:
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        for k, s in items:
            fh.write(f">{k}\n{s}\n")


def nterm_estimates(nonmet: pd.DataFrame, pool: pd.DataFrame, work: Path, par: dict, threads: int, step: str,
                    log) -> pd.DataFrame:
    """nonmet / pool: columns protein_acc, seq, best_ref_class. One row per non-Met hit with an HSP."""
    bdir = work / "blastdb"
    bdir.mkdir(parents=True, exist_ok=True)
    rows = []
    for cls, grp in nonmet.groupby("best_ref_class"):
        sub = pool[pool["best_ref_class"] == cls]
        if sub.empty:
            continue
        tag = re.sub(r"\W+", "_", cls) or "noclass"
        sfa, qfa, out = work / f"rel_{tag}.fasta", work / f"q_{tag}.fasta", work / f"blastp_{tag}.tsv"
        _write_fasta(sfa, zip(sub["protein_acc"], sub["seq"]))
        _write_fasta(qfa, ((a, s[:int(par["query_aa"])]) for a, s in zip(grp["protein_acc"], grp["seq"])))
        for old in bdir.glob(f"{tag}.*"):
            old.unlink()
        lc.run_tool("makeblastdb", ["-in", _rel_to(sfa, bdir), "-dbtype", "prot", "-out", tag, "-title", tag],
                    step=step, cwd=bdir, logger=log)
        out.unlink(missing_ok=True)
        lc.run_tool("blastp", ["-query", _rel_to(qfa, bdir), "-db", tag, "-evalue", par["evalue"], "-seg", "no",
                               "-comp_based_stats", 1, "-max_target_seqs", 200, "-num_threads", threads,
                               "-outfmt", f"6 {BLAST_FIELDS}", "-out", _rel_to(out, bdir)], step=step, cwd=bdir,
                    logger=log)
        if out.exists() and out.stat().st_size:
            df = pd.read_csv(out, sep="\t", header=None, names=BLAST_FIELDS.split(), dtype={"qseqid": str, "sseqid": str})
            df = df[df["sstart"] <= int(par["relative_max_sstart"])].copy()
            df["offset"] = df["sstart"] - df["qstart"]
            for q, g in df.groupby("qseqid", sort=False):
                g = g.sort_values(["bitscore", "sseqid"], ascending=[False, True])
                top = g.head(int(par["top_n"]))
                b = g.iloc[0]
                rows.append({"protein_acc": q, "nterm_offset_best": int(b.offset),
                             "nterm_offset_top_median": float(np.median(top["offset"])),
                             "nterm_offset_top_min": int(top["offset"].min()),
                             "nterm_offset_top_max": int(top["offset"].max()), "nterm_n_top_hits": len(top),
                             "nterm_relative": b.sseqid, "nterm_relative_len": int(b.slen),
                             "nterm_relative_pident": float(b.pident), "nterm_relative_evalue": float(b.evalue),
                             "nterm_query_range": f"{b.qstart}-{b.qend}", "nterm_relative_range": f"{b.sstart}-{b.send}",
                             "nterm_relative_start": int(b.sstart), "nterm_aligned_start_pos": int(b.qstart - b.sstart + 1)})
        for f in (sfa, qfa, out):
            f.unlink(missing_ok=True)
        for old in bdir.glob(f"{tag}.*"):
            old.unlink()
    cols = ["protein_acc", "nterm_offset_best", "nterm_offset_top_median", "nterm_offset_top_min", "nterm_offset_top_max",
            "nterm_n_top_hits", "nterm_relative", "nterm_relative_len", "nterm_relative_pident", "nterm_relative_evalue",
            "nterm_query_range", "nterm_relative_range", "nterm_relative_start", "nterm_aligned_start_pos"]
    return pd.DataFrame(rows, columns=cols)


# --------------------------------------------------------------------------- #
# The rule
# --------------------------------------------------------------------------- #
def _num(v):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return None
    s = str(v).strip()
    if s == "" or s.lower() in ("nan", "none"):
        return None
    return float(s)


def edge_groups(rules: dict) -> list[str]:
    return [g.format(t=rules["nterm_missing_exclude"]) for g in EDGE_GROUPS]


def evaluate(r, rules: dict) -> dict:
    """QC call of one hit (row of the QC table: dict or Series, values may be strings). Returns qc_call, qc_rules_failed
    (codes, ';'), qc_edge_group (N-terminus group), qc_note (plain-language reasons and notes)."""
    failed, notes = [], []
    groups = edge_groups(rules)
    n_reg = _num(r["nonstandard_in_nterm_region"]) or 0
    run = _num(r["max_x_run"]) or 0
    frac = _num(r["x_fraction"]) or 0.0
    n_ns = _num(r["n_nonstandard"]) or 0
    reg_end = int(_num(r["nterm_region_end"]) or 0)
    if n_reg > float(rules["max_nonstandard_in_nterm_region"]):
        failed.append("nonstandard_in_nterm_region")
        notes.append(f"{int(n_reg)} non-standard letter(s) in the signal-peptide + helix region (1-{reg_end})")
    if run >= float(rules["x_run_exclude"]):
        failed.append("x_run")
        notes.append(f"X run of {int(run)}")
    if frac >= float(rules["x_fraction_exclude"]):
        failed.append("x_fraction")
        notes.append(f"{frac:.1%} X")
    if n_ns and not failed:
        notes.append(f"{int(n_ns)} non-standard letter(s) after residue {reg_end}, longest X run {int(run)} (kept)")
    first = str(r["first_residue"])
    t = int(rules["nterm_missing_exclude"])
    if first == "M":
        group = groups[0]
    else:
        off = _num(r["nterm_offset_best"])
        if off is None:
            group = groups[5]
            if rules["nterm_no_estimate"] == "exclude":
                failed.append("nterm_no_estimate")
                notes.append(f"first residue {first}; no M-starting relative, so the N-terminus cannot be shown intact")
            else:
                notes.append(f"first residue {first}; no M-starting relative (kept: nterm_no_estimate = keep)")
        elif off >= 0:
            if off >= t:
                group = groups[2]
                failed.append("nterm_missing")
                notes.append(f"first residue {first}; about {int(off)} aa missing at the N-terminus (>= {t})")
            else:
                group = groups[1]
                notes.append(f"first residue {first}; about {int(off)} aa missing (< {t}, kept)")
        else:
            rs = _num(r["nterm_relative_start"])
            res = str(r.get("nterm_residue_at_aligned_start", "") or "")
            if rs is not None and rs <= float(rules["upstream_max_relative_start"]):
                group = groups[3]
                notes.append(f"first residue {first}; extends {int(-off)} aa upstream of its relative's start Met, "
                             f"which is aligned (relative from residue {int(rs)}); residue {res or '?'} at the aligned "
                             "start (kept)")
            else:
                group = groups[4]
                failed.append("nterm_upstream_unaligned")
                notes.append(f"first residue {first}; extends {int(-off)} aa upstream of its relative, whose alignment "
                             f"starts at its residue {int(rs) if rs is not None else '?'} (start of the signal peptide "
                             "not aligned)")
    ref = str(r.get("reference_structure", "") or "")
    if failed and ref and rules["exempt_reference_structures"]:
        return {"qc_call": CALL_PASS, "qc_rules_failed": ";".join(failed), "qc_edge_group": group,
                "qc_note": f"published reference structure {ref}: exempt (kept) although: " + "; ".join(notes)}
    return {"qc_call": CALL_EXCLUDE if failed else CALL_PASS, "qc_rules_failed": ";".join(failed),
            "qc_edge_group": group, "qc_note": "; ".join(notes)}


def rule_text(rules: dict) -> str:
    return ("exclude if a non-standard letter (X etc.) lies in the signal-peptide + helix region (more than "
            f"{rules['max_nonstandard_in_nterm_region']}), OR the longest X run is >= {rules['x_run_exclude']}, OR X is "
            f">= {float(rules['x_fraction_exclude']):.0%} of the sequence, OR the protein does not start with Met and "
            f"(the N-terminus is truncated by >= {rules['nterm_missing_exclude']} aa relative to its closest M-starting "
            "relative of the same class, OR no relative gives an estimate"
            + (" [excluded]" if rules["nterm_no_estimate"] == "exclude" else " [kept]")
            + ", OR it extends upstream of its relative's start but the relative's alignment starts after its residue "
            f"{rules['upstream_max_relative_start']})"
            + ("; hits identical to a published reference structure are exempt" if rules["exempt_reference_structures"]
               else ""))


# --------------------------------------------------------------------------- #
# Reading the table back (step 07, lib.common.all_trees_excluded, step 24): guarded
# --------------------------------------------------------------------------- #
def _norm(p) -> str:
    return str(p).replace("\\", "/")


def _abs(p) -> Path:
    p = Path(p)
    return p if p.is_absolute() else lc.ROOT / p


def find_manifest(table: Path) -> tuple[Path | None, dict]:
    """The newest step-04a manifest (results/manifests/04a_sequence_qc*.json) that lists ``table`` as an output."""
    key = _norm(Path(table).resolve().relative_to(lc.ROOT)) if lc.ROOT in Path(table).resolve().parents else _norm(table)
    found = []
    for m in Path(lc.MANIFESTS).glob(f"{QC_STEP}*.json"):
        rec = json.loads(m.read_text(encoding="utf-8"))
        if any(_norm(o["path"]) == key for o in rec.get("outputs", [])):
            found.append((m.stat().st_mtime, m, rec))
    if not found:
        return None, {}
    _, m, rec = max(found, key=lambda x: x[0])
    return m, rec


def table_path(st: dict, override=None) -> Path:
    return _abs(override) if override else _abs(st["qc_file"])


def load_checked(st: dict, accs: set[str] | None = None, hits_path=None, fasta_path=None, table=None,
                 log=None) -> tuple[pd.DataFrame, dict]:
    """Read the QC table of stage ``st`` and refuse it (SystemExit) unless
      * a step-04a manifest lists it and its sha256 is the one recorded there (not edited since);
      * the hits table and the sequences it was computed from are unchanged: sha256 of ``hits_path`` / ``fasta_path``
        (default: the files recorded in the manifest) equals the recorded sha256;
      * it was computed with the stage's current qc_rules;
      * it has exactly one row per hit of ``accs`` (if given);
      * re-evaluating the rule on its metrics gives its qc_call for every row.
    Returns (table with the re-evaluated columns, provenance info)."""
    path = table_path(st, table)
    if not path.exists():
        raise SystemExit(f"funnel stage {st['name']}: QC table {path} not found: run scripts/04a_sequence_qc.py")
    man_path, man = find_manifest(path)
    if man_path is None:
        raise SystemExit(f"funnel stage {st['name']}: no {QC_STEP} manifest lists {path}: run scripts/04a_sequence_qc.py")
    prm = man["params"]
    out_sha = {_norm(o["path"]): o.get("sha256") for o in man["outputs"]}
    t_sha = lc.sha256_file(path)
    if t_sha not in out_sha.values():
        raise SystemExit(f"funnel stage {st['name']}: {path} differs from the table recorded in {man_path.name} "
                         "(edited after step 04a?): re-run scripts/04a_sequence_qc.py")
    problems = []
    for kind, given in (("hits", hits_path), ("fasta", fasta_path), ("references", None)):
        p = _abs(given) if given else _abs(prm[kind])
        if not p.exists():
            problems.append(f"{kind} file {p} not found")
            continue
        sha = lc.sha256_file(p)
        if sha != prm[f"{kind}_sha256"]:
            problems.append(f"{kind}: {_norm(p)} sha256 {sha[:12]} != {prm[f'{kind}_sha256'][:12]} recorded for "
                            f"{prm[kind]} in {man_path.name}")
    rules = rules_of(st)
    if json.loads(json.dumps(prm.get("qc_rules"))) != json.loads(json.dumps(rules)):
        problems.append(f"qc_rules of stage {st['name']} in config {rules} != rules used by step 04a {prm.get('qc_rules')}")
    if problems:
        raise SystemExit(f"funnel stage {st['name']}: the sequence-QC table {path} does not match the current inputs "
                         "(re-run scripts/04a_sequence_qc.py on the current hits table):\n  " + "\n  ".join(problems))
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if df["protein_acc"].duplicated().any():
        raise SystemExit(f"{path}: duplicated protein_acc")
    if accs is not None:
        tab = set(df["protein_acc"])
        if tab != set(accs):
            raise SystemExit(f"funnel stage {st['name']}: {path} has {len(tab)} hits, the hits table {len(accs)}; "
                             f"{len(set(accs) - tab)} hits without a QC row (e.g. {sorted(set(accs) - tab)[:5]}), "
                             f"{len(tab - set(accs))} extra rows: re-run scripts/04a_sequence_qc.py")
    ev = pd.DataFrame([evaluate(r, rules) for r in df.to_dict("records")], index=df.index)
    bad = df.index[ev["qc_call"] != df["qc_call"]]
    if len(bad):
        raise SystemExit(f"funnel stage {st['name']}: re-evaluating the rule changes the call of {len(bad)} hits "
                         f"(e.g. {df.loc[bad[:5], 'protein_acc'].tolist()}): re-run scripts/04a_sequence_qc.py")
    for c in ev.columns:
        df[c] = ev[c]
    info = {"qc_table": _norm(path.relative_to(lc.ROOT)) if lc.ROOT in path.resolve().parents else _norm(path),
            "qc_table_sha256": t_sha, "qc_manifest": man_path.name, "qc_manifest_run_utc": man.get("run_utc"),
            "hits": prm["hits"], "hits_sha256": prm["hits_sha256"], "fasta": prm["fasta"],
            "fasta_sha256": prm["fasta_sha256"], "qc_rules": rules, "n_rows": len(df),
            "n_exclude": int((df["qc_call"] == CALL_EXCLUDE).sum())}
    if log:
        log.info("sequence QC table %s (%s, run %s): %d hits, %d excluded by the rule", info["qc_table"], man_path.name,
                 info["qc_manifest_run_utc"], len(df), info["n_exclude"])
    return df, info


def stage_values(rows, st: dict, table=None) -> dict[str, str]:
    """protein_acc -> qc_call for the hits ``rows`` (DataFrame or list of dicts with protein_acc); guarded."""
    accs = [r["protein_acc"] for r in (rows.to_dict("records") if hasattr(rows, "to_dict") else rows)]
    df, _ = load_checked(st, set(accs), table=table)
    return dict(zip(df["protein_acc"], df["qc_call"]))


def rule_counts(df: pd.DataFrame, rules: dict) -> dict:
    """Counts of the excluded hits per rule (overlapping) and per first-failing rule; exempt reference structures; per
    N-terminal edge group (all hits / excluded)."""
    failed = df["qc_rules_failed"].fillna("")
    exc = df["qc_call"] == CALL_EXCLUDE
    fx = failed[exc].str.split(";")
    exempt = df[(failed != "") & ~exc]
    out = {"n_hits": len(df), "n_exclude": int(exc.sum()), "n_pass": int((~exc).sum()),
           "by_rule_overlapping": {c: int(fx.map(lambda x, c=c: c in x).sum()) for c in RULE_CODES},
           "by_first_rule": {c: int(fx.map(lambda x, c=c: x[0] == c).sum()) for c in RULE_CODES},
           "exempt_reference_structures": dict(zip(exempt["protein_acc"], exempt["qc_rules_failed"])),
           "edge_groups": {}}
    for g in edge_groups(rules):
        sel = df["qc_edge_group"] == g
        out["edge_groups"][g] = {"n": int(sel.sum()), "n_exclude": int((sel & exc).sum()),
                                 "n_exclude_by_x_rules_only": int((sel & exc & ~failed.str.contains("nterm_")).sum())}
    return out
