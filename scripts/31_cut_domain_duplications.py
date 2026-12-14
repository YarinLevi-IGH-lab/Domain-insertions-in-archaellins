"""Step 31: cut-domain models in which the inserted domain is present twice (the lab's list), one row per member of the
structural cluster list, with the model's length against its cluster and an internal-repeat self-alignment.

USER 2026-12-08: "there are several model that have the same cut domain duplicated". The lab's list (config
inputs.structure_cluster_duplications, input/duplication_models.csv; read only) has columns Session_File (the lab's
ChimeraX session, gN.cxs or g_singels.cxs) and Model_Name (a member ID of the cluster list, or "missing structure").
THE LAB'S LIST IS THE SOURCE: this step does not add or remove any model; it maps the list onto the 430 members, records
the evidence that can be measured from the models, and raises pre-specified pointers for the lab to look at.
Steps 18-21, 26 and 27 are NOT changed for the duplication (pending the user's decision, 2026-12-08); the manifest
reports how many listed models each of their analysed clusters holds, so the user can judge the effect.

Table results/tables/cut_domain_duplicated_models.csv (columns in docs/RESULT_TABLES.md): ONE ROW PER MEMBER of the lab
list (config inputs.structure_clusters; lab list order), so that step 14c can join it on member_id or tree_leaf_id:
  * member_id (the list's spelling), tree_leaf_id (step 09's member table, column leaf_<tree>), the member's cluster in
    every clustering (lib.cluster_list.load_clustering: cluster_lab, cluster_first_foldseek, cluster_first_seq; empty
    if the member is not in that file);
  * duplicated_lab yes/no (the lab's list) and session_file (empty if not listed);
  * domain_residues: residues of the cut-domain model (CA atoms of model 1, read as step 15 reads the models;
    lib.cluster_list.match_cut_domain_files);
  * length against the cluster: the median domain_residues of the OTHER members of the member's comparison group that
    are NOT in the lab's list. Group = the member's first_foldseek cluster (the clustering of the lab's sessions); if it
    has fewer than MIN_REFERENCE such members (or the member is not in first_foldseek), the lab cluster; if that also has
    fewer, none (columns empty). length_ratio = domain_residues / that median. The member itself is never part of its
    own reference, so a not-listed model is compared with its not-listed cluster mates only.
  * internal repeat (self-alignment of the model's sequence): the sequence is split once into a first part (residues
    1..k-1) and the rest (k..n), for every k with SPLIT_MIN <= (k-1)/n <= SPLIT_MAX; the two parts are aligned locally
    (Biopython PairwiseAligner, BLOSUM62, gap existence 11 / extension 1 as in BLASTP, i.e. a gap of length L costs
    11 + L); the split with the highest score is kept (ties: the first). Reported: score, aligned residue pairs,
    identity (identical / aligned pairs), coverage (aligned pairs / length of the shorter part), split k and the aligned
    ranges in model residue numbers (1..n). A pointer only: on 2026-12-08 the listed models score higher on median, but
    the two groups overlap (manifest).
  * check_flag (pre-specified 2026-12-08, before the table was made; pointers for the lab, the list is NOT changed):
        listed_ratio_lt_1.5       listed in the lab's list, but length_ratio < RATIO_LISTED_BELOW (1.5)
        not_listed_ratio_ge_1.7   not listed, but length_ratio >= RATIO_NOT_LISTED_AT_LEAST (1.7)
    A duplicated domain should make the model about twice as long as its single-domain cluster mates (on 2026-12-08
    the listed models' CA residues: median 233, min 146; the others: median 114). Members without a comparison group
    get no flag (counted in the manifest).

Checks (the step stops on failure): every model of the lab's list is a member of the cluster list, listed once;
every listed model's session gN.cxs = its first_foldseek cluster N, and g_singels.cxs = a first_foldseek singleton
(2026-12-08: true for all 84 gN models and 3 of the 4 g_singels models; the exception, UPI00404F5818 in first_foldseek
cluster 9, is named in KNOWN_SESSION_EXCEPTIONS and reported; any other mismatch stops the step);
the "missing structure" rows are recorded per session (they name no model and cannot be mapped); every member has one
model file with residues; step 09's member table = the list, one distinct leaf per member; the table has one row per
member and reads back unchanged.

Input:  config inputs.structure_clusters, .structure_clusterings_alternative (lib.cluster_list.load_clustering),
        .structure_cluster_duplications, .cut_domains_dir (the 430 models; their combined sha256 in the manifest);
        results/tables/structural_cluster_members_on_trees.csv (step 09); results/tables/cut_domain_origin_verdicts.csv
        (step 27; analysis set and verdict of each lab cluster, reported only).
Output: results/tables/cut_domain_duplicated_models.csv; results/manifests/31_cut_domain_duplications.json; logs/.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import io
import logging
import math
import re
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices

sys.path.insert(0, str(Path(__file__).parent))
from lib.cluster_list import clustering_labels, load_clustering, match_cut_domain_files  # noqa: E402
from lib.common import (CONFIG_PATH, RESULTS, ROOT, get_logger, load_config, read_csv_table, sha256_file,  # noqa: E402
                        write_csv, write_step_manifest)
from lib.tree_helpers import rel  # noqa: E402

STEP = "31_cut_domain_duplications"
log = get_logger(STEP)

TABLES = RESULTS / "tables"
OUT = TABLES / "cut_domain_duplicated_models.csv"
MEMBER_TABLE = TABLES / "structural_cluster_members_on_trees.csv"       # step 09
VERDICTS = TABLES / "cut_domain_origin_verdicts.csv"                    # step 27 (reported only; retired 2026-12-10,
                                                                         # read only if present)

SESSION_CLUSTERING = "first_foldseek"     # the lab's sessions gN = first_foldseek cluster N (checked)
MISSING = "missing structure"             # Model_Name of a session row without a model
SESSION_RE = re.compile(r"^g(\d+)\.cxs$", re.I)
SESSION_SINGLES = "g_singels.cxs"         # the lab's spelling: the first_foldseek singletons
# 2026-12-08 (first run): the session check holds for every gN.cxs model and for 3 of the 4 g_singels.cxs models; this
# one is not a first_foldseek singleton. Recorded (manifest stats.session_exceptions) for the lab to check; the step
# stops on any other mismatch, or if this one disappears (then remove it here).
KNOWN_SESSION_EXCEPTIONS = {
    "UPI00404F5818": {"session": "g_singels.cxs", "first_foldseek_cluster": 9,
                      "note": "listed in g_singels.cxs, but in first_foldseek cluster 9 (12 members; session g9.cxs "
                              "lists 3 other models of that cluster); a singleton of the lab list (cluster 94)"}}
RATIO_LISTED_BELOW = 1.5                  # pre-specified 2026-12-08 (pointer only)
RATIO_NOT_LISTED_AT_LEAST = 1.7           # pre-specified 2026-12-08 (pointer only)
MIN_REFERENCE = 2                         # not-listed members needed in a comparison group
SPLIT_MIN, SPLIT_MAX = 0.30, 0.70         # self-alignment split range (share of the model's residues before the split)
GAP_EXISTENCE, GAP_EXTENSION = 11, 1      # BLASTP defaults: a gap of length L costs 11 + L
FLAG_LISTED, FLAG_NOT_LISTED = "listed_ratio_lt_1.5", "not_listed_ratio_ge_1.7"
COLUMNS = ["member_id", "tree_leaf_id", "cluster_lab", "cluster_first_foldseek", "cluster_first_seq", "duplicated_lab",
           "session_file", "model_file", "domain_residues", "comparison_clustering", "comparison_cluster",
           "comparison_n_not_listed", "comparison_median_residues", "length_ratio", "selfrep_split", "selfrep_score",
           "selfrep_aligned_pairs", "selfrep_identity", "selfrep_coverage", "selfrep_ranges", "check_flag"]


def _load_step(step: str):
    """Another step's script as a module (functions reused); its logger is silenced (no log file of that step)."""
    logging.getLogger(step).addHandler(logging.NullHandler())
    spec = importlib.util.spec_from_file_location(f"step_{step}", Path(__file__).parent / f"{step}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.log = log
    return mod


s15 = _load_step("15_cut_domains_id_map")       # read_pdb: CA residues of each model (as step 15 reads the models)


def read_duplication_list(path: Path, lab) -> tuple[dict, dict]:
    """{member.lower(): session} from the lab's list; facts incl. the "missing structure" rows per session. Stops if a
    model is not a member or is listed twice."""
    rows = list(csv.DictReader(io.StringIO(path.read_bytes().decode("utf-8-sig"), newline="")))
    cols = [c.strip() for c in (rows[0].keys() if rows else [])]
    if cols[:2] != ["Session_File", "Model_Name"]:
        raise SystemExit(f"{path.name}: columns Session_File, Model_Name expected (found {cols})")
    listed, problems, missing, sessions = {}, [], Counter(), Counter()
    for i, r in enumerate(rows, start=2):
        s, m = (r["Session_File"] or "").strip(), (r["Model_Name"] or "").strip()
        if not s and not m:
            continue
        if not s or not m:
            problems.append(f"row {i}: Session_File={s!r} Model_Name={m!r} (one of the two is empty)")
            continue
        sessions[s] += 1
        if m.lower() == MISSING:
            missing[s] += 1
            continue
        if lab.canonical(m) is None:
            problems.append(f"row {i}: {m} ({s}) is not a member of the cluster list")
        elif m.lower() in listed:
            problems.append(f"row {i}: {m} listed twice ({listed[m.lower()]} and {s})")
        else:
            listed[m.lower()] = s
    if problems:
        raise SystemExit(f"{path.name} check failed:\n  " + "\n  ".join(problems))
    return listed, {"file": rel(path), "sha256": sha256_file(path), "n_rows": sum(sessions.values()),
                    "n_models": len(listed), "n_missing_structure_rows": sum(missing.values()),
                    "missing_structure_rows_per_session": dict(sorted(missing.items())),
                    "rows_per_session": dict(sorted(sessions.items(), key=lambda kv: _session_key(kv[0])))}


def _session_key(s: str) -> tuple:
    m = SESSION_RE.match(s)
    return (0, int(m.group(1))) if m else (1, s)


def check_sessions(listed: dict, ff, lab, dfacts: dict) -> tuple[dict, list]:
    """Every listed model's session gN.cxs = its first_foldseek cluster N; g_singels.cxs = a first_foldseek singleton.
    Deviations named in KNOWN_SESSION_EXCEPTIONS are recorded (and must still occur); any other stops the step.
    Returns per-session facts (cluster, size, models listed, missing-structure rows) and the recorded exceptions."""
    bad, per, seen_known = [], {}, []
    for s in dfacts["rows_per_session"]:
        models = [m for m, ss in listed.items() if ss == s]
        mm = SESSION_RE.match(s)
        if mm:
            n = int(mm.group(1))
            for m in models:
                if ff.cluster(m) != n:
                    bad.append(f"{lab.canonical(m)} in {s} but {SESSION_CLUSTERING} cluster {ff.cluster(m)}")
            per[s] = {"first_foldseek_cluster": n, "cluster_n_members": ff.counts.get(n), "n_models_listed": len(models),
                      "n_missing_structure_rows": dfacts["missing_structure_rows_per_session"].get(s, 0)}
        elif s.lower() == SESSION_SINGLES:
            for m in models:
                c = ff.cluster(m)
                if c is None or ff.counts[c] != 1:
                    known = KNOWN_SESSION_EXCEPTIONS.get(lab.canonical(m))
                    if known and known["session"] == s and known["first_foldseek_cluster"] == c:
                        seen_known.append({"member_id": lab.canonical(m), "session": s, "first_foldseek_cluster": c,
                                           "first_foldseek_cluster_n_members": ff.counts.get(c),
                                           "lab_cluster": lab.cluster(m), "lab_cluster_n_members":
                                               lab.counts.get(lab.cluster(m)), "note": known["note"]})
                        continue
                    bad.append(f"{lab.canonical(m)} in {s} but {SESSION_CLUSTERING} cluster {c} "
                               f"({ff.counts.get(c)} members)")
            per[s] = {"first_foldseek_cluster": "singletons",
                      "first_foldseek_singletons": sum(1 for c in ff.clusters if c["n_members"] == 1),
                      "n_models_listed": len(models),
                      "first_foldseek_clusters_of_listed": sorted(ff.cluster(m) for m in models),
                      "n_missing_structure_rows": dfacts["missing_structure_rows_per_session"].get(s, 0)}
        else:
            bad.append(f"session {s!r}: not gN.cxs or {SESSION_SINGLES}")
    gone = sorted(set(KNOWN_SESSION_EXCEPTIONS) - {x["member_id"] for x in seen_known})
    if gone:
        bad.append(f"known session exceptions no longer seen (update KNOWN_SESSION_EXCEPTIONS): {gone}")
    if bad:
        raise SystemExit("session / first_foldseek check failed:\n  " + "\n  ".join(bad))
    return per, seen_known


def model_residues(files: dict) -> tuple[dict, dict]:
    """{member.lower(): one-letter sequence of the CA residues of model 1} (step 15's reader); facts."""
    seqs, n_models, chains = {}, Counter(), Counter()
    for m, p in files.items():
        r = s15.read_pdb(p)
        if not r["models"] or not r["models"][0]:
            raise SystemExit(f"{p.name}: no CA residue")
        seqs[m] = "".join(aa for _, _, _, aa in r["models"][0])
        n_models[len(r["models"])] += 1
        chains["".join(sorted({c for c, _, _, _ in r["models"][0]}))] += 1
    return seqs, {"files_by_number_of_models": dict(n_models), "files_by_chains_of_model_1": dict(chains)}


def aligner() -> Align.PairwiseAligner:
    al = Align.PairwiseAligner()
    al.mode = "local"
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -(GAP_EXISTENCE + GAP_EXTENSION)   # Biopython: a gap of length L = open + (L - 1) * extend
    al.extend_gap_score = -GAP_EXTENSION
    return al


def self_repeat(seq: str, al: Align.PairwiseAligner) -> dict:
    """Best split of the sequence into two parts by local alignment score of part 1 vs part 2 (module text)."""
    n = len(seq)
    ks = [k for k in range(1, n) if SPLIT_MIN <= k / n <= SPLIT_MAX]     # part 1 = seq[:k] (residues 1..k)
    best_k, best = None, -math.inf
    for k in ks:
        sc = al.score(seq[:k], seq[k:])
        if sc > best:
            best_k, best = k, sc
    if best_k is None or best <= 0:
        return {"split": "", "score": 0.0, "pairs": 0, "identity": "", "coverage": 0.0, "ranges": ""}
    a = al.align(seq[:best_k], seq[best_k:])[0]
    pairs = ident = 0
    p1, p2 = [], []
    for (s1, e1), (s2, e2) in zip(*a.aligned):
        for i, j in zip(range(s1, e1), range(s2, e2)):
            pairs += 1
            ident += seq[i] == seq[best_k + j]
            p1.append(i + 1)
            p2.append(best_k + j + 1)
    if abs(float(a.score) - float(best)) > 1e-9:
        raise SystemExit("self-alignment: alignment score != aligner score")
    return {"split": best_k + 1, "score": float(best), "pairs": pairs,
            "identity": round(ident / pairs, 4) if pairs else "",
            "coverage": round(pairs / min(best_k, n - best_k), 4),
            "ranges": f"{min(p1)}-{max(p1)}|{min(p2)}-{max(p2)}" if pairs else ""}


def comparison(m: str, listed: dict, ff, lab) -> tuple[str, int | str, list[str]]:
    """(clustering, cluster, reference members): the not-listed OTHER members of m's first_foldseek cluster, else of
    its lab cluster, else none (fewer than MIN_REFERENCE)."""
    for name, cl in ((SESSION_CLUSTERING, ff), ("lab", lab)):
        c = cl.cluster(m)
        if c is None:
            continue
        mem = next(x["members"] for x in cl.clusters if x["cluster"] == c)
        ref = [x for x in mem if x.lower() != m.lower() and x.lower() not in listed]
        if len(ref) >= MIN_REFERENCE:
            return name, c, ref
    return "none", "", []


def q(v: list) -> dict:
    v = [float(x) for x in v]
    if not v:
        return {"n": 0}
    return {"n": len(v), "min": min(v), "q25": float(np.percentile(v, 25)), "median": float(np.median(v)),
            "q75": float(np.percentile(v, 75)), "max": max(v)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.parse_args()
    t0 = time.time()
    cfg = load_config()
    tree = cfg["motility_annotation"]["tree"]
    keys = list(clustering_labels(cfg))
    cls = {k: load_clustering(k, cfg) for k in keys}
    lab, ff = cls["lab"], cls[SESSION_CLUSTERING]
    if [f"cluster_{k}" for k in keys] != ["cluster_lab", "cluster_first_foldseek", "cluster_first_seq"]:
        raise SystemExit(f"clusterings {keys}: the table's columns name lab, first_foldseek and first_seq")
    dup_path = ROOT / cfg["inputs"]["structure_cluster_duplications"]
    listed, dfacts = read_duplication_list(dup_path, lab)
    sessions, session_exceptions = check_sessions(listed, ff, lab, dfacts)
    log.info("lab's list: %d rows, %d models (all members), %d 'missing structure' rows %s; sessions = first_foldseek "
             "clusters: ok, known exceptions %s", dfacts["n_rows"], dfacts["n_models"],
             dfacts["n_missing_structure_rows"], dfacts["missing_structure_rows_per_session"],
             [x["member_id"] for x in session_exceptions])

    mt = read_csv_table(MEMBER_TABLE)
    if sorted(mt["member"]) != sorted(lab.members):
        raise SystemExit(f"{MEMBER_TABLE.name}: members differ from the cluster list: re-run step 09")
    leaf = dict(zip(mt["member"].str.lower(), mt[f"leaf_{tree}"]))
    if any(not v for v in leaf.values()) or len(set(leaf.values())) != len(leaf):
        raise SystemExit("step 09: a member without a leaf, or two members on one leaf")

    files, ffacts = match_cut_domain_files(lab, cfg=cfg)
    seqs, mfacts = model_residues(files)
    nres = {m: len(s) for m, s in seqs.items()}
    combined = hashlib.sha256("".join(f"{files[m.lower()].name}\t{sha256_file(files[m.lower()])}\n"
                                      for m in sorted(lab.members, key=str.lower)).encode()).hexdigest()
    al = aligner()
    rows = []
    for m in lab.members:
        k = m.lower()
        grp, gc, ref = comparison(m, listed, ff, lab)
        med = float(np.median([nres[x.lower()] for x in ref])) if ref else None
        ratio = nres[k] / med if med else None
        sr = self_repeat(seqs[k], al)
        is_listed = k in listed
        flag = ""
        if ratio is not None and is_listed and ratio < RATIO_LISTED_BELOW:
            flag = FLAG_LISTED
        elif ratio is not None and not is_listed and ratio >= RATIO_NOT_LISTED_AT_LEAST:
            flag = FLAG_NOT_LISTED
        rows.append({"member_id": m, "tree_leaf_id": leaf[k],
                     **{f"cluster_{key}": (cls[key].cluster(m) if cls[key].cluster(m) is not None else "")
                        for key in keys},
                     "duplicated_lab": "yes" if is_listed else "no", "session_file": listed.get(k, ""),
                     "model_file": files[k].name, "domain_residues": nres[k], "comparison_clustering": grp,
                     "comparison_cluster": gc, "comparison_n_not_listed": len(ref),
                     "comparison_median_residues": med if med is not None else "",
                     "length_ratio": round(ratio, 3) if ratio is not None else "",
                     "selfrep_split": sr["split"], "selfrep_score": sr["score"], "selfrep_aligned_pairs": sr["pairs"],
                     "selfrep_identity": sr["identity"], "selfrep_coverage": sr["coverage"],
                     "selfrep_ranges": sr["ranges"], "check_flag": flag})
    out = pd.DataFrame(rows, columns=COLUMNS)
    if len(out) != len(lab.members) or out["member_id"].str.lower().duplicated().any() \
            or int((out.duplicated_lab == "yes").sum()) != len(listed):
        raise SystemExit("table: not one row per member, or listed models lost")
    write_csv(out, OUT)
    back = read_csv_table(OUT)
    if list(back.columns) != COLUMNS or len(back) != len(out) or list(back.member_id) != list(out.member_id) \
            or list(back.duplicated_lab) != list(out.duplicated_lab) \
            or list(back.domain_residues) != [str(x) for x in out.domain_residues]:
        raise SystemExit("read-back of the written table failed")

    # ---------------- report (manifest) ----------------
    yes, no = out[out.duplicated_lab == "yes"], out[out.duplicated_lab == "no"]
    per_clustering = {}
    for key in keys:
        col = f"cluster_{key}"
        per = {}
        for c in cls[key].clusters:
            n_l = int(((out[col] == c["cluster"]) & (out.duplicated_lab == "yes")).sum())
            if n_l:
                per[str(c["cluster"])] = {"n_members": c["n_members"], "n_listed": n_l}
        per_clustering[key] = {"clusters_with_listed_models": per, "n_clusters_with_listed_models": len(per),
                               "n_listed_not_in_clustering": int(((out[col] == "") & (out.duplicated_lab == "yes")).sum()),
                               "n_clusters_all_members_listed": sum(1 for v in per.values()
                                                                   if v["n_listed"] == v["n_members"])}
    # 2026-12-10 cleanup (scripts/cleanup_20261210_superseded.py): step 27 retired, its verdict table removed; it was
    # reported only (manifest), so without it the columns stay empty and the output table is unchanged
    if VERDICTS.exists():
        ver = read_csv_table(VERDICTS)
        vmap = {int(c): (a, v) for c, a, v in zip(ver.structural_cluster, ver.analysis_set, ver.verdict)}
    else:
        vmap = {}
    analysed = {}
    for c, v in per_clustering["lab"]["clusters_with_listed_models"].items():
        a, verdict = vmap.get(int(c), ("", ""))
        analysed[c] = {**v, "step26_analysis_set": a, "step27_verdict": verdict}
    n_in_analysed = sum(v["n_listed"] for v in analysed.values() if v["step26_analysis_set"].startswith("analysed"))
    flags = {}
    for f in (FLAG_LISTED, FLAG_NOT_LISTED):
        sub = out[out.check_flag == f]
        flags[f] = {"n": int(len(sub)), "members": [
            {"member_id": r.member_id, "cluster_lab": r.cluster_lab, "cluster_first_foldseek": r.cluster_first_foldseek,
             "session_file": r.session_file, "domain_residues": int(r.domain_residues),
             "comparison": f"{r.comparison_clustering} {r.comparison_cluster}",
             "comparison_median_residues": r.comparison_median_residues, "length_ratio": r.length_ratio,
             "selfrep_score": r.selfrep_score, "selfrep_coverage": r.selfrep_coverage} for r in sub.itertuples()]}
    num = lambda s: [float(x) for x in s if x != ""]  # noqa: E731
    stats = {
        "n_members": len(out), "duplicated_lab": {"yes": int(len(yes)), "no": int(len(no))},
        "duplication_list": dfacts, "sessions": sessions, "session_exceptions": session_exceptions,
        "per_clustering": per_clustering,
        "lab_clusters_with_listed_models_steps_26_27": analysed,
        "n_listed_in_lab_clusters_analysed_by_steps_26_27": n_in_analysed,
        "n_listed_in_lab_singleton_clusters": sum(v["n_listed"] for v in analysed.values()
                                                  if v["step26_analysis_set"].startswith("singleton")),
        "domain_residues": {"listed": q(yes.domain_residues), "not_listed": q(no.domain_residues)},
        "comparison_groups": {"listed": dict(Counter(yes.comparison_clustering)),
                              "not_listed": dict(Counter(no.comparison_clustering))},
        "length_ratio": {"listed": q(num(yes.length_ratio)), "not_listed": q(num(no.length_ratio))},
        "selfrep_score": {"listed": q(yes.selfrep_score), "not_listed": q(no.selfrep_score)},
        "selfrep_coverage": {"listed": q(yes.selfrep_coverage), "not_listed": q(no.selfrep_coverage)},
        "selfrep_identity": {"listed": q(num(yes.selfrep_identity)), "not_listed": q(num(no.selfrep_identity))},
        "check_flags": flags,
        "listed_without_comparison_group": [r.member_id for r in yes.itertuples() if r.comparison_clustering == "none"],
        # descriptive only (no flag; the pre-specified flag needs a comparison group): not-listed models without one
        # that are at least as long as the shortest listed model
        "not_listed_without_comparison_group_as_long_as_shortest_listed": {
            "min_listed_residues": int(yes.domain_residues.min()),
            "members": [{"member_id": r.member_id, "cluster_lab": r.cluster_lab,
                         "cluster_first_foldseek": r.cluster_first_foldseek, "domain_residues": int(r.domain_residues),
                         "selfrep_score": r.selfrep_score, "selfrep_coverage": r.selfrep_coverage}
                        for r in no.sort_values("domain_residues", ascending=False).itertuples()
                        if r.comparison_clustering == "none" and r.domain_residues >= yes.domain_residues.min()]},
        "models": {**mfacts, "n_files": len(files), "combined_sha256": combined,
                   "combined_sha256_rule": "sha256 of the lines '<file name>\\t<sha256>\\n' sorted by member ID"},
        "clusterings": {k: {"label": cls[k].label, "file": rel(cls[k].path), "sha256": cls[k].facts["sha256"],
                            "n_clusters": len(cls[k].clusters), "n_members": len(cls[k].members)} for k in keys},
        "checks": {"every_listed_model_is_a_member_listed_once": True,
                   "session_gN_equals_first_foldseek_cluster_N": True,
                   "g_singels_are_first_foldseek_singletons": "yes, except the named KNOWN_SESSION_EXCEPTIONS "
                                                              "(stats.session_exceptions)",
                   "missing_structure_rows_recorded_not_mapped": dfacts["missing_structure_rows_per_session"],
                   "member_table_equals_list_one_leaf_each": True,
                   "every_member_one_model_file": ffacts["all_members_have_one_file_and_no_other_files"],
                   "one_row_per_member_read_back": True},
        "seconds": round(time.time() - t0, 1)}
    log.info("%d members: listed (duplicated) %d, not %d; residues median listed %.0f / not %.0f",
             len(out), len(yes), len(no), stats["domain_residues"]["listed"]["median"],
             stats["domain_residues"]["not_listed"]["median"])
    log.info("length ratio median listed %.2f / not %.2f; self-alignment score median listed %.0f / not %.0f",
             stats["length_ratio"]["listed"]["median"], stats["length_ratio"]["not_listed"]["median"],
             stats["selfrep_score"]["listed"]["median"], stats["selfrep_score"]["not_listed"]["median"])
    for f, v in flags.items():
        log.info("flag %s: %d %s", f, v["n"], [x["member_id"] for x in v["members"]])
    log.info("listed per lab cluster (analysed by 26/27: %d of %d) %s", n_in_analysed, len(yes),
             {c: f"{v['n_listed']}/{v['n_members']}" for c, v in analysed.items()})
    write_step_manifest(
        STEP, params={
            "tree": tree, "session_clustering": SESSION_CLUSTERING,
            "residues": "CA atoms of model 1 of the cut-domain model (step 15's read_pdb)",
            "comparison_group": f"the not-listed OTHER members of the member's {SESSION_CLUSTERING} cluster; if fewer "
                                f"than {MIN_REFERENCE}, of its lab cluster; else none",
            "length_ratio": "domain_residues / median domain_residues of the comparison group",
            "check_flag": {FLAG_LISTED: f"listed and length_ratio < {RATIO_LISTED_BELOW}",
                           FLAG_NOT_LISTED: f"not listed and length_ratio >= {RATIO_NOT_LISTED_AT_LEAST}",
                           "status": "pre-specified 2026-12-08 before the table was made; pointers for the lab only, "
                                     "the lab's list is the source and is not changed"},
            "self_alignment": {"mode": "local", "matrix": "BLOSUM62", "gap_existence": GAP_EXISTENCE,
                               "gap_extension": GAP_EXTENSION,
                               "biopython_scores": {"open_gap_score": -(GAP_EXISTENCE + GAP_EXTENSION),
                                                    "extend_gap_score": -GAP_EXTENSION},
                               "split_range": [SPLIT_MIN, SPLIT_MAX],
                               "rule": "part 1 = residues 1..k-1, part 2 = k..n for every split with "
                                       f"{SPLIT_MIN} <= (k-1)/n <= {SPLIT_MAX}; best score kept (ties: first)"},
            "steps_not_changed": "steps 18-21, 26, 27 are not changed for the duplication (pending the user's "
                                 "decision, 2026-12-08)"},
        inputs=[CONFIG_PATH, lab.path, cls["first_foldseek"].path, cls["first_seq"].path, dup_path, MEMBER_TABLE]
               + ([VERDICTS] if VERDICTS.exists() else []),     # 2026-12-10: step 27 retired
        outputs=[OUT], stats=stats,
        notes=['USER 2026-12-08: "there are several model that have the same cut domain duplicated". The lab\'s list '
               "is the source; this step maps it onto the 430 members and adds measurable evidence and pointers.",
               "The 'missing structure' rows name no model; they are counted per session and cannot be mapped.",
               "Steps 18-21, 26 and 27 still treat each model as one domain (pending the user's decision); "
               "lab_clusters_with_listed_models_steps_26_27 shows how many listed models each of their clusters has."])
    log.info("wrote %s (%.1f s)", rel(OUT), time.time() - t0)


if __name__ == "__main__":
    main()
