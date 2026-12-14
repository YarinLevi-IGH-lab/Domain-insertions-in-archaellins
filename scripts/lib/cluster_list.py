"""The structural cluster list of the hand-cut extra domains and their models: ONE loader for every step.

USER 2026-12-02: "please remove all analysis based on the cut domains. we now have a new list with clusters:
archellins_280plus_table_filtered.xlsx and filtered list of cut domains in a folder called cut_domains_filtered. I need
you to rerun the scripts with the new cluster list."

The list (config inputs.structure_clusters; lab file, read only) has ONE ROW PER PROTEIN:
    upi         the member ID: a UniParc ID, or an NCBI protein accession without version for the few proteins without
                one (RefSeq WP_..., INSDC e.g. BHU16904)
    Cluster_ID  the member's Foldseek cluster (a whole number)
The other columns of the sheet (length_aa, organism, kingdom, niche, criteria_met, ...; the lab's own annotation) are
not read: every annotation comes from the pipeline. Member IDs are compared case-insensitively (some model files are
named in lower case, 'upi...'); outputs use the spelling of the list.
The models (config inputs.cut_domains_dir; read only) are one .pdb per member, file stem = member ID (case-insensitive).

Until 2026-12-02 the cluster file had ONE ROW PER CLUSTER (Cluster_ID, Representative, Count, Members = comma list;
input/clusters_with_ids_updated.xlsx, 117 clusters, 473 members, read by lib.leaf_annotations.read_struct_clusters,
which is gone). That layout is refused here. The new list names no representative and no count: the number of members
of a cluster is its number of rows, and where a step labels a representative (step 18's table columns) it is the FIRST
MEMBER OF THE CLUSTER IN FILE ORDER - a label only, no analysis depends on it.

Checks (the loader stops on any problem): one sheet (.xlsx) or a UTF-8 .csv; columns upi and Cluster_ID present;
no empty row with only one of the two; upi non-empty, without white space, unique case-insensitively; Cluster_ID a whole
number >= 1; and, if config inputs.structure_clusters_expected is set, its n_members / n_clusters.

    load_cluster_list(path=None, cfg=None) -> ClusterList
        .members        member IDs in file order (as written)
        .cluster_of     {member.lower(): cluster}
        .clusters       [{cluster, members (file order), n_members, representative (first member in file order)}],
                        ascending cluster number
        .counts         {cluster: n_members}
        .facts          file facts for manifests (sha256, columns, sizes, numbered_by_size, member_id_types, ...)
        .cluster(m), .canonical(m)   case-insensitive lookups (None if not a member)
    match_cut_domain_files(cl, folder=None, cfg=None) -> ({member.lower(): Path}, facts)
        every member has exactly one .pdb in the folder and every .pdb is a member (stops otherwise)
    member_id_type(m) -> uniparc_id / ncbi_accession_no_version (RefSeq without '.version') / other (e.g. INSDC BHU16904)

ALTERNATIVE CLUSTERINGS (added 2026-12-08). USER 2026-12-08: "there's are new strucutre domain cluster files: 1 that did
mmseq then foldseq clustring the other is foldseq then mmseq. I want to add these to the interactive tree, with also the
ability to filter clusters by their N (so I can see cluster above 2 proteins for example)". Config
inputs.structure_clusterings_alternative names them by key (first_foldseek = Foldseek first, then MMseqs2,
input/first_foldseek.xlsx; first_seq = MMseqs2 first, then Foldseek, input/first_seq.xlsx; run parameters [TBD]). They
have ONE ROW PER CLUSTER: Cluster_ID, a representative column (config representative_column: Representative /
Foldseek_Rep), Count, Members (comma-separated IDs, mixed case). The old-layout refusal above stays for the MAIN list
(config inputs.structure_clusters, load_cluster_list); only these configured files are read in that layout, by
load_clustering. Their members are a subset of the lab list (389 of 430 in both files on 2026-12-08); the ClusterList
spells every member as the LAB LIST does (the file's own spelling is only counted in facts), so joins with the other
steps' tables (step 09's member table, steps 18-21) are exact. The representative is the file's representative column.

Checks of an alternative file (the loader stops on any problem): the configured sheet exists (.xlsx) or a UTF-8 .csv;
columns Cluster_ID, the representative column, Count, Members present; Cluster_ID a whole number >= 1, unique; Count a
whole number = the number of listed members; no empty member entry, no white space inside an ID; member IDs unique
case-insensitively across the file; the representative is a member of its row; every member is a member of the lab list;
the config's expected n_clusters / n_members; and, if inputs.structure_clusterings_same_members is true, every
alternative file has the same member set. Facts record the lab members not in the clustering (by lab cluster too).

    load_clustering(key='lab', cfg=None) -> ClusterList
        key 'lab' = load_cluster_list() unchanged (+ .key/.label/.method); other keys = the alternative files above
    clustering_labels(cfg=None) -> {key: display label}, 'lab' first, then the alternatives in config order
    ClusterList.key / .label / .method   the clustering's key, display label and method text (config)
"""
from __future__ import annotations

import csv
import io
import re
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from .common import ROOT, load_config, sha256_file

ID_COLUMN, CLUSTER_COLUMN = "upi", "Cluster_ID"
REPRESENTATIVE_RULE = "first member of the cluster in file order (the list names no representative; label only)"
UPI_RE = re.compile(r"^UPI[0-9A-F]{10}$", re.I)
NCBI_NO_VERSION_RE = re.compile(r"^[A-Z]{2}_\d+$", re.I)         # RefSeq protein accession without '.version'
OLD_LAYOUT = ["Cluster_ID", "Representative", "Count", "Members"]


def member_id_type(m: str) -> str:
    """uniparc_id / ncbi_accession_no_version (RefSeq, e.g. WP_505377257) / other (e.g. the INSDC ID BHU16904,
    resolved through step 15's tables)."""
    return "uniparc_id" if UPI_RE.match(m) else ("ncbi_accession_no_version" if NCBI_NO_VERSION_RE.match(m) else "other")


def _rel(p: Path) -> str:
    try:
        return p.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return p.as_posix()


@dataclass
class ClusterList:
    path: Path
    members: list[str]
    cluster_of: dict[str, int]
    clusters: list[dict]
    facts: dict = field(default_factory=dict)
    key: str = "lab"            # 2026-12-08: which clustering (load_clustering); load_cluster_list leaves 'lab'
    label: str = ""             # display label (config), set by load_clustering
    method: str = ""            # method text (config), set by load_clustering

    @property
    def counts(self) -> dict[int, int]:
        return {c["cluster"]: c["n_members"] for c in self.clusters}

    def cluster(self, member: str) -> int | None:
        return self.cluster_of.get(member.strip().lower())

    def canonical(self, member: str) -> str | None:
        return self._canon.get(member.strip().lower())

    def __post_init__(self):
        self._canon = {m.lower(): m for m in self.members}


def _read_rows(path: Path) -> tuple[list[dict], dict]:
    suf = path.suffix.lower()
    if suf in (".xlsx", ".xlsm"):
        sheets = pd.read_excel(path, sheet_name=None, dtype=str, keep_default_na=False, engine="openpyxl")
        if len(sheets) != 1:
            raise SystemExit(f"{path.name}: expected one sheet, found {list(sheets)}")
        sheet, df = next(iter(sheets.items()))
        cols = [str(c).strip() for c in df.columns]
        rows = [{c: str(v).strip() for c, v in zip(cols, r)} for r in df.itertuples(index=False)]
    elif suf == ".csv":
        sheet = None
        rows = list(csv.DictReader(io.StringIO(path.read_bytes().decode("utf-8-sig"), newline="")))
        cols = [c.strip() for c in rows[0].keys()] if rows else []
        rows = [{(k or "").strip(): (v or "").strip() for k, v in r.items()} for r in rows]
    else:
        raise SystemExit(f"{path.name}: the structural cluster list must be .xlsx or .csv")
    if cols[:len(OLD_LAYOUT)] == OLD_LAYOUT:
        raise SystemExit(f"{path.name} has the old one-row-per-cluster layout {OLD_LAYOUT} (until 2026-12-02); the "
                         f"cluster list must have one row per protein with columns {ID_COLUMN!r} and {CLUSTER_COLUMN!r}")
    missing = [c for c in (ID_COLUMN, CLUSTER_COLUMN) if c not in cols]
    if missing:
        raise SystemExit(f"{path.name}: columns {missing} missing (found {cols})")
    n_read = len(rows)
    rows = [r for r in rows if any(r.get(c, "") for c in cols)]
    return rows, {"file": _rel(path), "format": suf[1:], "sheet": sheet, "columns": cols,
                  "columns_read": [ID_COLUMN, CLUSTER_COLUMN],
                  "columns_not_read": [c for c in cols if c not in (ID_COLUMN, CLUSTER_COLUMN)],
                  "n_rows": len(rows), "n_empty_rows_dropped": n_read - len(rows)}


def _cluster_number(v: str, member: str) -> int:
    try:
        f = float(v)
    except ValueError:
        raise SystemExit(f"structural cluster list: {member}: Cluster_ID {v!r} is not a number")
    if f != int(f) or f < 1:
        raise SystemExit(f"structural cluster list: {member}: Cluster_ID {v!r} is not a whole number >= 1")
    return int(f)


def load_cluster_list(path: Path | None = None, cfg: dict | None = None) -> ClusterList:
    """The structural cluster list (config inputs.structure_clusters unless `path`), checked; see the module text."""
    cfg = cfg or load_config()
    path = Path(path) if path is not None else ROOT / cfg["inputs"]["structure_clusters"]
    rows, facts = _read_rows(path)
    problems, members, cluster_of, seen = [], [], {}, {}
    for i, r in enumerate(rows, start=2):
        m, c = r[ID_COLUMN], r[CLUSTER_COLUMN]
        if not m or not c:
            problems.append(f"row {i}: {ID_COLUMN}={m!r} {CLUSTER_COLUMN}={c!r} (one of the two is empty)")
            continue
        if re.search(r"\s", m):
            problems.append(f"row {i}: member ID with white space {m!r}")
            continue
        if m.lower() in seen:
            problems.append(f"row {i}: {m} listed twice (also row {seen[m.lower()]}; IDs compared case-insensitively)")
            continue
        seen[m.lower()] = i
        members.append(m)
        cluster_of[m.lower()] = _cluster_number(c, m)
    if problems:
        raise SystemExit(f"structural cluster list {path.name} check failed:\n  " + "\n  ".join(problems))
    by_cluster: dict[int, list[str]] = {}
    for m in members:
        by_cluster.setdefault(cluster_of[m.lower()], []).append(m)
    clusters = [{"cluster": c, "members": ms, "n_members": len(ms), "representative": ms[0]}
                for c, ms in sorted(by_cluster.items())]
    sizes = [c["n_members"] for c in clusters]
    facts.update({"sha256": sha256_file(path), "n_members": len(members), "n_clusters": len(clusters),
                  "cluster_ids": f"{clusters[0]['cluster']}-{clusters[-1]['cluster']}" if clusters else "",
                  "cluster_ids_consecutive": [c["cluster"] for c in clusters] == list(range(1, len(clusters) + 1)),
                  "numbered_by_size": all(a >= b for a, b in zip(sizes, sizes[1:])),
                  "n_members_per_cluster": {str(c["cluster"]): c["n_members"] for c in clusters},
                  "n_singleton_clusters": sum(1 for s in sizes if s == 1),
                  "member_id_types": dict(Counter(member_id_type(m) for m in members)),
                  "member_id_not_upper_case": [m for m in members if m != m.upper()],
                  "representative_rule": REPRESENTATIVE_RULE,
                  "loader": "lib.cluster_list.load_cluster_list"})
    exp = (cfg.get("inputs", {}) or {}).get("structure_clusters_expected") or {}
    bad = {k: (facts[k], int(v)) for k, v in exp.items() if k in ("n_members", "n_clusters") and facts[k] != int(v)}
    if bad:
        raise SystemExit(f"structural cluster list {path.name}: {bad} (found, config inputs.structure_clusters_expected)")
    facts["expected_checked"] = {k: int(v) for k, v in exp.items() if k in ("n_members", "n_clusters")}
    return ClusterList(path=path, members=members, cluster_of=cluster_of, clusters=clusters, facts=facts)


def match_cut_domain_files(cl: ClusterList, folder: Path | None = None, cfg: dict | None = None,
                           require_all: bool = True) -> tuple[dict[str, Path], dict]:
    """{member.lower(): the member's .pdb} for the model folder (config inputs.cut_domains_dir unless `folder`), file
    stem = member ID compared case-insensitively. Stops (require_all) unless the folder holds only .pdb files, exactly one
    per member, and no file of a non-member."""
    if folder is None:
        cfg = cfg or load_config()
        folder = ROOT / cfg["inputs"]["cut_domains_dir"]
    folder = Path(folder)
    if not folder.is_dir():
        raise SystemExit(f"cut-domain model folder {_rel(folder)} not found")
    entries = sorted(folder.iterdir(), key=lambda p: p.name)
    not_pdb = [p.name for p in entries if not p.is_file() or p.suffix.lower() != ".pdb"]
    by_stem: dict[str, list[Path]] = {}
    for p in entries:
        if p.is_file() and p.suffix.lower() == ".pdb":
            by_stem.setdefault(p.stem.lower(), []).append(p)
    dup = sorted(p.name for ps in by_stem.values() if len(ps) > 1 for p in ps)
    files_not_members = sorted(ps[0].name for s, ps in by_stem.items() if s not in cl.cluster_of)
    members_without_file = [m for m in cl.members if m.lower() not in by_stem]
    out = {m.lower(): by_stem[m.lower()][0] for m in cl.members if m.lower() in by_stem}
    facts = {"folder": _rel(folder), "n_pdb_files": sum(len(v) for v in by_stem.values()), "n_members": len(cl.members),
             "n_members_with_file": len(out), "members_without_file": members_without_file,
             "files_not_in_list": files_not_members, "not_pdb": not_pdb, "duplicate_stems": dup,
             "stem_exactly_as_listed": sum(1 for m in cl.members if m.lower() in out and out[m.lower()].stem == m),
             "stem_differs_in_case_only": sum(1 for m in cl.members if m.lower() in out and out[m.lower()].stem != m)}
    facts["all_members_have_one_file_and_no_other_files"] = not (not_pdb or dup or files_not_members
                                                                 or members_without_file)
    if require_all and not facts["all_members_have_one_file_and_no_other_files"]:
        raise SystemExit(f"cut-domain models {_rel(folder)} vs cluster list {cl.path.name}:\n"
                         f"  not .pdb: {not_pdb}\n  duplicate stems (case-insensitive): {dup}\n"
                         f"  files of non-members: {files_not_members}\n  members without a file: {members_without_file}")
    return out, facts


# --------------------------------------------------------------------------- #
# Alternative clusterings of the same domains (one row per cluster; added 2026-12-08, see the module text)
# --------------------------------------------------------------------------- #
LAB_KEY = "lab"
ALT_ID, ALT_COUNT, ALT_MEMBERS = "Cluster_ID", "Count", "Members"
LAB_LABEL_DEFAULT = "Lab list"
LAB_METHOD = "the lab's structural cluster list (config inputs.structure_clusters); method not stated in the file"


def _alternatives(cfg: dict) -> dict:
    return (cfg.get("inputs", {}) or {}).get("structure_clusterings_alternative") or {}


def clustering_labels(cfg: dict | None = None) -> dict[str, str]:
    """{key: display label} of every clustering: 'lab' (config inputs.structure_clusters_label) first, then the
    alternative clusterings in config order (inputs.structure_clusterings_alternative)."""
    cfg = cfg or load_config()
    out = {LAB_KEY: (cfg.get("inputs", {}) or {}).get("structure_clusters_label") or LAB_LABEL_DEFAULT}
    for k, spec in _alternatives(cfg).items():
        if k == LAB_KEY:
            raise SystemExit("config inputs.structure_clusterings_alternative: the key 'lab' is reserved")
        out[k] = spec.get("label") or k
    return out


def _whole(v: str, what: str) -> int:
    try:
        f = float(v)
    except ValueError:
        raise SystemExit(f"{what}: {v!r} is not a number")
    if f != int(f) or f < 1:
        raise SystemExit(f"{what}: {v!r} is not a whole number >= 1")
    return int(f)


def _read_alt_rows(path: Path, sheet: str | None, rep_col: str) -> tuple[list[dict], dict]:
    suf = path.suffix.lower()
    if suf in (".xlsx", ".xlsm"):
        sheets = pd.read_excel(path, sheet_name=None, dtype=str, keep_default_na=False, engine="openpyxl")
        if sheet is None:
            if len(sheets) != 1:
                raise SystemExit(f"{path.name}: expected one sheet (or a configured sheet), found {list(sheets)}")
            sheet = next(iter(sheets))
        if sheet not in sheets:
            raise SystemExit(f"{path.name}: sheet {sheet!r} not found (sheets {list(sheets)})")
        df = sheets[sheet]
        cols = [str(c).strip() for c in df.columns]
        rows = [{c: str(v).strip() for c, v in zip(cols, r)} for r in df.itertuples(index=False)]
        sheets_in_file = list(sheets)
    elif suf == ".csv":
        sheet, sheets_in_file = None, None
        rows = list(csv.DictReader(io.StringIO(path.read_bytes().decode("utf-8-sig"), newline="")))
        cols = [c.strip() for c in rows[0].keys()] if rows else []
        rows = [{(k or "").strip(): (v or "").strip() for k, v in r.items()} for r in rows]
    else:
        raise SystemExit(f"{path.name}: an alternative clustering must be .xlsx or .csv")
    need = [ALT_ID, rep_col, ALT_COUNT, ALT_MEMBERS]
    missing = [c for c in need if c not in cols]
    if missing:
        raise SystemExit(f"{path.name}: columns {missing} missing (found {cols})")
    n_read = len(rows)
    rows = [r for r in rows if any(r.get(c, "") for c in cols)]
    return rows, {"file": _rel(path), "format": suf[1:], "sheet": sheet, "sheets_in_file": sheets_in_file,
                  "columns": cols, "columns_read": need, "columns_not_read": [c for c in cols if c not in need],
                  "n_rows": len(rows), "n_empty_rows_dropped": n_read - len(rows)}


def _load_alternative(key: str, spec: dict, lab: ClusterList, cfg: dict) -> ClusterList:
    """One alternative clustering (one row per cluster), checked; members in the lab list's spelling."""
    if not spec.get("file") or not spec.get("representative_column"):
        raise SystemExit(f"config inputs.structure_clusterings_alternative.{key}: 'file' and 'representative_column' "
                         "are required")
    path = ROOT / spec["file"]
    rep_col = spec["representative_column"]
    rows, facts = _read_alt_rows(path, spec.get("sheet"), rep_col)
    problems, seen_id, seen_m = [], {}, {}
    members, cluster_of, by_cluster, rep_of, spelled_diff = [], {}, {}, {}, 0
    for i, r in enumerate(rows, start=2):
        cid = _whole(r[ALT_ID], f"{path.name} row {i} {ALT_ID}")
        if cid in seen_id:
            problems.append(f"row {i}: {ALT_ID} {cid} also in row {seen_id[cid]}")
            continue
        seen_id[cid] = i
        raw = [x.strip() for x in r[ALT_MEMBERS].split(",")]
        if any(not x for x in raw):
            problems.append(f"row {i} (cluster {cid}): empty member entry in {ALT_MEMBERS}")
        ms = [x for x in raw if x]
        cnt = _whole(r[ALT_COUNT], f"{path.name} row {i} {ALT_COUNT}")
        if cnt != len(ms):
            problems.append(f"row {i} (cluster {cid}): {ALT_COUNT} {cnt} != {len(ms)} listed members")
        row_members = []
        for m in ms:
            if re.search(r"\s", m):
                problems.append(f"row {i} (cluster {cid}): member ID with white space {m!r}")
                continue
            if m.lower() in seen_m:
                problems.append(f"row {i} (cluster {cid}): {m} also in row {seen_m[m.lower()]} (IDs compared "
                                "case-insensitively)")
                continue
            seen_m[m.lower()] = i
            canon = lab.canonical(m)
            if canon is None:
                problems.append(f"row {i} (cluster {cid}): {m} is not a member of the lab list {lab.path.name}")
                continue
            spelled_diff += canon != m
            row_members.append(canon)
            members.append(canon)
            cluster_of[canon.lower()] = cid
        rep = r[rep_col]
        if rep.lower() not in {m.lower() for m in ms}:
            problems.append(f"row {i} (cluster {cid}): representative {rep!r} is not a member of the row")
        by_cluster[cid] = row_members
        rep_of[cid] = lab.canonical(rep) or rep
    if problems:
        raise SystemExit(f"clustering {key!r} ({path.name}) check failed:\n  " + "\n  ".join(problems))
    clusters = [{"cluster": c, "members": ms, "n_members": len(ms), "representative": rep_of[c]}
                for c, ms in sorted(by_cluster.items())]
    sizes = [c["n_members"] for c in clusters]
    file_sizes = [len(by_cluster[c]) for c in seen_id]            # file (row) order
    not_in = [m for m in lab.members if m.lower() not in cluster_of]
    facts.update({"key": key, "label": spec.get("label") or key, "method": spec.get("method", ""),
                  "sha256": sha256_file(path), "n_members": len(members), "n_clusters": len(clusters),
                  "cluster_ids": f"{clusters[0]['cluster']}-{clusters[-1]['cluster']}" if clusters else "",
                  "cluster_ids_consecutive": [c["cluster"] for c in clusters] == list(range(1, len(clusters) + 1)),
                  "numbered_by_size": all(a >= b for a, b in zip(sizes, sizes[1:])),
                  "rows_in_cluster_id_order": list(seen_id) == sorted(seen_id),
                  "rows_ordered_by_size": all(a >= b for a, b in zip(file_sizes, file_sizes[1:])),
                  "n_members_per_cluster": {str(c["cluster"]): c["n_members"] for c in clusters},
                  "cluster_size_distribution": {str(s): n for s, n in sorted(Counter(sizes).items())},
                  "n_singleton_clusters": sum(1 for s in sizes if s == 1),
                  "n_clusters_ge2": sum(1 for s in sizes if s >= 2), "n_clusters_ge3": sum(1 for s in sizes if s >= 3),
                  "member_id_types": dict(Counter(member_id_type(m) for m in members)),
                  "n_member_ids_spelled_differently_in_file": spelled_diff,
                  "member_spelling": "the lab list's spelling (config inputs.structure_clusters); IDs compared "
                                     "case-insensitively",
                  "representative_rule": f"the file's column {rep_col!r}",
                  "lab_list": {"file": _rel(lab.path), "sha256": lab.facts.get("sha256"), "n_members": len(lab.members)},
                  "n_lab_members_not_in_clustering": len(not_in), "lab_members_not_in_clustering": not_in,
                  "lab_members_not_in_clustering_by_lab_cluster":
                      {str(c): n for c, n in sorted(Counter(lab.cluster(m) for m in not_in).items())},
                  "loader": "lib.cluster_list.load_clustering"})
    exp = spec.get("expected") or {}
    bad = {k: (facts[k], int(v)) for k, v in exp.items() if k in ("n_members", "n_clusters") and facts[k] != int(v)}
    if bad:
        raise SystemExit(f"clustering {key!r} ({path.name}): {bad} (found, config expected)")
    facts["expected_checked"] = {k: int(v) for k, v in exp.items() if k in ("n_members", "n_clusters")}
    return ClusterList(path=path, members=members, cluster_of=cluster_of, clusters=clusters, facts=facts, key=key,
                       label=facts["label"], method=facts["method"])


def load_clustering(key: str = LAB_KEY, cfg: dict | None = None) -> ClusterList:
    """The clustering `key` as a checked ClusterList: 'lab' = load_cluster_list() (unchanged; .label / .method from
    config), any other key = config inputs.structure_clusterings_alternative[key] (one row per cluster; see the module
    text). For an alternative, the other alternatives are read too to check that all hold the same member set
    (inputs.structure_clusterings_same_members)."""
    cfg = cfg or load_config()
    labels = clustering_labels(cfg)
    if key not in labels:
        raise SystemExit(f"unknown clustering {key!r}; available: {list(labels)}")
    lab = load_cluster_list(cfg=cfg)
    if key == LAB_KEY:
        lab.key, lab.label, lab.method = LAB_KEY, labels[LAB_KEY], LAB_METHOD
        return lab
    alts = _alternatives(cfg)
    cl = _load_alternative(key, alts[key], lab, cfg)
    same = {}
    for k, spec in alts.items():
        if k != key:
            same[k] = set(_load_alternative(k, spec, lab, cfg).cluster_of) == set(cl.cluster_of)
    cl.facts["same_member_set_as_other_alternatives"] = same
    if (cfg.get("inputs", {}) or {}).get("structure_clusterings_same_members") and not all(same.values()):
        raise SystemExit(f"clustering {key!r}: member set differs from {[k for k, v in same.items() if not v]} "
                         "(config inputs.structure_clusterings_same_members is true)")
    return cl
