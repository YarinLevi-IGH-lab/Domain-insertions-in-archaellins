"""Helpers for steps 07 (funnel filters), 08 (MSA + tree) and 09 (per-leaf tree annotations; lib/leaf_annotations.py).

Contents
--------
* StepPaths        production vs test output locations (``--test-dir``)
* table helpers    tolerant TSV reading, optional-column warnings, funnel_counts.tsv append
* sequences        FASTA I/O, sequence digests, blastdbcmd extraction from the local BLAST DB
* clustering       all-vs-all pairs (MMseqs2 or BLASTP) + deterministic greedy clustering
* leaf IDs         Newick-safe leaf identifiers
* colours          the colour palettes of every annotation layer (single source for steps 09-14c)
* legacy iTOL      validate_itol_file / reference_structure_leaves: used only by the superseded scripts/09_itol.py
                   (no iTOL files since USER 2026-11-24)
"""
from __future__ import annotations

import hashlib
import logging
import re
import shutil
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from .common import INTERIM, RESULTS, ROOT, run_tool

# --------------------------------------------------------------------------- #
# Paths
# --------------------------------------------------------------------------- #


@dataclass
class StepPaths:
    """Where steps 07-09 read/write. With a test dir, everything goes below it. (No results/itol since 2026-11-24.)"""
    interim: Path
    funnel: Path
    tree: Path
    validation: Path
    test: bool

    @classmethod
    def make(cls, test_dir: str | Path | None) -> "StepPaths":
        if not test_dir:
            return cls(INTERIM, RESULTS / "funnel", RESULTS / "tree", RESULTS / "validation", False)
        t = Path(test_dir)
        t = t if t.is_absolute() else ROOT / t
        return cls(t / "interim", t / "funnel", t / "tree", t / "validation", True)

    def mkdirs(self) -> None:
        for p in (self.interim, self.funnel, self.tree, self.validation):
            p.mkdir(parents=True, exist_ok=True)


def tree_base(tree: str) -> str:
    """File stem of a tree's outputs: 'archaellins_full' for the archaellin tree, '<tree>_full' otherwise."""
    return "archaellins_full" if tree == "archaellin" else f"{tree}_full"


def rel(p: Path | str) -> str:
    try:
        return str(Path(p).resolve().relative_to(ROOT)).replace("\\", "/")
    except ValueError:
        return str(p)


def abspath(p: str | Path) -> Path:
    p = Path(p)
    return p if p.is_absolute() else ROOT / p


# --------------------------------------------------------------------------- #
# Tables
# --------------------------------------------------------------------------- #
def read_tsv(path: Path | str) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def warn_missing_columns(df: pd.DataFrame, cols: list[str], what: str, log: logging.Logger) -> list[str]:
    missing = [c for c in cols if c not in df.columns]
    if missing:
        log.warning("%s: optional columns missing (features depending on them are skipped/blank): %s",
                    what, ", ".join(missing))
    return missing


def truthy(v) -> bool:
    s = str(v).strip()
    return s != "" and s.lower() not in {"false", "0", "na", "nan", "none", "<na>"}


def to_float(v) -> float | None:
    try:
        s = str(v).strip()
        return float(s) if s != "" else None
    except ValueError:
        return None


FUNNEL_COLUMNS = ["stage", "n_sequences", "definition", "script"]


def append_funnel_rows(path: Path, rows: list[dict], script: str) -> pd.DataFrame:
    """Append rows to funnel_counts.tsv; rows previously written by ``script`` are replaced (idempotent re-runs).

    Rows written by other scripts (e.g. step 03b) are kept in place and order.
    """
    if path.exists():
        old = read_tsv(path)
        for c in FUNNEL_COLUMNS:
            if c not in old.columns:
                old[c] = ""
        old = old[old["script"] != script]
    else:
        old = pd.DataFrame(columns=FUNNEL_COLUMNS)
    new = pd.DataFrame([{**r, "script": script} for r in rows], columns=FUNNEL_COLUMNS)
    out = pd.concat([old, new], ignore_index=True)
    path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(path, sep="\t", index=False)
    return out


# --------------------------------------------------------------------------- #
# Sequences
# --------------------------------------------------------------------------- #
def seq_digest(seq: str) -> str:
    """Digest of a protein sequence (upper case, no whitespace, terminal '*' removed)."""
    s = re.sub(r"\s+", "", str(seq)).upper().rstrip("*")
    return hashlib.blake2b(s.encode(), digest_size=16).hexdigest()


def clean_seq(seq: str) -> str:
    return re.sub(r"\s+", "", str(seq)).upper().rstrip("*")


def read_fasta(path: Path) -> dict[str, str]:
    """{first word of header: sequence}."""
    out, head, parts = {}, None, []
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if head is not None:
                    out[head] = "".join(parts)
                head, parts = ln[1:].split()[0] if ln[1:].strip() else "", []
            else:
                parts.append(ln.strip())
    if head is not None:
        out[head] = "".join(parts)
    return out


def write_fasta(path: Path, records: dict[str, str] | list[tuple[str, str]], width: int = 80) -> None:
    items = records.items() if isinstance(records, dict) else records
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for name, seq in items:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def normalise_blast_id(raw: str) -> str:
    """'pdb|5TFY|A' -> '5TFY_A'; 'ref|WP_1.1|' -> 'WP_1.1'; plain IDs unchanged."""
    raw = raw.strip()
    if "|" not in raw:
        return raw
    parts = [p for p in raw.split("|")]
    if parts[0] == "pdb" and len(parts) >= 3:
        return f"{parts[1]}_{parts[2]}"
    if parts[0] in {"lcl", "gnl"}:
        return parts[-1] or parts[1]
    return parts[1] if len(parts) > 1 and parts[1] else raw


def blastdbcmd_sequences(accs: list[str], dbdir: Path, db_name: str, step: str, workdir: Path,
                         log: logging.Logger | None = None) -> dict[str, str]:
    """Extract sequences from a local BLAST DB with blastdbcmd -entry_batch.

    BLAST+ on Windows: run with cwd = DB folder and a bare DB name; the ID list is
    written to ``workdir`` and the output is read from stdout ('%a<TAB>%s').
    """
    if not accs:
        return {}
    workdir.mkdir(parents=True, exist_ok=True)
    ids = workdir / "blastdbcmd_ids.txt"
    todo = list(dict.fromkeys(accs))
    # blastdbcmd exits with rc=1 if any ID is absent ('Skipped <id>'); drop those and retry.
    for _ in range(50):
        if not todo:
            return {}
        ids.write_text("\n".join(todo) + "\n", encoding="utf-8")
        try:
            proc = run_tool("blastdbcmd", ["-db", db_name, "-entry_batch", ids.resolve(), "-outfmt", "%a\t%s"],
                            step=step, cwd=dbdir, logger=log)
            break
        except RuntimeError as err:
            skipped = set(re.findall(r"Skipped (\S+)", str(err)))
            if not skipped:
                raise
            todo = [a for a in todo if a not in skipped]
            if log:
                log.info("blastdbcmd: %d IDs not in %s; retrying without them", len(skipped), db_name)
    else:
        raise RuntimeError("blastdbcmd: too many retries")
    out = {}
    for ln in proc.stdout.splitlines():
        if "\t" in ln:
            a, s = ln.split("\t", 1)
            out[normalise_blast_id(a)] = s.strip()
    ids.unlink(missing_ok=True)
    return out


def load_sequences(accs: list[str], fasta_paths: list[Path], dbdirs: list[Path], db_name: str,
                   step: str, workdir: Path, log: logging.Logger) -> tuple[dict[str, str], dict[str, str]]:
    """Full-length sequences for ``accs``: first from FASTA files that exist, then local BLAST DBs.

    Returns ({acc: seq}, {acc: source}). Accessions not found anywhere are absent.
    """
    want = list(dict.fromkeys(accs))
    seqs, src = {}, {}
    for fp in fasta_paths:
        if fp and Path(fp).exists():
            fa = read_fasta(Path(fp))
            for a in want:
                if a not in seqs and a in fa:
                    seqs[a], src[a] = clean_seq(fa[a]), rel(fp)
            log.info("sequences: %d/%d from %s", sum(1 for v in src.values() if v == rel(fp)), len(want), rel(fp))
    for d in dbdirs:
        missing = [a for a in want if a not in seqs]
        if not missing:
            break
        if not (Path(d) / f"{db_name}.pin").exists() and not (Path(d) / f"{db_name}.pal").exists():
            log.warning("BLAST DB %s not found; skipped", rel(Path(d) / db_name))
            continue
        got = blastdbcmd_sequences(missing, Path(d), db_name, step, workdir, log)
        for a in missing:
            if a in got:
                seqs[a], src[a] = clean_seq(got[a]), f"blastdbcmd:{rel(Path(d) / db_name)}"
        log.info("sequences: %d/%d missing ones extracted from %s", sum(a in got for a in missing),
                 len(missing), rel(Path(d) / db_name))
    return seqs, src


# --------------------------------------------------------------------------- #
# Taxonomy-conflict evidence (contig proteins vs the local archaeal DB)
# --------------------------------------------------------------------------- #
def domain_of(tax: dict) -> str:
    """Top rank ('domain' or legacy 'superkingdom') from a fetch_taxonomy record; '' if unknown."""
    if not tax:
        return ""
    r = tax.get("ranks", {})
    if r.get("domain") or r.get("superkingdom"):
        return r.get("domain") or r.get("superkingdom")
    for name in ("Archaea", "Bacteria", "Eukaryota", "Viruses"):
        if name in tax.get("lineage", "").split("; "):
            return name
    return ""


def parse_cds_fasta(text: str) -> list[dict]:
    """NCBI efetch rettype=fasta_cds_aa -> [{protein_id, product, locus_tag, start, end, strand, seq}]."""
    out, cur, parts = [], None, []

    def flush():
        if cur is not None:
            cur["seq"] = clean_seq("".join(parts))
            out.append(cur)
    for ln in text.splitlines():
        if ln.startswith(">"):
            flush()
            tags = dict(re.findall(r"\[(\w+)=([^\]]*)\]", ln))
            loc = tags.get("location", "")
            nums = [int(x) for x in re.findall(r"\d+", loc)]
            cur = {"protein_id": tags.get("protein_id", ln[1:].split()[0]), "product": tags.get("protein", ""),
                   "locus_tag": tags.get("locus_tag", ""), "start": min(nums) if nums else None,
                   "end": max(nums) if nums else None, "strand": "-" if "complement" in loc else "+"}
            parts = []
        else:
            parts.append(ln.strip())
    flush()
    return out


def blastp_vs_db(query_fasta: Path, dbdir: Path, db_name: str, evalue: float, max_target_seqs: int,
                 threads: int, step: str, log: logging.Logger | None = None) -> pd.DataFrame:
    """BLASTP of a FASTA file against a local DB (cwd = DB folder, bare DB name; output via stdout)."""
    cols = ["qseqid", "saccver", "pident", "length", "qlen", "slen", "qcovhsp", "evalue", "bitscore", "stitle"]
    proc = run_tool("blastp", ["-query", Path(query_fasta).resolve(), "-db", db_name, "-evalue", evalue,
                               "-max_target_seqs", max_target_seqs, "-max_hsps", 1, "-num_threads", threads,
                               "-outfmt", "6 " + " ".join(cols)], step=step, cwd=dbdir, logger=log)
    rows = [ln.split("\t") for ln in proc.stdout.splitlines() if ln.strip()]
    df = pd.DataFrame(rows, columns=cols)
    for c in ("pident", "evalue", "bitscore"):
        df[c] = pd.to_numeric(df[c])
    df["sacc"] = df["saccver"].map(normalise_blast_id)
    return df.drop(columns=["saccver"])


# --------------------------------------------------------------------------- #
# Tandem archaellins (recomputed from step 05's neighbourhood table; user definition 2026-10-23)
# --------------------------------------------------------------------------- #
TANDEM_DEFINITION = (
    "A neighbouring CDS counts as an archaellin if (i) it is a PSI-BLAST hit (hits.tsv, matched by accession, "
    "UniParc-mapped NCBI accession or identical-sequence accession) whose best_ref_class is 'archaellin', or "
    "(ii) it is not a hit and step 05 called it archaellin with high confidence through full-length homology to a "
    "reference archaellin or the competitive N-terminal test with E <= {nterm_e:g}; NCBI annotation alone does not "
    "count. Starting from the leaf's gene, archaellins separated by <= {gap} other genes are chained in both "
    "directions; cluster size = 1 (the leaf's gene, whatever its class) + chained archaellins; tandem = size >= 2.")


def tandem_archaellins(neigh_path: Path, hits: pd.DataFrame, ann_input: pd.DataFrame | None,
                       nterm_e: float, max_gap: int) -> tuple[pd.DataFrame, dict]:
    """Per step-05 query (protein_acc): archaellin gene cluster around the query under TANDEM_DEFINITION.

    Returns (table: protein_acc, tandem_cluster_size, n_adjacent_archaellins, adjacent_archaellins), stats.
    """
    cols = ["protein_acc", "cds_index", "is_query", "protein_id", "is_archaellin", "archaellin_evidence",
            "archaellin_confidence"]
    n = pd.read_csv(neigh_path, sep="\t", dtype=str, keep_default_na=False, usecols=cols)

    def unv(a: str) -> str:
        return re.sub(r"\.\d+$", "", a)
    acc2hit: dict[str, str] = {}

    def add(acc: str, hit: str) -> None:
        acc = acc.strip()
        if acc and not acc.startswith("..."):
            acc2hit.setdefault(acc, hit)
            acc2hit.setdefault(unv(acc), hit)
    for h in hits["protein_acc"]:
        add(h, h)
    if "ncbi_protein_acc_mapped" in hits.columns:
        for h, m in zip(hits["protein_acc"], hits["ncbi_protein_acc_mapped"]):
            add(m, h)
    if "identical_accessions" in hits.columns:
        for h, ids in zip(hits["protein_acc"], hits["identical_accessions"]):
            for a in str(ids).split(";"):
                add(a, h)
    if ann_input is not None:
        hit_set = set(hits["protein_acc"])  # only hits passed in (callers may drop excluded hits)
        for a, hid in zip(ann_input["protein_acc"], ann_input["hit_id"]):
            for h in str(hid).split(";"):
                if h and h in hit_set:
                    add(a, h)
    hit_class = dict(zip(hits["protein_acc"], hits.get("best_ref_class", pd.Series([""] * len(hits)))))

    def strong_05(ev: str, conf: str) -> bool:
        if conf != "high":
            return False
        if "d:fullhom" in ev:
            return True
        m = re.search(r"b:nterm\(E=([^)]+)\)", ev)
        try:
            return bool(m) and float(m.group(1)) <= nterm_e
        except ValueError:
            return False

    basis = []
    for q, pid, isa, ev, conf in zip(n["is_query"], n["protein_id"], n["is_archaellin"], n["archaellin_evidence"],
                                     n["archaellin_confidence"]):
        if q == "True":
            basis.append("query")
            continue
        h = acc2hit.get(pid) or acc2hit.get(unv(pid))
        if h:
            basis.append("hit_archaellin" if hit_class.get(h) == "archaellin" else "hit_other_class")
        elif isa == "True" and strong_05(ev, conf):
            basis.append("05_high_homology_or_nterm")
        elif isa == "True":
            basis.append("05_rejected_weak_or_annotation_only")
        else:
            basis.append("")
    n["arch_basis"] = basis
    n["is_arch"] = n["arch_basis"].isin(["hit_archaellin", "05_high_homology_or_nterm"])
    n["ci"] = pd.to_numeric(n["cds_index"], errors="coerce")
    rows = []
    for acc, g in n.sort_values(["protein_acc", "ci"]).groupby("protein_acc", sort=False):
        flags = g["is_arch"].tolist()
        ids = g["protein_id"].tolist()
        qpos = [i for i, x in enumerate(g["is_query"]) if x == "True"]
        if not qpos:
            continue
        members = []
        for step in (-1, 1):
            gap, i = 0, qpos[0] + step
            while 0 <= i < len(flags):
                if flags[i]:
                    members.append(ids[i])
                    gap = 0
                else:
                    gap += 1
                    if gap > max_gap:
                        break
                i += step
        rows.append({"protein_acc": acc, "tandem_cluster_size": 1 + len(members),
                     "n_adjacent_archaellins": len(members), "adjacent_archaellins": ";".join(members),
                     "n_window_archaellins": sum(f for f, q in zip(flags, g["is_query"]) if q != "True")})
    out = pd.DataFrame(rows, columns=["protein_acc", "tandem_cluster_size", "n_adjacent_archaellins",
                                      "adjacent_archaellins", "n_window_archaellins"])
    nq = n[n["is_query"] != "True"]
    stats = {"neighbour_cds": len(nq), "basis_counts": nq["arch_basis"].replace("", "not_archaellin")
             .value_counts().to_dict(), "queries": len(out),
             "queries_with_tandem": int((out["tandem_cluster_size"] >= 2).sum())}
    return out, stats


# --------------------------------------------------------------------------- #
# Redundancy reduction
# --------------------------------------------------------------------------- #
PAIR_COLS = ["query", "target", "fident", "alnlen", "qstart", "qend", "qlen", "tstart", "tend", "tlen", "evalue", "bits"]


def pairs_mmseqs(fasta: Path, workdir: Path, min_seq_id: float, coverage: float, threads: int,
                 sensitivity: float, max_seqs: int, step: str, log: logging.Logger) -> pd.DataFrame:
    """All-vs-all MMseqs2 easy-search; returns pairs passing identity and two-sided coverage."""
    workdir.mkdir(parents=True, exist_ok=True)
    local = workdir / "cluster_input.fasta"
    if fasta.resolve() != local.resolve():
        shutil.copyfile(fasta, local)
    tmp = workdir / "mmseqs_tmp"
    out = workdir / "allvsall.m8"
    out.unlink(missing_ok=True)
    run_tool("mmseqs", ["easy-search", local.name, local.name, out.name, tmp.name,
                        "--min-seq-id", min_seq_id, "-c", coverage, "--cov-mode", 0,
                        "-s", sensitivity, "--max-seqs", max_seqs, "--threads", threads,
                        "--format-output", ",".join(PAIR_COLS), "-v", 1],
             step=step, cwd=workdir, logger=log)
    if not out.exists():
        raise RuntimeError("mmseqs produced no output file")
    shutil.rmtree(tmp, ignore_errors=True)
    if out.stat().st_size == 0:
        return pd.DataFrame(columns=PAIR_COLS)
    df = pd.read_csv(out, sep="\t", header=None, names=PAIR_COLS, dtype={"query": str, "target": str})
    return df


def pairs_blast(fasta: Path, workdir: Path, evalue: float, threads: int, step: str,
                log: logging.Logger) -> pd.DataFrame:
    """All-vs-all BLASTP fallback (best HSP per pair); same columns as pairs_mmseqs (fident in 0-1)."""
    workdir.mkdir(parents=True, exist_ok=True)
    local = workdir / "cluster_input.fasta"
    if fasta.resolve() != local.resolve():
        shutil.copyfile(fasta, local)
    n = sum(1 for ln in open(local, encoding="utf-8") if ln.startswith(">"))
    run_tool("makeblastdb", ["-in", local.name, "-dbtype", "prot", "-out", "allvsall_db"], step=step, cwd=workdir)
    run_tool("blastp", ["-query", local.name, "-db", "allvsall_db", "-evalue", evalue, "-max_target_seqs", n,
                        "-max_hsps", 1, "-num_threads", threads, "-outfmt",
                        "6 qseqid sseqid pident length qstart qend qlen sstart send slen evalue bitscore",
                        "-out", "allvsall.tsv"], step=step, cwd=workdir, logger=log)
    df = pd.read_csv(workdir / "allvsall.tsv", sep="\t", header=None, names=PAIR_COLS,
                     dtype={"query": str, "target": str})
    df["fident"] = df["fident"] / 100.0
    for f in workdir.glob("allvsall_db.*"):
        f.unlink()
    return df


def filter_pairs(df: pd.DataFrame, min_seq_id: float, coverage: float) -> pd.DataFrame:
    """Keep non-self pairs with identity >= min_seq_id and coverage >= coverage of both sequences."""
    if df.empty:
        return df.assign(qcov=[], tcov=[])
    df = df[df["query"] != df["target"]].copy()
    df["qcov"] = (df["qend"] - df["qstart"] + 1) / df["qlen"]
    df["tcov"] = (df["tend"] - df["tstart"] + 1) / df["tlen"]
    return df[(df["fident"] >= min_seq_id) & (df["qcov"] >= coverage) & (df["tcov"] >= coverage)]


def greedy_cluster(order: list[str], pairs: pd.DataFrame, own_leaf: set[str]) -> pd.DataFrame:
    """Deterministic greedy (CD-HIT-like) clustering.

    Sequences are visited in ``order`` (priority). An unassigned sequence becomes a
    representative and absorbs every still-unassigned sequence linked to it by a
    passing pair (either search direction). Sequences in ``own_leaf`` are never
    absorbed: they always become representatives of their own cluster.
    Returns member, representative, identity_to_rep, qcov, tcov (member-vs-rep pair).
    """
    edges: dict[str, dict[str, tuple]] = {}
    for q, t, fi, qc, tc in pairs[["query", "target", "fident", "qcov", "tcov"]].itertuples(index=False):
        for a, b, ca, cb in ((q, t, qc, tc), (t, q, tc, qc)):
            prev = edges.setdefault(a, {}).get(b)
            if prev is None or fi > prev[0]:
                edges[a][b] = (float(fi), float(ca), float(cb))
    assigned: dict[str, tuple] = {}
    for s in order:
        if s in assigned:
            continue
        assigned[s] = (s, 1.0, 1.0, 1.0)
        for nb, (fi, cov_rep, cov_nb) in sorted(edges.get(s, {}).items()):
            if nb not in assigned and nb not in own_leaf:
                assigned[nb] = (s, fi, cov_nb, cov_rep)
    rows = [{"protein_acc": m, "representative": r, "identity_to_rep": round(fi, 4),
             "member_coverage": round(cm, 4), "rep_coverage": round(cr, 4)}
            for m, (r, fi, cm, cr) in assigned.items()]
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# Leaf IDs
# --------------------------------------------------------------------------- #
_UNSAFE = re.compile(r"[^A-Za-z0-9_.\-]")


def safe_leaf_id(acc: str) -> str:
    """Newick/iTOL-safe ID: keep [A-Za-z0-9_.-], replace anything else by '_'."""
    s = _UNSAFE.sub("_", str(acc).strip())
    return s or "unnamed"


def unique_leaf_ids(accs: list[str]) -> list[str]:
    seen: dict[str, int] = {}
    out = []
    for a in accs:
        base = safe_leaf_id(a)
        k = seen.get(base, 0)
        seen[base] = k + 1
        out.append(base if k == 0 else f"{base}_{k + 1}")
    return out


# --------------------------------------------------------------------------- #
# iTOL: palettes (colour-blind safe) and validation
# --------------------------------------------------------------------------- #
# Okabe & Ito (2008) for the structural subsets = PSI-BLAST seed subsets (used in every file that shows subsets).
SUBSET_COLOURS = {"1BS": "#0072B2", "2BS": "#009E73", "3BS": "#E69F00", "DUF7305": "#CC79A7",
                  "DUF7308": "#D55E00", "BPROP": "#56B4E9", "BSH": "#F0E442"}
NO_DATA = "#E0E0E0"        # not annotated / not determined
NEGATIVE = "#999999"       # determined: none / unknown
# Niches (2026-11-29, USER allowed new niche colours; team-lead brief): in the annotated circular figure (step 14d) the
# niche ring lies between the kingdom ring and the motility tracks, and the former Tol colours (#EE6677 / #0077BB /
# #228833) were confusable with them (Halophile vs Methanobacteriati #2A78D6 dE 4.6, Thermophile vs Thermoproteati
# 11.3, Mesophile vs Nanobdellati 8.7; deutan Mesophile vs absent red 3.7). Systematic search over OKLCH (L 0.43-0.78
# step 0.01, C 0.10-0.32 step 0.01, h step 2 deg; in sRGB gamut; validator maths: OKLab dE x100, Machado 2009 protan /
# deutan severity 1): every niche colour >= 15 (normal) and >= 8 (min protan, deutan) from each kingdom colour, the
# motility present/absent green and red (#00C800, #C60000), the solved-structure yellow #CCBB44 and the greys
# (Unknown #999999, no data #E0E0E0, step 14b's neutral branch #8F8D87); then the triple with the largest worst-case
# margin with a warm Thermophile, a blue Halophile and a green Mesophile (maximin 1.08 x the targets). Worst pairs:
# Mesophile vs Nanobdellati 16.2 (CVD 15.9), Halophile vs Methanobacteriati 19.7 (12.9), Thermophile vs Unknown grey
# 19.6 (9.4). dataviz validator, light, --pairs all, the three colours: PASS (CVD 26.4, normal 33.1; Thermophile
# 2.16:1 on white = contrast WARN, relieved by keys / labels). No data keeps NO_DATA. Unknown: the shared grey NEGATIVE
# #999999 clashed with Nanobdellati in the neighbouring kingdom ring (normal 14.4, CVD 5.4), so the niche ring has its
# own grey, the best of all greys (#505050-#D6D6D6) against the kingdom, track and other niche colours: #A4A4A4
# (every normal dE >= 16.3; worst CVD 7.7, vs Nanobdellati (protan) and Thermophile (deutan); no grey reaches 8).
NICHE_UNKNOWN = "#A4A4A4"
NICHE_COLOURS = {"Thermophile": "#FD88D9", "Halophile": "#1505EB", "Mesophile": "#036946",
                 "Unknown": NICHE_UNKNOWN}
NICHE_COLOURS_UNTIL_20261129 = {"Thermophile": "#EE6677", "Halophile": "#0077BB", "Mesophile": "#228833"}
# Kingdoms (user 2026-11-23: the former Tol 'vibrant' blue #0077BB and cyan #33BBEE could not be told apart as thin
# branch lines). Four hue families, one blue only, no yellow/pale: blue (dataviz reference slot 1), vermillion and
# bluish green (Okabe-Ito), purple (Tol muted). dataviz validator, light mode on white, --pairs all: PASS, worst CVD
# dE 10.7 (deutan), normal-vision dE 21.1, all >= 3.4:1. Assigned by frequency over all trees' members
# (Methanobacteriati, Thermoproteati, Nanobdellati, Promethearchaeati); a 5th kingdom would be 'other'.
KINGDOM_PALETTE = ["#2A78D6", "#D55E00", "#009E73", "#AA4499"]
# Paul Tol 'muted' for phyla (9 colours).
PHYLUM_PALETTE = ["#CC6677", "#332288", "#DDCC77", "#117733", "#88CCEE", "#882255", "#44AA99", "#999933", "#AA4499"]
# Extension for a fixed phylum order (config tree_annotation.phylum_colour_order): Tol 'light' blue/orange/pink.
PHYLUM_PALETTE_EXT = PHYLUM_PALETTE + ["#77AADD", "#EE8866", "#FFAABB"]
OTHER_CATEGORY = "#BBBBBB"
# Paul Tol 'light' for best reference class.
REF_CLASS_COLOURS = {"archaellin": "#77AADD", "DUF7305/7308": "#FFAABB", "T4P_pilin": "#EE8866",
                     "flaF": "#EEDD88", "flaG": "#BBCC33", "other": "#44BB99", "none": NEGATIVE}
# Locus call: Tol 'muted' subset.
LOCUS_COLOURS = {"complete_core": "#117733", "partial_with_H": "#DDCC77", "J/I_only_ambiguous_T4F": "#CC6677",
                 "accessory_only": "#88CCEE", "none": NEGATIVE}
# Tol 'high-contrast'. (lab_supplement hits are removed by step 07 since USER 2026-11-01; added_not_in_hits =
# a reference structure absent from the hit set.)
ID_SOURCE_COLOURS = {"ncbi_snapshot": "#004488", "uniparc": "#DDAA33", "added_not_in_hits": "#BB5566"}
GENOME_SOURCE_COLOURS = {"MAG": "#BB5566", "SAG": "#DDAA33", "isolate/other": "#004488",
                         "environmental (no assembly)": "#997700", "unknown": NEGATIVE}
# Genomic-context window status (Tol 'bright' cyan/purple): truncated = absence of locus genes unverified.
WINDOW_COLOURS = {"complete window": "#66CCEE", "window truncated by contig end": "#AA3377",
                  "no genomic location": NEGATIVE}
# Locus by FlaH/FlaI/FlaJ only (user 2026-10-21). 'none (contig ends ...)' reuses the truncation colour.
HIJ_COLOURS = {"H+I+J": "#117733", "2 of 3": "#DDCC77", "1 of 3": "#CC6677",
               "none (full window examined)": "#4D4D4D", "none (contig ends inside window)": "#AA3377",
               "not determined / no genome record": NO_DATA}
# Protein class = best full-length reference class, grouped (same hues as REF_CLASS_COLOURS, except
# none/other: pastel lavender, user 2026-11-01).
PROTEIN_CLASS_COLOURS = {"archaellin": "#77AADD", "DUF7305/7308": "#FFAABB", "type IV pilin": "#EE8866",
                         "FlaG": "#BBCC33", "FlaF": "#EEDD88", "none/other": "#CFB8EC"}
PROTEIN_CLASS_MAP = {"archaellin": "archaellin", "DUF7305/7308": "DUF7305/7308", "T4P_pilin": "type IV pilin",
                     "flaG": "FlaG", "flaF": "FlaF", "other": "none/other", "none": "none/other"}
# Motility-context criteria (step 11 table -> step 09 per-leaf datasets; USER 2026-11-24: annotation on the one tree).
# Whether an absence is verified depends on the +/-window_bp genomic window around the gene (step 05):
#   full window         the window lies inside the contig: an absent gene is absent;
#   contig ends inside  a contig end falls inside the window: an absent gene may lie beyond the contig end (unverified);
#   no genomic location no CDS location (UniParc-only record without an NCBI record, or no IPG location): not assessed.
WINDOW_FULL, WINDOW_TRUNCATED, WINDOW_NONE = "full window", "contig ends inside window", "no genomic location"
CRITERIA = [("FlaH", "has_FlaH_locus"), ("tandem", "has_tandem_archaellin"), ("Che", "has_chemotaxis_gene")]
CRIT_YES = "yes"
CRIT_ABSENT = {WINDOW_FULL: "no (full window examined)", WINDOW_TRUNCATED: "not found (contig ends inside window)",
               WINDOW_NONE: "not assessed (no genomic location)"}
NONE_COMBINATION = {WINDOW_FULL: "none (full window examined)", WINDOW_TRUNCATED: "none found (contig ends inside window)",
                    WINDOW_NONE: "not assessed (no genomic location)"}
# Absences in greys, darkest = verified (full window), light = not assessed (= NO_DATA); 2026-11-24.
ABSENCE_GREYS = {WINDOW_FULL: "#4D4D4D", WINDOW_TRUNCATED: "#A0A0A0", WINDOW_NONE: NO_DATA}
# Motility criteria combination (Tol muted, darkest = all three criteria; since 2026-11-24 the former 'none' is split
# by window status).
CRITERIA_COLOURS = {"FlaH+tandem+Che": "#332288", "FlaH+tandem": "#88CCEE", "FlaH+Che": "#44AA99",
                    "tandem+Che": "#DDCC77", "FlaH only": "#117733", "tandem only": "#CC6677",
                    "Che only": "#AA4499",
                    **{NONE_COMBINATION[w]: ABSENCE_GREYS[w] for w in (WINDOW_FULL, WINDOW_TRUNCATED, WINDOW_NONE)}}
# One criterion: present in its own colour (as the step-09 binary datasets: FlaH = LOCUS_FIELD_COLOURS flaH, tandem =
# binary_tandem_archaellin green, chemotaxis = LOCUS_FIELD_COLOURS chemotaxis), absent in the greys above.
CRITERION_YES_COLOURS = {"FlaH": "#332288", "tandem": "#117733", "Che": "#882255"}


def criteria_combination(found: dict[str, bool], window: str) -> str:
    """Combination label of the three criteria (keys of CRITERIA_COLOURS); found = {'FlaH': bool, 'tandem': ..., 'Che': ...}."""
    parts = [n for n, _ in CRITERIA if found[n]]
    if not parts:
        return NONE_COMBINATION[window]
    return parts[0] + " only" if len(parts) == 1 else "+".join(parts)


def criterion_status(found: bool, window: str) -> str:
    """'yes', or the absence label of the window status (CRIT_ABSENT)."""
    return CRIT_YES if found else CRIT_ABSENT[window]


# Motility class of an archaellin (2026-12-06; USER 2026-12-06 main unrooted tree: "overlay dots: length >=280aa
# colored by criteria (this will require changing the colors also in the length histogram) / gray: not assessable /
# other color: no motility feature (known context) / other color2: >= 1 motility criterion"). ONE source for the main
# unrooted tree (step 14f, dots on the >= 280 aa leaves) and the length histogram (step 12b, stacked bars), so a class
# has one colour in both figures. Nothing else uses these names; every other figure keeps its own colours.
#   motility        >= 1 of the three criteria (FlaH locus, tandem archaellin, chemotaxis gene)
#   no_feature      no criterion and the context counts as known (see ABSENCE_NEEDS_FULL_WINDOW)
#   not_assessable  no criterion and the context does not count as known; always for 'no genomic location'
# ABSENCE_NEEDS_FULL_WINDOW (team lead 2026-12-06, the user may reverse it): True = an absence is shown only when the
# whole +/-window was examined (step 11 'none (full window examined)'); a contig end inside the window counts as not
# assessable. False = an absence over a partial window (contig end inside the window) also counts as no_feature.
ABSENCE_NEEDS_FULL_WINDOW = True
MOTILITY_CLASSES = ["motility", "no_feature", "not_assessable"]          # display order (histogram: bottom first)
# Colours (dataviz validator, light, --pairs all, 2026-12-06), checked against BOTH branch palettes of step 14f
# (kingdom and niche), black (published structures) and the 14b branch grey #8F8D87: every pair that involves an
# overlay colour >= 16.7 normal / >= 12.3 CVD (protan/deutan) with the kingdom colours, >= 17.9 / >= 8.9 with the niche
# colours (light grey vs Thermophile pink, deutan); light grey vs the branch grey 21.4 / 21.4. Gold and a dark wine
# avoid the kingdom and niche hues; the wine is darker than every branch colour (a first wine #7F142C was only 6.3 CVD
# from Mesophile #036946, a first grey #C4C4C4 only 6.0 from Thermophile #FD88D9). The former histogram blue #2A78D6
# was the Methanobacteriati colour, its orange #F47230 close to Thermoproteati.
MOTILITY_CLASS_COLOURS = {"motility": "#E2A520", "no_feature": "#691432", "not_assessable": "#D0D0D0"}
MOTILITY_CLASS_COLOUR_NAMES = {"motility": "gold", "no_feature": "wine", "not_assessable": "light grey"}


def motility_class_windows(full_window_only: bool | None = None) -> dict[str, tuple[str, ...]]:
    """Window statuses of the no-criterion records per class under the switch (default ABSENCE_NEEDS_FULL_WINDOW)."""
    strict = ABSENCE_NEEDS_FULL_WINDOW if full_window_only is None else full_window_only
    return ({"no_feature": (WINDOW_FULL,), "not_assessable": (WINDOW_TRUNCATED, WINDOW_NONE)} if strict else
            {"no_feature": (WINDOW_FULL, WINDOW_TRUNCATED), "not_assessable": (WINDOW_NONE,)})


def motility_class(any_criterion: bool, window: str, full_window_only: bool | None = None) -> str:
    """'motility' / 'no_feature' / 'not_assessable' of one record (see MOTILITY_CLASSES)."""
    if any_criterion:
        return "motility"
    for cls, wins in motility_class_windows(full_window_only).items():
        if window in wins:
            return cls
    raise ValueError(f"unknown window status {window!r}")


def motility_class_labels(full_window_only: bool | None = None) -> dict[str, str]:
    """Key / legend labels of the three classes under the switch."""
    strict = ABSENCE_NEEDS_FULL_WINDOW if full_window_only is None else full_window_only
    return {"motility": "≥ 1 motility criterion",
            "no_feature": ("no motility feature (full window examined)" if strict else
                           "no motility feature (window examined, incl. contig ends)"),
            "not_assessable": ("not assessable (contig end in window or no location)" if strict else
                               "not assessable (no genomic location)")}


# Solved structures (iTOL stars, step 14b/14c circles; user 2026-11-23: one colour for this study, another for other
# papers). Black = published elsewhere; Tol bright yellow = this study (validated all-pairs against the kingdom
# and the niche branch palettes: worst CVD dE 8.9, normal-vision 20.0); 'both' (this study and published
# independently) = the this-study colour, drawn with a black ring in the figures (iTOL stars cannot have a ring).
REF_STATUS_COLOURS = {"published": "#000000", "this_study": "#CCBB44", "both": "#CCBB44"}
# Binary locus fields (Tol 'muted', fixed order).
LOCUS_FIELD_COLOURS = {"flaH": "#332288", "flaI": "#88CCEE", "flaJ": "#44AA99", "flaF": "#117733",
                       "flaG": "#999933", "flaCDE": "#DDCC77", "flaX": "#CC6677",
                       "chemotaxis": "#882255", "walkerA_exact": "#AA4499"}

HEX_RE = re.compile(r"^#[0-9A-Fa-f]{6}$")

# Expected number of tab-separated DATA columns per iTOL dataset type (min, max); None = from header.
_DATA_COLS = {"LABELS": (2, 2), "DATASET_COLORSTRIP": (2, 3), "DATASET_SIMPLEBAR": (2, 2),
              "DATASET_SYMBOL": (7, 7), "POPUP_INFO": (3, 3), "TREE_COLORS": (3, 5),
              "DATASET_BINARY": None, "DATASET_TEXT": (3, 7), "DATASET_STYLE": (5, 7)}


def validate_itol_file(path: Path, leaf_ids: set[str]) -> list[str]:
    """LEGACY (superseded scripts/09_itol.py only). Check one iTOL v6 dataset file; returns problems (empty = OK).

    Checks: known dataset keyword, SEPARATOR TAB, required header keys, matching
    lengths of FIELD_* and LEGEND_* lists, DATA section present, every data row's
    node ID is a tree leaf, column counts, numeric values, and #RRGGBB colours.
    """
    errs: list[str] = []
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        return [f"{path.name}: empty"]
    kind = lines[0].strip()
    if kind not in _DATA_COLS:
        return [f"{path.name}: unknown dataset type '{kind}'"]
    if "SEPARATOR TAB" not in lines[:5]:
        errs.append(f"{path.name}: 'SEPARATOR TAB' missing in the first lines")
    try:
        d = lines.index("DATA")
    except ValueError:
        return errs + [f"{path.name}: no DATA line"]
    header: dict[str, list[str]] = {}
    for ln in lines[1:d]:
        if not ln.strip() or ln.startswith("#") or ln == "SEPARATOR TAB":
            continue
        parts = ln.split("\t")
        header[parts[0]] = parts[1:]
    if kind.startswith("DATASET_"):
        for key in ("DATASET_LABEL", "COLOR"):
            if key not in header:
                errs.append(f"{path.name}: header {key} missing")
    for key, vals in header.items():
        if key in {"COLOR", "LEGEND_COLORS", "FIELD_COLORS"} or key.endswith("_COLOR"):
            for v in vals:
                if not HEX_RE.match(v):
                    errs.append(f"{path.name}: invalid colour '{v}' in {key}")
    leg = [k for k in ("LEGEND_SHAPES", "LEGEND_COLORS", "LEGEND_LABELS") if k in header]
    if leg and len({len(header[k]) for k in leg}) != 1:
        errs.append(f"{path.name}: LEGEND_* lists differ in length {[len(header[k]) for k in leg]}")
    if leg and len(leg) != 3:
        errs.append(f"{path.name}: incomplete legend ({leg})")
    ncols = _DATA_COLS[kind]
    if kind == "DATASET_BINARY":
        fl = [k for k in ("FIELD_SHAPES", "FIELD_LABELS", "FIELD_COLORS") if k in header]
        if len(fl) != 3:
            errs.append(f"{path.name}: DATASET_BINARY needs FIELD_SHAPES, FIELD_LABELS and FIELD_COLORS")
            return errs
        n = {len(header[k]) for k in fl}
        if len(n) != 1:
            errs.append(f"{path.name}: FIELD_* lists differ in length")
        nf = len(header["FIELD_LABELS"])
        ncols = (1 + nf, 1 + nf)
    n_rows = 0
    seen = set()
    for i, ln in enumerate(lines[d + 1:], start=d + 2):
        if not ln.strip():
            continue
        parts = ln.split("\t")
        n_rows += 1
        node = parts[0]
        nodes = node.split("|") if kind == "TREE_COLORS" else [node]
        for nd in nodes:
            if nd not in leaf_ids:
                errs.append(f"{path.name}:{i}: node '{nd}' is not a tree leaf")
        if kind not in ("TREE_COLORS", "DATASET_STYLE"):  # several rows per node allowed
            if node in seen:
                errs.append(f"{path.name}:{i}: duplicate node '{node}'")
            seen.add(node)
        if not (ncols[0] <= len(parts) <= ncols[1]):
            errs.append(f"{path.name}:{i}: {len(parts)} columns, expected {ncols[0]}-{ncols[1]}")
            continue
        if kind == "DATASET_COLORSTRIP" and not HEX_RE.match(parts[1]):
            errs.append(f"{path.name}:{i}: invalid colour '{parts[1]}'")
        if kind == "DATASET_SIMPLEBAR" and to_float(parts[1]) is None:
            errs.append(f"{path.name}:{i}: non-numeric value '{parts[1]}'")
        if kind == "DATASET_BINARY" and any(v not in {"1", "0", "-1"} for v in parts[1:]):
            errs.append(f"{path.name}:{i}: binary values must be 1/0/-1")
        if kind == "DATASET_SYMBOL":
            if parts[1] not in {"1", "2", "3", "4", "5"} or not HEX_RE.match(parts[3]) or parts[4] not in {"0", "1"}:
                errs.append(f"{path.name}:{i}: invalid symbol row")
        if kind == "TREE_COLORS" and (parts[1] not in {"range", "clade", "branch", "label", "label_background"}
                                      or not HEX_RE.match(parts[2])):
            errs.append(f"{path.name}:{i}: invalid TREE_COLORS row")
        if kind == "DATASET_STYLE" and (parts[1] not in {"branch", "label"} or parts[2] not in {"node", "clade"}
                                        or not HEX_RE.match(parts[3])):
            errs.append(f"{path.name}:{i}: invalid DATASET_STYLE row")
        if kind == "POPUP_INFO" and ("\n" in parts[2] or not parts[1]):
            errs.append(f"{path.name}:{i}: invalid popup row")
    if n_rows == 0:
        errs.append(f"{path.name}: no data rows")
    return errs[:50]


# --------------------------------------------------------------------------- #
# Annotation lookup and the branch-colouring rule (moved from scripts/09_itol.py on 2026-11-23 so that step 09 and
# step 14b use one implementation; behaviour unchanged)
# --------------------------------------------------------------------------- #
def lookup(df: pd.DataFrame, keys: list[list[str]]) -> list[dict]:
    """For each leaf, the annotation row of the first key (accession candidates) present in df."""
    idx = {a: i for i, a in enumerate(df["protein_acc"])} if len(df) else {}
    recs = df.to_dict("records")
    out = []
    for cands in keys:
        i = next((idx[c] for c in cands if c and c in idx), None)
        out.append(recs[i] if i is not None else {})
    return out


def category_clades(tree, leaf_cat: dict[str, str], missing: str) -> tuple[dict, dict]:
    """Branch-colouring rule of step 09 (TREE_COLORS niche branches), for any categorical leaf attribute.

    Post-order over the Bio.Phylo tree as read (for an unrooted FastTree Newick the root is the basal trifurcation, so
    'below' = away from that central node): a leaf has its category (a missing one counts as `missing`); an internal
    node has a category only if ALL leaves below it share it, else None (mixed).
    Returns ({id(clade): category or None}, {id(child clade): category of its parent}). A *maximal* single-category
    node is one whose parent category is None (or the root); it is coloured with the branch leading to it. Callers
    leave the uncoloured categories (e.g. Unknown) uncoloured, so no category is inferred for those leaves.
    """
    cat: dict[int, str | None] = {}
    for node in tree.find_clades(order="postorder"):
        if node.is_terminal():
            cat[id(node)] = leaf_cat.get(node.name) or missing
        else:
            kids = {cat[id(c)] for c in node.clades}
            cat[id(node)] = kids.pop() if len(kids) == 1 and None not in kids else None
    parent_cat = {id(c): cat[id(p)] for p in tree.find_clades() for c in p.clades}
    return cat, parent_cat


def reference_structure_leaves(itol_dir: Path) -> dict:
    """LEGACY (no iTOL files since 2026-11-24; use lib.leaf_annotations.structure_leaves). Solved-structure leaves
    exactly as the former step 09 wrote them for iTOL: symbol_reference_structures.txt (star colour)
    and text_structure_labels.txt (caption by step 09's structure_caption()). Status from the caption: '(this study;
    PDB ...)' = both (this study and published independently, config itol.reference_status_both), '(this study)' =
    this_study, '(PDB)' = published; checked against REF_STATUS_COLOURS. Returns {leaf: {status, colour, caption,
    protein, tag, short}} with short = '<protein> (<tag>)'."""
    def rows(path: Path) -> dict:
        out, data = {}, False
        for ln in path.read_text(encoding="utf-8").splitlines():
            if ln.strip() == "DATA":
                data = True
                continue
            if data and ln.strip() and not ln.startswith("#"):
                f = ln.split("\t")
                out[f[0]] = f
        return out
    sym = rows(itol_dir / "symbol_reference_structures.txt")
    txt = rows(itol_dir / "text_structure_labels.txt")
    if set(sym) != set(txt):
        raise SystemExit(f"{itol_dir}: structure symbol and label files list different leaves")
    out = {}
    for leaf, f in sym.items():
        caption = txt[leaf][1]
        m = re.search(r"\(([^()]*)\)\s*$", caption)
        tag = m.group(1) if m else ""
        status = "both" if tag.startswith("this study;") else ("this_study" if tag == "this study" else "published")
        if f[3].upper() != REF_STATUS_COLOURS[status].upper():
            raise SystemExit(f"{leaf}: star colour {f[3]} does not match status {status}")
        protein = caption.split(" ")[0]
        out[leaf] = {"status": status, "colour": f[3].upper(), "caption": caption, "protein": protein, "tag": tag,
                     "short": f"{protein} ({tag})"}
    return out
