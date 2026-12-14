"""Step 07: funnel filters, forced inclusion of reference structures, and redundancy reduction.

Usage (from project root):
    env\\Scripts\\python.exe scripts\\07_funnel_filter.py
    env\\Scripts\\python.exe scripts\\07_funnel_filter.py --hits <tsv> --blastdb <dir> --context <tsv> \\
        --test-dir results/dev/ncbi_only_baseline        # test run: all outputs below the test dir

Production order (USER 2026-11-24, one tree): 07 -> 11 -> 08 -> 09. Step 11 reads this step's tree set of the
archaellin tree (config motility_annotation.tree) and evaluates the motility criteria as per-leaf annotations; no tree
is defined by step 11's table any more, so step 07 runs once. (Kept for a future subset tree: a tree defined by a
membership file that does not exist yet is SKIPPED with a warning, and its earlier tree-set files are deleted; records
of an existing membership file that are no longer in the hit set, or that an all-trees stage removes, are dropped with
a STALE warning.)
results/funnel/funnel_counts.tsv: this step keeps only the rows of step 03b (which writes the file fresh), checks that
they describe the hits table read here, and replaces its own rows.

Inputs
    data/interim/hits.tsv (step 03b; one row per sequence; optional columns tolerated)
    full-length sequences: data/interim/hits_full.fasta (step 04) if present, otherwise extracted from
        the local BLAST DB (data/interim/blastdb_archaea/archaea_nr) with blastdbcmd -entry_batch
    data/interim/hits_sequence_qc.tsv (step 04a; config stage key qc_file, or --sequence-qc): per-hit sequence-QC
        metrics for the stage exclude_incomplete_sequences (USER 2026-11-15). The step REFUSES to run unless the
        table's manifest (results/manifests/04a_sequence_qc*.json) records the sha256 of the --hits table and the
        --hits-fasta sequences read here and the stage's current qc_rules (lib.sequence_qc.load_checked)
    results/annotation/genomic_context.tsv (step 05; archaellum_locus stage), joined to the hits through
        data/interim/annotation_input.tsv (hit_id -> NCBI protein_acc; UniParc hits via
        ncbi_protein_acc_mapped); data/interim/annotation_input_unmappable.tsv (UniParc hits, no NCBI record)
    data/interim/reference_structures.tsv (published/solved archaellin structures; step 01 --references-only)
    data/interim/fused_tandem_archaellins/multi_copy_hits.tsv (step 17; stage exclude_multi_copy_helix): refused unless
        results/manifests/17_fused_tandem_archaellins.json lists it with its current sha256 and lists the sha256 of the
        hits table read here (stage key excluded_file_manifest)
    config.yaml: funnel (stages, trees, force_include, taxonomy_evidence, redundancy)
    The lab list (input/Source_data.xlsx) is NOT read anywhere in the production chain (USER 2026-11-15).
Outputs (test runs: <test-dir>/interim and <test-dir>/funnel)
    data/interim/funnel_<stage>.tsv        sequences entering each enabled filter: protein_acc, value, passed
    data/interim/funnel_force_include.tsv  every reference structure: matched hit, filter outcome, per-tree status
    data/interim/funnel_filtered_set.tsv   every hit (+ any reference structure absent from the hits): filter
                                           outcome (removed_at_stage), annotation key, in_tree_<tree> (by_class/forced)
    per tree in config funnel.trees:
    data/interim/tree_set_<tree>_clusters.tsv  cluster membership: one row per sequence of the tree set
    data/interim/tree_set_<tree>.tsv       one row per tree leaf (cluster representative; without redundancy
                                           reduction every sequence) + cluster summaries
    data/interim/tree_set_<tree>.fasta     full-length sequences of the tree leaves ('>protein_acc')
    results/funnel/funnel_counts.tsv       rows of this script appended (rows of other scripts kept)
    results/validation/taxonomy_conflicts.tsv  contig-protein BLASTP evidence for forced-in proteins whose
                                           NCBI taxonomy is not Archaea; written only if there is a conflict
                                           (test runs: <test-dir>/validation)

Methods
-------
Filters. The PSI-BLAST hit set is reduced by an ordered series of named, configurable filters
(config funnel.stages; each can be switched off). Each filter is applied to the output of the
previous one and its count is recorded in funnel_counts.tsv. USER 2026-11-15 (standalone rebase): there is no
lab-supplement stage any more. The first stage (exclude_incomplete_sequences) is the sequence-quality filter on the
PSI-BLAST output: it drops hits with an X (or other non-standard letter) in the signal-peptide + helix region, an X
run >= 5, >= 5% X, or a non-Met start whose N-terminus is truncated by >= 3 aa relative to its closest M-starting
relative (or cannot be shown intact); metrics from step 04a, thresholds config qc_rules, re-evaluated here
(lib/sequence_qc.py). The second (exclude_multi_copy_helix) drops every hit in which step 17 counted >= 2 copies of
the base helix (list data/interim/fused_tandem_archaellins/multi_copy_hits.tsv, checked against the step-17
manifest). The third (exclude_curated_artefacts) drops the proteins of config/curated_exclusions.tsv by protein_acc
(manual decisions; empty since the rebase). Stages marked all_trees apply to every tree. Only stages also marked
exclude_from_annotation (the sequence-quality filter) leave the annotation side (04b/05/09/17); the multi-copy and
curated records keep their genomic context and their role as neighbour archaellins. This step checks that the hits it
records as removed by an annotation-excluded stage are exactly lib.common.all_trees_excluded.

Trees (config funnel.trees). USER 2026-11-24: ONE tree, archaellin = every sequence passing the all-trees stages and
the helix-coverage stage whose best full-length reference class is archaellin (6,943 sequences on the 2026-11-16 run;
config expected_n_leaves is checked); the archaellum-locus (FlaH) stage is disabled, the locus call is an annotation.
(Until 2026-11-24: four trees - archaellin with the FlaH-locus filter, helix_all, archaellin_all and
archaellin_motility from step 11's table.) A tree may use its own stage list, all globally enabled stages, or a record
list (membership_file; no forced inclusion).

Forced inclusion. Reference structures (data/interim/reference_structures.tsv) are matched to the hit
set by identical full-length sequence. Trees with `references: true` receive them even if a filter
removed them, their reference class differs, or they are absent from the hit set
(force_included = True, force_reason gives why). Nothing else is force-included.

Taxonomy conflicts. The NCBI taxonomy of every force-included protein is checked (esummary/
GenPept taxid -> NCBI Taxonomy domain); a non-archaeal one is flagged and reported. For each
conflict, the proteins encoded within +/- window_bp on the same contig (IPG location, NCBI
fasta_cds_aa) are searched by BLASTP against the local archaeal database; the top hits with their
NCBI taxonomy are saved as evidence (taxonomy_conflict / taxonomy_evidence columns).

Redundancy reduction (per tree; config funnel.trees.<tree>.redundancy, else funnel.redundancy.enabled). USER
2026-11-24: the archaellin tree has redundancy: false, so every sequence is its own leaf (the tree-set tables keep the
same columns: one cluster per sequence). When enabled: all-vs-all MMseqs2 (easy-search; identity = identical
residues / alignment length, coverage >= threshold of both sequences, --cov-mode 0) or, as a
fallback, BLASTP. Sequences are then clustered greedily (CD-HIT-like) in a deterministic
priority order: forced-in (reference structures) > reference structure > complete sequence (starts with M,
no non-standard letter; USER 2026-11-15 "Prefer complete") > RefSeq (XX_ accession) > longer > accession. Each unassigned sequence in that order becomes a representative and absorbs all
unassigned sequences linked to it; every member therefore meets the identity/coverage
thresholds against its own representative. Reference structures always stay their own leaf
(config redundancy.always_own_leaf). Annotations of members are summarised per cluster.
"""
from __future__ import annotations

import argparse
import copy
import json
import re
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import lib.sequence_qc as sq  # noqa: E402
from lib.common import (INTERIM, RESULTS, all_trees_excluded, annotation_excluded_stages, eutils,  # noqa: E402
                        funnel_stage_excluded, get_logger, load_config, nterm_region_length, sha256_file,
                        tool_version, write_step_manifest)
from lib.ncbi_helpers import fetch_protein_taxids, fetch_taxonomy, resolve_ipg  # noqa: E402
from lib.tree_helpers import (StepPaths, abspath, append_funnel_rows, blastp_vs_db, domain_of,  # noqa: E402
                              filter_pairs, greedy_cluster, load_sequences, pairs_blast, pairs_mmseqs,
                              parse_cds_fasta, read_tsv, rel, seq_digest, to_float, truthy, warn_missing_columns,
                              write_fasta)

STEP = "07_funnel_filter"
SCRIPT = "07_funnel_filter.py"
log = get_logger(STEP)
cfg = load_config()
FCFG = cfg["funnel"]
# Exclusion lists kept in a file (stage key excluded_file; USER 2026-11-15: config/curated_exclusions.tsv) are
# read once here, so the test, the definitions, the funnel rows and the manifest params all see the full list.
for _st in FCFG["stages"]:
    if _st.get("excluded_file"):
        _st["excluded"] = funnel_stage_excluded(_st)
DB_NAME = "archaea_nr"
REFSEQ_RE = re.compile(r"^[A-Z]{2}_\d")
OPTIONAL_HIT_COLS = ["found_by_subsets", "n_subsets", "best_evalue", "best_subset", "slen", "staxid", "organism",
                     "stitle", "first_iteration_included", "first_iteration_min", "included_final_iteration",
                     "max_iteration_seen", "best_ref_class", "annotation_class", "helix_coverage", "id_source",
                     "upi", "ncbi_protein_acc_mapped", "archaeal_xref_taxids", "also_in_non_archaea",
                     "n_identical_accessions"]


def _norm(path: str) -> str:
    return str(path).replace("\\", "/")


def check_step_list(st: dict, hits_path: Path) -> Path:
    """excluded_file written by a pipeline step (stage key excluded_file_manifest, USER 2026-11-15): the step manifest
    must list the file with its current sha256 and the hits table read here with its current sha256, so a list made
    from another hit set (e.g. an earlier run) is never used."""
    man = abspath(st["excluded_file_manifest"])
    lst = abspath(st["excluded_file"])
    if not man.exists():
        sys.exit(f"stage {st['name']}: {rel(man)} not found: run the step that writes {rel(lst)}")
    m = json.loads(man.read_text(encoding="utf-8"))
    outs = {_norm(d["path"]): d.get("sha256") for d in m.get("outputs", [])}
    ins = {_norm(d["path"]): d.get("sha256") for d in m.get("inputs", [])}
    if outs.get(_norm(rel(lst))) != sha256_file(lst):
        sys.exit(f"stage {st['name']}: {rel(lst)} differs from the file recorded in {rel(man)}")
    if ins.get(_norm(rel(hits_path))) != sha256_file(hits_path):
        sys.exit(f"stage {st['name']}: {rel(man)} was made from another {rel(hits_path)}: re-run that step")
    log.info("stage %s: %s checked against %s (same hits table)", st["name"], rel(lst), rel(man))
    return man


def fresh_funnel_base(funnel_path: Path, n_hits: int) -> None:
    """USER 2026-11-15 (fresh run): funnel_counts.tsv keeps only the rows of step 03b of this run (checked: its hits.tsv
    row equals the hits table read here); rows of any other script are dropped before this step adds its own."""
    if not funnel_path.exists():
        sys.exit(f"{rel(funnel_path)} not found: step 03b writes it (run 03b tables first)")
    fc = read_tsv(funnel_path)
    base = fc[fc["script"].str.startswith("03b_local_psiblast.py")]
    row = base[base["stage"] == "included_any_iteration_with_archaeal_xref"]
    if len(row) != 1 or int(row["n_sequences"].iloc[0]) != n_hits:
        sys.exit(f"{rel(funnel_path)}: the step-03b rows do not describe the hits table read here ({n_hits} hits)")
    dropped = sorted(set(fc.loc[~fc.index.isin(base.index), "script"]) - {SCRIPT})
    if dropped:
        log.warning("funnel_counts.tsv: rows of %s dropped (only 03b rows are kept before this step's rows)", dropped)
    base.to_csv(funnel_path, sep="\t", index=False)


# --------------------------------------------------------------------------- #
# Filters
# --------------------------------------------------------------------------- #
def stage_definition(st: dict) -> str:
    params = {k: v for k, v in st.items() if k not in {"definition", "name"}}
    params["nterm_len"] = nterm_region_length(cfg)   # 2026-11-16: the seed's master length
    for k in ("allowed", "excluded"):
        if k in params:
            params[k] = " or ".join(map(str, params[k]))
    try:
        return st["definition"].format(**params)
    except (KeyError, ValueError, IndexError):
        return st["definition"]


def stage_pass(value, st: dict) -> bool:
    on_missing = st.get("on_missing", "fail") == "pass"
    test = st["test"]
    if test == "truthy":
        return truthy(value)
    if str(value).strip() == "":
        return on_missing
    if test == "in_set":
        return str(value).strip() in {str(a) for a in st["allowed"]}
    if test == "not_in_set":
        return str(value).strip() not in {str(a) for a in st["excluded"]}
    x = to_float(value)
    if x is None:
        return on_missing
    if test == "min":
        return x >= float(st["min"])
    if test == "max":
        return x <= float(st["max"])
    if test == "range":
        return float(st["min"]) <= x <= float(st["max"])
    raise ValueError(f"unknown test '{test}' in funnel stage {st['name']}")


def apply_filters(hits: pd.DataFrame, paths: StepPaths) -> tuple[pd.DataFrame, list[dict], dict, list[Path]]:
    """Apply enabled stages in order; returns (survivors, funnel rows, stage report, written tables)."""
    cur = hits
    rows, report, written = [], {}, []
    for i, st in enumerate(FCFG["stages"], start=1):
        name, col = st["name"], st["column"]
        if not st.get("enabled", False):
            report[name] = {"enabled": False}
            continue
        if col not in cur.columns:
            msg = f"stage '{name}': column '{col}' not in input"
            if FCFG.get("missing_column", "skip") == "fail":
                sys.exit(msg)
            log.warning("%s -> stage SKIPPED", msg)
            report[name] = {"enabled": True, "skipped": "column missing"}
            continue
        if st["test"] in ("in_set", "not_in_set"):
            key = "allowed" if st["test"] == "in_set" else "excluded"
            present, present_all = set(cur[col].astype(str)), set(hits[col].astype(str))
            absent = [a for a in st[key] if a not in present_all]
            earlier = [a for a in st[key] if a in present_all and a not in present]
            if earlier:  # e.g. a curated artefact that the sequence-quality filter already removed
                log.info("stage '%s': %s value(s) %s were already removed by an earlier stage", name, key, earlier)
            if absent and st.get("qc_file"):  # computed column: 'exclude' absent = no hit fails the rule
                log.info("stage '%s': no hit has %s value(s) %s", name, key, absent)
            elif absent:
                log.warning("stage '%s': %s value(s) %s never occur in column %s (values: %s)",
                            name, key, absent, col, hits[col].value_counts().head(10).to_dict())
        passed = cur[col].map(lambda v: stage_pass(v, st))
        tab = pd.DataFrame({"protein_acc": cur["protein_acc"], col: cur[col], "passed": passed})
        out = paths.interim / f"funnel_{name}.tsv"
        tab.to_csv(out, sep="\t", index=False)
        written.append(out)
        definition = stage_definition(st)
        report[name] = {"enabled": True, "order": i, "column": col, "n_in": len(cur), "n_out": int(passed.sum()),
                        "n_removed": int((~passed).sum()), "definition": definition,
                        "values_removed_top": cur.loc[~passed, col].astype(str).value_counts().head(8).to_dict()}
        hits.loc[hits["protein_acc"].isin(cur.loc[~passed, "protein_acc"]), "removed_at_stage"] = name
        cur = cur[passed.values]
        rows.append({"stage": f"filter_{name}", "n_sequences": len(cur), "definition": definition})
        log.info("stage %-18s %6d -> %6d  (%s)", name, report[name]["n_in"], len(cur), definition)
    return cur, rows, report, written


# --------------------------------------------------------------------------- #
# Forced inclusion
# --------------------------------------------------------------------------- #
def reference_proteins() -> pd.DataFrame:
    """One row per reference structure (data/interim/reference_structures.tsv) with its sequence digest."""
    cols = ["id", "acc", "organism", "status", "pdb_ids", "sequence", "title"]
    rows = []
    if FCFG["force_include"].get("reference_structures", True):
        refs = read_tsv(INTERIM / "reference_structures.tsv")
        for r in refs.itertuples():
            rows.append({"id": r.ref_label, "acc": r.uniprot_acc, "organism": r.organism, "status": r.status,
                         "pdb_ids": r.pdb_ids, "sequence": r.sequence,
                         "title": f"{r.protein} (reference structure {r.ref_label})"})
    df = pd.DataFrame(rows, columns=cols)
    df = df[df["sequence"] != ""].copy()
    df["digest"] = df["sequence"].map(seq_digest)
    return df


def annotate_refs(df: pd.DataFrame, key: pd.Series, refs: pd.DataFrame, ref_key: str) -> pd.DataFrame:
    """Add is_reference / ref_labels / ref_status to df rows by key."""
    agg = {k: {"is_reference": True, "ref_labels": ";".join(g["id"]), "ref_status": ";".join(sorted(set(g["status"])))}
           for k, g in refs.groupby(ref_key)}
    empty = {"is_reference": False, "ref_labels": "", "ref_status": ""}
    for c in empty:
        df[c] = [agg.get(k, empty)[c] for k in key]
    return df


def build_universe(hits: pd.DataFrame, seqs: dict[str, str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Hits + reference structures absent from the hits (one row per distinct sequence).

    Returns (universe, reference table). Hit rows keep their filter outcome (removed_at_stage);
    added rows get removed_at_stage = 'not_in_hits'. Reference flags are set by identical sequence.
    """
    refs = reference_proteins()
    dig2hit = {}
    for a in hits["protein_acc"]:
        if a in seqs:
            dig2hit.setdefault(seq_digest(seqs[a]), a)
    refs["matched_hit"] = refs["digest"].map(dig2hit).fillna("")
    hits = annotate_refs(hits.copy(), hits["protein_acc"], refs[refs["matched_hit"] != ""], "matched_hit")
    absent = refs[refs["matched_hit"] == ""]
    new_rows = []
    for d, g in absent.groupby("digest", sort=True):
        first = g.iloc[0]
        new_rows.append({"protein_acc": first["acc"], "organism": first["organism"], "stitle": first["title"],
                         "length": str(len(first["sequence"])), "slen": str(len(first["sequence"])),
                         "id_source": "added_not_in_hits", "removed_at_stage": "not_in_hits",
                         "_digest": d, "_seq": first["sequence"]})
    added = pd.DataFrame(new_rows)
    refs["added_as"] = ""
    if len(added):
        clash = added["protein_acc"].isin(hits["protein_acc"])
        added.loc[clash, "protein_acc"] = added.loc[clash, "protein_acc"] + "_added"
        dmap = dict(zip(added["_digest"], added["protein_acc"]))
        refs.loc[refs["matched_hit"] == "", "added_as"] = refs.loc[refs["matched_hit"] == "", "digest"].map(dmap)
        for a, sq in zip(added["protein_acc"], added["_seq"]):
            seqs[a] = sq
        added = annotate_refs(added, added["_digest"], refs[refs["matched_hit"] == ""], "digest")
        added = added.drop(columns=["_digest", "_seq"])
        added["annot_key"] = [a if is_ncbi_acc(a) else "" for a in added["protein_acc"]]
        log.warning("%d reference structure(s) are not in the hit set and were added: %s", len(added),
                    added["protein_acc"].tolist())
    uni = pd.concat([hits, added], ignore_index=True)
    uni = uni.astype(object).where(uni.notna(), "")
    uni["passed_filters"] = uni["removed_at_stage"] == ""
    for c in [c for c in uni.columns if c.startswith("pass_")]:  # added rows did not pass any stage
        uni[c] = uni[c].map(lambda x: x is True or str(x) == "True")
    refs["row_acc"] = [m or a for m, a in zip(refs["matched_hit"], refs["added_as"])]
    return uni, refs


def global_stages() -> list[str]:
    return [st["name"] for st in FCFG["stages"] if st.get("enabled", False)]


def all_tree_stages() -> list[str]:
    """Globally enabled stages with `all_trees: true`: required by every rule-based tree, including
    trees with their own stage list (USER 2026-11-01: exclude_lab_supplement)."""
    return [st["name"] for st in FCFG["stages"] if st.get("enabled", False) and st.get("all_trees", False)]


def tree_stages(tcfg: dict) -> list[str]:
    """Stages a tree requires: the all-trees stages + its own `stages` list, or all globally enabled stages."""
    if tcfg.get("stages") is None:
        return global_stages()
    own = list(tcfg["stages"])
    return [s for s in all_tree_stages() if s not in own] + own


def stage_pass_columns(hits: pd.DataFrame, names: list[str]) -> list[str]:
    """pass_<stage> = stage test evaluated on EVERY hit (independently of the other stages).

    Used for trees with their own stage list; the sequential global funnel (apply_filters) is unchanged.
    A sequence passes a stage list exactly when it passes each stage, so for the globally enabled
    stages the result equals the sequential funnel.
    """
    by_name = {st["name"]: st for st in FCFG["stages"]}
    done = []
    for n in names:
        st = by_name.get(n)
        if st is None:
            sys.exit(f"funnel.trees: unknown stage '{n}'")
        if st["column"] not in hits.columns:
            sys.exit(f"stage '{n}' is required by a tree but column '{st['column']}' is missing")
        hits[f"pass_{n}"] = hits[st["column"]].map(lambda v, s=st: stage_pass(v, s))
        done.append(n)
    return done


def tree_force_mask(uni: pd.DataFrame, tcfg: dict) -> pd.Series:
    """Reference structures, for trees with `references: true` (the only forced inclusion)."""
    if tcfg.get("references", False):
        return uni["is_reference"].astype(bool)
    return pd.Series(False, index=uni.index)


def assemble_tree(uni: pd.DataFrame, name: str, tcfg: dict) -> tuple[pd.DataFrame, dict]:
    """Members of one tree: sequences passing the tree's stages with one of its reference classes,
    plus the reference structures if the tree has `references: true`.
    A tree with `membership_file` is exactly the listed records (no stages, no forcing)."""
    if tcfg.get("membership_file"):
        return assemble_membership_tree(uni, name, tcfg)
    stages = tree_stages(tcfg)
    if tcfg.get("best_ref_class") == "any":
        cls = pd.Series(True, index=uni.index)
    elif "best_ref_class" in uni.columns:
        cls = uni["best_ref_class"].isin(set(tcfg["best_ref_class"]))
    else:
        cls = pd.Series(False, index=uni.index)
    if tcfg.get("stages") is None:  # global sequential funnel
        passed = uni["passed_filters"]
        first_fail = uni["removed_at_stage"]
    else:
        passed = pd.Series(True, index=uni.index)
        for s in stages:
            passed &= uni[f"pass_{s}"].astype(bool)
        first_fail = pd.Series([("not_in_hits" if rs == "not_in_hits" else
                                 next((s for s in stages if not uni.at[i, f"pass_{s}"]), ""))
                                for i, rs in zip(uni.index, uni["removed_at_stage"])], index=uni.index)
    by_class = passed & cls
    forced = tree_force_mask(uni, tcfg) & ~by_class
    keep = by_class | forced
    t = uni[keep].copy()
    t["force_included"] = forced[keep].values
    t["tree_failed_stage"] = first_fail[keep].values

    def reason(r):
        fs_ = r["tree_failed_stage"]
        why = ("not in the PSI-BLAST hit set" if fs_ == "not_in_hits" else
               f"identical-sequence hit removed at filter {fs_}" if fs_ else
               f"passed the filters but best_ref_class is '{r.get('best_ref_class', '')}'")
        return f"reference structure {r['ref_labels']}: {why}"
    t["force_reason"] = [reason(r) if f else "" for f, (_, r) in zip(t["force_included"], t.iterrows())]
    f = t[t["force_included"]]
    locus_on = "archaellum_locus" in stages
    before_locus = cls.copy()
    if locus_on:
        for s in stages:
            if s != "archaellum_locus":
                before_locus &= (uni[f"pass_{s}"].astype(bool) if f"pass_{s}" in uni.columns
                                 else ~uni["removed_at_stage"].isin([s, "not_in_hits"]))
    rep = {"stages": stages, "best_ref_class": tcfg.get("best_ref_class"),
           "n_before_locus_filter": int((before_locus & (uni["removed_at_stage"] != "not_in_hits")).sum())
           if locus_on else None,
           "n_by_reference_class": int(by_class.sum()), "n_forced": len(f), "n_total": len(t),
           "forced_by_reason": f["tree_failed_stage"].replace("", "passed_filters_other_class").value_counts().to_dict(),
           "forced_references": f["ref_labels"].tolist(),
           "n_references_in_tree": int(t["is_reference"].astype(bool).sum())}
    log.info("tree %s: %d by reference class + %d forced-in reference structures = %d (forced by reason %s)", name,
             rep["n_by_reference_class"], rep["n_forced"], rep["n_total"], rep["forced_by_reason"])
    return t, rep


def assemble_membership_tree(uni: pd.DataFrame, name: str, tcfg: dict) -> tuple[pd.DataFrame, dict]:
    """Tree = exactly the records of tcfg['membership_file'] (column tcfg['membership_column']).

    Records that are not in the step-07 universe, or that an all-trees stage removed (e.g.
    exclude_lab_supplement), are dropped with a warning: the list is stale (written by step 11 from an
    earlier step-07 run). Re-run step 11 and then step 07; the second run must report none.
    """
    mpath = abspath(tcfg["membership_file"])
    mcol = tcfg.get("membership_column", "protein_acc")
    mem = read_tsv(mpath)
    if mcol not in mem.columns:
        sys.exit(f"tree {name}: column '{mcol}' not in {rel(mpath)}")
    ids = [x for x in mem[mcol] if x]
    dup = sorted({x for x in ids if ids.count(x) > 1}) if len(ids) != len(set(ids)) else []
    missing = sorted(set(ids) - set(uni["protein_acc"]))
    excl = set(all_tree_stages())
    in_list = uni["protein_acc"].isin(set(ids))
    excluded = sorted(uni.loc[in_list & uni["removed_at_stage"].isin(excl), "protein_acc"])
    if missing or excluded:
        log.warning("tree %s: STALE membership file %s: %d records not in the step-07 universe %s and %d removed by "
                    "an all-trees stage %s were dropped. Re-run step 11, then step 07.", name, rel(mpath),
                    len(missing), missing[:10], len(excluded), excluded[:10])
    t = uni[in_list & ~uni["removed_at_stage"].isin(excl)].copy()
    t["force_included"] = False
    t["force_reason"] = ""
    t["tree_failed_stage"] = ""
    refs = read_tsv(INTERIM / "reference_structures.tsv")["ref_label"].tolist()
    present = sorted({x for v in t["ref_labels"] for x in str(v).split(";") if x})
    rep = {"membership_file": rel(mpath), "membership_column": mcol, "n_records": len(set(ids)),
           "duplicated_records": dup, "stale_not_in_universe": missing, "stale_removed_by_all_trees_stage": excluded,
           "n_stale": len(missing) + len(excluded), "stages": [], "best_ref_class": "membership file",
           "n_before_locus_filter": None, "n_by_reference_class": len(t), "n_forced": 0, "n_total": len(t),
           "forced_by_reason": {}, "forced_references": [],
           "n_references_in_tree": int(t["is_reference"].astype(bool).sum()),
           "reference_structures_present": present,
           "reference_structures_absent": [r for r in refs if r not in present]}
    log.info("tree %s: %d records from %s (no forced inclusion); references absent: %s",
             name, len(t), rel(mpath), rep["reference_structures_absent"])
    return t, rep


# --------------------------------------------------------------------------- #
# Taxonomy conflicts of forced-in proteins
# --------------------------------------------------------------------------- #
def strip_v(acc: str) -> str:
    return re.sub(r"\.\d+$", "", str(acc))


def is_ncbi_acc(acc: str) -> bool:
    """NCBI protein accession (versioned INSDC/RefSeq); UniProt/UniParc/PDB IDs are not looked up."""
    return bool(re.match(r"^([A-Z]{2}_)?[A-Z]{2,3}\d{5,}\.\d+$", str(acc)))


def taxonomy_checks(fs: pd.DataFrame, paths: StepPaths, threads: int) -> tuple[pd.DataFrame, dict, Path | None]:
    """Source taxonomy of force-included proteins and contig BLAST evidence for conflicts.

    Adds columns source_taxid, source_domain, taxonomy_conflict, taxonomy_note, taxonomy_evidence.
    A force-included protein whose NCBI taxonomy is not Archaea is a conflict (flagged, kept).
    """
    fs = fs.copy()
    for c in ("source_taxid", "source_domain", "taxonomy_note", "taxonomy_evidence"):
        fs[c] = ""
    fs["taxonomy_conflict"] = False
    sel = pd.Series(True, index=fs.index)  # caller passes forced-in rows only
    staxid = fs["staxid"] if "staxid" in fs.columns else pd.Series("", index=fs.index)
    taxid = {a: str(t) for a, t in zip(fs["protein_acc"], staxid) if str(t).strip()}
    need = [a for a in fs.loc[sel, "protein_acc"] if not taxid.get(a) and is_ncbi_acc(a)]
    if need:
        got = fetch_protein_taxids(need, replay_cache=True)
        taxid.update({a: r["taxid"] for a, r in got.items()})
        for c in ("organism", "staxid"):  # added proteins have no PSI-BLAST organism/taxid
            if c not in fs.columns:
                fs[c] = ""
        for i in fs.index[fs["protein_acc"].isin(got)]:
            r = got[fs.at[i, "protein_acc"]]
            fs.at[i, "staxid"] = fs.at[i, "staxid"] or r["taxid"]
            fs.at[i, "organism"] = fs.at[i, "organism"] or r.get("organism", "")
    tax = fetch_taxonomy(sorted({taxid[a] for a in fs.loc[sel, "protein_acc"] if taxid.get(a)}), replay_cache=True)
    report = {"n_checked": int(sel.sum()), "conflicts": []}
    for i in fs.index[sel]:
        a = fs.at[i, "protein_acc"]
        t = taxid.get(a, "")
        fs.at[i, "source_taxid"] = t
        fs.at[i, "source_domain"] = domain_of(tax.get(t, {})) if t else ""
        if fs.at[i, "source_domain"] and fs.at[i, "source_domain"] != "Archaea":
            fs.at[i, "taxonomy_conflict"] = True
            fs.at[i, "taxonomy_note"] = (f"NCBI source taxonomy {fs.at[i, 'source_domain']} "
                                         f"({tax.get(t, {}).get('name', '')})")
            log.warning("force-included %s has non-archaeal source taxonomy (%s)", a, fs.at[i, "source_domain"])

    conf = fs[fs["taxonomy_conflict"]]
    report["conflicts"] = conf[["protein_acc", "source_taxid", "source_domain", "taxonomy_note"]].to_dict("records")
    log.info("taxonomy: %d forced-in proteins checked, %d conflicts %s", report["n_checked"], len(conf),
             conf["protein_acc"].tolist())
    if conf.empty:
        return fs, report, None

    # Evidence: proteins of the contig (CDS within +/- window) vs the local archaeal DB.
    ev = FCFG.get("taxonomy_evidence", {})
    dbdir = abspath(ev.get("blastdb", "data/interim/blastdb_archaea_ncbi_only"))
    w = int(ev.get("window_bp", 20000))
    accs = [a for a in conf["protein_acc"] if is_ncbi_acc(a)]
    loc = resolve_ipg(accs) if accs else {}
    queries, qinfo = [], {}
    for a in accs:
        L = loc.get(a, {})
        if L.get("ipg_status") != "ok":
            log.warning("taxonomy evidence: no CDS location for %s", a)
            continue
        cds = parse_cds_fasta(eutils("efetch.fcgi", ext="fasta", db="nuccore", id=L["nuc_acc"],
                                     rettype="fasta_cds_aa", retmode="text"))
        for c in cds:
            if c["start"] is None or c["end"] < L["start"] - w or c["start"] > L["stop"] + w or not c["seq"]:
                continue
            q = f"q{len(queries) + 1}"
            queries.append((q, c["seq"]))
            qinfo[q] = {"protein_acc": a, "nuc_acc": L["nuc_acc"], "contig_protein": c["protein_id"],
                        "is_forced_protein": strip_v(c["protein_id"]) == strip_v(a),
                        "contig_protein_location": f"{c['start']}..{c['end']}({c['strand']})",
                        "contig_protein_product": c["product"], "contig_protein_length": len(c["seq"])}
    rows = []
    if queries:
        work = paths.interim / "taxonomy_work"
        work.mkdir(parents=True, exist_ok=True)
        qfa = work / "contig_proteins.fasta"
        write_fasta(qfa, queries)
        hits = blastp_vs_db(qfa, dbdir, DB_NAME, ev.get("evalue", 1e-5), ev.get("max_target_seqs", 5), threads,
                            STEP, log)
        qfa.unlink()
        work.rmdir()
        hit_tax = fetch_protein_taxids([s for s in hits["sacc"].unique() if is_ncbi_acc(s)], replay_cache=True)
        htax = fetch_taxonomy(sorted({r["taxid"] for r in hit_tax.values()}), replay_cache=True)
        for q, _ in queries:
            hq = hits[hits["qseqid"] == q].sort_values("bitscore", ascending=False)
            if hq.empty:
                rows.append({**qinfo[q], "hit_rank": 0})
            for k, h in enumerate(hq.itertuples(), start=1):
                t = hit_tax.get(h.sacc, {}).get("taxid", "")
                rk = htax.get(t, {}).get("ranks", {})
                rows.append({**qinfo[q], "hit_rank": k, "hit_acc": h.sacc, "pident": h.pident,
                             "align_len": h.length, "qcov_hsp": h.qcovhsp, "evalue": h.evalue, "bitscore": h.bitscore,
                             "hit_taxid": t,
                             "hit_organism": (hit_tax.get(h.sacc, {}).get("organism", "")
                                              or (re.findall(r"\[([^\[\]]+)\]\s*$", h.stitle) or [""])[0]),
                             "hit_domain": domain_of(htax.get(t, {})), "hit_phylum": rk.get("phylum", ""),
                             "hit_class": rk.get("class", ""), "hit_title": h.stitle})
    tab = pd.DataFrame(rows)
    for a in conf["protein_acc"]:
        sub = tab[(tab["protein_acc"] == a)] if len(tab) else tab
        if sub.empty:
            summary = "no contig proteins retrieved"
        else:
            best = sub[sub["hit_rank"] == 1]
            n_q = sub["contig_protein"].nunique()
            phyla = (best["hit_phylum"].replace("", "?") + "/" + best["hit_class"].replace("", "?")
                     ).value_counts().to_dict()
            summary = (f"{len(best)}/{n_q} proteins of contig {sub['nuc_acc'].iloc[0]} hit the archaeal DB; "
                       f"best-hit (bitscore) phylum/class {phyla}; highest identity among top hits "
                       f"{sub['pident'].max():.0f}% ({sub.loc[sub['pident'].idxmax(), 'hit_organism']})" if len(best)
                       else f"0/{n_q} proteins of contig {sub['nuc_acc'].iloc[0]} hit the archaeal DB")
        fs.loc[fs["protein_acc"] == a, "taxonomy_evidence"] = summary
        log.info("taxonomy evidence %s: %s", a, summary)
    out = paths.validation / "taxonomy_conflicts.tsv"
    tab.to_csv(out, sep="\t", index=False)
    report["evidence"] = {"blastdb": rel(dbdir / DB_NAME), "window_bp": w, "evalue": ev.get("evalue", 1e-5),
                          "max_target_seqs": ev.get("max_target_seqs", 5), "n_contig_proteins": len(queries),
                          "summaries": dict(zip(conf["protein_acc"],
                                                fs.loc[fs["taxonomy_conflict"], "taxonomy_evidence"]))}
    return fs, report, out


# --------------------------------------------------------------------------- #
# Redundancy reduction
# --------------------------------------------------------------------------- #
def priority_order(df: pd.DataFrame) -> list[str]:
    """forced-in (reference structures) > reference structure > complete sequence > RefSeq > longer > accession
    (USER 2026-11-01: lab Source_data proteins no longer get priority; USER 2026-11-15 "Prefer complete": complete =
    starts with M and has no non-standard letter, column _complete)."""
    key = pd.DataFrame({
        "acc": df["protein_acc"],
        "k_forced": (~df["force_included"].astype(bool)).astype(int),
        "k_ref": (~df["is_reference"].astype(bool)).astype(int),
        "k_complete": (~df["_complete"].astype(bool)).astype(int),
        "k_refseq": (~df["protein_acc"].str.match(REFSEQ_RE)).astype(int),
        "k_len": -pd.to_numeric(df["_len"]),
    })
    return key.sort_values(["k_forced", "k_ref", "k_complete", "k_refseq", "k_len", "acc"])["acc"].tolist()


def join_unique(values, sep=";") -> str:
    items = sorted({x for v in values for x in str(v).split(sep) if x})
    return sep.join(items)


def tree_redundancy_on(tcfg: dict) -> bool:
    """Redundancy reduction for one tree: its own `redundancy:` key (USER 2026-11-24: archaellin has `redundancy: false`)
    or, if absent, the global funnel.redundancy.enabled."""
    own = tcfg.get("redundancy")
    return bool(FCFG["redundancy"].get("enabled", True) if own is None else own)


def reduce_redundancy(fs: pd.DataFrame, seqs: dict[str, str], paths: StepPaths,
                      threads: int, tag: str = "", enabled: bool = True) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Greedy clustering of one tree set; with enabled=False every sequence is its own cluster (one leaf per sequence;
    the output tables keep the same columns)."""
    rc = FCFG["redundancy"]
    fs = fs.copy()
    fs["_len"] = [len(seqs[a]) for a in fs["protein_acc"]]
    fs["_complete"] = [sq.is_complete(seqs[a]) for a in fs["protein_acc"]]
    order = priority_order(fs)
    unknown_own = [x for x in rc.get("always_own_leaf", []) if x != "reference"]
    if unknown_own:
        sys.exit(f"funnel.redundancy.always_own_leaf: unsupported value(s) {unknown_own} (only 'reference')")
    own = set()
    if "reference" in rc.get("always_own_leaf", []):
        own |= set(fs.loc[fs["is_reference"].astype(bool), "protein_acc"])
    t0 = time.time()
    info = {"enabled": bool(enabled)}
    if fs.empty:  # e.g. the duf tree of a hit set without DUF7305/7308 hits (the PI-alignment-seeded search, step 23)
        log.warning("redundancy %s: the tree set is EMPTY (no sequence passes the tree's filters and class): empty "
                    "outputs written; steps 08/09 cannot build this tree", tag)
        lead = ["cluster_id", "representative", "is_representative", "protein_acc", "identity_to_rep",
                "member_coverage", "rep_coverage"]
        rest = [c for c in fs.columns if c not in lead + ["_len", "_complete"]] + ["complete_sequence", "length_aa"]
        members = pd.DataFrame(columns=lead + rest)
        summ_cols = ["cluster_n_members", "cluster_members", "cluster_found_by_subsets", "cluster_ref_labels",
                     "cluster_taxonomy_conflicts", "cluster_n_force_included", "cluster_min_identity_to_rep",
                     "cluster_first_iteration_min"]
        tree_set = pd.DataFrame(columns=["cluster_id", "protein_acc"] + rest + summ_cols)
        info.update({"n_input": 0, "n_clusters": 0, "n_own_leaf": 0, "singletons": 0, "largest_cluster": 0,
                     "seconds": 0.0, "empty_tree_set": True, "n_complete": 0, "n_leaves_not_complete": 0})
        return tree_set, members, info
    if enabled:
        work = paths.interim / f"redundancy_work_{tag}"
        fasta = work / "cluster_input.fasta"
        work.mkdir(parents=True, exist_ok=True)
        write_fasta(fasta, [(a, seqs[a]) for a in order])
        if rc["method"] == "mmseqs2":
            raw = pairs_mmseqs(fasta, work, rc["min_seq_id"], rc["coverage"], threads, rc["mmseqs_sensitivity"],
                               rc["mmseqs_max_seqs"], STEP, log)
            info["tool"] = f"MMseqs2 {tool_version('mmseqs')}"
            info["command"] = (f"mmseqs easy-search in in out tmp --min-seq-id {rc['min_seq_id']} -c {rc['coverage']} "
                               f"--cov-mode 0 -s {rc['mmseqs_sensitivity']} --max-seqs {rc['mmseqs_max_seqs']}")
        elif rc["method"] == "blast":
            raw = pairs_blast(fasta, work, rc["blast_evalue"], threads, STEP, log)
            info["tool"] = f"BLASTP {tool_version('blastp')}"
        else:
            sys.exit(f"unknown redundancy method {rc['method']}")
        pairs = filter_pairs(raw, float(rc["min_seq_id"]), float(rc["coverage"]))
        info.update({"n_raw_pairs": len(raw), "n_passing_pairs_nonself": len(pairs),
                     "min_seq_id": rc["min_seq_id"], "coverage": rc["coverage"], "method": rc["method"]})
        for f in work.iterdir():
            f.unlink()
        work.rmdir()
    else:
        pairs = pd.DataFrame(columns=["query", "target", "fident", "qcov", "tcov"])
    cl = greedy_cluster(order, pairs, own)
    rank = {a: i for i, a in enumerate(order)}
    reps = sorted(cl["representative"].unique(), key=rank.get)
    cid = {r: f"C{i + 1:05d}" for i, r in enumerate(reps)}
    cl["cluster_id"] = cl["representative"].map(cid)
    cl["is_representative"] = cl["protein_acc"] == cl["representative"]
    members = fs.drop(columns=["_len"]).rename(columns={"_complete": "complete_sequence"}).merge(
        cl, on="protein_acc", how="left")
    members["length_aa"] = [len(seqs[a]) for a in members["protein_acc"]]
    members = members.sort_values(["cluster_id", "is_representative", "protein_acc"],
                                  ascending=[True, False, True])
    lead = ["cluster_id", "representative", "is_representative", "protein_acc", "identity_to_rep",
            "member_coverage", "rep_coverage"]
    members = members[lead + [c for c in members.columns if c not in lead]]

    # Cluster summaries on the representative rows.
    g = members.groupby("cluster_id", sort=True)

    def col(c):
        return c if c in members.columns else None
    summ = pd.DataFrame({
        "cluster_id": list(g.groups.keys()),
        "cluster_n_members": g.size().values,
        "cluster_members": g["protein_acc"].apply(lambda s: ";".join(s)).values,
        "cluster_found_by_subsets": (g[col("found_by_subsets")].apply(join_unique).values
                                     if col("found_by_subsets") else ""),
        "cluster_ref_labels": g["ref_labels"].apply(join_unique).values,
        "cluster_taxonomy_conflicts": g.apply(lambda x: ";".join(x.loc[x["taxonomy_conflict"].astype(bool),
                                                                       "protein_acc"]), include_groups=False).values
        if "taxonomy_conflict" in members.columns else "",
        "cluster_n_force_included": g["force_included"].apply(lambda s: int(s.astype(bool).sum())).values,
        "cluster_min_identity_to_rep": g["identity_to_rep"].min().values,
        "cluster_first_iteration_min": (g[col("first_iteration_min")].apply(
            lambda s: min([int(x) for x in s if str(x).strip()], default="")).values
            if col("first_iteration_min") else ""),
    })
    tree_set = members[members["is_representative"]].drop(
        columns=["representative", "is_representative", "identity_to_rep", "member_coverage", "rep_coverage"]
    ).merge(summ, on="cluster_id", how="left")
    info.update({"n_input": len(fs), "n_clusters": len(reps), "n_own_leaf": len(own),
                 "singletons": int((summ["cluster_n_members"] == 1).sum()),
                 "largest_cluster": int(summ["cluster_n_members"].max()) if len(summ) else 0,
                 "seconds": round(time.time() - t0, 1),
                 "representative_priority": "force_included (reference structures) > reference structure > "
                                            "complete sequence (starts with M, no non-standard letter; USER "
                                            "2026-11-15) > RefSeq accession > longer sequence > accession (lexical)",
                 "n_complete": int(fs["_complete"].sum()),
                 "n_leaves_not_complete": int((~members.loc[members["is_representative"], "complete_sequence"]
                                               .astype(bool)).sum()),
                 "always_own_leaf": rc.get("always_own_leaf", [])})
    log.info("redundancy %s: %d sequences -> %d clusters (%d singletons, largest %d) in %.0fs",
             tag, len(fs), len(reps), info["singletons"], info["largest_cluster"], info["seconds"])
    return tree_set, members, info


# --------------------------------------------------------------------------- #
def annotation_keys(hits: pd.DataFrame, ann_path: Path) -> pd.Series:
    """Accession under which steps 05/06 annotated each hit (data/interim/annotation_input.tsv).

    annotation_input maps NCBI protein_acc -> hit_id; for UniParc hits the NCBI accession is
    ncbi_protein_acc_mapped. Fallbacks: ncbi_protein_acc_mapped, then the hit accession itself.
    """
    amap = {}
    if ann_path.exists():
        a = read_tsv(ann_path)
        for acc, hid in zip(a["protein_acc"], a["hit_id"]):
            for h in str(hid).split(";"):
                if h:
                    amap.setdefault(h, acc)
    mapped = (hits["ncbi_protein_acc_mapped"] if "ncbi_protein_acc_mapped" in hits.columns
              else pd.Series("", index=hits.index))
    return pd.Series([amap.get(h) or m or (h if not str(h).startswith("UPI") else "")
                      for h, m in zip(hits["protein_acc"], mapped)], index=hits.index)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--hits", default=str(INTERIM / "hits.tsv"))
    ap.add_argument("--hits-fasta", default=str(INTERIM / "hits_full.fasta"),
                    help="full-length sequences '>protein_acc' (used first if it exists)")
    ap.add_argument("--blastdb", nargs="+", default=[str(INTERIM / "blastdb_archaea")],
                    help="BLAST DB folder(s) holding archaea_nr, for sequences missing from --hits-fasta")
    ap.add_argument("--context", default=str(RESULTS / "annotation" / "genomic_context.tsv"))
    ap.add_argument("--annotation-input", default=str(INTERIM / "annotation_input.tsv"))
    ap.add_argument("--unmappable", default=str(INTERIM / "annotation_input_unmappable.tsv"))
    ap.add_argument("--sequence-qc", default=None,
                    help="per-hit sequence-QC table of step 04a (default: config qc_file of the QC stage)")
    ap.add_argument("--test-dir", default=None, help="TEST: write all outputs below this folder")
    ap.add_argument("--threads", type=int, default=int(cfg.get("tree_threads", 8)))
    args = ap.parse_args()
    paths = StepPaths.make(args.test_dir)
    paths.mkdirs()
    t0 = time.time()
    hits_path = abspath(args.hits)
    hits = read_tsv(hits_path)
    if hits["protein_acc"].duplicated().any():
        sys.exit("hits.tsv has duplicated protein_acc")
    hits_read = hits.copy()  # as read (for the check against lib.common.all_trees_excluded)
    log.info("input: %d sequences from %s", len(hits), rel(hits_path))
    missing_cols = warn_missing_columns(hits, OPTIONAL_HIT_COLS, "hits.tsv", log)
    if "length" not in hits.columns:
        hits["length"] = hits["slen"] if "slen" in hits.columns else ""
    hits["removed_at_stage"] = ""
    inputs = [hits_path, INTERIM / "reference_structures.tsv"]
    inputs += [abspath(st["excluded_file"]) for st in FCFG["stages"] if st.get("enabled") and st.get("excluded_file")]
    inputs += [check_step_list(st, hits_path) for st in FCFG["stages"]
               if st.get("enabled") and st.get("excluded_file") and st.get("excluded_file_manifest")]

    # Sequence-quality stage (USER 2026-11-15): its column is computed from the step-04a table with the config rules;
    # the table is refused unless it was computed from exactly this hits table and these sequences, with these rules.
    qc_reports = {}
    for st in sq.qc_stages(cfg):
        qc, qc_info = sq.load_checked(st, set(hits["protein_acc"]), hits_path=hits_path,
                                      fasta_path=abspath(args.hits_fasta), table=args.sequence_qc, log=log)
        by = qc.set_index("protein_acc")
        hits[st["column"]] = hits["protein_acc"].map(by["qc_call"])
        for c in ("qc_rules_failed", "qc_edge_group", "missing_nterm_estimate", "complete"):
            hits[f"sequence_qc_{c}" if not c.startswith("qc_") else f"sequence_{c}"] = hits["protein_acc"].map(by[c])
        qc_reports[st["name"]] = {**qc_info, **sq.rule_counts(qc, sq.rules_of(st)),
                                  "rule": sq.rule_text(sq.rules_of(st))}
        inputs += [p for p in (sq.table_path(st, args.sequence_qc), sq.find_manifest(sq.table_path(st, args.sequence_qc))[0])
                   if p and sq.lc.ROOT in Path(p).resolve().parents]

    # Annotation key (accession used by steps 05/06) and UniParc hits without an NCBI record.
    ann_path, unm_path = abspath(args.annotation_input), abspath(args.unmappable)
    hits["annot_key"] = annotation_keys(hits, ann_path)
    unmappable = set(read_tsv(unm_path)["hit_id"]) if unm_path.exists() else set()
    hits["no_ncbi_record"] = hits["protein_acc"].isin(unmappable)
    inputs += [p for p in (ann_path, unm_path) if p.exists()]
    log.info("annotation keys: %d/%d hits; %d UniParc hits without NCBI record",
             int((hits["annot_key"] != "").sum()), len(hits), int(hits["no_ncbi_record"].sum()))

    ctx_path = abspath(args.context)
    ctx_calls = {}
    if ctx_path.exists():
        ctx = read_tsv(ctx_path)
        if "archaellum_locus_call" in ctx.columns:
            ctx_calls = dict(zip(ctx["protein_acc"], ctx["archaellum_locus_call"]))
            hits["archaellum_locus_call"] = [ctx_calls.get(k, "") if k else "" for k in hits["annot_key"]]
            if {"window_truncated_left", "window_truncated_right"} <= set(ctx.columns):
                trunc = {a: truthy(l_) or truthy(r_) for a, l_, r_ in
                         zip(ctx["protein_acc"], ctx["window_truncated_left"], ctx["window_truncated_right"])}
                hits["locus_window_truncated"] = [trunc.get(k, "") if k else "" for k in hits["annot_key"]]
            log.info("genomic context: %d/%d hits have a locus call (%s)",
                     int((hits["archaellum_locus_call"] != "").sum()), len(hits), rel(ctx_path))
        inputs.append(ctx_path)
    else:
        log.warning("genomic context table %s not found (archaellum_locus stage cannot run)", rel(ctx_path))

    seqs, seq_src = load_sequences(hits["protein_acc"].tolist(), [abspath(args.hits_fasta)],
                                   [abspath(d) for d in args.blastdb], DB_NAME, STEP, paths.interim / "seq_work", log)
    try:
        (paths.interim / "seq_work").rmdir()
    except OSError:
        pass
    no_seq = [a for a in hits["protein_acc"] if a not in seqs]
    if no_seq:
        log.warning("%d hits have no sequence and are excluded: %s", len(no_seq), no_seq[:10])
        hits = hits[hits["protein_acc"].isin(seqs)].copy()
    lens = pd.to_numeric(hits["length"], errors="coerce")
    bad_len = [(a, int(n), len(seqs[a])) for a, n in zip(hits["protein_acc"], lens)
               if pd.notna(n) and n != len(seqs[a])]
    if bad_len:
        log.warning("%d sequences differ in length from the table: %s", len(bad_len), bad_len[:5])

    # ---- 1. filters on the whole set
    funnel_rows = [{"stage": "funnel_input", "n_sequences": len(hits),
                    "definition": f"sequences with a full-length sequence in {rel(hits_path)} (step-07 input; "
                                  "equals the last step-03b hits.tsv row unless sequences are missing)"}]
    kept, rows, stage_report, stage_tables = apply_filters(hits, paths)
    funnel_rows += rows
    # Exclusion stages (test not_in_set, e.g. exclude_lab_supplement): one extra row naming what was removed.
    for st in FCFG["stages"]:
        rep_ = stage_report.get(st["name"], {})
        if st.get("test") == "not_in_set" and rep_.get("enabled") and "n_removed" in rep_:
            rem_acc = hits.loc[hits["removed_at_stage"] == st["name"], "protein_acc"].tolist()
            rep_["removed_accessions"] = rem_acc
            i = next(k for k, r in enumerate(funnel_rows) if r["stage"] == f"filter_{st['name']}")
            funnel_rows.insert(i + 1, {
                "stage": f"filter_{st['name']}_removed", "n_sequences": len(rem_acc),
                "definition": f"of the sequences entering filter {st['name']}: removed ({st['column']} = "
                              + " or ".join(map(str, st["excluded"])) + "): " + ", ".join(rem_acc[:20])
                              + (" ..." if len(rem_acc) > 20 else "")})
            log.info("stage %s removed %d: %s", st["name"], len(rem_acc), rem_acc[:50])
            if st.get("qc_file"):  # sequence-quality stage: removals per rule (a sequence can fail several rules)
                rem = hits[hits["removed_at_stage"] == st["name"]]
                rules = sq.rules_of(st)
                by_rule = {c: int(rem["sequence_qc_rules_failed"].str.split(";").map(lambda x, c=c: c in x).sum())
                           for c in sq.RULE_CODES}
                by_group = rem["sequence_qc_edge_group"].value_counts().to_dict()
                rep_.update({"removed_by_rule_overlapping": by_rule, "removed_by_nterm_group": by_group,
                             "all_hits": qc_reports.get(st["name"], {})})
                txt = "; ".join(f"{sq.RULE_CODES[c].format(**rules)}: {n}" for c, n in by_rule.items() if n)
                funnel_rows.insert(i + 2, {
                    "stage": f"filter_{st['name']}_removed_by_rule", "n_sequences": len(rem_acc),
                    "definition": f"of the sequences removed by filter {st['name']}, per rule (a sequence can fail "
                                  f"several): {txt or 'none'}"})
                log.info("stage %s removed per rule %s; per N-terminus group %s", st["name"], by_rule, by_group)
    # The hits this run records as removed by an annotation-excluded stage must be exactly the set that the annotation
    # side (04b, 05, 09, 17; lib.common.all_trees_excluded) leaves out: otherwise the stage order is inconsistent.
    ann_names = {st["name"] for st in annotation_excluded_stages(cfg)}
    here = set(hits.loc[hits["removed_at_stage"].isin(ann_names), "protein_acc"])
    cfg_chk = copy.deepcopy(cfg)
    if args.sequence_qc:  # the check reads the same table as this run
        for st in sq.qc_stages(cfg_chk):
            st["qc_file"] = str(abspath(args.sequence_qc))
    lib_set = all_trees_excluded(hits_read, cfg_chk) & set(hits["protein_acc"])
    if here != lib_set:
        sys.exit(f"annotation-excluded hits differ between this run ({len(here)}) and lib.common.all_trees_excluded "
                 f"({len(lib_set)}): e.g. {sorted(here ^ lib_set)[:10]}; put the annotation-excluded stages first")
    log.info("annotation-excluded stages %s: %d hits (= lib.common.all_trees_excluded)", sorted(ann_names), len(here))
    loc_st = stage_report.get("archaellum_locus", {})
    if loc_st.get("n_removed"):
        rem = hits[hits["removed_at_stage"] == "archaellum_locus"]
        n_unm = int(rem["no_ncbi_record"].sum())
        n_nocall = int(((rem["archaellum_locus_call"] == "") & ~rem["no_ncbi_record"]).sum())
        calls = rem.loc[rem["archaellum_locus_call"] != "", "archaellum_locus_call"].value_counts().to_dict()
        if "locus_window_truncated" in rem.columns:  # absence not verifiable: window reaches a contig end
            for c in list(calls):
                n_tr = int(((rem["archaellum_locus_call"] == c) & (rem["locus_window_truncated"] == True)).sum())  # noqa: E712
                calls[c] = f"{calls[c]} (window truncated by contig end: {n_tr})" if n_tr else calls[c]
        loc_st["removed_breakdown"] = {"uniparc_without_ncbi_record": n_unm, "no_context_row": n_nocall, **calls}
        funnel_rows.append({"stage": "filter_archaellum_locus_removed_no_ncbi_record", "n_sequences": n_unm,
                            "definition": "of the sequences removed by the locus filter: UniParc-only hits without "
                                          "an NCBI record (no genomic context possible; kept only if force-included)"})
        funnel_rows.append({"stage": "filter_archaellum_locus_removed_by_call", "n_sequences": len(rem) - n_unm,
                            "definition": "of the sequences removed by the locus filter: other locus calls ("
                                          + ", ".join(f"{k} {v}" for k, v in calls.items())
                                          + (f", no context row {n_nocall}" if n_nocall else "") + ")"})
        log.info("locus filter removed %d: %s", len(rem), loc_st["removed_breakdown"])

    # Independent per-stage results for trees with their own stage list (config funnel.trees.<t>.stages,
    # plus the all-trees stages).
    explicit = sorted({s for tc in FCFG["trees"].values()
                       if tc.get("stages") is not None and not tc.get("membership_file") for s in tree_stages(tc)})
    stage_pass_columns(hits, explicit)

    # ---- 2. universe (hits + any reference structure absent from the hits) and per-tree membership
    uni, refs = build_universe(hits, seqs)
    if ctx_calls:
        add = uni["id_source"] == "added_not_in_hits"
        uni.loc[add, "archaellum_locus_call"] = [ctx_calls.get(k, "") for k in uni.loc[add, "annot_key"]]
    trees = FCFG["trees"]
    # USER 2026-11-15 (fresh run): a tree defined by a membership file that does not exist yet (the first 07 run, before
    # step 11) is skipped; earlier tree-set files of that tree are deleted so that nothing stale is left or reused.
    skipped = sorted(t for t, tc in trees.items()
                     if tc.get("membership_file") and not abspath(tc["membership_file"]).exists())
    for t in skipped:
        log.warning("tree %s SKIPPED: membership file %s does not exist yet (first run; run step 11, then step 07 "
                    "again)", t, trees[t]["membership_file"])
        for f in (f"tree_set_{t}.tsv", f"tree_set_{t}.fasta", f"tree_set_{t}_clusters.tsv"):
            if (paths.interim / f).exists():
                log.warning("deleting the earlier %s of the skipped tree", f)
                (paths.interim / f).unlink()
    trees = {t: tc for t, tc in trees.items() if t not in skipped}
    inputs += [abspath(tc["membership_file"]) for tc in trees.values() if tc.get("membership_file")]
    tree_rows, tree_reports = {}, {}
    for tname, tcfg in trees.items():
        tree_rows[tname], tree_reports[tname] = assemble_tree(uni, tname, tcfg)
    forced_union = set().union(*[set(t.loc[t["force_included"], "protein_acc"]) for t in tree_rows.values()])
    chk = uni[uni["protein_acc"].isin(forced_union)]
    chk, tax_report, tax_path = taxonomy_checks(chk, paths, args.threads)
    tax_cols = ["source_taxid", "source_domain", "taxonomy_conflict", "taxonomy_note", "taxonomy_evidence",
                "organism", "staxid"]
    tax_by = chk.set_index("protein_acc")[tax_cols].to_dict("index")

    def apply_tax(df: pd.DataFrame) -> pd.DataFrame:
        df = df.copy()
        for c in tax_cols:
            if c not in df.columns:
                df[c] = ""
            df[c] = [tax_by[a][c] if a in tax_by else v for a, v in zip(df["protein_acc"], df[c])]
        df["taxonomy_conflict"] = df["taxonomy_conflict"].map(lambda x: x is True or str(x) == "True")
        return df
    uni = apply_tax(uni)

    # Per-tree membership of every sequence and of every reference structure.
    for tname in list(tree_rows):
        t = apply_tax(tree_rows[tname])
        tree_rows[tname] = t
        memb = dict(zip(t["protein_acc"], t["force_included"].map(lambda f: "forced" if f else "by_class")))
        refs[f"in_tree_{tname}"] = refs["row_acc"].map(memb).fillna("")
        uni[f"in_tree_{tname}"] = uni["protein_acc"].map(memb).fillna("")
    removed = dict(zip(uni["protein_acc"], uni["removed_at_stage"]))
    refs["removed_at_stage"] = refs["row_acc"].map(removed).fillna("")
    ref_report = {
        "n_reference_structures": len(refs),
        "in_hits": int((refs["matched_hit"] != "").sum()),
        "absent_from_hits": refs.loc[refs["matched_hit"] == "", "id"].tolist(),
        "filter_outcome": dict(zip(refs["id"], refs["removed_at_stage"].replace("", "passed_all_filters"))),
        "in_tree": {t: refs[f"in_tree_{t}"].replace("", "not_in_tree").value_counts().to_dict() for t in trees},
    }
    log.info("reference structures: %d, %d in the hit set; per tree %s", ref_report["n_reference_structures"],
             ref_report["in_hits"], ref_report["in_tree"])
    force_path = paths.interim / "funnel_force_include.tsv"
    refs.drop(columns=["sequence", "digest"]).to_csv(force_path, sep="\t", index=False)
    fs_path = paths.interim / "funnel_filtered_set.tsv"
    uni.to_csv(fs_path, sep="\t", index=False)

    # ---- 3. per-tree redundancy reduction
    rc = FCFG["redundancy"]
    outputs = stage_tables + [force_path, fs_path] + ([tax_path] if tax_path else [])
    red_infos = {}
    for tname, t in tree_rows.items():
        rr = tree_reports[tname]
        tc = trees[tname]
        if tc.get("membership_file"):  # tree defined by a record list: one membership row, then leaves
            stale = (f"; STALE list: {rr['n_stale']} records dropped (not in the hit set or removed by an all-trees "
                     "stage; re-run step 11, then step 07)" if rr["n_stale"] else "")
            funnel_rows.append({"stage": f"tree_{tname}_membership_file", "n_sequences": rr["n_total"],
                                "definition": f"{tname} tree: exactly the records of {rr['membership_file']} "
                                              f"(column {rr['membership_column']}); no filters applied here and "
                                              f"nothing force-included; reference structures absent: "
                                              f"{', '.join(rr['reference_structures_absent']) or 'none'}{stale}"})
        else:
            any_cls = tc.get("best_ref_class") == "any"
            cls_txt = "any" if any_cls else " or ".join(tc["best_ref_class"])
            if rr.get("n_before_locus_filter") is not None:
                funnel_rows.append({"stage": f"tree_{tname}_before_locus_filter",
                                    "n_sequences": rr["n_before_locus_filter"],
                                    "definition": f"{tname} tree: best_ref_class {cls_txt}, passing all filters before "
                                                  "the archaellum_locus filter"})
            if tc.get("stages") is not None:  # tree with its own stage list (e.g. helix_all, archaellin_all)
                funnel_rows.append({"stage": f"tree_{tname}_passing_filters", "n_sequences": rr["n_by_reference_class"],
                                    "definition": f"{tname} tree: passing only the filter(s) {', '.join(rr['stages'])}; "
                                                  f"best_ref_class {cls_txt}"
                                                  + ("; reference class and locus are annotations only" if any_cls
                                                     else "; locus is an annotation only")})
            else:
                funnel_rows.append({"stage": f"tree_{tname}_after_locus_filter"
                                    if rr.get("n_before_locus_filter") is not None
                                    else f"tree_{tname}_by_reference_class", "n_sequences": rr["n_by_reference_class"],
                                    "definition": f"{tname} tree: best_ref_class {cls_txt}, passing all filters"})
            if rr["n_forced"]:
                why = "; ".join(f"{k} {v}" for k, v in rr["forced_by_reason"].items())
                funnel_rows.append({"stage": f"tree_{tname}_forced_reference", "n_sequences": rr["n_forced"],
                                    "definition": f"{tname} tree: force-included reference structures that the tree's "
                                                  f"filters or class would exclude ({why}): "
                                                  + ", ".join(rr["forced_references"])})
            funnel_rows.append({"stage": f"tree_{tname}_set", "n_sequences": rr["n_total"],
                                "definition": f"{tname} tree set before redundancy reduction: "
                                              f"{rr['n_by_reference_class']} passing the tree's filters + "
                                              f"{rr['n_forced']} force-included reference structures"
                                              + ("" if tc.get("references") else " (references not forced: "
                                                                                 "references: false)")})
        red_on = tree_redundancy_on(tc)
        ts, members, info = reduce_redundancy(t, seqs, paths, args.threads, tag=tname, enabled=red_on)
        red_infos[tname] = info
        rr["redundancy"] = red_on
        if not red_on:  # USER 2026-11-24 (archaellin: redundancy false): one leaf per sequence
            funnel_rows.append({"stage": f"tree_{tname}_leaves", "n_sequences": len(ts),
                                "definition": f"{tname} tree leaves: every sequence of the tree set is a leaf (no "
                                              f"redundancy reduction; config funnel.trees.{tname}.redundancy: false)"})
        elif red_on:
            funnel_rows.append({"stage": f"tree_{tname}_redundancy_{int(round(float(rc['min_seq_id']) * 100))}id",
                                "n_sequences": len(ts),
                                "definition": (f"{tname} tree leaves: one representative per cluster at >= "
                                               f"{rc['min_seq_id']:.0%} identity and >= {rc['coverage']:.0%} coverage "
                                               f"of both sequences ({rc['method']}; reference structures kept as own "
                                               "leaves)")})
        cl_path = paths.interim / f"tree_set_{tname}_clusters.tsv"
        ts_path = paths.interim / f"tree_set_{tname}.tsv"
        fa_path = paths.interim / f"tree_set_{tname}.fasta"
        members.to_csv(cl_path, sep="\t", index=False)
        ts.to_csv(ts_path, sep="\t", index=False)
        write_fasta(fa_path, [(a, seqs[a]) for a in ts["protein_acc"]])
        outputs += [ts_path, fa_path, cl_path]
        rr["n_leaves"] = len(ts)
        exp = tc.get("expected_n_leaves")
        if exp is not None and len(ts) != int(exp):  # USER 2026-11-24 "the tree should have 6943 leaves" (check)
            sys.exit(f"tree {tname}: {len(ts)} leaves, config funnel.trees.{tname}.expected_n_leaves = {exp}")
        if exp is not None:
            log.info("tree %s: %d leaves = expected_n_leaves (config)", tname, len(ts))

    funnel_path = paths.funnel / "funnel_counts.tsv"
    fresh_funnel_base(funnel_path, len(hits_read))
    for t in skipped:
        funnel_rows.append({"stage": f"tree_{t}_skipped", "n_sequences": 0,
                            "definition": f"{t} tree not built in this run: its membership file "
                                          f"{FCFG['trees'][t]['membership_file']} does not exist yet (run step 11, then "
                                          "step 07 again)"})
    funnel_all = append_funnel_rows(funnel_path, funnel_rows, SCRIPT)
    for r in funnel_rows:
        log.info("funnel  %-48s %7d  %s", r["stage"], r["n_sequences"], r["definition"][:160])
    stats = {
        "n_input": len(hits), "hits_without_sequence": no_seq, "length_mismatches": bad_len[:50],
        "sequence_sources": pd.Series(list(seq_src.values())).value_counts().to_dict(),
        "missing_optional_columns": missing_cols, "n_annotation_key": int((hits["annot_key"] != "").sum()),
        "n_no_ncbi_record": int(hits["no_ncbi_record"].sum()), "stages": stage_report,
        "n_passing_filters": len(kept), "trees": tree_reports, "reference_structures": ref_report,
        "taxonomy": tax_report, "redundancy": red_infos, "sequence_qc": qc_reports,
        "annotation_excluded_hits": len(here), "trees_skipped_no_membership_file": skipped,
        "funnel_rows_written": funnel_rows, "funnel_counts_all_rows": len(funnel_all),
        "seconds": round(time.time() - t0, 1),
    }
    write_step_manifest(
        STEP if not paths.test else f"{STEP}_test",
        params={"funnel": FCFG, "hits": rel(hits_path), "blastdb": [rel(abspath(d)) for d in args.blastdb],
                "threads": args.threads, "test_dir": args.test_dir,
                "mmseqs": tool_version("mmseqs") if rc["method"] == "mmseqs2" else None,
                "annotation_join": "hits.protein_acc -> annotation_input.tsv (hit_id -> NCBI protein_acc); "
                                   "fallback ncbi_protein_acc_mapped"},
        inputs=inputs,
        outputs=outputs + [funnel_path],
        stats=stats, requests=True,
        notes=["Funnel settings: user decisions 2026-10-19 (config funnel.*).",
               "USER 2026-11-15 (standalone rebase on the Alignment.aln seed): no lab supplement stage; stage "
               "exclude_multi_copy_helix removes the hits with >= 2 counted base-helix copies (step 17 list, checked "
               "against the step-17 manifest); exclude_curated_artefacts has an empty list; reference class archaellin "
               "only (no duf tree).",
               "USER 2026-11-01/2026-11-15: the lab list is not used: no forced inclusion of lab proteins, no "
               "taxonomy override, no lab priority in clustering.",
               "USER 2026-11-15: stage exclude_curated_artefacts removes the protein records listed in "
               "config/curated_exclusions.tsv from every tree (empty since the rebase); they would keep their genomic "
               "context (exclude_from_annotation: false).",
               "USER 2026-11-15: stage exclude_incomplete_sequences = the sequence-quality filter on the PSI-BLAST output "
               "('Strict: intact N-terminus'; metrics from step 04a, rules config qc_rules, re-evaluated here; the "
               "table was checked against the sha256 of the hits table and sequences read here); removed from every "
               "tree and from the annotation side (exclude_from_annotation: true). Representative priority 'Prefer "
               "complete': complete sequences (start with M, no non-standard letter) before RefSeq.",
               "funnel_counts.tsv: rows with script == '07_funnel_filter.py' are replaced on each run.",
               "USER 2026-11-24: one tree (archaellin: all archaellin-class sequences, no FlaH-locus filter, no "
               "redundancy reduction); the archaellum_locus stage is disabled (annotation only)."],
    )
    stale = {t: r["n_stale"] for t, r in tree_reports.items() if r.get("n_stale")}
    if stale:
        log.warning("STALE membership lists %s: re-run step 11, then step 07", stale)
    if skipped:
        log.warning("trees skipped (no membership file yet): %s: run step 11, then step 07", skipped)
    log.info("done: %d input -> %d passing filters -> %s (%.0fs)", len(hits), len(kept),
             {t: f"{r['n_total']} seqs / {r['n_leaves']} leaves" for t, r in tree_reports.items()},
             time.time() - t0)


if __name__ == "__main__":
    main()
