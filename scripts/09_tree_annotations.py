"""Step 09: per-leaf annotation table of the tree (one CSV; no iTOL files since 2026-11-24).

USER 2026-11-24: "if we don't use the itol files anymore you can delete those too" (all tree figures are drawn in
Python by steps 14, 14b and 14c). This step replaces scripts/09_itol.py (superseded; it wrote iTOL v6 dataset files
to results/itol/<tree>/, deleted on 2026-11-24, logs/single_tree_2026-11-24_deleted_paths.tsv). It writes ONE table
with every annotation those files carried, as plain values; the figure steps derive categories, colours, branch
colours (junction rule), structure circles and hover text from it with lib/leaf_annotations.py (colours:
lib/tree_helpers.py). Column definitions: docs/RESULT_TABLES.md.

Usage (from project root):
    env\\Scripts\\python.exe scripts\\09_tree_annotations.py --tree archaellin
    env\\Scripts\\python.exe scripts\\09_tree_annotations.py --tandem-only   # tandem table only (before steps 17 and 11)
    env\\Scripts\\python.exe scripts\\09_tree_annotations.py --tree archaellin --compare-itol results/itol/archaellin
        (one-off check of 2026-11-24: the table + lib/leaf_annotations.py reproduce the iTOL files of the superseded
        09_itol.py for the same tree, leaf by leaf, branch by branch and popup by popup; results in the manifest)

Inputs
    results/tree/<tree>/archaellins_full.nwk (+ .midpoint.nwk for --compare-itol), leaf_map.tsv (step 08)
    data/interim/tree_set_<tree>.tsv, tree_set_<tree>_clusters.tsv (step 07)
    results/annotation/genomic_context.tsv (05), neighbourhood_genes.tsv (05), ecology.tsv (06), joined by the
        annotation key of step 07 (annot_key), else protein_acc, else ncbi_protein_acc_mapped; data/interim/hits_meta.tsv
        (04; kingdom/phylum/organism fallback), data/interim/reference_structures.tsv (01)
    step 11's table (config motility_annotation.table) for the tree of config motility_annotation.tree; the step stops
        unless results/manifests/11_archaellin_motility_table.json records the current tree set, the tandem table this
        run writes and the table itself (production order 07 -> 11 -> 08 -> 09)
    config inputs.structure_clusters (Foldseek clusters of the cut extra domains; read only; read by the shared loader
        lib.cluster_list.load_cluster_list; USER 2026-12-02 input/archellins_280plus_table_filtered.xlsx, one row per
        protein: upi + Cluster_ID, 96 clusters, 430 members; until 2026-12-02 input/clusters_with_ids_updated.xlsx, one
        row per cluster). Checks (stop on failure): the loader's counts (config inputs.structure_clusters_expected
        n_members / n_clusters), every member on a tree leaf (members_on_tree), and the domains placed on leaves per
        cluster (leaf-table columns) = the list's rows per cluster. Members mapped to hits by lib.leaf_annotations.map_members
        (UniParc ID / NCBI accession without version against data/interim/hits.tsv and the search database's
        identical-sequence groups data/interim/blastdb_archaea/identical_groups.tsv.gz; other IDs and a cross-check
        through results/tables/cut_domains_id_map.csv and cut_domains_folder_files.csv, step 15, read only; hits not in
        the tree: data/interim/funnel_filtered_set.tsv; non-hits: the PSI-BLAST output data/raw/psiblast_local/)
Niche (USER 2026-11-29, "unknown and no data should be the same niche category"): leaves without a niche call (UniParc-
only sequences without an NCBI record, no step-06 row) get niche 'Unknown', like genomes without niche evidence, and
niche_evidence_level 'no NCBI record' (NICHE_NO_RECORD; 'none' = an NCBI record without evidence); no leaf has a blank
niche (checked). Kingdom 'no data' is unchanged.

Outputs
    results/tables/tree_leaf_annotations.csv          one row per leaf (lib.leaf_annotations.leaf_table_path)
    results/tables/structural_cluster_members_on_trees.csv   one row per cluster member: hit, status and leaf per
        tree (written by step 14b until 2026-11-24)
    data/interim/tandem_archaellins.tsv               tandem-archaellin table (also --tandem-only; read by 11 and 17)
    results/manifests/09_tree_annotations_<tree>.json (--tandem-only: 09_tree_annotations_tandem_table.json)

Tandem table. Written by --tandem-only right after steps 05/06 (it depends only on the hits, step 05's neighbourhood
and the annotation input, not on any tree), so steps 17 and 11 read the table of the current run; each per-tree run
rewrites the same table. The hits left out as neighbour-archaellin evidence are lib.common.all_trees_excluded (the
annotation-excluded funnel stages; step 07 checks that its own removals by those stages are exactly this set).
Leaves are cluster representatives (step 07); since USER 2026-11-24 the archaellin tree has no redundancy reduction,
so every sequence is a leaf (the cluster columns are written only for a tree with redundancy reduction).
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import Phylo

sys.path.insert(0, str(Path(__file__).parent))
import lib.leaf_annotations as la  # noqa: E402
from lib.cluster_list import load_cluster_list  # noqa: E402  (2026-12-02: one loader for the cluster list)
from lib.common import (INTERIM, MANIFESTS, RESULTS, ROOT, all_trees_excluded, annotation_exclusion_files,  # noqa: E402
                        get_logger, load_config, read_csv_table, sha256_file, write_csv, write_step_manifest)
from lib.tree_helpers import (TANDEM_DEFINITION, abspath, lookup, read_tsv, rel, tandem_archaellins,  # noqa: E402
                              tree_base, truthy, warn_missing_columns)

STEP = "09_tree_annotations"
log = get_logger(STEP)
cfg = load_config()
ACFG = la.annotation_cfg(cfg)
LONG_AA = int(cfg["hits"]["long_length_flag_aa"])
NICHE_NO_RECORD = "no NCBI record"   # niche_evidence_level of the leaves without a niche call (niche 'Unknown'; USER 2026-11-29)
MEMBER_TABLE = RESULTS / "tables" / "structural_cluster_members_on_trees.csv"


def load_annotation(path: Path, what: str, cols: list[str]) -> pd.DataFrame:
    if not path.exists():
        log.warning("%s table %s not found: its columns will be empty", what, rel(path))
        return pd.DataFrame(columns=["protein_acc"])
    df = read_tsv(path).drop_duplicates("protein_acc")
    warn_missing_columns(df, cols, what, log)
    return df


def write_tandem_table(td_path: Path, neigh_path: Path) -> tuple[pd.DataFrame, dict, str]:
    """data/interim/tandem_archaellins.tsv from step 05's neighbourhood table (lib.tree_helpers.tandem_archaellins).
    Hits of the annotation-excluded funnel stages (lib.common.all_trees_excluded) are not hits here (USER 2026-11-15).
    Hits removed from the trees only (exclude_multi_copy_helix, exclude_curated_artefacts) stay hits: their genes count
    as neighbour archaellins."""
    gcfg = cfg.get("genomic_context", {})
    nterm_e = float(gcfg.get("archaellin_nterm_high_conf_evalue", 1e-10))
    max_gap = int(gcfg.get("archaellin_cluster_max_gap_genes", 2))
    tandem_def = TANDEM_DEFINITION.format(nterm_e=nterm_e, gap=max_gap)
    hits_t = read_tsv(INTERIM / "hits.tsv")
    dropped = all_trees_excluded(hits_t, cfg)
    hits_t = hits_t[~hits_t["protein_acc"].isin(dropped)]
    td, td_stats = tandem_archaellins(neigh_path, hits_t, read_tsv(INTERIM / "annotation_input.tsv"), nterm_e, max_gap)
    td_stats["hits_excluded_by_all_trees_stages"] = sorted(dropped)
    td.to_csv(td_path, sep="\t", index=False)
    log.info("tandem archaellins: %s", {k: v for k, v in td_stats.items() if k != "hits_excluded_by_all_trees_stages"})
    return td, td_stats, tandem_def


def tandem_only(neigh_path: Path) -> None:
    td_path = INTERIM / "tandem_archaellins.tsv"
    td, td_stats, tandem_def = write_tandem_table(td_path, neigh_path)
    write_step_manifest(f"{STEP}_tandem_table",
                        params={"mode": "--tandem-only", "tandem_archaellin_definition": tandem_def},
                        inputs=[neigh_path, INTERIM / "hits.tsv", INTERIM / "annotation_input.tsv",
                                *annotation_exclusion_files(cfg)],
                        outputs=[td_path], stats={"n_rows": len(td), "neighbourhood_stats": td_stats})


def check_step11(cl_path: Path, td_path: Path, mem_path: Path, accs: list[str], mem: dict) -> dict:
    """Step 11 must describe the current tree set, the tandem table just written and its own table (07 -> 11 -> 09)."""
    m11 = json.loads((MANIFESTS / "11_archaellin_motility_table.json").read_text(encoding="utf-8"))
    ins = {d_["path"].replace("\\", "/"): d_.get("sha256") for d_ in m11["inputs"]}
    outs = {d_["path"].replace("\\", "/"): d_.get("sha256") for d_ in m11["outputs"]}
    for what, path, rec in (("tree set", cl_path, ins), ("tandem table", td_path, ins), ("motility table", mem_path, outs)):
        if rec.get(rel(path)) != sha256_file(path):
            sys.exit(f"step 11 manifest: {rel(path)} ({what}) differs from the file step 11 used/wrote: re-run step 11, "
                     "then this step")
    if set(mem) != set(accs):
        sys.exit(f"{rel(mem_path)}: records differ from the tree leaves ({len(set(mem) ^ set(accs))}): re-run step 11")
    return {"step11_manifest": "results/manifests/11_archaellin_motility_table.json",
            "same_tree_set_tandem_table_and_table": True, "records_equal_leaves": True}


# --------------------------------------------------------------------------- #
def build_table(tree: str, neigh_path: Path, ctx_path: Path, eco_path: Path, meta_path: Path) -> tuple:
    tdir = RESULTS / "tree" / tree
    nwk = tdir / f"{tree_base(tree)}.nwk"
    tree_leaves = {c.name for c in Phylo.read(nwk, "newick").get_terminals()}
    lm = read_tsv(tdir / "leaf_map.tsv")
    if set(lm["leaf_id"]) != tree_leaves:
        sys.exit("leaf_map.tsv and the tree have different leaves")
    ts_path, cl_path = INTERIM / f"tree_set_{tree}.tsv", INTERIM / f"tree_set_{tree}_clusters.tsv"
    ts = read_tsv(ts_path).drop_duplicates("protein_acc")
    members = read_tsv(cl_path)
    tcfg = cfg["funnel"]["trees"][tree]
    clustered = bool(cfg["funnel"]["redundancy"].get("enabled", True) if tcfg.get("redundancy") is None
                     else tcfg.get("redundancy"))
    ctx = load_annotation(ctx_path, "genomic_context", ["archaellum_locus_call", "flaH_dist_bp", "flaI_dist_bp",
                                                        "flaJ_dist_bp", "che_closest_gene", "che_closest_dist_bp",
                                                        "n_che_genes_window", "flaI_walkerA_exact",
                                                        "n_other_archaellins_window"])
    eco = load_annotation(eco_path, "ecology", ["kingdom", "phylum", "niche_category_4", "genome_source",
                                                "niche_evidence", "habitat"])
    meta = read_tsv(meta_path) if meta_path.exists() else pd.DataFrame(columns=["protein_acc"])
    refs = read_tsv(INTERIM / "reference_structures.tsv")
    ref_status = dict(zip(refs["ref_label"], refs["status"]))
    ref_pdb = dict(zip(refs["ref_label"], refs["pdb_ids"]))
    for lab in ACFG.get("reference_status_both", {}):
        ref_status[lab] = "both"
    mot = cfg.get("motility_annotation", {})
    mem_path = ROOT / mot["table"] if mot.get("tree") == tree else None
    if mem_path and not mem_path.exists():
        sys.exit(f"{rel(mem_path)} not found: run step 11 (after step 07) first")
    MEMT = read_tsv(mem_path).drop_duplicates("record_id").set_index("record_id").to_dict("index") if mem_path else {}

    d = lm[["leaf_id", "protein_acc"]].merge(ts, on="protein_acc", how="left", suffixes=("", "_ts")).fillna("")
    blank = pd.Series([""] * len(d))
    keys = [[k, a, m] for k, a, m in zip(d.get("annot_key", blank), d["protein_acc"],
                                         d.get("ncbi_protein_acc_mapped", blank))]
    C, E, M = lookup(ctx, keys), lookup(eco, keys), lookup(meta, keys)
    td_path = INTERIM / "tandem_archaellins.tsv"
    if not neigh_path.exists():
        sys.exit(f"{rel(neigh_path)} not found: run step 05 first")
    td, td_stats, tandem_def = write_tandem_table(td_path, neigh_path)
    TD = lookup(td, keys)
    mot_check = check_step11(cl_path, td_path, mem_path, d["protein_acc"].tolist(), MEMT) if mem_path else {}
    g = lambda recs, i, c: str(recs[i].get(c, "")).strip()  # noqa: E731
    col = lambda c: d[c].tolist() if c in d.columns else [""] * len(d)  # noqa: E731

    # structural clusters of the cut extra domains (moved from step 14b, 2026-11-24)
    sc_csv = ROOT / cfg["inputs"]["structure_clusters"]
    cl = load_cluster_list(sc_csv, cfg)      # 2026-12-02: one row per protein (upi, Cluster_ID); counts checked
    sc_facts = {k: v for k, v in cl.facts.items() if k != "n_members_per_cluster"}
    clusters = cl.clusters
    mt, mt_info = la.map_members(clusters, cfg)
    leaf_sc = la.leaf_struct_columns(mt, tree)
    log.info("structural clusters: %s (%d clusters, %d members); %s", rel(sc_csv), len(clusters), len(mt),
             {k: mt_info["stats"][k] for k in ("member_id_type", "match_basis", f"status_{tree}")})
    # 2026-12-02 checks: member table = the list (rows per cluster), members on tree leaves, domains on leaves per cluster
    if Counter(mt["structural_cluster"].astype(int)) != Counter(cl.counts) or \
            sorted(mt["member"].str.lower()) != sorted(m.lower() for m in cl.members):
        sys.exit("structural cluster member table differs from the cluster list (members or rows per cluster)")
    on_tree = mt[f"status_{tree}"].isin(["leaf_representative", "in_leaf_cluster"])
    exp_on = (cfg["inputs"].get("structure_clusters_expected") or {}).get("members_on_tree")
    if exp_on is not None and int(on_tree.sum()) != int(exp_on):
        sys.exit(f"{int(on_tree.sum())} of {len(mt)} cluster members are on the tree, config "
                 f"inputs.structure_clusters_expected.members_on_tree {exp_on}; off the tree: "
                 f"{dict(zip(mt.loc[~on_tree, 'member'], mt.loc[~on_tree, f'status_{tree}']))}")
    placed = Counter()
    for cs, ns in leaf_sc.values():
        for c_, n_ in zip(cs.split(";"), ns.split(";")):
            placed[int(c_)] += int(n_)
    on_per_cluster = Counter(mt.loc[on_tree, "structural_cluster"].astype(int))
    if placed != on_per_cluster or (bool(on_tree.all()) and placed != Counter(cl.counts)):
        sys.exit("domains placed on leaves per cluster differ from the member table / the cluster list")
    sc_checks = {"n_members": len(mt), "n_clusters": len(clusters), "members_on_tree": int(on_tree.sum()),
                 "all_members_on_tree": bool(on_tree.all()),
                 "rows_per_cluster_equal_list": True, "domains_on_leaves_per_cluster_equal_list": bool(on_tree.all()),
                 "expected": cfg["inputs"].get("structure_clusters_expected")}
    log.info("CHECK structural clusters: %s", sc_checks)

    def presence(i: int, gene: str) -> str:   # '' = not determined (no locus call); 'yes' / 'no'
        call = g(C, i, "archaellum_locus_call")
        if call in ("", "not_determined"):
            return ""
        return "yes" if g(C, i, f"{gene}_dist_bp") != "" else "no"

    def window_status(i: int) -> str:
        if not C[i]:
            return ""
        if g(C, i, "region_status") and g(C, i, "region_status") != "ok":
            return "no genomic location"
        if truthy(g(C, i, "window_truncated_left")) or truthy(g(C, i, "window_truncated_right")):
            return "window truncated by contig end"
        return "complete window"

    def hij_cat(i: int, wst: str) -> str:
        if (not C[i] or g(C, i, "archaellum_locus_call") in ("", "not_determined")
                or (g(C, i, "region_status") and g(C, i, "region_status") != "ok")):
            return "not determined / no genome record"
        n = sum(1 for x in la.HIJ if g(C, i, f"{x}_dist_bp") != "")
        if n:
            return {3: "H+I+J", 2: "2 of 3", 1: "1 of 3"}[n]
        return ("none (contig ends inside window)" if wst == "window truncated by contig end"
                else "none (full window examined)")

    rows = []
    for i in range(len(d)):
        r = d.iloc[i]
        acc, lf = r["protein_acc"], r["leaf_id"]
        wst = window_status(i)
        labs = [x for x in str(r.get("ref_labels", "")).split(";") if x]
        dists = {x: g(C, i, f"{x}_dist_bp") for x in la.FLA_GENES}
        hij_d = [float(dists[x]) for x in la.HIJ if dists[x] != ""]
        length = r.get("length_aa", "")
        tdr = TD[i]
        mr = MEMT.get(acc, {})
        sc = leaf_sc.get(lf, ("", ""))
        row = {
            "leaf_id": lf, "protein_acc": acc, "identical_accessions": r.get("identical_accessions", ""),
            "ncbi_protein_acc_mapped": r.get("ncbi_protein_acc_mapped", ""), "upi": r.get("upi", ""),
            "annot_key": r.get("annot_key", ""), "id_source": r.get("id_source", ""),
            "organism": g(E, i, "organism") or r.get("organism", "") or g(M, i, "organism"),
            "taxid": g(E, i, "taxid") or r.get("staxid", ""),
            "kingdom": g(E, i, "kingdom") or g(M, i, "kingdom"), "phylum": g(E, i, "phylum") or g(M, i, "phylum"),
            "niche": g(E, i, "niche_category_4"), "habitat": g(E, i, "habitat"),
            "niche_evidence_level": g(E, i, "niche_evidence_level"), "niche_evidence": g(E, i, "niche_evidence"),
            "genome_source": g(E, i, "genome_source"),
            "length_aa": length, "length_ge_280": "" if not str(length).isdigit() else
            ("yes" if int(length) >= LONG_AA else "no"),
            "best_ref_class": r.get("best_ref_class", ""), "best_evalue": r.get("best_evalue", ""),
            "first_iteration_included": r.get("first_iteration_included", ""),
            "first_iteration_min": r.get("cluster_first_iteration_min", "") or r.get("first_iteration_min", ""),
            "archaellum_locus_call": g(C, i, "archaellum_locus_call"), "locus_HIJ": hij_cat(i, wst),
            **{f"{x}_present": presence(i, x) for x in la.FLA_GENES},
            **{f"{x}_dist_bp": dists[x] for x in la.FLA_GENES},
            "min_dist_flaHIJ_bp": f"{min(hij_d):g}" if hij_d else "",
            "flaI_walkerA_exact": g(C, i, "flaI_walkerA_exact"),
            "locus_window": wst,
            "window_truncated_side": "/".join(x for x, c in (("left", "window_truncated_left"),
                                                            ("right", "window_truncated_right"))
                                              if truthy(g(C, i, c))),
            "n_che_core_window": g(C, i, "n_che_core_window"), "n_che_genes_window": g(C, i, "n_che_genes_window"),
            "che_closest_gene": g(C, i, "che_closest_gene"), "che_closest_dist_bp": g(C, i, "che_closest_dist_bp"),
            "n_other_archaellins_window": g(C, i, "n_other_archaellins_window"),
            "tandem_archaellin": ("" if presence(i, "flaH") == "" or not tdr else
                                  ("yes" if int(tdr["tandem_cluster_size"]) >= 2 else "no")),
            "archaellin_cluster_size": tdr.get("tandem_cluster_size", "") if tdr else "",
            "adjacent_archaellins": tdr.get("adjacent_archaellins", "") if tdr else "",
            "n_window_archaellins": tdr.get("n_window_archaellins", "") if tdr else "",
            **{c: mr.get(c, "") for c in ("has_FlaH_locus", "has_tandem_archaellin", "has_chemotaxis_gene",
                                          "FlaH_locus_status", "tandem_archaellin_status", "chemotaxis_gene_status",
                                          "criteria_combination", "window_status", "locus_HIJ_class")},
            "ref_labels": r.get("ref_labels", ""),
            "structure_status": la.structure_status(labs, ref_status),
            "structure_label": " / ".join(la.structure_caption(x, ref_status, ACFG.get("reference_status_both", {}))
                                          for x in labs),
            "structure_pdb_ids": ";".join(ref_pdb.get(x, "") for x in labs if ref_pdb.get(x, "")),
            "structural_clusters": sc[0], "structural_cluster_n_domains": sc[1],
            "force_included": r.get("force_included", ""), "force_reason": r.get("force_reason", ""),
            "taxonomy_conflict": r.get("taxonomy_conflict", ""), "source_domain": r.get("source_domain", ""),
            "taxonomy_note": r.get("taxonomy_note", ""), "taxonomy_evidence": r.get("taxonomy_evidence", ""),
        }
        if clustered:  # only for a tree with redundancy reduction (none since USER 2026-11-24)
            row.update({"cluster_id": r.get("cluster_id", ""), "cluster_n_members": r.get("cluster_n_members", "1"),
                        "cluster_members": r.get("cluster_members", ""),
                        "cluster_ref_labels": r.get("cluster_ref_labels", ""),
                        "cluster_taxonomy_conflicts": r.get("cluster_taxonomy_conflicts", "")})
        rows.append(row)
    df = pd.DataFrame(rows)
    # USER 2026-11-29: "unknown and no data should be the same niche category". A leaf without a niche call (a
    # UniParc-only sequence without an NCBI record, so step 06 has no row) gets niche 'Unknown' like a genome without
    # niche evidence; niche_evidence_level keeps the reason (NICHE_NO_RECORD; 'none' = record, no evidence).
    no_niche = df["niche"].eq("")
    if (df.loc[no_niche, ["niche_evidence_level", "habitat", "niche_evidence", "ncbi_protein_acc_mapped"]] != "").any(
            axis=None):
        sys.exit("leaves without a niche call that have niche evidence or an NCBI record: check step 06")
    df.loc[no_niche, "niche_evidence_level"] = NICHE_NO_RECORD
    df.loc[no_niche, "niche"] = "Unknown"
    if df["niche"].eq("").any():
        sys.exit("leaves with a blank niche")
    if clustered and len(members):  # niches of the members of each leaf's cluster
        eco_idx = eco.set_index("protein_acc")["niche_category_4"].to_dict() if "niche_category_4" in eco.columns else {}
        mkey = dict(zip(members["protein_acc"], members.get("annot_key", members["protein_acc"])))
        mem_by_cl = members.groupby("cluster_id")["protein_acc"].apply(list).to_dict()
        df["cluster_member_niches"] = [", ".join(f"{k} {v}" for k, v in pd.Series(
            [eco_idx.get(mkey.get(m, m), "") or eco_idx.get(m, "") or "no data" for m in mem_by_cl.get(c, [])])
            .value_counts().items()) for c in df["cluster_id"]]
    info = {"niche_no_record_to_unknown": int(no_niche.sum()),
            "tree": tree, "nwk": nwk, "tree_leaves": tree_leaves, "clustered": clustered, "mem_path": mem_path,
            "mot_check": mot_check, "td_path": td_path, "td_stats": td_stats, "tandem_def": tandem_def,
            "inputs": [nwk, tdir / "leaf_map.tsv", ts_path, cl_path, sc_csv]
            + [p for p in mt_info["inputs"] if p not in (ts_path, cl_path, tdir / "leaf_map.tsv")]
            + [p for p in (ctx_path, eco_path, meta_path, neigh_path, INTERIM / "reference_structures.tsv", mem_path)
               if p and p.exists()],
            "member_table": mt, "n_struct_clusters": len(clusters), "struct_file": sc_facts,
            "struct_mapping": mt_info["stats"], "struct_checks": sc_checks}
    return df, info


# --------------------------------------------------------------------------- #
# One-off check against the iTOL files of the superseded scripts/09_itol.py (2026-11-24)
# --------------------------------------------------------------------------- #
def _itol_rows(path: Path) -> tuple[dict, dict]:
    rows, header, data = {}, {}, False
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.strip() == "DATA":
            data = True
            continue
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if data:
            rows.setdefault(f[0], []).append(f[1:])
        else:
            header[f[0]] = f[1:]
    return rows, header


def compare_itol(df: pd.DataFrame, itol: Path, tree: str) -> dict:
    """Every per-leaf value, legend, branch colour and popup of the iTOL files vs the table + lib.leaf_annotations."""
    from lib.tree_helpers import REF_STATUS_COLOURS
    res, bad = {}, {}
    views = la.leaf_views(df, cfg)
    leaves = df["leaf_id"].tolist()
    by = df.set_index("leaf_id")
    strips = {"colorstrip_niche.txt": "niche", "colorstrip_kingdom.txt": "kingdom", "colorstrip_phylum.txt": "phylum",
              "colorstrip_protein_class.txt": "protein_class", "colorstrip_locus_call.txt": "locus_call",
              "colorstrip_locus_HIJ.txt": "locus_HIJ", "colorstrip_locus_window.txt": "locus_window",
              "colorstrip_genome_source.txt": "genome_source", "colorstrip_id_source.txt": "id_source",
              "colorstrip_motility_criteria.txt": "motility_criteria", "colorstrip_motility_FlaH.txt": "motility_FlaH",
              "colorstrip_motility_tandem.txt": "motility_tandem",
              "colorstrip_motility_chemotaxis.txt": "motility_chemotaxis"}
    for fname, key in strips.items():
        rows, head = _itol_rows(itol / fname)
        v = views[key]
        lab = dict(zip(leaves, v["labels"]))
        col = dict(v["legend"])
        diff = [lf for lf in leaves if rows[lf][0][1] != lab[lf] or rows[lf][0][0].upper() != col[lab[lf]]]
        leg_same = list(zip(head["LEGEND_LABELS"], [c.upper() for c in head["LEGEND_COLORS"]])) == v["legend"]
        res[fname] = {"leaves": len(rows), "leaves_differing": len(diff), "legend_identical": leg_same}
        if diff or not leg_same or set(rows) != set(leaves):
            bad[fname] = diff[:5]
    for fname, key in (("binary_tandem_archaellin.txt", "tandem"), ("binary_length_ge_280.txt", "length280")):
        rows, _ = _itol_rows(itol / fname)
        m = {"1": "yes", "0": "no", "-1": la.NO_DATA_LABEL}
        lab = dict(zip(leaves, views[key]["labels"]))
        diff = [lf for lf in leaves if m[rows[lf][0][0]] != lab[lf]]
        res[fname] = {"leaves": len(rows), "leaves_differing": len(diff)}
        if diff:
            bad[fname] = diff[:5]
    pres = lambda lf, x: {"yes": "1", "no": "0", "": "-1"}[by.at[lf, f"{x}_present"]]  # noqa: E731
    for fname, genes in (("binary_HIJ.txt", la.HIJ), ("binary_accessory_genes.txt", la.ACCESSORY)):
        rows, _ = _itol_rows(itol / fname)
        diff = [lf for lf in leaves if rows[lf][0] != [pres(lf, x) for x in genes]]
        res[fname] = {"leaves": len(rows), "leaves_differing": len(diff)}
        if diff:
            bad[fname] = diff[:5]
    rows, _ = _itol_rows(itol / "binary_chemotaxis.txt")
    diff = [lf for lf in leaves if rows[lf][0] != (["-1", "-1"] if pres(lf, "flaH") == "-1" else
                                                    [str(int(float(by.at[lf, c] or 0) >= 1))
                                                     for c in ("n_che_core_window", "n_che_genes_window")])]
    res["binary_chemotaxis.txt"] = {"leaves": len(rows), "leaves_differing": len(diff)}
    if diff:
        bad["binary_chemotaxis.txt"] = diff[:5]
    rows, _ = _itol_rows(itol / "binary_walkerA_flaI.txt")
    wa = lambda v: "1" if truthy(v) else ("0" if v.lower() == "false" else "-1")  # noqa: E731
    diff = [lf for lf in leaves if rows[lf][0][0] != wa(by.at[lf, "flaI_walkerA_exact"])]
    res["binary_walkerA_flaI.txt"] = {"leaves": len(rows), "leaves_differing": len(diff)}
    if diff:
        bad["binary_walkerA_flaI.txt"] = diff[:5]
    for fname, column in (("simplebar_length.txt", "length_aa"), ("simplebar_dist_flaHIJ.txt", "min_dist_flaHIJ_bp"),
                          ("simplebar_dist_chemotaxis.txt", "che_closest_dist_bp"),
                          ("simplebar_n_other_archaellins.txt", "n_window_archaellins"),
                          ("simplebar_archaellin_cluster_size.txt", "archaellin_cluster_size"),
                          ("simplebar_first_iteration.txt", "first_iteration_min")):
        rows, _ = _itol_rows(itol / fname)
        mine = {lf: f"{float(v):g}" for lf, v in zip(leaves, df[column]) if v != ""}
        diff = sorted(set(mine) ^ set(rows)) + [lf for lf in mine if lf in rows and rows[lf][0][0] != mine[lf]]
        res[fname] = {"leaves_with_value": len(rows), "leaves_differing": len(diff)}
        if diff:
            bad[fname] = diff[:5]
    rows, _ = _itol_rows(itol / "labels.txt")
    diff = [lf for lf, o, a in zip(leaves, df["organism"], df["protein_acc"])
            if rows[lf][0][0] != la.clean(f"{o} {a}" if o else a)]
    res["labels.txt"] = {"leaves": len(rows), "leaves_differing": len(diff)}
    if diff:
        bad["labels.txt"] = diff[:5]
    sym, _ = _itol_rows(itol / "symbol_reference_structures.txt")
    txt, _ = _itol_rows(itol / "text_structure_labels.txt")
    st = la.structure_leaves(df)
    diff = sorted(set(sym) ^ set(st)) + [lf for lf in st if lf in sym and (
        sym[lf][0][2].upper() != REF_STATUS_COLOURS[st[lf]["status"]].upper() or txt[lf][0][0] != st[lf]["caption"])]
    res["symbol_reference_structures.txt + text_structure_labels.txt"] = {"leaves": len(sym), "leaves_differing": len(diff)}
    if diff:
        bad["structures"] = diff[:5]
    pop, _ = _itol_rows(itol / "popup_info.txt")
    diff = [lf for lf, (_, r) in zip(leaves, df.iterrows()) if list(la.leaf_popup(r.to_dict())) != pop[lf][0][:2]]
    res["popup_info.txt"] = {"leaves": len(pop), "leaves_differing": len(diff)}
    if diff:
        bad["popup_info.txt"] = diff[:5]
    # branch colours (junction rule) vs TREE_COLORS, on both Newick files
    lab = dict(zip(leaves, views["niche"]["labels"]))
    col = dict(views["niche"]["legend"])
    for label, nwk in (("unrooted", RESULTS / "tree" / tree / f"{tree_base(tree)}.nwk"),
                       ("midpoint", RESULTS / "tree" / tree / f"{tree_base(tree)}.midpoint.nwk")):
        t = Phylo.read(nwk, "newick")
        cats, stats = la.junction_branch_categories(t, lab, la.BRANCH_UNCOLOURED["niche"])
        from_file = {}
        rows, _ = _itol_rows(itol / f"tree_colors_niche_branches.{label}.txt")
        for key, rr in rows.items():
            for rec in rr:
                if rec[0] == "clade":
                    a, b = key.split("|")
                    for c in t.common_ancestor(a, b).find_clades():
                        from_file[id(c)] = rec[1].upper()
                else:
                    from_file[id(next(t.find_clades(name=key)))] = rec[1].upper()
        nodes = [c for c in t.find_clades() if c is not t.root]
        diff = [c for c in nodes if (col[cats[id(c)]] if cats[id(c)] else None) != from_file.get(id(c))]
        n_max = sum(s["clades"] + s["single_leaves"] for s in stats.values())
        res[f"tree_colors_niche_branches.{label}.txt"] = {"rows": sum(len(v) for v in rows.values()),
                                                          "maximal_nodes_lib": n_max, "branches_compared": len(nodes),
                                                          "branches_differing": len(diff)}
        if diff or n_max != sum(len(v) for v in rows.values()):
            bad[f"tree_colors_niche_branches.{label}.txt"] = len(diff)
    # unrooted-mode twins of the colour strips (iTOL display only): same colour and label per leaf as the strip
    for fname in strips:
        twin = itol / ("unrooted_symbol_" + fname.removeprefix("colorstrip_"))
        srows, _ = _itol_rows(itol / fname)
        trows, _ = _itol_rows(twin)
        diff = [lf for lf in leaves if [trows[lf][0][2].upper(), trows[lf][0][5]] != [srows[lf][0][0].upper(),
                                                                                       srows[lf][0][1]]]
        res[twin.name] = {"leaves": len(trows), "leaves_differing_from_strip": len(diff)}
        if diff or set(trows) != set(leaves):
            bad[twin.name] = diff[:5]
    compared = sorted(p.name for p in itol.glob("*.txt"))
    not_compared = [f for f in compared if not any(f in k for k in res)]  # iTOL display only: red branch style, legend carrier
    return {"itol_dir": rel(itol), "files": res, "differences": bad, "files_not_compared": not_compared}


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tree", choices=list(cfg["funnel"]["trees"]))
    ap.add_argument("--tandem-only", action="store_true",
                    help="write only data/interim/tandem_archaellins.tsv (no tree needed; before steps 17 and 11)")
    ap.add_argument("--compare-itol", default=None, help="one-off check against iTOL files of scripts/09_itol.py")
    ap.add_argument("--context", default=str(RESULTS / "annotation" / "genomic_context.tsv"))
    ap.add_argument("--ecology", default=str(RESULTS / "annotation" / "ecology.tsv"))
    ap.add_argument("--hits-meta", default=str(INTERIM / "hits_meta.tsv"))
    ap.add_argument("--neighbourhood", default=str(RESULTS / "annotation" / "neighbourhood_genes.tsv"))
    args = ap.parse_args()
    if args.tandem_only:
        tandem_only(abspath(args.neighbourhood))
        return
    if not args.tree:
        sys.exit("--tree is required (or --tandem-only)")
    df, info = build_table(args.tree, abspath(args.neighbourhood), abspath(args.context), abspath(args.ecology),
                           abspath(args.hits_meta))
    out = la.leaf_table_path(args.tree, cfg)
    write_csv(df, out)
    back = read_csv_table(out)
    if not back.equals(df.astype(str)):
        sys.exit(f"{rel(out)} does not read back identically")
    mt = info["member_table"]
    write_csv(mt, MEMBER_TABLE)
    views = la.leaf_views(df, cfg)
    exp = cfg["funnel"]["trees"][args.tree].get("expected_n_leaves")
    if exp is not None and len(df) != int(exp):
        sys.exit(f"{len(df)} leaves, config expected_n_leaves {exp}")
    for k, v in views.items():
        if sum(v["counts"].values()) != len(df):
            sys.exit(f"layer {k}: counts do not add up to {len(df)}")
    cmp = compare_itol(df, abspath(args.compare_itol), args.tree) if args.compare_itol else None
    if cmp:
        log.info("comparison with %s: %s", cmp["itol_dir"], {k: v.get("leaves_differing", v.get("branches_differing"))
                                                              for k, v in cmp["files"].items()})
        if cmp["differences"]:
            sys.exit(f"the table differs from the iTOL files: {cmp['differences']}")
    hij_vs_11 = ({f"{a} | {b}": int(n) for (a, b), n in
                  pd.crosstab(df["locus_HIJ"], df["locus_HIJ_class"]).stack().items() if n}
                 if "locus_HIJ_class" in df.columns else {})
    win_vs_11 = ({f"{a or '(none)'} | {b}": int(n) for (a, b), n in
                  pd.crosstab(df["locus_window"].replace("", "(no context row)"), df["window_status"]).stack().items()
                  if n} if "window_status" in df.columns else {})
    stats = {"tree": args.tree, "n_leaves": len(df), "n_columns": len(df.columns), "columns": list(df.columns),
             "redundancy_clusters": info["clustered"],
             "layers": {k: {"title": v["title"], "counts": v["counts"]} for k, v in views.items()},
             "coverage": {"with_genomic_context": int((df["archaellum_locus_call"] != "").sum()),
                          "with_ecology_niche": int((df["niche_evidence_level"] != NICHE_NO_RECORD).sum()),
                          "niche_unknown_without_ncbi_record": info["niche_no_record_to_unknown"],
                          "solved_structures": int((df["structure_status"] != "").sum()),
                          "with_structural_cluster": int((df["structural_clusters"] != "").sum())},
             "motility_annotation": {"table": rel(info["mem_path"]) if info["mem_path"] else None,
                                     "check": info["mot_check"], "locus_HIJ_09_vs_11": hij_vs_11,
                                     "locus_window_09_vs_window_status_11": win_vs_11},
             "tandem_archaellin": {"definition": info["tandem_def"], "neighbourhood_stats": info["td_stats"]},
             "structural_clusters": {"n_clusters": info["n_struct_clusters"], "n_domains": len(mt),
                                     "status": dict(Counter(mt[f"status_{args.tree}"])),
                                     "file": {**info["struct_file"], "sha256": sha256_file(
                                         ROOT / cfg["inputs"]["structure_clusters"])},
                                     "checks": info["struct_checks"],
                                     "mapping": info["struct_mapping"],
                                     "leaves_with_cluster": int((df["structural_clusters"] != "").sum()),
                                     "leaves_with_cluster_1_to_15_only": int(df["structural_clusters"].map(
                                         lambda s: bool(s) and all(int(c) <= la.N_NAMED for c in s.split(";"))).sum()),
                                     "leaves_with_cluster_16_plus_only": int(df["structural_clusters"].map(
                                         lambda s: bool(s) and all(int(c) > la.N_NAMED for c in s.split(";"))).sum()),
                                     "leaves_with_several_clusters": int(df["structural_clusters"].str.contains(
                                         ";").sum())},
             "compare_itol": cmp}
    log.info("%d leaves x %d columns -> %s; layers %s", len(df), len(df.columns), rel(out),
             {k: v["counts"] for k, v in views.items() if k.startswith("motility") or k in ("niche", "kingdom")})
    write_step_manifest(
        f"{STEP}_{args.tree}",
        params={"tree": args.tree, "long_length_flag_aa": LONG_AA, "tree_annotation": ACFG,
                "motility_annotation": cfg.get("motility_annotation"), "compare_itol": args.compare_itol,
                "layers_and_colours": "lib.leaf_annotations.leaf_views (colours lib.tree_helpers)",
                "branch_rule": "lib.leaf_annotations.junction_branch_categories"},
        inputs=info["inputs"] + ([abspath(args.compare_itol) / f for f in sorted(
            p.name for p in abspath(args.compare_itol).glob("*.txt"))] if args.compare_itol else []),
        outputs=[out, MEMBER_TABLE, info["td_path"]], stats=stats,
        notes=["USER 2026-11-24: no iTOL files; one per-leaf CSV (columns in docs/RESULT_TABLES.md).",
               "Replaces scripts/09_itol.py (superseded).",
               "USER 2026-12-02: structural clusters from the new list (config inputs.structure_clusters, one row per "
               "protein, read by lib.cluster_list.load_cluster_list); cluster numbers are not comparable with the "
               "117-cluster file used until 2026-12-02."])


if __name__ == "__main__":
    main()
