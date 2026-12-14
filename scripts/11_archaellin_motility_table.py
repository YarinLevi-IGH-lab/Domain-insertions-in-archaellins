"""Step 11: motility-context annotation of every archaellin of the tree (FlaH locus, tandem archaellin, chemotaxis gene).

USER 2026-11-24: "the tree should have 6943 leaves. the 'motility' annotation is just annotation on top of that tree.
there's no justification of having trees per subset for now". So this step no longer defines a tree (the former
archaellin_motility tree was dropped). It evaluates three criteria for every sequence ("record") of the tree named in
config motility_annotation.tree (archaellin: every PSI-BLAST hit that passes step 07's all-trees stages and the
alpha1-helix stage and whose best full-length BLASTP reference class is archaellin; 6,943 records). Step 09 turns the
table into per-leaf columns of results/tables/tree_leaf_annotations.csv; steps 14, 14b and 14c draw them.

Input: data/interim/tree_set_<tree>_clusters.tsv (step 07; one row per sequence of the tree set; until 2026-11-24 the
helix_all set), results/annotation/genomic_context.tsv (05), data/interim/tandem_archaellins.tsv (09 --tandem-only, or
any per-tree 09 run: same table), results/annotation/ecology.tsv (06),
data/interim/blastdb_archaea/identical_groups.tsv.gz (full identical-accession lists).
Production order (2026-11-24): 07 -> 11 -> 08 -> 09 (step 09 checks that it reads this table of the current tree set
and tandem table); 11 needs no tree, only step 07's tree set.

Criteria (each its own column):
  * has_FlaH_locus        - FlaH called within +/-20 kb (step 05 final call: homology preferred);
                            FlaI/FlaJ presence and the H/I/J class are given alongside.
  * has_tandem_archaellin - another archaellin in the same gene cluster (<= 2 intervening genes);
                            neighbour = hit with best_ref_class archaellin, or non-hit with a
                            high-confidence step-05 archaellin call (data/interim/tandem_archaellins.tsv).
  * has_chemotaxis_gene   - any chemotaxis gene (Che proteins incl. CheY, or MCP) within +/-20 kb;
                            n_core_che counts CheA/B/C/D/F/R/W only.
Whether an absence is verified (USER 2026-11-24 brief): window_status = 'full window' (the +/-20 kb window lies inside
the contig: an absent gene is absent), 'contig ends inside window' (absence unverified: the gene may lie beyond the
contig end) or 'no genomic location' (no CDS location: not assessed). Per criterion: <criterion>_status = yes /
no (full window examined) / not found (contig ends inside window) / not assessed (no genomic location);
criteria_combination = FlaH+tandem+Che ... Che only, or (no criterion met) none (full window examined) / none found
(contig ends inside window) / not assessed (no genomic location). Labels and colours: lib.tree_helpers (CRITERIA_*).

All identifiers of a record are kept: every NCBI accession with the identical sequence (identical_groups.tsv.gz), the
UniParc ID, the NCBI accession used for genome annotation, reference-structure labels, and the tree leaf.

Outputs: data/interim/archaellin_records_all.tsv (config motility_annotation.table; every record, incl. those meeting no
         criterion; read by steps 09 and 25; step 13 read it directly until 2026-11-26 and, since its reinstatement
         2026-11-29, reads the step-09 leaf table results/tables/tree_leaf_annotations.csv built from it);
         results/tables/archaellins_FlaH_tandem_chemotaxis.csv (the records meeting >= 1 criterion; read by steps
         12b and 13 (step 13: its default motility view, the leaves of this table; since 2026-11-29 the niche comes
         from the step-09 leaf table and this table checks the selection); step 12 until its retirement 2026-11-26;
         no longer a tree membership file). USER 2026-11-24 "why keeping tsv and xlsx and not just one csv?":
         one CSV (lib.common.write_csv); until then .tsv + .xlsx (sheets records, definitions). Column definitions:
         docs/RESULT_TABLES.md (the former definitions sheet is kept in the manifest, params.definitions).
"""
import gzip
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import (INTERIM, RESULTS, ROOT, get_logger, load_config, nterm_region_length,  # noqa: E402
                        write_csv, write_step_manifest)
from lib.tree_helpers import (CRITERIA, CRITERIA_COLOURS, WINDOW_FULL, WINDOW_NONE, WINDOW_TRUNCATED,  # noqa: E402
                              criteria_combination, criterion_status)

STEP = "11_archaellin_motility_table"
log = get_logger(STEP)


def read(path, **kw):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, low_memory=False, **kw)


def yes(v) -> bool:
    return str(v).strip().lower() in {"true", "1", "yes"}


def main():
    cfg = load_config()
    window_kb = int(cfg["genomic_context"]["window_bp"]) // 1000
    tree = cfg["motility_annotation"]["tree"]
    if tree not in cfg["funnel"]["trees"]:
        sys.exit(f"config motility_annotation.tree {tree!r} is not a tree of funnel.trees")
    cl_path = INTERIM / f"tree_set_{tree}_clusters.tsv"
    out_all_path = ROOT / cfg["motility_annotation"]["table"]
    cl = read(cl_path)
    if cl["id_source"].isin(["lab_supplement", "added_not_in_hits"]).any():
        sys.exit(f"{cl_path.name} contains lab-supplement or added (non-hit) sequences: re-run step 07")
    rec = cl[cl["best_ref_class"].eq("archaellin")].copy()
    other = cl[~cl["best_ref_class"].eq("archaellin")]
    if len(other):
        log.warning("%d sequences of the %s tree set are not archaellin class and get no record: %s", len(other), tree,
                    other["protein_acc"].tolist()[:10])
    log.info("archaellin records: %d (best_ref_class archaellin in the %s tree set, %s)", len(rec), tree, cl_path.name)

    ctx = read(RESULTS / "annotation" / "genomic_context.tsv").set_index("protein_acc")
    tan = read(INTERIM / "tandem_archaellins.tsv").set_index("protein_acc")
    eco = read(RESULTS / "annotation" / "ecology.tsv").set_index("protein_acc")

    # full identical-sequence groups (the hits table truncates very large lists)
    want = set(rec["protein_acc"])
    groups = {}
    with gzip.open(INTERIM / "blastdb_archaea" / "identical_groups.tsv.gz", "rt", encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            rep, n, members, *_ = line.rstrip("\n").split("\t")
            if rep in want:
                groups[rep] = members
    log.info("identical groups found for %d of %d records", len(groups), len(want))

    rows = []
    for _, r in rec.iterrows():
        k = r["annot_key"]
        c = ctx.loc[k] if k in ctx.index else None
        t = tan.loc[k] if k in tan.index else None
        e = eco.loc[k] if k in eco.index else None
        g = lambda s, col: (s[col] if s is not None and col in s.index else "")  # noqa: E731
        present = {x: bool(g(c, f"{x}_dist_bp")) for x in ("flaH", "flaI", "flaJ")}
        n_hij = sum(present.values())
        determined = c is not None and g(c, "region_status") in ("ok", "") and g(c, "ipg_status") == "ok"
        truncated = yes(g(c, "window_truncated_left")) or yes(g(c, "window_truncated_right"))
        window = WINDOW_NONE if not determined else (WINDOW_TRUNCATED if truncated else WINDOW_FULL)
        if not determined:
            hij = "not determined"
        elif n_hij == 3:
            hij = "H+I+J"
        elif n_hij:
            hij = f"{n_hij} of 3 (" + "+".join(x[-1].upper() for x, p in present.items() if p) + ")"
        else:
            hij = "none (contig ends in window)" if truncated else f"none (full ±{window_kb} kb)"
        n_che = int(g(c, "n_che_genes_window") or 0) if determined else 0
        crit = {
            "has_FlaH_locus": present["flaH"],
            "has_tandem_archaellin": t is not None and int(g(t, "tandem_cluster_size") or 1) >= 2,
            "has_chemotaxis_gene": n_che > 0,
        }
        found = {n: crit[col] for n, col in CRITERIA}
        rows.append({
            "record_id": r["protein_acc"],
            "all_identical_accessions": groups.get(r["protein_acc"], r["identical_accessions"]),
            "n_identical_accessions": len(groups.get(r["protein_acc"], r["identical_accessions"]).split(";")),
            "upi": r["upi"], "ncbi_acc_used_for_annotation": k, "id_source": r["id_source"],
            "reference_structure": r["ref_labels"],
            f"{tree}_tree_leaf": r["representative"],   # the leaf standing for the record (itself: no clustering)
            "organism": g(e, "organism") or r["organism"], "taxid": g(e, "taxid") or r["staxid"],
            "kingdom": g(e, "kingdom"), "phylum": g(e, "phylum"), "niche": g(e, "niche_category_4"),
            "genome_source": g(e, "genome_source"), "length_aa": r["length"] or r["length_aa"],
            "found_by_subsets": r["found_by_subsets"], "best_evalue": r["best_evalue"],
            "first_iteration": r["first_iteration_min"], "helix_coverage": r["helix_coverage"],
            # criteria
            **crit, "n_criteria_met": sum(crit.values()),
            "criteria_met": ";".join(k2 for k2, v in crit.items() if v),
            "window_status": window,
            **{f"{col.removeprefix('has_')}_status": criterion_status(found[n], window) for n, col in CRITERIA},
            "criteria_combination": criteria_combination(found, window),
            # FlaH locus detail
            "locus_HIJ_class": hij, "flaH_present": present["flaH"], "flaI_present": present["flaI"],
            "flaJ_present": present["flaJ"],
            "flaH_protein": g(c, "flaH_protein"), "flaH_dist_bp": g(c, "flaH_dist_bp"),
            "flaI_protein": g(c, "flaI_protein"), "flaI_dist_bp": g(c, "flaI_dist_bp"),
            "flaJ_protein": g(c, "flaJ_protein"), "flaJ_dist_bp": g(c, "flaJ_dist_bp"),
            "flaI_walkerA_exact": g(c, "flaI_walkerA_exact"),
            "accessory_operon_genes": ";".join(x for x in ("flaF", "flaG", "flaCDE", "flaX") if g(c, f"{x}_dist_bp")),
            "window_truncated": truncated if determined else "",
            "nuc_acc": g(c, "nuc_acc"), "start": g(c, "start"), "stop": g(c, "stop"), "strand": g(c, "strand"),
            "assembly": g(c, "assembly"),
            # tandem detail
            "tandem_cluster_size": g(t, "tandem_cluster_size"), "adjacent_archaellins": g(t, "adjacent_archaellins"),
            # chemotaxis detail
            "n_che_genes_window": n_che if determined else "", "n_core_che_window": g(c, "n_che_core_window"),
            "che_closest_gene": g(c, "che_closest_gene"), "che_closest_dist_bp": g(c, "che_closest_dist_bp"),
            "che_genes_window": g(c, "che_genes_window"),
        })
    df = pd.DataFrame(rows)
    if set(df["criteria_combination"]) - set(CRITERIA_COLOURS):
        sys.exit(f"combination labels without a colour: {set(df['criteria_combination']) - set(CRITERIA_COLOURS)}")
    # a record without a genome location cannot meet a criterion (the criteria need the genomic window)
    bad = df[(df["window_status"] == WINDOW_NONE) & (df["n_criteria_met"] > 0)]
    if len(bad):
        sys.exit(f"{len(bad)} records without a genome location meet a criterion, e.g. {bad['record_id'].tolist()[:5]}")
    # all archaellin records incl. those meeting no criterion (step 09 per-leaf annotation; step 25)
    out_all_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_all_path, sep="\t", index=False)
    out_all = df[df["n_criteria_met"] > 0].sort_values(["n_criteria_met", "record_id"], ascending=[False, True])
    # protein length right after the record ID (user request 2026-10-25)
    out_all = out_all[["record_id", "length_aa"] + [c for c in out_all.columns if c not in ("record_id", "length_aa")]]
    log.info("records meeting >= 1 criterion: %d of %d archaellins", len(out_all), len(df))

    out_dir = RESULTS / "tables"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_csv = out_dir / "archaellins_FlaH_tandem_chemotaxis.csv"
    write_csv(out_all, out_csv)
    defs = pd.DataFrame([
        ("record", "one unique sequence of the tree (config motility_annotation.tree, here "
                   f"'{tree}'); record_id = its representative accession in the searched database"),
        ("archaellin", "PSI-BLAST hit whose best full-length BLASTP reference class = archaellin (not pilin, FlaG, "
                       f"none) and that passed the alpha1-helix coverage stage (>= 50% of the {nterm_region_length(cfg)}-"
                       "residue query, the seed's master sequence); hits removed by step 07's all-trees stages (the "
                       "sequence-quality filter, hits with two or more base-helix copies, curated exclusions) are not "
                       "records"),
        ("has_FlaH_locus", f"FlaH gene within +/-{window_kb} kb (step 05 final call, homology preferred); "
                           "FlaI/FlaJ and the H/I/J class are given separately"),
        ("has_tandem_archaellin", "another archaellin (hit with archaellin class, or non-hit with a high-confidence "
                                  "homology/competitive N-terminal call) in the same gene cluster, <= 2 genes apart"),
        ("has_chemotaxis_gene", f"any chemotaxis gene (Che proteins incl. CheY, or MCP) within +/-{window_kb} kb; "
                                "n_core_che_window counts CheA/B/C/D/F/R/W"),
        ("window_status", f"'{WINDOW_FULL}': the +/-{window_kb} kb window lies inside the contig (an absent gene is "
                          f"absent); '{WINDOW_TRUNCATED}': a contig end falls inside the window (an absent gene may lie "
                          f"beyond the contig end: absence unverified); '{WINDOW_NONE}': no CDS location (UniParc-only "
                          "record without an NCBI record, or no NCBI IPG location): not assessed"),
        ("*_status (FlaH_locus, tandem_archaellin, chemotaxis_gene)",
         "yes / no (full window examined) / not found (contig ends inside window) / not assessed (no genomic location)"),
        ("criteria_combination", "the criteria met (FlaH+tandem+Che ... Che only); if none: none (full window examined) "
                                 "/ none found (contig ends inside window) / not assessed (no genomic location)"),
        ("all_identical_accessions", "every NCBI/UniParc identifier sharing the identical sequence"),
        (f"{tree}_tree_leaf", "accession of the tree leaf that stands for the record (the record itself: the tree has "
                              "no redundancy reduction since USER 2026-11-24)"),
    ], columns=["term", "definition"])

    combos = out_all["criteria_met"].value_counts().to_dict()
    stats = {"tree": tree, "n_archaellin_records": len(df), "n_listed": len(out_all),
             "n_by_criterion": {k: int(df[k].sum()) for k in
                                ("has_FlaH_locus", "has_tandem_archaellin", "has_chemotaxis_gene")},
             "combinations": combos,
             "criteria_combination": {k: int(v) for k, v in Counter(df["criteria_combination"]).items()},
             "window_status": {k: int(v) for k, v in Counter(df["window_status"]).items()},
             "no_criterion_by_window_status": {k: int(v) for k, v in
                                               Counter(df.loc[df["n_criteria_met"] == 0, "window_status"]).items()},
             "status_per_criterion": {f"{c.removeprefix('has_')}_status": {k: int(v) for k, v in
                                                                          Counter(df[f"{c.removeprefix('has_')}_status"]).items()}
                                      for _, c in CRITERIA},
             "records_by_id_source": df["id_source"].value_counts().to_dict()}
    log.info("%s", stats)
    write_step_manifest(STEP, params={"window_kb": window_kb, "tree": tree, "table": cfg["motility_annotation"]["table"],
                                      "record_definition": f"{tree} tree set (step 07), best_ref_class archaellin "
                                      "(USER 2026-11-24: annotation on the one tree; until 2026-11-24 the helix_all set)",
                                      "definitions": dict(zip(defs["term"], defs["definition"]))},
                        inputs=[cl_path, RESULTS / "annotation" / "genomic_context.tsv",
                                INTERIM / "tandem_archaellins.tsv", RESULTS / "annotation" / "ecology.tsv",
                                INTERIM / "blastdb_archaea" / "identical_groups.tsv.gz"],
                        outputs=[out_all_path, out_csv], stats=stats)


if __name__ == "__main__":
    main()
