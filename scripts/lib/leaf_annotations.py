"""Per-leaf tree annotations: the table written by step 09 and the display rules every figure step uses.

USER 2026-11-24: "if we don't use the itol files anymore you can delete those too" -> step 09 (scripts/09_tree_annotations.py)
writes ONE table per tree, results/tables/tree_leaf_annotations.csv (one row per leaf, plain values; every column is
defined in docs/RESULT_TABLES.md). The figure steps (14, 14b, 14c) derive the categories and colours of every
annotation layer, the branch colours (junction rule), the solved-structure circles and labels, and the hover text from
that table with the functions below; colours come from lib.tree_helpers (single source). Nothing reads files written
for iTOL any more. Until 2026-11-24 these rules lived in scripts/09_itol.py (iTOL v6 dataset files, results/itol/);
step 09 checked once that this module reproduces those files leaf by leaf and branch by branch (option --compare-itol).

Contents
--------
* leaf_table_path / read_leaf_table   where the table is; reading it (all values strings)
* kingdom_palette / phylum_palette    frequency-ranked colours (same rule as the former iTOL strips)
* leaf_views                          every annotation layer: per-leaf label, legend (label, colour) in display order
* junction_branch_categories          branch colouring rule (a branch is coloured only if every leaf below it shares
                                      the category; mixed / uncoloured categories stay neutral)
* structure_status / structure_caption / structure_leaves   solved-structure circles and labels
* leaf_popup                          hover text (the former iTOL popup) from one table row
* map_members / struct_markers       Foldseek structural clusters of the cut extra domains (the list is read ONLY by
                                      lib.cluster_list.load_cluster_list since 2026-12-02; read_struct_clusters, the
                                      reader of the old one-row-per-cluster file, is gone); members mapped to hits by
                                      UniParc ID / NCBI accession since 2026-11-29; cluster colours = step 14d's
                                      (STRUCT_CLUSTER_COLOURS assigned by 14d; the lab's TAB20_15 retired 2026-12-02)
* sparse_junction_branch_categories   branch rule for a sparse leaf attribute (structural clusters; USER 2026-11-29):
                                      leaves without a category neither colour nor block
"""
from __future__ import annotations

import gzip
import html
import math
import re
import time
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

from .cluster_list import UPI_RE, member_id_type  # noqa: F401  (2026-12-02: single source; member_id_type re-exported)
from .common import INTERIM, RAW, RESULTS, read_csv_table
from .tree_helpers import (ABSENCE_GREYS, CRIT_ABSENT, CRIT_YES, CRITERIA, CRITERIA_COLOURS, CRITERION_YES_COLOURS,
                           GENOME_SOURCE_COLOURS, HIJ_COLOURS, ID_SOURCE_COLOURS, KINGDOM_PALETTE, LOCUS_COLOURS,
                           NICHE_COLOURS, NO_DATA, OTHER_CATEGORY, PHYLUM_PALETTE, PROTEIN_CLASS_COLOURS,
                           PROTEIN_CLASS_MAP, REF_STATUS_COLOURS, WINDOW_COLOURS, category_clades, read_tsv)

FLA_GENES = ["flaH", "flaI", "flaJ", "flaF", "flaG", "flaCDE", "flaX"]
HIJ = ["flaH", "flaI", "flaJ"]                    # core: the locus is defined by these (user 2026-10-21)
ACCESSORY = ["flaF", "flaG", "flaCDE", "flaX"]    # other operon genes, shown separately
NO_DATA_LABEL = "no data"
NO_CLASS = "no class (not a hit)"
NOT_IN_11 = "not in step-11 table"
TANDEM_COLOUR = "#117733"
LONG_COLOUR = "#666666"


def annotation_cfg(cfg: dict) -> dict:
    """config tree_annotation (until 2026-11-24 the section was called itol)."""
    return cfg.get("tree_annotation", {})


# --------------------------------------------------------------------------- #
# The table
# --------------------------------------------------------------------------- #
def leaf_table_path(tree: str, cfg: dict) -> Path:
    """results/tables/tree_leaf_annotations.csv (one tree; with several trees: tree_leaf_annotations_<tree>.csv)."""
    trees = list(cfg["funnel"]["trees"])
    name = "tree_leaf_annotations.csv" if trees == [tree] else f"tree_leaf_annotations_{tree}.csv"
    return RESULTS / "tables" / name


def read_leaf_table(tree: str, cfg: dict, leaves: list[str] | None = None) -> pd.DataFrame:
    """The table of step 09; checks unique leaf IDs and, if given, that the leaves equal the tree's leaves."""
    df = read_csv_table(leaf_table_path(tree, cfg))
    if df["leaf_id"].duplicated().any():
        raise SystemExit(f"{leaf_table_path(tree, cfg).name}: duplicated leaf_id")
    if leaves is not None and set(df["leaf_id"]) != set(leaves):
        raise SystemExit(f"{leaf_table_path(tree, cfg).name}: leaves differ from the tree "
                         f"({len(set(df['leaf_id']) ^ set(leaves))} differences): re-run step 09")
    return df


# --------------------------------------------------------------------------- #
# Palettes ranked by frequency
# --------------------------------------------------------------------------- #
def categorical_palette(values, palette: list[str], max_n: int) -> dict[str, str]:
    """The max_n most frequent non-empty values get the palette colours in rank order (ties: alphabetical);
    'other' (OTHER_CATEGORY) is added if there are more values."""
    counts = pd.Series([v for v in values if v]).value_counts()
    cats = sorted(counts.index, key=lambda c: (-counts[c], c))
    pal = {c: palette[i] for i, c in enumerate(cats[:min(max_n, len(palette))])}
    if len(cats) > len(pal):
        pal["other"] = OTHER_CATEGORY
    return pal


def kingdom_palette(kingdoms) -> dict[str, str]:
    return categorical_palette(kingdoms, KINGDOM_PALETTE, len(KINGDOM_PALETTE))


def phylum_palette(phyla, cfg: dict) -> dict[str, str]:
    """The tree_annotation.max_phylum_colours (9, colour-blind-safe limit) most frequent phyla, or a fixed order
    (tree_annotation.phylum_colour_order); all others 'other phyla'."""
    acfg = annotation_cfg(cfg)
    n_ph = min(int(acfg.get("max_phylum_colours", 9)), len(PHYLUM_PALETTE))
    if acfg.get("phylum_colour_order"):
        ppal = {p: PHYLUM_PALETTE[i] for i, p in enumerate(list(acfg["phylum_colour_order"])[:n_ph])}
    else:
        ppal = {k: v for k, v in categorical_palette(phyla, PHYLUM_PALETTE, n_ph).items() if k != "other"}
    ppal["other phyla"] = OTHER_CATEGORY
    return ppal


# --------------------------------------------------------------------------- #
# Annotation layers
# --------------------------------------------------------------------------- #
def _strip(values: list[str], colours: dict[str, str], no_data_label: str = NO_DATA_LABEL) -> tuple[list, list]:
    """Categorical layer: values without a palette colour become 'other' (OTHER_CATEGORY); '' = no data (NO_DATA).
    Legend = categories present, in palette order, then the no-data label."""
    unknown = sorted({v for v in values if v and v not in colours})
    if unknown:
        colours = {**colours, "other": colours.get("other", OTHER_CATEGORY)}
        values = ["other" if v in unknown else v for v in values]
    present = [c for c in colours if c in set(values)]
    legend = [(c, colours[c].upper()) for c in present] + ([(no_data_label, NO_DATA.upper())] if "" in set(values) else [])
    return [v if v else no_data_label for v in values], legend


def _binary(values: list[str], colour: str) -> tuple[list, list]:
    """yes / no / '' (no data) layer; legend yes and no in the field colour, no data light grey."""
    labs = [v if v in ("yes", "no") else NO_DATA_LABEL for v in values]
    return labs, [(x, colour.upper() if x != NO_DATA_LABEL else NO_DATA.upper())
                  for x in ("yes", "no", NO_DATA_LABEL) if x in set(labs)]


VIEW_TITLES = {"niche": "Ecological niche", "kingdom": "Kingdom", "phylum": "Phylum", "protein_class": "Protein class",
               "motility_criteria": "Motility context (FlaH / tandem / Che)", "motility_FlaH": "FlaH within +/-20 kb",
               "motility_tandem": "Tandem archaellin", "motility_chemotaxis": "Chemotaxis gene within +/-20 kb",
               "locus_HIJ": "Archaellum locus (FlaH/I/J)", "locus_call": "Archaellum locus call",
               "locus_window": "Locus window (+/-20 kb)", "tandem": "Tandem archaellin(s) on locus (binary)",
               "length280": "Length >= 280 aa", "genome_source": "Genome source (MAG flag)",
               "id_source": "Sequence source"}
# branch-coloured layers and the categories that are never coloured (Unknown / no data / lumped 'other')
BRANCH_UNCOLOURED = {"niche": {"Unknown", NO_DATA_LABEL}, "kingdom": {NO_DATA_LABEL, "other"},
                     "phylum": {"other phyla", NO_DATA_LABEL}}


def leaf_views(df: pd.DataFrame, cfg: dict) -> dict[str, dict]:
    """Every annotation layer of the table: {key: {title, kind ('strip'|'binary'), labels (one per row, in table
    order), legend [(label, COLOUR)] in display order, counts {label: n}}}. Same categories and colours as the former
    iTOL files of step 09 (checked by step 09 --compare-itol on 2026-11-24)."""
    wkb = int(cfg.get("genomic_context", {}).get("window_bp", 20000)) // 1000
    if df["niche"].eq("").any():   # USER 2026-11-29: "unknown and no data should be the same niche category"
        raise SystemExit(f"{int(df['niche'].eq('').sum())} leaves with a blank niche: step 09 writes 'Unknown' for "
                         "leaves without a niche call (no NCBI record); re-run step 09")
    kpal = kingdom_palette(df["kingdom"])
    ppal = phylum_palette(df["phylum"], cfg)
    views = {
        "niche": _strip(list(df["niche"]), NICHE_COLOURS),
        "kingdom": _strip([k if k in kpal else ("other" if k else "") for k in df["kingdom"]], kpal),
        "phylum": _strip([p if p in ppal else ("other phyla" if p else "") for p in df["phylum"]], ppal),
        "protein_class": _strip([PROTEIN_CLASS_MAP.get(x, "none/other") if x else "" for x in df["best_ref_class"]],
                                PROTEIN_CLASS_COLOURS, NO_CLASS),
        "locus_call": _strip([x if x != "not_determined" else "" for x in df["archaellum_locus_call"]], LOCUS_COLOURS),
        "locus_HIJ": _strip(list(df["locus_HIJ"]), HIJ_COLOURS),
        "locus_window": _strip(list(df["locus_window"]), WINDOW_COLOURS),
        "genome_source": _strip(list(df["genome_source"]), GENOME_SOURCE_COLOURS),
        "id_source": _strip(list(df["id_source"]), ID_SOURCE_COLOURS),
        "tandem": _binary(list(df["tandem_archaellin"]), TANDEM_COLOUR),
        "length280": _binary(list(df["length_ge_280"]), LONG_COLOUR),
    }
    if "criteria_combination" in df.columns:
        views["motility_criteria"] = _strip(list(df["criteria_combination"]), CRITERIA_COLOURS, NOT_IN_11)
        for (name, col), key in zip(CRITERIA, ("motility_FlaH", "motility_tandem", "motility_chemotaxis")):
            pal = {CRIT_YES: CRITERION_YES_COLOURS[name], **{CRIT_ABSENT[w]: ABSENCE_GREYS[w] for w in CRIT_ABSENT}}
            views[key] = _strip(list(df[f"{col.removeprefix('has_')}_status"]), pal, NOT_IN_11)
    out = {}
    for k, (labels, legend) in views.items():
        title = VIEW_TITLES[k].replace("+/-20 kb", f"+/-{wkb} kb")
        out[k] = {"title": title, "kind": "binary" if k in ("tandem", "length280") else "strip", "labels": labels,
                  "legend": legend, "counts": dict(Counter(labels))}
        if sum(out[k]["counts"].values()) != len(df) or set(out[k]["counts"]) - {x for x, _ in legend}:
            raise SystemExit(f"layer {k}: categories and legend do not cover every leaf once")
    return out


# --------------------------------------------------------------------------- #
# Branch colouring rule
# --------------------------------------------------------------------------- #
def junction_branch_categories(tree, leaf_cat: dict[str, str], uncoloured: set[str],
                               missing: str = NO_DATA_LABEL) -> tuple[dict[int, str | None], dict]:
    """The branch-colouring rule (former iTOL TREE_COLORS niche files; user 2026-10-20 / 2026-11-23 "until a junction
    that connects different niches"), on a Bio.Phylo tree as read (for an unrooted FastTree Newick the root is the basal
    trifurcation, so 'below' = away from it): a leaf has its category; an internal node has a category only if ALL
    leaves below it share it. The branch INTO a node is coloured with the category of the nearest node on the path to
    the root that is single-category and maximal (its parent mixed, or the root); categories in `uncoloured` are never
    coloured (no category is inferred for those leaves); mixed = None (neutral).
    Returns ({id(clade): category or None for the branch leading into the clade}, {category: {clades, single_leaves,
    leaves}} counted over the maximal coloured nodes)."""
    cat, parent_cat = category_clades(tree, leaf_cat, missing)
    parent = {id(c): p for p in tree.find_clades() for c in p.clades}
    out, stats = {}, {}
    for node in tree.find_clades(order="preorder"):
        p = parent.get(id(node))
        if p is not None and out[id(p)] is not None:
            out[id(node)] = out[id(p)]
            continue
        c = cat[id(node)]
        if c is None or c in uncoloured or (p is not None and parent_cat.get(id(node)) is not None):
            out[id(node)] = None
            continue
        out[id(node)] = c
        s = stats.setdefault(c, {"clades": 0, "single_leaves": 0, "leaves": 0})
        s["single_leaves" if node.is_terminal() else "clades"] += 1
        s["leaves"] += node.count_terminals()
    return out, stats


MIXED = object()   # sparse rule: two different categories (or a leaf with several) below a node


def sparse_junction_branch_categories(tree, leaf_cat: dict) -> tuple[dict[int, object], dict[int, object]]:
    """Branch rule for a SPARSE leaf attribute (USER 2026-11-29, structural clusters on the circular tree: "every 2
    nodes that meet with the same color, color their parent branch until 2 nodes of 2 different colors meet").
    Same traversal and propagation as junction_branch_categories, on the Bio.Phylo tree as given, but leaves WITHOUT
    a category (not in leaf_cat, or None) are transparent: they neither colour nor block. leaf_cat values: a category
    (e.g. a cluster number) or MIXED (a leaf carrying several categories). Post-order: a node's category = the single
    category shared by all categorised leaves below it; two different ones (or a MIXED leaf) -> MIXED; none -> None.
    Pre-order: the branch INTO a node takes the category of the nearest maximal single-category node on its path to
    the root (its parent MIXED, or the root), so every branch inside that clade, including those of uncategorised
    leaves, is coloured. Categories are compared as given (not by display colour).
    Returns ({id(clade): category or None for the branch into the clade}, {id(clade): node category / MIXED / None})."""
    node_cat: dict[int, object] = {}
    for node in tree.find_clades(order="postorder"):
        if node.is_terminal():
            node_cat[id(node)] = leaf_cat.get(node.name)
            continue
        kids = [node_cat[id(c)] for c in node.clades]
        cats = {c for c in kids if c is not None and c is not MIXED}
        node_cat[id(node)] = MIXED if any(c is MIXED for c in kids) or len(cats) > 1 else (cats.pop() if cats else None)
    parent = {id(c): p for p in tree.find_clades() for c in p.clades}
    out: dict[int, object] = {}
    for node in tree.find_clades(order="preorder"):
        p = parent.get(id(node))
        if p is not None and out[id(p)] is not None:
            out[id(node)] = out[id(p)]
            continue
        c = node_cat[id(node)]
        out[id(node)] = c if c is not None and c is not MIXED and (p is None or node_cat[id(p)] is MIXED) else None
    return out, node_cat


# --------------------------------------------------------------------------- #
# Solved structures
# --------------------------------------------------------------------------- #
def structure_caption(ref_label: str, ref_status: dict, both_cfg: dict) -> str:
    """'9EQ7_Hbt.salinarum_ArlB1' -> 'ArlB1 Hbt. salinarum (9EQ7)'; this-study entries say so; the 'both' entries take
    the PDB IDs from config tree_annotation.reference_status_both."""
    first, _, rest = ref_label.partition("_")
    org, _, protein = rest.rpartition("_")
    org = org.replace(".", ". ", 1)
    status = ref_status.get(ref_label, "published")
    if status == "this_study":
        tag = "this study"
    elif status == "both":
        # PDB IDs: a digit plus three alphanumerics containing a letter (excludes years such as 2026)
        ids = [m for m in re.findall(r"\b\d[A-Z0-9]{3}\b", both_cfg.get(ref_label, "")) if re.search(r"[A-Z]", m)]
        tag = "this study; " + ", ".join(ids) if ids else "this study"
    else:
        tag = first
    return f"{protein} {org} ({tag})"


def structure_status(labels: list[str], ref_status: dict) -> str:
    """published / this_study / both for a leaf carrying these reference labels ('' = none)."""
    if not labels:
        return ""
    sts = {ref_status.get(x, "published") for x in labels}
    return "both" if "both" in sts or len(sts) > 1 else sts.pop()


def structure_leaves(df: pd.DataFrame) -> dict:
    """Solved-structure leaves from the table: {leaf: {status, colour, caption, protein, tag, short}} with
    short = '<protein> (<tag>)' (the figure label)."""
    out = {}
    for lf, st, cap in zip(df["leaf_id"], df["structure_status"], df["structure_label"]):
        if not st:
            continue
        m = re.search(r"\(([^()]*)\)\s*$", cap)
        tag = m.group(1) if m else ""
        protein = cap.split(" ")[0]
        out[lf] = {"status": st, "colour": REF_STATUS_COLOURS[st].upper(), "caption": cap, "protein": protein,
                   "tag": tag, "short": f"{protein} ({tag})"}
    return out


# --------------------------------------------------------------------------- #
# Hover text (the former iTOL popup)
# --------------------------------------------------------------------------- #
def clean(v) -> str:
    return " ".join(str(v).replace("\t", " ").split())


def leaf_popup(r: dict) -> tuple[str, str]:
    """(title, HTML body) of a leaf from its table row; identical to the popup_info.txt of the former step 09 (checked
    by --compare-itol). Cluster lines only for trees with redundancy reduction (column cluster_n_members present)."""
    def line(k, v):
        v = clean(v)
        return f"<b>{html.escape(k)}</b>: {html.escape(v)}" if v else ""
    acc = r["protein_acc"]
    hij_present = [x for x in HIJ if r.get(f"{x}_dist_bp", "")]
    call = r.get("archaellum_locus_call", "")
    determined = call not in ("", "not_determined")
    mapped = r.get("ncbi_protein_acc_mapped", "")
    sides = r.get("window_truncated_side", "")
    wst = r.get("locus_window", "")
    n_mem = int(r.get("cluster_n_members") or 1)
    others = [m for m in r.get("cluster_members", "").split(";") if m and m != acc]
    parts = [
        line("Accession", acc),
        line("Identical accessions", r.get("identical_accessions", "")),
        line("NCBI accession (mapped)", mapped if mapped != acc else ""),
        line("UniParc", r.get("upi", "")),
        line("Cluster", f"{r.get('cluster_id', '')}: {n_mem} sequence(s)"
             + (f"; members: {', '.join(others[:25])}" + (" ..." if len(others) > 25 else "") if others else "")
             if "cluster_n_members" in r else ""),
        line("Organism", r.get("organism", "")),
        line("Taxonomy", "; ".join(x for x in (r.get("kingdom", ""), r.get("phylum", "")) if x)),
        line("Niche", "; ".join(x for x in (r.get("niche", ""), r.get("habitat", ""), r.get("niche_evidence_level", ""),
                                            r.get("niche_evidence", "")) if x)),
        line("Niche of cluster members", r.get("cluster_member_niches", "") if n_mem > 1 else ""),
        line("Genome source", r.get("genome_source", "")),
        line("FlaH/I/J locus", r.get("locus_HIJ", "") + (f" ({', '.join(hij_present)})" if hij_present else "")),
        line("Archaellum locus call (step 05)", call),
        line("Accessory genes on locus", ", ".join(x for x in ACCESSORY if r.get(f"{x}_dist_bp", ""))),
        line("Archaellin gene cluster", (f"{r['archaellin_cluster_size']} gene(s)"
                                         + (f"; adjacent archaellins: {r['adjacent_archaellins']}"
                                            if r.get("adjacent_archaellins", "") else ""))
             if r.get("archaellin_cluster_size", "") else ""),
        line("Chemotaxis genes in window", f"{r.get('n_che_core_window', '') or 0} core, "
             f"{r.get('n_che_genes_window', '') or 0} any" if determined else ""),
        line("Locus window", (wst + (f"; truncated at {sides} end; absence of locus genes unverified"
                                     if wst == "window truncated by contig end" else "")) if wst else ""),
        line("Distances (bp)", ", ".join(f"{x} {r[f'{x}_dist_bp']}" for x in FLA_GENES if r.get(f"{x}_dist_bp", ""))),
        line("Nearest chemotaxis gene", f"{r['che_closest_gene']} at {r.get('che_closest_dist_bp', '')} bp"
             if r.get("che_closest_gene", "") else ""),
        line("Other archaellins on locus", r.get("n_other_archaellins_window", "")),
        line("Best PSI-BLAST E-value", r.get("best_evalue", "")),
        line("First iteration included", r.get("first_iteration_included", "")),
        line("Best reference class", r.get("best_ref_class", "")),
        line("Motility context (step 11)", (r["criteria_combination"] + " - FlaH: " + r["FlaH_locus_status"]
                                            + "; tandem: " + r["tandem_archaellin_status"] + "; Che: "
                                            + r["chemotaxis_gene_status"]) if r.get("criteria_combination", "") else ""),
        line("Reference structure", r.get("cluster_ref_labels", r.get("ref_labels", ""))),
        line("Length", f"{r['length_aa']} aa" if r.get("length_aa", "") else ""),
        line("Forced into tree", r.get("force_reason", "")),
        line("TAXONOMY CONFLICT", "; ".join(x for x in (
            f"NCBI source domain {r.get('source_domain', '')}" if r.get("source_domain", "") else "",
            r.get("taxonomy_note", ""), r.get("taxonomy_evidence", "")) if x)
             if r.get("taxonomy_conflict", "") == "True" else ""),
        line("Taxonomy conflicts among cluster members", r.get("cluster_taxonomy_conflicts", "")
             if r.get("cluster_taxonomy_conflicts", "") not in ("", acc) else ""),
    ]
    return clean(f"{acc} {r.get('organism', '')}"), "<br>".join(p for p in parts if p)


# --------------------------------------------------------------------------- #
# Structural clusters (Foldseek clusters of the hand-cut extra domains; moved from step 14b on 2026-11-24)
# --------------------------------------------------------------------------- #
# The cluster list (config inputs.structure_clusters; read only) is read by lib.cluster_list.load_cluster_list (ONE
# loader for every step since USER 2026-12-02: input/archellins_280plus_table_filtered.xlsx, one row per protein, columns
# upi + Cluster_ID; 96 clusters, 430 members). The reader of the old one-row-per-cluster file (STRUCT_COLUMNS Cluster_ID,
# Representative, Count, Members; input/clusters_with_ids_updated.xlsx, 117 clusters, 473 members, and before it
# input/stracture_clusters/clusters_with_ids_updated0911.csv) was removed on 2026-12-02. The functions below take the
# loader's `clusters` ([{cluster, members, n_members, representative}]).
STRUCT_ID_MAP = RESULTS / "tables" / "cut_domains_id_map.csv"            # step 15 (read only)
STRUCT_FOLDER_FILES = RESULTS / "tables" / "cut_domains_folder_files.csv"   # step 15 (read only): config cut_domains_dir
SEARCH_DB_GROUPS = INTERIM / "blastdb_archaea" / "identical_groups.tsv.gz"  # step 03b: identical-sequence groups
N_NAMED = 15                                                     # clusters 1-15 (step 09's statistics; struct_markers default)
# Until 2026-12-02 step 14b coloured the markers of clusters 1-15 in the lab's colours TAB20_15 (matplotlib tab20 in
# order, input/stracture_clusters/cluster_color_legend.png). Retired: USER rejected tab20's light/dark pairs (they
# suggest one domain in two places), and the numbering they were made for (117-cluster file) is gone; 14b now reads
# step 14d's colours (its manifest, colour_assignment.colours), as 14c does. One dark neutral for the clusters that
# have no colour (14b markers). 2026-12-02: #4C4C4C (was #3a3936, which came within CVD dE 6.0 (protan) of 14d's dark
# red #94180D): the grey with the largest separation from 14d's 10 colours of 2026-12-02 (scan of all greys; dataviz
# validator maths: >= 16.1 normal, >= 9.5 CVD), 41.7 from the black published-structure circles and 30.9 from 14b's
# branch grey; 14b stops if it falls below 15 / 8 against a future 14d colour.
STRUCT_OTHER_COLOUR = "#4C4C4C"
# Branch colours of the structural clusters on the annotated circular tree (step 14d; since 2026-12-02 also the marker
# colours of 14b and the branch colours of 14c, read from 14d's manifest). USER 2026-11-29: "there are multiple cluster colors that look very similar ... this
# might suggest the same domain is on 2 different part of the tree" (tab20 = dark/light pairs of one hue), then "it's
# better the clusters that are close to each other on the tree will have the closer the color". Candidate palette:
# 9 hue families x 2 variants, {family: (main, variant)}. Systematic search over OKLCH (L 0.43-0.78 step 0.015,
# C 0.10-0.32, h step 3 deg; >= 2:1 on white for thin lines; >= 15 normal / >= 8 CVD from the neutral branch #52514E,
# black and the solved-structure yellow #CCBB44; >= 10 normal from every ring colour of step 14d -- kingdom, niche incl.
# its greys, motility green / red -- so that no branch colour repeats a ring colour; a floor of 12 leaves no 9 colours).
# Main colours: maximin over all pairs of min(normal dE / 15, CVD dE / 8, hue difference / 30 deg) = 1.112 (worst
# normal 16.7, CVD 8.9; dataviz validator --pairs all on white: PASS, contrast WARN for the light ones). Variant: same
# hue family (<= 20 deg), >= 9 normal / >= 4.5 CVD from its main colour (fallback 25 deg, 8 / 4), as far as possible
# from the other families. Step 14d assigns them to clusters by tree position (similar colours only for clusters close
# on the circle).
STRUCT_CLUSTER_COLOURS = {"salmon/red": ("#E68C78", "#94180D"), "ochre/khaki": ("#9A6509", "#A9873E"),
                          "green/olive": ("#66A516", "#5F7D3A"), "turquoise": ("#22CBB9", "#3BACB6"),
                          "teal/sky": ("#0B839E", "#37C2EF"), "blue": ("#60A5FC", "#0F52C4"),
                          "violet": ("#7D4AF2", "#9475FA"), "purple": ("#8B1196", "#D252D5"),
                          "pink": ("#E22E7E", "#A75B69")}
# 2026-12-10 (USER: the trees with the MMseqs2 -> Foldseek clusters of >= 4 domains, and a pie "using the same colors
# as the tree annotations"): one colour PER shown cluster (no re-use; 23 clusters), so a larger candidate palette for
# step 14d's unique-colour mode (--clustering / --min-cluster-size). 26 colours, ordered by OKLCH hue, from
# scripts/cluster_palette_search_20261210.py (deterministic; --check reproduces this list): OKLCH L 0.44-0.77,
# C >= 0.11, >= 2:1 on white, >= 15 normal / >= 8 CVD from #52514E, #4C4C4C, black, #CCBB44 and white, >= 10 normal
# from every ring colour of 14d; maximin over all pairs of min(normal dE / 15, CVD dE / 8) with at most 3 colours per
# 1/14 of the hue circle (without the cap the palette is mostly violet). Worst pair over all 26: normal 8.4, CVD 4.5
# (dataviz validator: band and chroma PASS, contrast WARN for 8 light colours -> number labels / slice labels; all-pairs
# separation FAILs by design for 26 colours). Two colours count as one hue family when their OKLCH hues differ by
# < STRUCT_UNIQUE_HUE_FAMILY_DEG (as step 14c's HUE_FAMILY_DEG).
STRUCT_CLUSTER_COLOURS_UNIQUE = ("#E0527F", "#B25664", "#D9818C", "#FF6557", "#A05001", "#8D7E22", "#63A402", "#10D095",
                                 "#3AB8A9", "#3EC7E3", "#1D94B7", "#2AA1FE", "#7DB4FC", "#0158B2", "#7C8CDB", "#7673FD",
                                 "#5A06FB", "#7867AE", "#8602D7", "#683997", "#AD41DA", "#D173F4", "#8C1382", "#B671A6",
                                 "#ED32C8", "#DC0D8C")
STRUCT_UNIQUE_HUE_FAMILY_DEG = 25.0
# UPI_RE and member_id_type: lib.cluster_list (imported above; 2026-12-02)


def _unversioned(a: str) -> str:
    return a.split(".")[0].upper()


def scan_search_db(hit_reps: set[str], upis: set[str], bases: set[str]) -> dict:
    """One pass over the search database's identical-sequence groups (step 03b, SEARCH_DB_GROUPS; ~24 M lines):
    the full member list of every hit (hits.tsv shortens long lists with '...(+n)'), the groups whose UniParc ID is
    one of `upis`, and the groups holding an accession whose unversioned form is one of `bases` (any version)."""
    t0 = time.time()
    pat = re.compile("|".join(re.escape(b) for b in sorted(bases))) if bases else None
    members, by_upi, by_base, n = {}, defaultdict(set), defaultdict(set), 0
    with gzip.open(SEARCH_DB_GROUPS, "rt", encoding="utf-8") as fh:
        if next(fh).rstrip("\n").split("\t") != ["representative", "n_members", "members", "defline", "upi"]:
            raise SystemExit(f"{SEARCH_DB_GROUPS.name}: unexpected header")
        for line in fh:
            n += 1
            rep = line[:line.find("\t")]
            upi = line[line.rfind("\t") + 1:].rstrip("\n")
            if not (rep in hit_reps or (upi and upi in upis) or (pat is not None and pat.search(line))):
                continue
            rep, _n, mem, _defl, upi = line.rstrip("\n").split("\t")
            ms = [m for m in mem.split(";") if m]
            if rep in hit_reps:
                members[rep] = ms
            if upi and upi in upis:
                by_upi[upi].add(rep)
            for m in {rep, *ms}:
                if _unversioned(m) in bases:
                    by_base[_unversioned(m)].add((rep, m))
    return {"members": members, "by_upi": by_upi, "by_base": by_base, "n_groups": n,
            "seconds": round(time.time() - t0, 1)}


def psiblast_best_evalues(path: Path, subjects: set[str]) -> dict[str, float]:
    """Best E-value of each subject (database representative, 'subject acc.ver') over all iterations of the
    production PSI-BLAST output (outfmt 7; reported = E <= psiblast.evalue)."""
    best = {}
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            f = ln.split("\t")
            if len(f) > 3 and f[2] in subjects:          # (psiblast's 'Search has CONVERGED!' line has no tabs)
                best[f[2]] = min(best.get(f[2], math.inf), float(f[3]))
    return best


def map_members(clusters: list[dict], cfg: dict) -> tuple[pd.DataFrame, dict]:
    """One row per member of the structural cluster list (a hand-cut extra domain of one protein; `clusters` from
    lib.cluster_list.load_cluster_list, since 2026-12-02), mapped to its PSI-BLAST hit and to the tree leaf (since
    2026-11-29 directly, no longer only through step 15's ID table):
      uniparc_id                 -> the hit with this UniParc ID (hits.tsv upi, case-insensitive; or the search-database
                                    group with this UniParc ID when that group is a hit);
      ncbi_accession_no_version  -> the hit holding an accession with this base (any '.version'; protein_acc,
                                    ncbi_protein_acc_mapped or the full identical-accession list); exactly one hit;
      other (INSDC IDs such as BHU16904) -> step 15's ID table (file name; project_hit_ids), else (2026-12-02) step 15's
                                    per-file table (the model file's own project hit), checked against the
                                    accession-base match.
    Step 15's tables are a cross-check: where the ID table (by file name, else UniParc ID) or, since 2026-12-02, the
    per-file table (the member's model file) names a hit, it must be the same.
    Status per tree: leaf_representative (the hit is a leaf) / in_leaf_cluster (only with redundancy reduction) /
    hit_not_in_tree (funnel_removed_at_stage: the step-07 stage that removed the hit) / not_a_hit (not_a_hit_reason:
    not in the searched database, or in it but not reported / not included by PSI-BLAST). cut_domain_file: the file of
    config inputs.cut_domains_dir (step 15's folder table) with the member's name, else with the member's UniParc ID.
    Returns (table, info with inputs and stats); nothing is dropped (one row per member, checked)."""
    trees = list(cfg["funnel"]["trees"])
    hits = read_tsv(INTERIM / "hits.tsv")
    hit_set = set(hits["protein_acc"])
    fs = read_tsv(INTERIM / "funnel_filtered_set.tsv").drop_duplicates("protein_acc").set_index("protein_acc")
    members = [(c["cluster"], m) for c in clusters for m in c["members"]]
    kinds = {m: member_id_type(m) for _, m in members}
    t_upis = {m.upper() for m, k in kinds.items() if k == "uniparc_id"}
    t_bases = {m.upper() for m, k in kinds.items() if k != "uniparc_id"}
    db = scan_search_db(hit_set, t_upis, t_bases)
    missing = sorted(hit_set - set(db["members"]))
    if missing:
        raise SystemExit(f"{len(missing)} hits are not representatives in {SEARCH_DB_GROUPS.name}: {missing[:5]}")
    # hit-side indexes
    upi_to_hits, base_to = defaultdict(set), defaultdict(set)
    for r in hits.itertuples(index=False):
        if r.upi:
            upi_to_hits[r.upi.upper()].add(r.protein_acc)
        ids = {r.protein_acc, r.ncbi_protein_acc_mapped, *db["members"][r.protein_acc],
               *[x for x in r.identical_accessions.split(";") if x and not x.startswith("...")]}
        for x in ids:
            if x and not UPI_RE.match(x):
                base_to[_unversioned(x)].add((r.protein_acc, x))
    for u, reps in db["by_upi"].items():
        upi_to_hits[u] |= reps & hit_set
    # step 15 (cross-check and the 'other' IDs)
    s15 = read_csv_table(STRUCT_ID_MAP)
    by_name, by_upi = defaultdict(list), defaultdict(list)
    for i, r in s15.iterrows():
        for nm in (r["file_name"], *r["structure_file"].split(";")):
            if nm:
                by_name[Path(nm).stem.lower()].append(i)
        if r["uniparc_id"]:
            by_upi[r["uniparc_id"].upper()].append(i)
    ff = read_csv_table(STRUCT_FOLDER_FILES)
    file_by_stem = {Path(p).stem.lower(): p for p in ff["relative_path"]}
    file_by_upi = defaultdict(list)
    for p, u in zip(ff["relative_path"], ff["uniparc_id"]):
        if u:
            file_by_upi[u.upper()].append(p)
    # 2026-12-02: the per-file table's own project hit of each model (cross-check; and the 'other' IDs that are not rows
    # of step 15's ID table)
    file_hits = {Path(p).stem.lower(): sorted({h for h in hs.split(";") if h})
                 for p, hs in zip(ff["relative_path"], ff["project_hit_ids"])}
    # PSI-BLAST evidence for members that are in the database but not hits
    seed = cfg["psiblast"]["seed"]["name"]
    psi_tsv = RAW / "psiblast_local" / seed / f"{seed}.tsv"
    reps_of = {m: (db["by_upi"].get(m.upper(), set()) if k == "uniparc_id"
                   else {rep for rep, _ in db["by_base"].get(m.upper(), set())}) for m, k in kinds.items()}
    best_e = psiblast_best_evalues(psi_tsv, {rep for v in reps_of.values() for rep in v} - hit_set)
    rep_ev, incl = float(cfg["psiblast"]["evalue"]), float(cfg["psiblast"]["inclusion_ethresh"])
    tmaps = {}
    for t in trees:
        tc = read_tsv(INTERIM / f"tree_set_{t}_clusters.tsv")
        lm = read_tsv(RESULTS / "tree" / t / "leaf_map.tsv")
        tmaps[t] = {"cluster_of": dict(zip(tc["protein_acc"], tc["cluster_id"])),
                    "is_rep": dict(zip(tc["protein_acc"], tc["is_representative"] == "True")),
                    "leaf_of": dict(zip(lm["cluster_id"], lm["leaf_id"]))}
    recs, problems, n_file_cross = [], [], 0
    for cid, m in members:
        k = kinds[m]
        rows = by_name.get(m.lower()) or by_upi.get(m.upper()) or []
        how = "name" if by_name.get(m.lower()) else ("uniparc_id" if rows else "none")
        s15_hits = sorted({h for i in rows for h in s15.at[i, "project_hit_ids"].split(";") if h})
        f_hits = file_hits.get(m.lower(), [])
        if k == "uniparc_id":
            cands, basis = sorted(upi_to_hits.get(m.upper(), set())), "uniparc_id"
            matched = m.upper()
        elif k == "ncbi_accession_no_version":
            pairs = base_to.get(m.upper(), set())
            cands, basis = sorted({h for h, _ in pairs}), "ncbi_accession_base"
            matched = ";".join(sorted({a for _, a in pairs}))
        else:
            if rows:
                cands, basis, matched = s15_hits, "step15_file_name", ";".join(s15_hits)
            else:   # 2026-12-02: not a row of step 15's ID table -> the model file's own step-15 match
                cands, basis, matched = f_hits, "step15_model_file", ";".join(f_hits)
            pairs = base_to.get(m.upper(), set())
            if pairs and sorted({h for h, _ in pairs}) != cands:
                problems.append(f"{m}: step 15 {cands} but accession base -> {sorted({h for h, _ in pairs})}")
        if len(cands) > 1:
            problems.append(f"{m}: several hits {cands}")
        if s15_hits and s15_hits != cands:
            problems.append(f"{m}: step-15 table {s15_hits} != direct mapping {cands}")
        if f_hits and f_hits != cands:
            problems.append(f"{m}: step-15 per-file table {f_hits} != direct mapping {cands}")
        n_file_cross += bool(f_hits)
        hit = cands[0] if cands else ""
        reason = stage = ""
        if not hit:
            basis, reps = "none", sorted(reps_of[m])
            if k == "other" and not rows and not f_hits:
                reason = "identifier not resolvable (not a UniParc ID or NCBI accession; not in step 15's table)"
            elif not reps:
                reason = "not in the searched database (NCBI txid2157 + UniParc Archaea, active entries)"
            else:
                ev = [best_e[r_] for r_ in reps if r_ in best_e]
                where = f"in the searched database as {';'.join(reps)}"
                if not ev:
                    reason = f"{where}; not reported by PSI-BLAST (E > {rep_ev:g} in every iteration)"
                elif min(ev) <= incl:
                    reason = f"{where}; included by PSI-BLAST (best E {min(ev):.2g}) but not in hits.tsv"
                    problems.append(f"{m}: {reason}")
                else:
                    reason = (f"{where}; reported by PSI-BLAST but never included (best E {min(ev):.2g} > "
                              f"inclusion {incl:g})")
        cfile = file_by_stem.get(m.lower(), "")
        cfile_how = "name" if cfile else ""
        if not cfile and k == "uniparc_id" and file_by_upi.get(m.upper()):
            cfile, cfile_how = ";".join(file_by_upi[m.upper()]), "uniparc_id"
        rec = {"structural_cluster": cid, "member": m, "member_id_type": k, "match_basis": basis,
               "matched_accession": matched if hit else "", "hit": hit, "id_map_match": how,
               "id_map_rows": len(rows), "step15_hit": ";".join(s15_hits), "cut_domain_file": cfile,
               "cut_domain_file_match": cfile_how}
        for t in trees:
            if not hit:
                st, leaf = "not_a_hit", ""
            elif hit not in tmaps[t]["cluster_of"]:
                st, leaf = "hit_not_in_tree", ""
                stage = (fs.at[hit, "removed_at_stage"] if hit in fs.index else "") or "passes all funnel stages"
            else:
                leaf = tmaps[t]["leaf_of"][tmaps[t]["cluster_of"][hit]]
                st = "leaf_representative" if tmaps[t]["is_rep"][hit] else "in_leaf_cluster"
            rec[f"status_{t}"], rec[f"leaf_{t}"] = st, leaf
        rec["funnel_removed_at_stage"], rec["not_a_hit_reason"] = stage, reason
        recs.append(rec)
    if problems:
        raise SystemExit("structural cluster members: mapping problems:\n  " + "\n  ".join(problems))
    df = pd.DataFrame(recs)
    if len(df) != len(members) or df["member"].str.lower().duplicated().any():
        raise SystemExit("structural cluster members: not exactly one row per member")
    t0 = trees[0]
    stem_members = {m.lower() for _, m in members}
    placed = df.loc[df[f"leaf_{t0}"] != "", f"leaf_{t0}"]
    info = {"inputs": [INTERIM / "hits.tsv", INTERIM / "funnel_filtered_set.tsv", SEARCH_DB_GROUPS, psi_tsv,
                       STRUCT_ID_MAP, STRUCT_FOLDER_FILES]
            + [p for t in trees for p in (INTERIM / f"tree_set_{t}_clusters.tsv", RESULTS / "tree" / t / "leaf_map.tsv")],
            "stats": {"n_members": len(df), "member_id_type": dict(Counter(df["member_id_type"])),
                      "match_basis": dict(Counter(df["match_basis"])),
                      **{f"status_{t}": dict(Counter(df[f"status_{t}"])) for t in trees},
                      "step15_cross_check": {"members_in_step15_table": int((df["id_map_match"] != "none").sum()),
                                             "with_a_step15_hit": int((df["step15_hit"] != "").sum()),
                                             "members_whose_model_file_has_a_step15_hit": n_file_cross,
                                             "differences": 0},
                      "ncbi_accession_matches": {m: a for m, a, k in zip(df["member"], df["matched_accession"],
                                                                          df["member_id_type"])
                                                 if k == "ncbi_accession_no_version"},
                      "ncbi_accession_all_versions_in_database": {
                          m: sorted(a for _, a in db["by_base"].get(m.upper(), set()))
                          for m, k in kinds.items() if k == "ncbi_accession_no_version"},
                      "hit_not_in_tree": {m: f"{h} ({s})" for m, h, s in zip(df["member"], df["hit"],
                                                                             df["funnel_removed_at_stage"]) if s},
                      "not_a_hit": dict(zip(df.loc[df["hit"] == "", "member"],
                                            df.loc[df["hit"] == "", "not_a_hit_reason"])),
                      f"leaves_with_several_members_{t0}": {lf: n for lf, n in placed.value_counts().items() if n > 1},
                      "cut_domain_file_match": dict(Counter(df["cut_domain_file_match"].replace("", "none"))),
                      "members_without_cut_domain_file": sorted(df.loc[df["cut_domain_file"] == "", "member"]),
                      "cut_domain_files_not_in_cluster_file": sorted(p for s, p in file_by_stem.items()
                                                                     if s not in stem_members),
                      "search_database_scan": {"groups": db["n_groups"], "seconds": db["seconds"]}}}
    return df, info


def leaf_struct_columns(mt: pd.DataFrame, tree: str) -> dict[str, tuple[str, str]]:
    """{leaf: ('3;7', '2;1')} = the structural clusters of the cut domains mapped to the leaf and their numbers of
    domains (ascending cluster number)."""
    placed = mt[mt[f"leaf_{tree}"] != ""]
    leaf_cl = defaultdict(Counter)
    for lf, c in zip(placed[f"leaf_{tree}"], placed["structural_cluster"]):
        leaf_cl[lf][int(c)] += 1
    return {lf: (";".join(str(c) for c in sorted(cs)), ";".join(str(cs[c]) for c in sorted(cs)))
            for lf, cs in leaf_cl.items()}


def struct_markers(df: pd.DataFrame, mt: pd.DataFrame, tree: str, coloured: set | None = None) -> dict:
    """Markers of the structural-cluster figure layers, from the leaf table (structural_clusters /
    structural_cluster_n_domains) and the member table (status counts): kind per leaf = its cluster number if that
    cluster has its own colour (`coloured`, e.g. step 14d's coloured clusters; default clusters 1-N_NAMED), 'other'
    otherwise, or 'multiple' (domains of several clusters on one leaf)."""
    leaf_cl = {}
    for lf, cs, ns in zip(df["leaf_id"], df["structural_clusters"], df["structural_cluster_n_domains"]):
        if cs:
            leaf_cl[lf] = {int(c): int(n) for c, n in zip(cs.split(";"), ns.split(";"))}
    own = (lambda c: c in coloured) if coloured is not None else (lambda c: c <= N_NAMED)
    kind = {lf: ("multiple" if len(cs) > 1 else (min(cs) if own(min(cs)) else "other"))
            for lf, cs in leaf_cl.items()}
    placed = mt[mt[f"leaf_{tree}"] != ""]
    per_cluster = Counter(int(c) for c in placed["structural_cluster"])
    from_leaves = Counter()
    for cs in leaf_cl.values():
        for c, n in cs.items():
            from_leaves[c] += n
    if per_cluster != from_leaves:
        raise SystemExit("structural clusters: leaf table and member table disagree")
    status = {c: Counter(mt.loc[mt["structural_cluster"].astype(int) == c, f"status_{tree}"])
              for c in sorted(set(mt["structural_cluster"].astype(int)))}
    return {"leaf_clusters": leaf_cl, "kind": kind, "members_placed": per_cluster, "status_per_cluster": status,
            "status_total": dict(Counter(mt[f"status_{tree}"])),
            "collisions": {lf: dict(cs) for lf, cs in leaf_cl.items() if len(cs) > 1}}
