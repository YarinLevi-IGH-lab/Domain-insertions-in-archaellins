"""Step 05 - genomic context / archaellum-operon annotation of archaellin hits.

Usage (from project root):
    env\\Scripts\\python.exe scripts\\05_genomic_context.py
    env\\Scripts\\python.exe scripts\\05_genomic_context.py --input my.tsv --out-prefix results/validation/pi_

Input: any TSV with a ``protein_acc`` column (default data/interim/hits.tsv).
Outputs (default prefix results/annotation/):
    <prefix>genomic_context.tsv     one row per protein_acc
    <prefix>neighbourhood_genes.tsv one row per CDS in the window of each protein
Also (shared, step-level): data/interim/reference_neighbourhood_proteins.{tsv,fasta},
data/interim/reference_neighbourhood_uniprot_search.tsv, BLAST DBs in data/interim/context_blastdb/.

Method
------
1. Location: lib.ncbi_helpers.resolve_ipg (Identical Protein Groups; same rule
   as step 06) -> nucleotide accession, CDS start/stop/strand, assembly.
2. Region: contig length from efetch(db=nuccore, rettype=docsum). The region
   [start - window_bp, stop + window_bp] (clipped to the contig) is fetched with
   efetch(rettype=gbwithparts, seq_start/seq_stop); fetch boundaries are aligned
   to a REGION_GRID_BP grid so neighbouring proteins share one cached download.
   All CDS features overlapping the analysis window are kept (pseudo CDS
   included; RNA genes are not counted). window_truncated_left/right = the
   window reached a contig end (absence of genes is then uncertain).
3. Classification of every neighbouring CDS:
   - homology: blastp (BLAST+) of the translation against the reference set
     (data/interim/reference_neighbourhood_proteins.fasta: PI FlaH/I/J UniParc
     entries, model-archaea ArlF/G/CDE/X, Che proteins, MCPs, archaellins, and
     decoys = non-archaellum T4P ATPases/platform proteins and RecA/KaiC ATPases).
     Per subject, HSPs are merged; a subject passes if E <= homology_evalue and
     query and subject coverage >= homology_min_query_cov. The category of the
     best passing subject (highest bitscore) is the homology call; a decoy best
     hit means "not an archaellum gene".
   - annotation: keyword rules on /gene and /product (context_helpers.ANNOT_RULES).
     Generic NCBI names ("type II/IV secretion system ATPase", "type II secretion
     system F family protein", "archaellin/type IV pilin N-terminal domain") are
     'ambiguous' and never counted on their own.
   - CheY additionally needs query coverage >= 0.8 (CATEGORY_MIN_QCOV), because
     receiver+output-domain response regulators otherwise pass as CheY.
   - final call: homology if present (annotation conflicts flagged), otherwise a
     specific annotation category - unless the best hit that fails only the
     coverage rule points to another category (e.g. a 1,200-aa 'FlaI' whose best
     hit is a pilus ATPase): then the annotation is rejected and flagged.
     Best vs second-best category within 5% bitscore -> '[near_tie:<cat>]'.
   - archaellin (separately): (a) accession in data/interim/hits.tsv or in the
     --input table, (b) N-terminal NTERM aa blastp vs N-terminal regions of
     reference archaellins, reference structures and PSI-BLAST hits
     (data/interim/context_blastdb/archaellin_nterm.fasta; E <= archaellin_nterm_evalue) where the best
     N-terminal hit must be an archaellin and not a decoy N-terminus (archaeal
     type IV pilins, ArlF, ArlG - all carry class III signal peptides) and the
     CDS must not already be classified as another category, (c) product matches
     flagellin/archaellin/ArlA/ArlB/FlaA/FlaB (not the ambiguous PGAP
     'archaellin/type IV pilin N-terminal domain'), (d) full-length best homology
     hit = reference archaellin. Evidence recorded; archaellin_confidence = 'low'
     when the only evidence is (b) with E > NTERM_STRONG_E (1e-10), else 'high'.
     USER 2026-11-03: the lab list (source_members.fasta) is not an N-terminal
     reference, and hits that step 07 removes from every tree (lib.common.all_trees_excluded:
     the lab-supplement hits) are neither N-terminal references nor evidence (a).
   - Reference corrections: two PI entries in flaH_I_J.xlsx are not ArlH/ArlI
     (context_helpers.PI_REF_OVERRIDES); replaced by Hbt VNG_0950G / VNG_0949G.
4. Distances: edge-to-edge nt distance between the query CDS and the neighbour
   (0 = overlapping/adjacent), number of CDS between them, relative position
   (upstream/downstream w.r.t. the query strand), same/opposite strand.

genomic_context.tsv columns
---------------------------
protein_acc, ipg_status, ipg_protein, organism, nuc_acc, start, stop, strand, assembly,
biosample, bioproject, contig_len, contig_title, molecule, topology, region_status,
window_start, window_end, window_truncated_left, window_truncated_right,
query_cds_found, query_locus_tag, query_product, n_cds_window,
for G in flaH flaI flaJ flaF flaG flaCDE flaX:
    G_dist_bp, G_n_genes_between, G_protein, G_evidence     (nearest instance)
operon_closest_gene, operon_closest_dist_bp, operon_genes_present (sorted, ';'),
archaellum_locus_call: complete_core (H+I+J) | partial_with_H | J/I_only_ambiguous_T4F |
    accessory_only (F/G/CDE/X only) | none | not_determined,
absence_uncertain (window truncated and call != complete_core),
flaI_walkerA_exact (PI motif, input file), flaI_walkerA_exact_pos (1-based),
flaI_walkerA_generic_match / flaI_walkerA_pos (first match of config walkerA_regex),
che_closest_gene, che_closest_dist_bp, che_closest_protein, n_che_genes_window
(cheA/B/C/D/F/R/W/Y, MCP and annotation-only 'chemotaxis'), n_che_core_window
(cheA/B/C/D/F/R/W only), che_genes_window (gene:protein:dist, by distance),
n_other_archaellins_window, n_other_archaellins_high, other_archaellins
(protein:dist:evidence-codes, '(low)' = low confidence),
nearest_archaellin_dist_bp, archaellin_cluster_size, archaellin_cluster_members
(maximal run of archaellin CDS containing the query in which consecutive
archaellins are separated by <= ARCHAELLIN_CLUSTER_MAX_GAP_GENES other CDS),
archaellin_cluster_size_high (same, high-confidence archaellins only),
n_t4p_decoy_window, t4p_decoy_genes (non-archaellum T4P ATPase/platform/pilin homologs),
annotation_conflicts (CDS whose NCBI name says Fla*/Che* but homology disagrees).

All distances are restricted to report_max_distance_bp; 'nearest instance' =
smallest edge-to-edge distance. Empty = not found in the window.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import re
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import (INTERIM, RESULTS, ROOT, all_trees_excluded, annotation_exclusion_files, get_logger,  # noqa: E402
                        load_config, nterm_region_length, write_step_manifest)
from lib.ncbi_helpers import resolve_ipg  # noqa: E402
from lib import context_helpers as ch  # noqa: E402

STEP = "05_genomic_context"
# Parameters proposed for config.yaml (genomic_context section); read from config when present.
DEFAULTS = {
    "archaellin_cluster_max_gap_genes": 2,
    "region_grid_bp": 10000,
}
# CheY is a lone receiver domain; generic response regulators (receiver + output
# domain) otherwise pass the 0.5 coverage rule. Require the neighbour to be mostly
# receiver domain (query coverage >= 0.8) for a CheY call.
CATEGORY_MIN_QCOV = {"cheY": 0.8}
# Best and second-best categories within 5% bitscore -> flagged as near tie
NEAR_TIE_FRACTION = 0.95
# N-terminal-only archaellin calls with E above this are reported as low confidence
NTERM_STRONG_E = 1e-10
CHE_CORE = ["cheA", "cheB", "cheC", "cheD", "cheF", "cheR", "cheW"]


def strip_v(acc: str) -> str:
    return (acc or "").split(".")[0].strip()


def read_input(path: Path) -> list[str]:
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    accs = [r["protein_acc"].strip() for r in rows if r.get("protein_acc", "").strip()]
    return list(dict.fromkeys(accs))


def write_tsv(path: Path, rows: list[dict], cols: list[str]):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in cols})


def build_nterm_db(refs: list[dict], nterm_len: int, out_fasta: Path, db: Path, logger,
                   exclude: set[str]) -> dict:
    """N-terminal regions of reference archaellins (+ reference structures and PSI-BLAST hits when present).

    USER 2026-11-03: the lab list (source_members.fasta) is not used, and hits in `exclude` (removed from
    every tree by step 07: the lab-supplement hits) are skipped.
    """
    seqs: dict[str, tuple[str, str]] = {}
    src_counts = Counter()

    def add(name, seq, src):
        s = seq.replace("-", "").replace("*", "").upper()[:nterm_len]
        if len(s) < 20:
            return
        if s not in seqs:
            seqs[s] = (name, src)
            src_counts[src] += 1

    for r in refs:
        if r["category"] == ch.ARCHAELLIN_CAT:
            add(r["ref_id"], r["sequence"], "model_archaea_uniprot")
    n_skipped = 0
    for fname in ("reference_structures.fasta", "hits_full.fasta"):
        p = INTERIM / fname
        if p.exists():
            for h, s in ch.read_fasta(p):
                if h.split()[0] in exclude:
                    n_skipped += 1
                    continue
                add(h.split()[0], s, fname)
        else:
            logger.info("N-term archaellin DB: %s not present (yet) - skipped", fname)
    # decoy N-termini (pilins, ArlF, ArlG): an archaellin N-term call requires that the
    # best N-terminal hit is an archaellin, not one of these
    decoys: dict[str, tuple[str, str]] = {}
    for r in refs:
        if r["category"] in ch.NTERM_DECOY_CATS:
            s = r["sequence"].upper()[:nterm_len]
            if s not in seqs and s not in decoys:
                decoys[s] = (r["ref_id"], r["category"])
                src_counts["decoy_" + r["category"]] += 1
    with open(out_fasta, "w", encoding="utf-8") as fh:
        for i, (s, (name, src)) in enumerate(seqs.items(), 1):
            fh.write(f">NT{i:05d} {name} src={src}\n{s}\n")
        for i, (s, (name, cat)) in enumerate(decoys.items(), 1):
            fh.write(f">NTD{i:04d}_{cat} {name}\n{s}\n")
    ch.makeblastdb(out_fasta, db, STEP, logger)
    logger.info("N-term archaellin DB: %d sequences %s; %d excluded hits skipped", len(seqs), dict(src_counts),
                n_skipped)
    return dict(src_counts)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--input", default=str(INTERIM / "hits.tsv"))
    ap.add_argument("--out-prefix", default=str(RESULTS / "annotation") + "/")
    ap.add_argument("--workers", type=int, default=4, help="parallel region downloads (rate-limited)")
    ap.add_argument("--threads", type=int, default=4, help="blastp threads")
    ap.add_argument("--limit", type=int, default=0, help="debug: only first N proteins")
    args = ap.parse_args()

    global NEAR_TIE_FRACTION, NTERM_STRONG_E
    cfg = load_config()
    gc = cfg["genomic_context"]
    CATEGORY_MIN_QCOV["cheY"] = float(gc.get("chey_min_query_cov", CATEGORY_MIN_QCOV["cheY"]))
    NEAR_TIE_FRACTION = float(gc.get("near_tie_fraction", NEAR_TIE_FRACTION))
    NTERM_STRONG_E = float(gc.get("archaellin_nterm_high_conf_evalue", NTERM_STRONG_E))
    window = int(gc["window_bp"])
    max_report = int(gc["report_max_distance_bp"])
    hom_e = float(gc["homology_evalue"])
    hom_cov = float(gc["homology_min_query_cov"])
    nterm_e = float(gc["archaellin_nterm_evalue"])
    walker_rx = re.compile(gc["walkerA_regex"])
    max_gap = int(gc.get("archaellin_cluster_max_gap_genes", DEFAULTS["archaellin_cluster_max_gap_genes"]))
    grid = int(gc.get("region_grid_bp", DEFAULTS["region_grid_bp"]))
    nterm_len = nterm_region_length(cfg)   # 2026-11-16: the seed's master length (67), not a fixed 65
    walker_exact = re.sub(r"\s+", "", (ROOT / cfg["inputs"]["walkerA_motif_file"]).read_text(encoding="utf-8")).upper()

    in_path = Path(args.input)
    if not in_path.is_absolute():
        in_path = ROOT / in_path
    prefix = args.out_prefix
    out_prefix = Path(prefix) if Path(prefix).is_absolute() else ROOT / prefix
    if prefix.endswith(("/", "\\")):
        out_ctx = out_prefix / "genomic_context.tsv"
    else:
        out_ctx = Path(str(out_prefix) + "genomic_context.tsv")
    out_nb = Path(str(out_ctx).replace("genomic_context.tsv", "neighbourhood_genes.tsv"))
    is_default = out_ctx == RESULTS / "annotation" / "genomic_context.tsv"
    tag = "" if is_default else "__" + re.sub(r"[^A-Za-z0-9]+", "_", str(out_ctx.relative_to(ROOT).with_suffix("")))
    step_name = STEP + tag
    logger = get_logger(step_name)
    t_start = time.time()
    timings = {}

    accs = read_input(in_path)
    if args.limit:
        accs = accs[:args.limit]
    logger.info("input %s: %d unique protein accessions", in_path.relative_to(ROOT) if in_path.is_relative_to(ROOT) else in_path, len(accs))

    # ---------------- reference set + BLAST DBs ---------------- #
    t = time.time()
    work = INTERIM / "context_blastdb"
    work.mkdir(parents=True, exist_ok=True)
    ref_tsv = INTERIM / "reference_neighbourhood_proteins.tsv"
    ref_fa = INTERIM / "reference_neighbourhood_proteins.fasta"
    search_tsv = INTERIM / "reference_neighbourhood_uniprot_search.tsv"
    refs = ch.build_reference_set(cfg, ref_tsv, ref_fa, search_tsv, logger)
    ref_by_id = {r["ref_id"]: r for r in refs}
    ch.makeblastdb(ref_fa, work / "refs", STEP, logger)
    # hits removed from every tree by step 07 (lab-supplement hits): no N-term reference, no evidence (a)
    hits_rows = []
    hits_tsv = INTERIM / "hits.tsv"
    if hits_tsv.exists():
        with open(hits_tsv, encoding="utf-8") as fh:
            hits_rows = list(csv.DictReader(fh, delimiter="\t"))
    excluded = all_trees_excluded(hits_rows, cfg)
    nterm_fa = work / "archaellin_nterm.fasta"
    nterm_sources = build_nterm_db(refs, nterm_len, nterm_fa, work / "archaellin_nterm", logger, excluded)
    timings["references_s"] = round(time.time() - t, 1)

    # hit set for archaellin evidence (a)
    excl_v = {strip_v(a) for a in excluded}
    hitset_hits = {strip_v(r["protein_acc"]) for r in hits_rows} - excl_v
    hitset_input = {strip_v(a) for a in accs} - excl_v
    logger.info("archaellin accession sets: hits.tsv=%d, input=%d (excluded hits: %d)", len(hitset_hits),
                len(hitset_input), len(excluded))

    # ---------------- IPG + contig lengths ---------------- #
    t = time.time()
    ipg = resolve_ipg(sorted(set(accs)))
    n_ok = sum(1 for v in ipg.values() if v.get("ipg_status") == "ok")
    logger.info("IPG: %d/%d resolved to a CDS location", n_ok, len(accs))
    nucs = sorted({v["nuc_acc"] for v in ipg.values() if v.get("ipg_status") == "ok"})
    cinfo = ch.contig_info(nucs)
    timings["ipg_contig_s"] = round(time.time() - t, 1)

    # ---------------- region fetch (grid-aligned, parallel, cached) ---------------- #
    t = time.time()
    plan = {}
    for a in accs:
        v = ipg.get(a, {})
        if v.get("ipg_status") != "ok":
            continue
        clen = (cinfo.get(v["nuc_acc"]) or {}).get("length")
        plan[a] = (v["nuc_acc"],) + ch.grid_region(v["start"], v["stop"], window, grid, clen)
    keys = sorted(set(plan.values()))
    logger.info("regions to fetch: %d for %d proteins (grid %d bp)", len(keys), len(plan), grid)
    parsed: dict[tuple, dict] = {}
    errors: dict[tuple, str] = {}

    def job(k):
        nuc, fs, fe = k
        gb = ch.fetch_region_gb(nuc, fs, fe)
        return ch.parse_region(gb, fs)

    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as ex:
        futs = {ex.submit(job, k): k for k in keys}
        for i, f in enumerate(as_completed(futs), 1):
            k = futs[f]
            try:
                parsed[k] = f.result()
            except Exception as err:  # noqa: BLE001
                errors[k] = f"{type(err).__name__}: {str(err)[:200]}"
                logger.warning("region %s failed: %s", k, errors[k])
            if i % 100 == 0 or i == len(keys):
                logger.info("regions %d/%d (%.0fs)", i, len(keys), time.time() - t)
    timings["region_fetch_s"] = round(time.time() - t, 1)

    # ---------------- per-protein neighbourhoods ---------------- #
    t = time.time()
    seq_ids: dict[str, str] = {}   # sequence -> S id
    neigh: dict[str, dict] = {}
    for a in accs:
        v = ipg.get(a, {})
        rec = {"protein_acc": a, "ipg_status": v.get("ipg_status", "not_found"), **{
            k: v.get(k, "") for k in ("ipg_protein", "organism", "nuc_acc", "start", "stop", "strand", "assembly")}}
        neigh[a] = rec
        if a not in plan:
            rec["region_status"] = "no_ipg_location"
            continue
        k = plan[a]
        if k not in parsed:
            rec["region_status"] = "fetch_failed: " + errors.get(k, "")
            continue
        reg = parsed[k]
        nuc, fs, fe = k
        clen = (cinfo.get(nuc) or {}).get("length")
        title = (cinfo.get(nuc) or {}).get("title", "") or reg["definition"]
        fetched_end = fs + reg["record_len"] - 1
        qs, qe = int(v["start"]), int(v["stop"])
        ws, we = qs - window, qe + window
        rec.update({
            "region_status": "ok", "contig_len": clen or "", "contig_title": title,
            "biosample": reg["biosample"], "bioproject": reg["bioproject"],
            "topology": reg["topology"],
            "molecule": ("plasmid:" + reg["plasmid"]) if reg["plasmid"] else (
                "plasmid" if "plasmid" in title.lower() else (
                    "chromosome" if (reg["chromosome"] or "chromosome" in title.lower()
                                     or "complete genome" in title.lower()) else "contig")),
            "window_start": max(1, ws), "window_end": min(we, clen or fetched_end),
            "window_truncated_left": ws < 1,
            "window_truncated_right": we > (clen if clen else fetched_end),
        })
        if not rec["assembly"] and reg["dblink_assembly"]:
            rec["assembly"] = reg["dblink_assembly"]
        cds = [c for c in reg["cds"] if c["end"] >= ws and c["start"] <= we]
        # identify the query CDS
        qidx = None
        for i, c in enumerate(cds):
            if c["protein_id"] and strip_v(c["protein_id"]) in (strip_v(a), strip_v(v.get("ipg_protein", ""))):
                qidx = i
                break
        if qidx is None:
            for i, c in enumerate(cds):
                if c["start"] == qs and c["end"] == qe:
                    qidx = i
                    break
        rec["query_cds_found"] = qidx is not None
        if qidx is not None:
            qs, qe = cds[qidx]["start"], cds[qidx]["end"]
            rec["query_locus_tag"] = cds[qidx]["locus_tag"]
            rec["query_product"] = cds[qidx]["product"]
            qpos = qidx
        else:
            # position of the query among the CDS (for gene counts) by coordinate
            qpos = sum(1 for c in cds if c["start"] < qs) - 0.5
        rec["n_cds_window"] = len(cds)
        rows = []
        for i, c in enumerate(cds):
            c = dict(c)
            c["is_query"] = (i == qidx)
            c["cds_index"] = i
            c["dist_bp"] = ch.edge_distance(qs, qe, c["start"], c["end"])
            c["n_genes_between"] = int(max(0, abs(i - qpos) - 1)) if qidx is not None else int(abs(i - qpos) - 0.5)
            c["rel_position"] = "query" if c["is_query"] else ch.relative_position(qs, qe, v["strand"], c["start"], c["end"])
            c["same_strand"] = c["strand"] == v["strand"]
            c["length_aa"] = len(c["translation"]) if c["translation"] else ""
            if c["translation"]:
                sid = seq_ids.setdefault(c["translation"], f"S{len(seq_ids) + 1:07d}")
                c["_sid"] = sid
            rows.append(c)
        rec["_cds"] = rows
    timings["parse_s"] = round(time.time() - t, 1)

    # ---------------- BLAST classification ---------------- #
    t = time.time()
    tagdir = work / ("run" + (tag or "__default"))
    tagdir.mkdir(parents=True, exist_ok=True)
    q_full = tagdir / "neighbours.fasta"
    q_nt = tagdir / "neighbours_nterm.fasta"
    with open(q_full, "w", encoding="utf-8") as f1, open(q_nt, "w", encoding="utf-8") as f2:
        for s, sid in seq_ids.items():
            f1.write(f">{sid}\n{s}\n")
            f2.write(f">{sid}\n{s[:nterm_len]}\n")
    hom = {}
    nt = {}
    if seq_ids:
        out_full = tagdir / "neighbours_vs_refs.tsv"
        out_nt = tagdir / "neighbours_nterm_vs_archaellin_nterm.tsv"
        ch.blastp(q_full, work / "refs", out_full, hom_e, STEP, threads=args.threads, logger=logger)
        ch.blastp(q_nt, work / "archaellin_nterm", out_nt, nterm_e, STEP, threads=args.threads, logger=logger)
        hom = ch.parse_blast_pairs(out_full)
        nt = ch.parse_blast_pairs(out_nt)
    logger.info("BLAST: %d unique neighbour proteins; %d with ref hits; %d with N-term archaellin hits",
                len(seq_ids), len(hom), len(nt))
    timings["blast_s"] = round(time.time() - t, 1)

    def hom_call(sid):
        best, second = None, None
        for d in hom.get(sid, []):
            cat = ref_by_id[d["sseqid"]]["category"]
            qmin = max(hom_cov, CATEGORY_MIN_QCOV.get(cat, 0))
            if d["evalue"] <= hom_e and d["qcov"] >= qmin and d["scov"] >= hom_cov:
                if best is None:
                    best = (cat, d)
                elif second is None and cat != best[0]:
                    second = (cat, d)
                    break
        return best, second

    # ---------------- classify CDS + summaries ---------------- #
    nb_rows, ctx_rows = [], []
    exact_motif_rx = re.compile(re.escape(walker_exact))
    for a in accs:
        rec = neigh[a]
        rows = rec.pop("_cds", None)
        if rows is None:
            rec["archaellum_locus_call"] = "not_determined"
            ctx_rows.append(rec)
            continue
        for c in rows:
            sid = c.pop("_sid", None)
            best, second = hom_call(sid) if sid else (None, None)
            hcat = best[0] if best else ""
            if best:
                d = best[1]
                c.update({"homology_category": hcat, "homology_ref": d["sseqid"],
                          "homology_ref_acc": ref_by_id[d["sseqid"]]["accession"],
                          "homology_evalue": f"{d['evalue']:.2g}", "homology_bitscore": d["bitscore"],
                          "homology_pident": d["pident"], "homology_qcov": d["qcov"], "homology_scov": d["scov"]})
            near_tie = False
            if second:
                c["homology_second_category"] = second[0]
                c["homology_second_bitscore"] = second[1]["bitscore"]
                near_tie = second[1]["bitscore"] >= NEAR_TIE_FRACTION * best[1]["bitscore"]
            c["homology_near_tie"] = near_tie
            acat, amatch = ch.annotate(c["product"], c["gene"])
            c["annotation_category"], c["annotation_match"] = acat, amatch
            raw = next((d for d in hom.get(sid, []) if d["evalue"] <= hom_e), None) if sid else None
            raw_cat = ref_by_id[raw["sseqid"]]["category"] if raw else ""
            if raw and not best:
                c["homology_lowcov_category"] = raw_cat
                c["homology_lowcov_ref"] = raw["sseqid"]
                c["homology_lowcov_qcov_scov"] = f"{raw['qcov']}/{raw['scov']}"
            final, basis, conflict = ch.combine_calls(hcat, acat, raw_cat if not best else "")
            if near_tie:
                basis += f"[near_tie:{second[0]}]"
            c["final_category"], c["call_basis"], c["call_conflict"] = final, basis, conflict
            # archaellin evidence
            ev = []
            pid = strip_v(c["protein_id"])
            if pid and pid in hitset_hits:
                ev.append("a:hits_tsv")
            if pid and pid in hitset_input:
                ev.append("a:input_set")
            other_cat = final and final not in (ch.ARCHAELLIN_CAT,) and not final.endswith("_ambiguous")
            b_e = None
            if sid and sid in nt:
                d = nt[sid][0]                     # best N-terminal hit (by bitscore)
                if d["evalue"] <= nterm_e:
                    if d["sseqid"].startswith("NTD"):
                        c["nterm_rejected"] = "best_nterm_hit=" + d["sseqid"].split("_", 1)[1]
                    elif other_cat:
                        c["nterm_rejected"] = "classified_as=" + final
                    else:
                        b_e = d["evalue"]
                        ev.append(f"b:nterm(E={d['evalue']:.1g})")
            if acat == ch.ARCHAELLIN_CAT and not other_cat:
                ev.append(f"c:annot({amatch})")
            if hcat == ch.ARCHAELLIN_CAT:
                ev.append(f"d:fullhom(E={float(c['homology_evalue']):.1g})")
            c["is_archaellin"] = bool(ev)
            c["archaellin_evidence"] = ";".join(ev)
            # confidence: 'high' unless the only evidence is a weak N-terminal hit
            strong = any(e[0] in "acd" for e in ev) or (b_e is not None and b_e <= NTERM_STRONG_E)
            c["archaellin_confidence"] = ("high" if strong else "low") if ev else ""
            c["in_report_range"] = c["dist_bp"] <= max_report
            c["protein_acc"] = a
            c["nuc_acc"] = rec["nuc_acc"]

        others = [c for c in rows if not c["is_query"] and c["in_report_range"]]
        # operon genes
        present = []
        best_overall = None
        for g in ch.OPERON_CATS:
            inst = sorted([c for c in others if c["final_category"] == g], key=lambda c: c["dist_bp"])
            if inst:
                n = inst[0]
                present.append(g)
                rec[f"{g}_dist_bp"] = n["dist_bp"]
                rec[f"{g}_n_genes_between"] = n["n_genes_between"]
                rec[f"{g}_protein"] = n["protein_id"] or n["locus_tag"]
                evs = n["call_basis"]
                if n.get("homology_ref"):
                    evs += f":{n['homology_ref']}(E={n['homology_evalue']},id={n['homology_pident']})"
                if n["annotation_match"]:
                    evs += f";annot='{n['annotation_match']}'"
                if len(inst) > 1:
                    evs += f";n_copies={len(inst)}"
                rec[f"{g}_evidence"] = evs
                if best_overall is None or n["dist_bp"] < best_overall[1]:
                    best_overall = (g, n["dist_bp"])
        rec["operon_genes_present"] = ";".join(sorted(present))
        if best_overall:
            rec["operon_closest_gene"], rec["operon_closest_dist_bp"] = best_overall
        H, I, J = ("flaH" in present), ("flaI" in present), ("flaJ" in present)
        if H and I and J:
            call = "complete_core"
        elif H:
            call = "partial_with_H"
        elif I or J:
            call = "J/I_only_ambiguous_T4F"
        elif present:
            call = "accessory_only"
        else:
            call = "none"
        rec["archaellum_locus_call"] = call
        rec["absence_uncertain"] = bool((rec["window_truncated_left"] or rec["window_truncated_right"])
                                        and call != "complete_core")
        # Walker A on nearest FlaI
        if I:
            fi = min((c for c in others if c["final_category"] == "flaI"), key=lambda c: c["dist_bp"])
            seq = fi["translation"]
            m = exact_motif_rx.search(seq)
            rec["flaI_walkerA_exact"] = bool(m)
            rec["flaI_walkerA_exact_pos"] = m.start() + 1 if m else ""
            gm = walker_rx.search(seq)
            rec["flaI_walkerA_generic_match"] = gm.group(0) if gm else ""
            rec["flaI_walkerA_pos"] = gm.start() + 1 if gm else ""
        # chemotaxis
        che = sorted([c for c in others if c["final_category"] in ch.CHE_CATS + ["che_unspecified"]],
                     key=lambda c: c["dist_bp"])
        rec["n_che_genes_window"] = len(che)
        rec["n_che_core_window"] = sum(1 for c in che if c["final_category"] in CHE_CORE)
        if che:
            rec["che_closest_gene"] = che[0]["final_category"]
            rec["che_closest_dist_bp"] = che[0]["dist_bp"]
            rec["che_closest_protein"] = che[0]["protein_id"] or che[0]["locus_tag"]
            rec["che_genes_window"] = ";".join(
                f"{c['final_category']}:{c['protein_id'] or c['locus_tag']}:{c['dist_bp']}" for c in che)
        # archaellins
        arch = sorted([c for c in others if c["is_archaellin"]], key=lambda c: c["dist_bp"])
        rec["n_other_archaellins_window"] = len(arch)
        rec["n_other_archaellins_high"] = sum(1 for c in arch if c["archaellin_confidence"] == "high")
        if arch:
            rec["other_archaellins"] = ";".join(
                f"{c['protein_id'] or c['locus_tag']}:{c['dist_bp']}:"
                + ",".join(e.split(':')[0] for e in c["archaellin_evidence"].split(';'))
                + ("" if c["archaellin_confidence"] == "high" else "(low)") for c in arch)
            rec["nearest_archaellin_dist_bp"] = arch[0]["dist_bp"]

        def cluster(high_only: bool):
            idxs = sorted({c["cds_index"] for c in rows if c["is_query"] or (
                c["is_archaellin"] and c["in_report_range"]
                and (not high_only or c["archaellin_confidence"] == "high"))})
            q = next(c["cds_index"] for c in rows if c["is_query"])
            lo = hi = idxs.index(q)
            while lo > 0 and idxs[lo] - idxs[lo - 1] - 1 <= max_gap:
                lo -= 1
            while hi < len(idxs) - 1 and idxs[hi + 1] - idxs[hi] - 1 <= max_gap:
                hi += 1
            return [rows[i] for i in idxs[lo:hi + 1]]

        if rec.get("query_cds_found"):
            members = cluster(False)
            rec["archaellin_cluster_size"] = len(members)
            rec["archaellin_cluster_members"] = ";".join(m["protein_id"] or m["locus_tag"] for m in members)
            rec["archaellin_cluster_size_high"] = len(cluster(True))
        # T4P decoys
        dec = sorted([c for c in others if c["final_category"] in ("T4P_ATPase", "T4P_platform", "T4P_pilin")],
                     key=lambda c: c["dist_bp"])
        rec["n_t4p_decoy_window"] = len(dec)
        rec["t4p_decoy_genes"] = ";".join(f"{c['final_category']}:{c['protein_id'] or c['locus_tag']}:{c['dist_bp']}"
                                          for c in dec)
        # genes whose NCBI annotation names an archaellum/che protein but homology says otherwise
        conf = sorted([c for c in others if c["call_conflict"] or (
            c["annotation_category"] in ch.OPERON_CATS and c["final_category"] != c["annotation_category"])],
            key=lambda c: c["dist_bp"])
        rec["annotation_conflicts"] = ";".join(
            f"{c['protein_id'] or c['locus_tag']}:annot={c['annotation_category']}"
            f"->hom={c.get('homology_category') or (c.get('homology_lowcov_category', '') + '(lowcov)' if c.get('homology_lowcov_category') else 'none')}"
            f":{c['dist_bp']}" for c in conf)
        ctx_rows.append(rec)
        nb_rows.extend(rows)

    # ---------------- write ---------------- #
    ctx_cols = ["protein_acc", "ipg_status", "ipg_protein", "organism", "nuc_acc", "start", "stop", "strand",
                "assembly", "biosample", "bioproject", "contig_len", "contig_title", "molecule", "topology",
                "region_status", "window_start", "window_end", "window_truncated_left", "window_truncated_right",
                "query_cds_found", "query_locus_tag", "query_product", "n_cds_window"]
    for g in ch.OPERON_CATS:
        ctx_cols += [f"{g}_dist_bp", f"{g}_n_genes_between", f"{g}_protein", f"{g}_evidence"]
    ctx_cols += ["operon_closest_gene", "operon_closest_dist_bp", "operon_genes_present",
                 "archaellum_locus_call", "absence_uncertain",
                 "flaI_walkerA_exact", "flaI_walkerA_exact_pos", "flaI_walkerA_generic_match", "flaI_walkerA_pos",
                 "che_closest_gene", "che_closest_dist_bp", "che_closest_protein", "n_che_genes_window",
                 "n_che_core_window", "che_genes_window", "n_other_archaellins_window",
                 "n_other_archaellins_high", "other_archaellins",
                 "nearest_archaellin_dist_bp", "archaellin_cluster_size", "archaellin_cluster_members",
                 "archaellin_cluster_size_high",
                 "n_t4p_decoy_window", "t4p_decoy_genes", "annotation_conflicts"]
    nb_cols = ["protein_acc", "nuc_acc", "cds_index", "is_query", "locus_tag", "protein_id", "gene", "product",
               "start", "end", "strand", "length_aa", "pseudo", "partial_in_fetch", "dist_bp", "n_genes_between",
               "rel_position", "same_strand", "in_report_range",
               "homology_category", "homology_ref", "homology_ref_acc", "homology_evalue", "homology_bitscore",
               "homology_pident", "homology_qcov", "homology_scov", "homology_second_category",
               "homology_second_bitscore", "homology_near_tie", "homology_lowcov_category",
               "homology_lowcov_ref", "homology_lowcov_qcov_scov", "annotation_category", "annotation_match",
               "final_category", "call_basis", "call_conflict", "is_archaellin", "archaellin_evidence",
               "archaellin_confidence", "nterm_rejected"]
    write_tsv(out_ctx, ctx_rows, ctx_cols)
    write_tsv(out_nb, nb_rows, nb_cols)
    total = time.time() - t_start
    timings["total_s"] = round(total, 1)

    calls = Counter(r.get("archaellum_locus_call") for r in ctx_rows)
    stats = {
        "n_input": len(accs), "n_ipg_ok": n_ok, "n_regions_fetched": len(parsed), "n_region_errors": len(errors),
        "n_neighbour_cds": len(nb_rows), "n_unique_neighbour_proteins": len(seq_ids),
        "n_reference_proteins": len(refs),
        "reference_by_category": dict(Counter(r["category"] for r in refs)),
        "nterm_db_sources": nterm_sources,
        "excluded_hits_all_trees_stages": sorted(excluded),
        "locus_calls": dict(calls),
        "n_with_che_in_window": sum(1 for r in ctx_rows if r.get("n_che_genes_window")),
        "n_with_other_archaellin": sum(1 for r in ctx_rows if r.get("n_other_archaellins_window")),
        "n_window_truncated": sum(1 for r in ctx_rows if r.get("window_truncated_left") or r.get("window_truncated_right")),
        "n_call_conflicts": sum(1 for r in nb_rows if r.get("call_conflict")),
        "timings_s": timings,
    }
    params = {k: gc.get(k) for k in gc} | {
        "archaellin_cluster_max_gap_genes": max_gap, "region_grid_bp": grid, "nterm_length_aa": nterm_len,
        "walkerA_exact_motif": walker_exact, "input": str(in_path), "out_prefix": prefix,
        "ipg_rule": "lib.ncbi_helpers.resolve_ipg", "blast_version": "BLAST+ (tools_manifest)",
    }
    write_step_manifest(step_name, params,
                        inputs=[in_path, ref_tsv, ref_fa, nterm_fa, hits_tsv, INTERIM / "hits_full.fasta",
                                INTERIM / "reference_structures.fasta",
                                *[f for f in annotation_exclusion_files(cfg) if f.exists()]],
                        outputs=[out_ctx, out_nb, ref_tsv, ref_fa, search_tsv],
                        stats=stats, requests=True,
                        notes=["Region fetch boundaries are grid-aligned (region_grid_bp); analysis window is "
                               "exactly +/- window_bp around the archaellin CDS.",
                               "Locus call requires ArlH because ArlI/ArlJ have homologs in other type IV "
                               "filament systems (decoys in reference set)."])
    logger.info("locus calls: %s", dict(calls))
    logger.info("wrote %s (%d rows) and %s (%d rows); total %.0fs", out_ctx.relative_to(ROOT), len(ctx_rows),
                out_nb.relative_to(ROOT), len(nb_rows), total)


if __name__ == "__main__":
    main()
