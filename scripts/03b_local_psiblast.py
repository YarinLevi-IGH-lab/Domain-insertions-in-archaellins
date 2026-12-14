"""Step 03b: PSI-BLAST against a local non-redundant database of archaeal proteins (NCBI + UniParc).

USER 2026-11-15 (standalone rebase): ONE search, seeded with the PI's alignment input/Alignment.aln; the lab list
(input/Source_data.xlsx) plays no part (no lab seeds, no lab supplement database, no lab class references). Every
sub-command writes its outputs fresh: an existing database makes `build` stop (delete it first), `search` and `tables`
overwrite their previous outputs, and nothing of an earlier run is read.

  build   NCBI txid2157 snapshot (03a: data/raw/archaea_protein/) + UniParc
          taxonomy_id:2157 active entries (03c: data/raw/uniparc_archaea/)
          -> data/interim/blastdb_archaea/archaea_nr.fasta, BLAST DB 'archaea_nr',
             identical_groups.tsv.gz (representative, members, defline, upi), db_stats.json
          (--no-uniparc --dbdir data/interim/blastdb_archaea_ncbi_only: the NCBI-only database used by step 07's
          taxonomy evidence)
  seed    input/Alignment.aln (CLUSTAL, used as given) -> data/interim/seeds/<seed>.afa (aligned FASTA) and
          <seed>.seed_info.json (master choice; config psiblast.seed)
  search  one native multi-iteration psiblast (-in_msa <seed> -msa_master_idx <master>) against 'archaea_nr'
          -> data/raw/psiblast_local/<seed>/, search_db.json
  tables  the published class-reference set (data/interim/reference_neighbourhood_proteins.*; same function as step
          05), results/psiblast/psiblast_hits_long.tsv, data/interim/hits.tsv,
          results/funnel/funnel_counts.tsv (written fresh: the top-of-funnel rows; step 07 adds its own),
          manifest 03b_local_psiblast
  all     build + seed + search + tables

Test runs: --max-chunks N --max-uniparc-parts M --dbdir <dir> --outdir <dir>
--allow-incomplete-snapshot; with a non-default --outdir the tables go to that folder.

Methods
-------
Database. All NCBI Protein records returned by the Entrez query txid2157[ORGN]
were downloaded as FASTA (03a) and restricted to the accession list taken at
reconciliation. Because Entrez does not index ENV-division (metagenome-assembled
genome) and some other INSDC protein records, all active UniParc entries with an
archaeal cross-reference (taxonomy_id:2157; 03c) were added. Identical sequences
were collapsed into one entry (nr-like). Representative: the NCBI accession when
the sequence is in the NCBI snapshot (WP_ > other RefSeq > INSDC > Swiss-Prot >
PDB > other; ties lexical), otherwise the UniParc UPI. Databases were formatted
with makeblastdb (-dbtype prot -parse_seqids).

Seed. The PI's alignment of 18 N-terminal segments (signal peptide + alpha1) of classic archaellins, converted from
CLUSTAL to aligned FASTA without any change (no realignment; the one all-gap column is kept). psiblast builds the PSSM
only over the columns in which the master sequence has a residue, so the master is set with -msa_master_idx: among the
entries with the fewest gap columns (all-gap columns ignored), the one with the highest mean identity to the others
(identical aligned positions / length of the shorter ungapped sequence), then the lowest index.

Search. psiblast (BLAST+ 2.17.0) -in_msa <seed> -msa_master_idx <master>, -evalue, -inclusion_ethresh and
-comp_based_stats from config, iterated until convergence ('Search has CONVERGED!') with a safety cap (config
psiblast.max_iterations_safety_cap), and -max_target_seqs equal to the number of database sequences (no hit cap;
checked after the run). E-values are native to the searched database. A sequence is 'included' in iteration k when
its best HSP has E <= inclusion_ethresh.

hits.tsv (top of the funnel) = all sequences included in ANY iteration that have >= 1 active archaeal
cross-reference: NCBI taxonomy of the accession (NCBI snapshot) or active UniParc cross-references from archaeal
organisms (UPI entries; also mapped to an NCBI protein accession when an EMBL/EMBLWGS/RefSeq cross-reference exists).
Everything else is an annotation column for later funnel filters: first_iteration_included, included_final_iteration,
max_iteration_seen, best_ref_class (full-length blastp, E <= 1e-5, against the published reference set of
lib.context_helpers.build_reference_set: archaellins, type IV pilins, FlaF, FlaG, other archaellum / chemotaxis /
decoy proteins), annotation_class (defline regexes), helix_coverage (query span of the best included HSP / length of
the seed's master sequence), length, also_in_non_archaea (UPI entries), id_source (ncbi_snapshot / uniparc).
The column names found_by_subsets / best_subset / first_iteration_included keep their old names (value: the seed
name, e.g. 'pi_alignment' / 'pi_alignment:3').
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import lib.context_helpers as ch  # noqa: E402
from lib.common import (INTERIM, RAW, RESULTS, ROOT, get_logger, load_config, nterm_region_length, run_tool,  # noqa: E402
                        sha256_file, tool_version, uniprot_get, utcnow, write_step_manifest)
from lib.ncbi_helpers import _normalise_fasta_id, fetch_protein_taxids, fetch_taxonomy  # noqa: E402

STEP = "03b_local_psiblast"
log = get_logger(STEP)
cfg = load_config()
PB = cfg["psiblast"]
SEED_CFG = PB["seed"]                      # USER 2026-11-15: the single seed (input/Alignment.aln)
SEED_NAME = SEED_CFG["name"]
SEED_DIR = INTERIM / "seeds"
SEED_AFA = SEED_DIR / f"{SEED_NAME}.afa"
SEED_INFO = SEED_DIR / f"{SEED_NAME}.seed_info.json"

CHUNK_DIR = RAW / "archaea_protein" / "chunks"
SNAPSHOT_JSON = RAW / "archaea_protein" / "snapshot.json"
ACC_SNAPSHOT = RAW / "archaea_protein" / "accessions_snapshot.txt.gz"
UNIPARC_PARTS = RAW / "uniparc_archaea" / "parts"
UNIPARC_SNAPSHOT = RAW / "uniparc_archaea" / "snapshot.json"
DEFAULT_DBDIR = INTERIM / "blastdb_archaea"
DEFAULT_OUTDIR = RAW / "psiblast_local"
DB_NAME = "archaea_nr"
FIELDS = ["qseqid", "sacc", "saccver", "evalue", "bitscore", "pident", "length",
          "qstart", "qend", "sstart", "send", "slen"]
MAX_LISTED_IDENTICAL = 20  # hits.tsv lists at most this many identical accessions

REFSEQ_RE = re.compile(r"^[A-Z]{2}_")
INSDC_RE = re.compile(r"^[A-Z]{3}\d{5}(\d{2})?(\.\d+)?$")


def strip_version(acc: str) -> str:
    return acc.rsplit(".", 1)[0] if re.search(r"\.\d+$", acc) else acc


def rep_key(raw_id: str, acc: str) -> tuple[int, str]:
    """Sort key for choosing the representative of a group of identical sequences."""
    if acc.startswith("WP_"):
        rank = 0
    elif REFSEQ_RE.match(acc):
        rank = 1
    elif raw_id.startswith("sp|"):
        rank = 3
    elif raw_id.startswith("pdb|"):
        rank = 4
    elif INSDC_RE.match(acc):
        rank = 2
    else:
        rank = 5
    return rank, acc


def iter_fasta_gz(path: Path):
    """Yield (raw_id, title, sequence) from a gzip FASTA file."""
    raw_id, title, parts = None, "", []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if raw_id is not None:
                    yield raw_id, title, "".join(parts)
                head = line[1:].rstrip("\n")
                raw_id, _, title = head.partition(" ")
                parts = []
            elif raw_id is not None:
                parts.append(line.strip())
    if raw_id is not None:
        yield raw_id, title, "".join(parts)


def chunk_files(max_chunks: int | None) -> list[Path]:
    files = sorted(CHUNK_DIR.glob("chunk_*.fasta.gz")) + sorted(CHUNK_DIR.glob("supplement_*.fasta.gz"))
    return files[:max_chunks] if max_chunks else files


def load_accession_snapshot() -> set[str] | None:
    if not ACC_SNAPSHOT.exists():
        return None
    with gzip.open(ACC_SNAPSHOT, "rt", encoding="utf-8") as fh:
        return {_normalise_fasta_id(ln.strip()) for ln in fh if ln.strip()}


# --------------------------------------------------------------------------- #
# A. build
# --------------------------------------------------------------------------- #
def uniparc_files(max_parts: int | None) -> list[Path]:
    files = sorted(UNIPARC_PARTS.glob("*.fasta.gz"))
    return files[:max_parts] if max_parts else files


def build(dbdir: Path, max_chunks: int | None, allow_incomplete: bool,
          max_uniparc_parts: int | None = None, with_uniparc: bool = True) -> dict:
    """Merge the NCBI snapshot and UniParc (active entries) into one non-redundant FASTA + BLAST DB.

    Fresh build only (USER 2026-11-15): an existing database folder is never reused; delete it first."""
    stats_path = dbdir / "db_stats.json"
    if dbdir.exists() and any(dbdir.iterdir()):
        sys.exit(f"{rel(dbdir)} exists and is not empty: a fresh build needs an empty folder (delete it first)")
    snap = json.loads(SNAPSHOT_JSON.read_text(encoding="utf-8")) if SNAPSHOT_JSON.exists() else {}
    usnap = json.loads(UNIPARC_SNAPSHOT.read_text(encoding="utf-8")) if UNIPARC_SNAPSHOT.exists() else {}
    if not allow_incomplete:
        if "reconcile_utc" not in snap:
            sys.exit("NCBI snapshot.json has no 'reconcile_utc' (download not reconciled)")
        if with_uniparc and "utc_completed" not in usnap:
            sys.exit("UniParc snapshot.json has no 'utc_completed' (03c not finished)")
    dbdir.mkdir(parents=True, exist_ok=True)
    files = chunk_files(max_chunks)
    ufiles = uniparc_files(max_uniparc_parts) if with_uniparc else []
    allowed = None if max_chunks else load_accession_snapshot()
    log.info("build: %d NCBI chunk files (accession snapshot %s); %d UniParc parts", len(files),
             f"{len(allowed)} accessions" if allowed else "not used", len(ufiles))

    # Pass 1a: NCBI records grouped by sequence (16-byte BLAKE2b digest).
    # group = [rep_key, rep_raw_id, rep_title, ncbi_members, upi]
    t0 = time.time()
    groups: dict[bytes, list] = {}
    seen: set[str] = set()
    n_records = n_dup_acc = n_not_listed = 0
    for i, f in enumerate(files):
        for raw_id, title, seq in iter_fasta_gz(f):
            n_records += 1
            acc = _normalise_fasta_id(raw_id)
            if acc in seen:
                n_dup_acc += 1
                continue
            # Exact (versioned) match: an older version of a listed accession is excluded.
            if allowed is not None and acc not in allowed:
                n_not_listed += 1
                continue
            seen.add(acc)
            h = hashlib.blake2b(seq.encode(), digest_size=16).digest()
            g = groups.get(h)
            key = rep_key(raw_id, acc)
            if g is None:
                groups[h] = [key, raw_id, title, [acc], ""]
            else:
                g[3].append(acc)
                if key < g[0]:
                    g[0], g[1], g[2] = key, raw_id, title
        if (i + 1) % 200 == 0:
            log.info("  pass 1 NCBI: %d/%d files, %d records, %d unique sequences (%.0fs)",
                     i + 1, len(files), n_records, len(groups), time.time() - t0)
    n_ncbi_seqs = len(groups)
    log.info("pass 1 NCBI: %d records, %d unique accessions, %d unique sequences (%.0fs)",
             n_records, len(seen), n_ncbi_seqs, time.time() - t0)

    # Pass 1b: UniParc active entries. A UPI joins the NCBI group with the identical
    # sequence; otherwise it forms a new group represented by the UPI.
    n_up = n_up_active = n_up_both = 0
    for f in ufiles:
        for raw_id, title, seq in iter_fasta_gz(f):
            n_up += 1
            if "status=active" not in title:
                continue
            n_up_active += 1
            h = hashlib.blake2b(seq.encode(), digest_size=16).digest()
            g = groups.get(h)
            if g is None:
                groups[h] = [(6, raw_id), raw_id, "UniParc", [], raw_id]
            elif not g[4]:
                g[4] = raw_id
                n_up_both += g[0][0] < 6
        log.info("  pass 1 UniParc: %s done; %d records, %d active, %d groups (%.0fs)",
                 f.name, n_up, n_up_active, len(groups), time.time() - t0)
    n_up_only = len(groups) - n_ncbi_seqs
    rep_raw = {g[1]: h for h, g in groups.items()}

    # Pass 2: write each representative once (NCBI chunks first, then UniParc parts).
    fasta = dbdir / f"{DB_NAME}.fasta"
    written: set[bytes] = set()
    total_res = res_ncbi = 0
    with open(fasta, "w", encoding="utf-8", newline="\n") as out:
        for f in files + ufiles:
            for raw_id, title, seq in iter_fasta_gz(f):
                h = rep_raw.get(raw_id)
                if h is None or h in written:
                    continue
                written.add(h)
                total_res += len(seq)
                if groups[h][0][0] < 6:
                    res_ncbi += len(seq)
                out.write(f">{raw_id} {title}\n")
                for j in range(0, len(seq), 80):
                    out.write(seq[j:j + 80] + "\n")
    assert len(written) == len(groups), "some representatives were not written"

    groups_path = dbdir / "identical_groups.tsv.gz"
    with gzip.open(groups_path, "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("representative\tn_members\tmembers\tdefline\tupi\n")
        for g in groups.values():
            rep = _normalise_fasta_id(g[1])
            fh.write(f"{rep}\t{len(g[3])}\t{';'.join(sorted(g[3]))}\t{g[2]}\t{g[4]}\n")

    presence = presence_checks(groups, seen)

    log.info("makeblastdb on %d sequences, %d residues", len(groups), total_res)
    title = (f"Archaea non-redundant: NCBI Protein txid2157 ({snap.get('reconcile_utc', 'test')})"
             + (f" + UniParc {usnap.get('uniprot_release', '?')} active" if ufiles else ""))
    run_tool("makeblastdb", ["-in", fasta.name, "-dbtype", "prot", "-parse_seqids", "-out", DB_NAME,
                             "-title", title, "-blastdb_version", 5], step=STEP, cwd=dbdir)
    stats = {
        "built_utc": utcnow(), "test_build": bool(max_chunks or max_uniparc_parts), "title": title,
        "ncbi_snapshot": {k: snap.get(k) for k in ("count_first_search", "utc_completed", "reconcile_utc",
                                                   "count_reconciled", "n_still_missing", "n_downloaded_not_listed")},
        "uniparc_snapshot": {k: usnap.get(k) for k in ("query", "uniprot_release", "total", "utc_partitioned",
                                                       "utc_completed", "n_received", "n_active", "n_inactive")},
        "n_chunk_files": len(files), "n_uniparc_parts": len(ufiles),
        "n_records_read": n_records, "n_duplicate_accession_records": n_dup_acc,
        "n_records_not_in_accession_snapshot": n_not_listed,
        "n_unique_accessions": len(seen),
        "n_uniparc_records_read": n_up, "n_uniparc_active": n_up_active,
        "n_uniparc_inactive_dropped": n_up - n_up_active,
        "n_unique_sequences": len(groups),
        "n_sequences_ncbi_only": n_ncbi_seqs - n_up_both, "n_sequences_both": n_up_both,
        "n_sequences_uniparc_only": n_up_only,
        "total_residues": total_res, "residues_ncbi_snapshot": res_ncbi,
        "residues_uniparc_only": total_res - res_ncbi,
        "fasta_sha256": sha256_file(fasta),
        "representative_priority": "NCBI accession if the sequence is in the NCBI snapshot "
                                   "(WP_ > other RefSeq > INSDC > Swiss-Prot > PDB > other; ties lexical), else UPI",
        "presence": presence,
        "build_seconds": round(time.time() - t0, 1),
    }
    if snap.get("count_reconciled") and not max_chunks:
        stats["unique_accessions_minus_count_reconciled"] = len(seen) - snap["count_reconciled"]
    stats_path.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    log.info("build done: %s", {k: stats[k] for k in ("n_unique_sequences", "n_sequences_ncbi_only",
                                                      "n_sequences_both", "n_sequences_uniparc_only",
                                                      "total_residues")})
    describe_db(dbdir)
    return stats


def describe_db(dbdir: Path) -> Path:
    """Step manifest of a built database (03b_local_psiblast_build__<folder>): raw inputs (snapshot files), the
    database files with checksums, db_stats.json and blastdbcmd -info. Written at the end of `build`, or afterwards
    with the sub-command describe-db."""
    stats = json.loads((dbdir / "db_stats.json").read_text(encoding="utf-8"))
    info = run_tool("blastdbcmd", ["-db", str((dbdir / DB_NAME).resolve()), "-info"], step=STEP).stdout
    m = re.search(r"([\d,]+) sequences; ([\d,]+) total residues", info)
    blast_info = {"sequences": int(m.group(1).replace(",", "")), "residues": int(m.group(2).replace(",", ""))}
    if (blast_info["sequences"], blast_info["residues"]) != (stats["n_unique_sequences"], stats["total_residues"]):
        sys.exit(f"blastdbcmd -info {blast_info} differs from db_stats.json")
    raw_inputs = [SNAPSHOT_JSON, ACC_SNAPSHOT] + ([UNIPARC_SNAPSHOT] if stats.get("n_uniparc_parts") else [])
    return write_step_manifest(
        f"{STEP}_build__{dbdir.name}",
        params={"dbdir": rel(dbdir), "with_uniparc": bool(stats.get("n_uniparc_parts")),
                "n_chunk_files": stats.get("n_chunk_files"), "n_uniparc_parts": stats.get("n_uniparc_parts"),
                "makeblastdb": "-dbtype prot -parse_seqids -blastdb_version 5", "blast+": tool_version("makeblastdb"),
                "representative_priority": stats.get("representative_priority"),
                "chunk_folder": rel(CHUNK_DIR), "uniparc_parts_folder": rel(UNIPARC_PARTS)},
        inputs=raw_inputs, outputs=[dbdir / f"{DB_NAME}.fasta", dbdir / "identical_groups.tsv.gz", dbdir / "db_stats.json"],
        stats={"db_stats": stats, "blastdbcmd_info": blast_info,
               "identical_groups_uncompressed_sha256": _gz_sha256(dbdir / "identical_groups.tsv.gz")},
        notes=["Fresh build from the raw downloads in data/raw/ (USER 2026-11-15: standalone rebase; no lab supplement)."])


def _gz_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with gzip.open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def presence_checks(groups: dict[bytes, list], seen: set[str]) -> dict:
    """Reference structures (step 01 --references-only) present in the database by identical sequence.

    USER 2026-11-15: the lab list is not read (no lab presence check, no lab supplement database)."""
    seq_digests = set(groups)
    refs = pd.read_csv(INTERIM / "reference_structures.tsv", sep="\t", dtype=str, keep_default_na=False)

    def in_db_seq(seq: str) -> bool:
        return bool(seq) and hashlib.blake2b(seq.encode(), digest_size=16).digest() in seq_digests

    ref_ok = {r.ref_label: in_db_seq(r.sequence) for r in refs.itertuples()}
    log.info("presence: reference structures %d/%d", sum(ref_ok.values()), len(ref_ok))
    return {"reference_sequences_present": ref_ok}


def search_db_args(dbdir: Path) -> tuple[str, dict]:
    """-db value (archaea_nr only; USER 2026-11-15: no lab supplement) and its size from blastdbcmd -info."""
    dbs = [str((dbdir / DB_NAME).resolve())]
    db_arg = " ".join(dbs)
    sizes = {}
    for name, db in [("combined", db_arg)] + [(Path(d).name, d) for d in dbs]:
        out = run_tool("blastdbcmd", ["-db", db, "-info"], step=STEP).stdout
        m = re.search(r"([\d,]+) sequences; ([\d,]+) total residues", out)
        sizes[name] = {"sequences": int(m.group(1).replace(",", "")), "residues": int(m.group(2).replace(",", ""))}
    parts = [v for k, v in sizes.items() if k != "combined"]
    sizes["combined_equals_sum"] = (sizes["combined"]["sequences"] == sum(p["sequences"] for p in parts)
                                    and sizes["combined"]["residues"] == sum(p["residues"] for p in parts))
    return db_arg, sizes


# --------------------------------------------------------------------------- #
# B. search
# --------------------------------------------------------------------------- #
def n_iterations_param() -> tuple[int, str]:
    """-num_iterations value and its description (convergence with a safety cap, or fixed)."""
    if PB.get("iterate_to_convergence"):
        cap = int(PB["max_iterations_safety_cap"])
        return cap, f"until convergence, safety cap {cap} iterations"
    return int(PB["num_iterations"]), f"fixed {PB['num_iterations']} iterations"


def read_clustal(path: Path) -> dict[str, str]:
    """CLUSTAL -> {name: aligned sequence}, in file order (block lines 'name  sequence'; no re-alignment).
    Same parser as step 23 (the test run of this seed, 2026-11-15)."""
    rows: dict[str, list[str]] = {}
    for i, ln in enumerate(path.read_text(encoding="utf-8").splitlines()):
        if i == 0:
            if not ln.startswith("CLUSTAL"):
                sys.exit(f"{path} is not a CLUSTAL file")
            continue
        if not ln.strip() or ln[0].isspace() or ln.lstrip()[0] in "*:.":
            continue                       # blank or conservation line
        name, seq = ln.split()[:2]
        rows.setdefault(name, []).append(seq)
    aln = {k: "".join(v) for k, v in rows.items()}
    if len({len(s) for s in aln.values()}) != 1:
        sys.exit("alignment rows differ in length")
    if any("|" in k for k in aln):
        sys.exit("'|' in an alignment ID breaks the BLAST+ MSA reader")
    return aln


def identity(a: str, b: str) -> float:
    """Identical aligned positions / length of the shorter ungapped sequence."""
    ident = sum(x == y and x != "-" for x, y in zip(a, b))
    return ident / min(len(a.replace("-", "")), len(b.replace("-", "")))


def seed() -> dict:
    """input/Alignment.aln -> aligned FASTA (unchanged) + the master chosen by config psiblast.seed.master_rule."""
    aln_path = ROOT / SEED_CFG["alignment"]
    aln = read_clustal(aln_path)
    names = list(aln)
    ncol = len(aln[names[0]])
    all_gap = [c for c in range(ncol) if all(aln[n][c] == "-" for n in names)]
    rows = []
    for i, n in enumerate(names):
        s = aln[n]
        rows.append({"master_idx": i + 1, "name": n, "n_residues": len(s.replace("-", "")),
                     "gap_columns": (ncol - len(all_gap)) - len(s.replace("-", "")),
                     "leading_gaps": len(s) - len(s.lstrip("-")),
                     "mean_identity_to_others": round(float(np.mean([identity(s, aln[m]) for m in names if m != n])), 4)})
    cand = pd.DataFrame(rows)
    best = cand.sort_values(["gap_columns", "mean_identity_to_others", "master_idx"],
                            ascending=[True, False, True]).iloc[0]
    SEED_DIR.mkdir(parents=True, exist_ok=True)
    with open(SEED_AFA, "w", encoding="utf-8", newline="\n") as fh:
        for n in names:
            fh.write(f">{n}\n{aln[n]}\n")
    info = {"alignment": rel(aln_path), "alignment_sha256": sha256_file(aln_path), "seed": rel(SEED_AFA),
            "seed_sha256": sha256_file(SEED_AFA), "n_sequences": len(names), "alignment_columns": ncol,
            "all_gap_columns": len(all_gap), "master_rule": SEED_CFG["master_rule"],
            "master_idx_1based": int(best["master_idx"]), "master_name": best["name"],
            "master_length": int(best["n_residues"]), "master_gap_columns": int(best["gap_columns"]),
            "master_mean_identity_to_others": float(best["mean_identity_to_others"]),
            "master_ungapped": aln[best["name"]].replace("-", ""),
            "default_master_would_be": cand.iloc[0][["name", "leading_gaps", "gap_columns"]].to_dict(),
            "candidates": cand.to_dict("records"), "utc": utcnow()}
    SEED_INFO.write_text(json.dumps(info, indent=2, default=str), encoding="utf-8")
    log.info("seed: %d sequences, %d columns (%d all-gap); master #%d %s (%d aa, %d gap columns, mean identity %.4f)",
             len(names), ncol, len(all_gap), info["master_idx_1based"], info["master_name"], info["master_length"],
             info["master_gap_columns"], info["master_mean_identity_to_others"])
    return info


def search(db_arg: str, outdir: Path, n_seqs: int, threads: int) -> dict:
    """The single PSI-BLAST of the seed. A previous output folder is replaced (never reused)."""
    info = json.loads(SEED_INFO.read_text(encoding="utf-8"))
    if info["seed_sha256"] != sha256_file(SEED_AFA) or info["alignment_sha256"] != sha256_file(ROOT / SEED_CFG["alignment"]):
        sys.exit("seed files changed since `seed`: run the seed sub-command again")
    d = outdir / SEED_NAME
    if d.exists():
        log.warning("%s exists: replaced by this run (outputs are never reused)", rel(d))
        shutil.rmtree(d)
    d.mkdir(parents=True)
    n_iter, iter_desc = n_iterations_param()
    args = ["-in_msa", SEED_AFA, "-msa_master_idx", info["master_idx_1based"], "-db", db_arg,
            "-num_iterations", n_iter, "-evalue", PB["evalue"],
            "-inclusion_ethresh", PB["inclusion_ethresh"], "-comp_based_stats", PB["comp_based_stats"],
            "-max_target_seqs", n_seqs, "-num_threads", threads,
            "-save_each_pssm", "-out_pssm", f"{SEED_NAME}.pssm", "-out_ascii_pssm", f"{SEED_NAME}.pssm.txt",
            "-outfmt", "7 " + " ".join(FIELDS), "-out", f"{SEED_NAME}.tsv"]
    start, t0 = utcnow(), time.time()
    log.info("%s: psiblast started (%d threads, -num_iterations %d, master #%d %s)", SEED_NAME, threads, n_iter,
             info["master_idx_1based"], info["master_name"])
    run_tool("psiblast", args, step=STEP, cwd=d)
    res = {"subset": SEED_NAME, "utc_start": start, "utc_end": utcnow(), "wall_seconds": round(time.time() - t0, 1),
           "threads": threads, "max_target_seqs": n_seqs, "num_iterations_param": n_iter,
           "iterations_description": iter_desc, "db": db_arg, "seed": rel(SEED_AFA),
           "msa_master_idx": info["master_idx_1based"], "master_name": info["master_name"],
           "master_length": info["master_length"], "psiblast_args": [str(a) for a in args]}
    (d / "search.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
    log.info("%s: psiblast finished in %.0f s", SEED_NAME, res["wall_seconds"])
    return res


def parse_psiblast_tsv(path: Path, subset: str, incl: float) -> tuple[pd.DataFrame, dict]:
    """outfmt-7 PSI-BLAST output -> best HSP per (iteration, subject); plus run notes."""
    rows, it, converged, hits_found = [], 0, False, {}
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            if "CONVERGED" in ln.upper():  # psiblast writes 'Search has CONVERGED!' without '#'
                converged = True
                continue
            if ln.startswith("#"):
                m = re.match(r"# Iteration: (\d+)", ln)
                if m:
                    it = int(m.group(1))
                m = re.match(r"# (\d+) hits found", ln)
                if m:
                    hits_found[it] = int(m.group(1))
                continue
            if ln.strip():
                rows.append([it] + ln.rstrip("\n").split("\t"))
    df = pd.DataFrame(rows, columns=["iteration"] + FIELDS)
    for c in ("evalue", "bitscore", "pident"):
        df[c] = pd.to_numeric(df[c])
    for c in ("length", "qstart", "qend", "sstart", "send", "slen"):
        df[c] = pd.to_numeric(df[c]).astype("Int64")
    df = (df.sort_values(["iteration", "saccver", "evalue", "bitscore"], ascending=[True, True, True, False])
            .drop_duplicates(["iteration", "saccver"]))
    df.insert(0, "subset", subset)
    df["included"] = df["evalue"] <= incl
    return df.reset_index(drop=True), {"converged_flag_in_output": converged, "hits_found_comment": hits_found}


# --------------------------------------------------------------------------- #
# C/D. annotation, tables, cross-checks, funnel
# --------------------------------------------------------------------------- #
def load_groups(dbdir: Path, wanted_reps: set[str], wanted_members_unv: set[str]):
    """Stream identical_groups.tsv.gz -> ({rep: (n, members, defline, upi)}, {member_unversioned: rep})."""
    reps, member_to_rep = {}, {}
    with gzip.open(dbdir / "identical_groups.tsv.gz", "rt", encoding="utf-8") as fh:
        header = next(fh).rstrip("\n").split("\t")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            rep, n, members, defline = f[0], f[1], f[2], f[3]
            upi = f[4] if len(header) > 4 and len(f) > 4 else ""
            if rep in wanted_reps:
                reps[rep] = (int(n), [m for m in members.split(";") if m], defline, upi)
            if wanted_members_unv:
                for m in members.split(";"):
                    mu = strip_version(m)
                    if mu in wanted_members_unv:
                        member_to_rep[mu] = rep
    return reps, member_to_rep


def uniparc_xrefs(upi: str) -> list[dict]:
    """Cross-references of a UniParc entry (cached via lib.common.uniprot_get)."""
    d = json.loads(uniprot_get(f"uniparc/{upi}/databases", ext="json", format="json", size=500))
    return d.get("results", [])


NCBI_XREF_DBS = {"RefSeq": 0, "EMBL": 1, "EMBLWGS": 1, "EMBL_CON": 1, "EMBL_TPA": 1}


def annotate_uniparc(upis: list[str]) -> dict[str, dict]:
    """{upi: archaeal xref taxids, non-archaeal flag, mapped NCBI protein accession, organism, protein name}."""
    xrefs = {u: uniparc_xrefs(u) for u in upis}
    taxids = {str(x["organism"]["taxonId"]) for xs in xrefs.values() for x in xs
              if x.get("active") and x.get("organism")}
    tax = fetch_taxonomy(sorted(taxids), replay_cache=True)
    out = {}
    for u, xs in xrefs.items():
        act = [x for x in xs if x.get("active") and x.get("organism")]
        arch = [x for x in act if "Archaea" in tax.get(str(x["organism"]["taxonId"]), {}).get("lineage", "").split("; ")]
        ncbi = sorted((NCBI_XREF_DBS[x["database"]], 0 if x["id"].startswith("WP_") else 1,
                       f"{x['id']}.{x['version']}" if x.get("version") and "." not in x["id"] else x["id"], x)
                      for x in arch if x.get("database") in NCBI_XREF_DBS)
        best = ncbi[0][3] if ncbi else (arch[0] if arch else None)
        out[u] = {
            "n_xrefs_retrieved": len(xs),
            "archaeal_xref_taxids": ";".join(sorted({str(x["organism"]["taxonId"]) for x in arch}, key=int)),
            "also_in_non_archaea": len(arch) < len(act),
            "ncbi_protein_acc_mapped": ncbi[0][2] if ncbi else "",
            "staxid": str(best["organism"]["taxonId"]) if best else "",
            "organism": best["organism"].get("scientificName", "") if best else "",
            "protein_name": best.get("proteinName", "") if best else "",
        }
    return out


REF_TSV = INTERIM / "reference_neighbourhood_proteins.tsv"
REF_FA = INTERIM / "reference_neighbourhood_proteins.fasta"
REF_SEARCH_TSV = INTERIM / "reference_neighbourhood_uniprot_search.tsv"


def build_class_references() -> dict:
    """The published reference set (lib.context_helpers.build_reference_set, the same function as step 05: PI FlaH/I/J
    of input/flaH_I_J.xlsx with its two corrections, and the curated UniProtKB list CURATED_REFS), written fresh to
    data/interim/reference_neighbourhood_proteins.{tsv,fasta}. USER 2026-11-15: the class references are the published
    reference set only (the 101 lab DUF7305/7308 proteins are no longer references)."""
    refs = ch.build_reference_set(cfg, REF_TSV, REF_FA, REF_SEARCH_TSV, log)
    by_cat = pd.Series([r["category"] for r in refs]).value_counts().to_dict()
    log.info("class reference set: %d entries %s", len(refs), by_cat)
    return {"n_entries": len(refs), "n_in_fasta": sum(1 for r in refs if r["category"] != "excluded"),
            "by_category": by_cat, "fasta_sha256": sha256_file(REF_FA)}


def reference_classes(accs: list[str], db_arg: str, workdir: Path) -> dict[str, str]:
    """Best full-length BLASTP hit (E <= 1e-5) against the published reference set -> class.

    References: data/interim/reference_neighbourhood_proteins.fasta (archaellin, T4P_pilin, flaF, flaG and other
    archaellum/chemotaxis/decoy proteins; build_class_references). USER 2026-11-15: no lab DUF7305/7308 references.
    """
    ref_tsv = pd.read_csv(REF_TSV, sep="\t", dtype=str)
    cat = {r: c if c in ("archaellin", "T4P_pilin", "flaF", "flaG") else "other"
           for r, c in zip(ref_tsv["ref_id"], ref_tsv["category"])}
    refs = REF_FA.read_text(encoding="utf-8")
    work = workdir / "refclass_tmp"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)
    (work / "refs.fasta").write_text(refs, encoding="utf-8")
    (work / "ids.txt").write_text("\n".join(accs) + "\n", encoding="utf-8")
    run_tool("blastdbcmd", ["-db", db_arg, "-entry_batch", "ids.txt", "-out", "hits.fasta"],
             step=STEP, cwd=work)
    run_tool("makeblastdb", ["-in", "refs.fasta", "-dbtype", "prot", "-out", "refs"], step=STEP, cwd=work)
    run_tool("blastp", ["-query", "hits.fasta", "-db", "refs", "-evalue", "1e-5", "-max_target_seqs", 5,
                        "-outfmt", "6 qseqid sseqid evalue bitscore", "-num_threads", 12, "-out", "vs_refs.tsv"],
             step=STEP, cwd=work)
    res: dict[str, str] = {}
    out = work / "vs_refs.tsv"
    if out.stat().st_size:
        df = pd.read_csv(out, sep="\t", header=None, names=["q", "s", "e", "b"], dtype={"q": str, "s": str})
        df = df.sort_values(["q", "b"], ascending=[True, False]).drop_duplicates("q")
        res = {q: cat.get(s, "other") for q, s in zip(df["q"], df["s"])}
    for f in work.iterdir():
        f.unlink()
    work.rmdir()
    return res


def annot_class(title: str) -> str:
    """Regex annotation class (same rules as 03d_iteration_drift_report.py)."""
    rules = [("generic_Nterm", r"archaellin/type IV pilin N-terminal"),
             ("archaellin", r"archaellin|flagellin|\b(fla|arl)[AB]\d*\b"),
             ("pilin", r"pilin|type IV pil"), ("DUF", r"\bDUF\d+"),
             ("hypothetical", r"hypothetical|uncharacteri[sz]ed")]
    title = re.sub(r"\[[^\]]*\]\s*$", "", str(title))
    for name, rx in rules:
        if re.search(rx, title, re.I):
            return name
    return "other_named" if title.strip() else "none"


def tables(dbdir: Path, outdir: Path, production: bool, db_stats: dict) -> None:
    """Hit tables of the single search (USER 2026-11-15). All outputs are written fresh; no earlier output is read."""
    incl = float(PB["inclusion_ethresh"])
    seed_info = json.loads(SEED_INFO.read_text(encoding="utf-8"))
    qlen = nterm_region_length(cfg)                 # USER 2026-11-15: helix coverage relative to the master (67 aa)
    assert qlen == int(seed_info["master_length"])
    n_iter_param, iter_desc = n_iterations_param()
    s = SEED_NAME
    search = json.loads((outdir / s / "search.json").read_text(encoding="utf-8"))
    if search.get("msa_master_idx") != seed_info["master_idx_1based"] or search.get("seed") != rel(SEED_AFA):
        sys.exit("search.json does not belong to the current seed: run `search` again")
    df, notes = parse_psiblast_tsv(outdir / s / f"{s}.tsv", s, incl)
    iters = sorted(df["iteration"].unique())
    last = int(max(iters)) if iters else 0
    prev: set[str] = set()
    it_stats = []
    for k in iters:
        sub = df[df["iteration"] == k]
        inc = set(sub.loc[sub["included"], "saccver"])
        it_stats.append({"iteration": int(k), "n_hits": int(len(sub)), "n_included": len(inc),
                         "n_new_included": len(inc - prev), "n_lost_included": len(prev - inc)})
        prev = inc
    n_last = int((df["iteration"] == last).sum())
    per_subset = {s: {
        "iterations_run": last, "converged": bool(notes["converged_flag_in_output"]),
        "num_iterations_param": search.get("num_iterations_param"),
        "final_iteration_hits": n_last, "max_target_seqs": search["max_target_seqs"],
        "final_iteration_truncated": n_last >= search["max_target_seqs"],
        "per_iteration": it_stats, "wall_seconds": search["wall_seconds"], "threads": search["threads"],
        "utc_start": search["utc_start"], "msa_master_idx": search["msa_master_idx"],
        "master_name": search["master_name"], "master_length": qlen,
    }}
    log.info("%s: %d iterations (converged=%s), final iteration %d hits / %d included",
             s, last, per_subset[s]["converged"], n_last, it_stats[-1]["n_included"] if it_stats else 0)
    df["final_iteration"] = df["iteration"] == last
    long = df
    search_db = json.loads((outdir / "search_db.json").read_text(encoding="utf-8"))

    def id_source(a: str) -> str:
        return "uniparc" if a.startswith("UPI") else "ncbi_snapshot"

    long["id_source"] = [id_source(a) for a in long["saccver"]]
    reps, _ = load_groups(dbdir, set(long["saccver"].unique()), set())

    # Taxonomy / cross-references: NCBI-represented sequences via esummary (GenPept fallback),
    # UniParc-represented sequences via their active UniParc cross-references.
    all_accs = sorted(long["saccver"].unique())
    ncbi_accs = [a for a in all_accs if not a.startswith("UPI")]
    upis = [a for a in all_accs if a.startswith("UPI")]
    log.info("annotating %d NCBI-represented and %d UniParc-represented subjects", len(ncbi_accs), len(upis))
    taxo = fetch_protein_taxids(ncbi_accs, replay_cache=True)   # 2026-11-16: raw records of the first retrieval
    upa = annotate_uniparc(upis)
    tax = fetch_taxonomy(sorted({r["taxid"] for r in taxo.values()} | {u["staxid"] for u in upa.values() if u["staxid"]}),
                         replay_cache=True)

    def is_arch(taxid: str) -> bool:
        return "Archaea" in tax.get(taxid, {}).get("lineage", "").split("; ")

    def info(a: str) -> dict:
        if a.startswith("UPI"):
            u = upa.get(a, {})
            return {"staxid": u.get("staxid", ""), "organism": u.get("organism", ""),
                    "stitle": u.get("protein_name", ""), "upi": a,
                    "ncbi_protein_acc_mapped": u.get("ncbi_protein_acc_mapped", ""),
                    "archaeal_xref_taxids": u.get("archaeal_xref_taxids", ""),
                    "also_in_non_archaea": u.get("also_in_non_archaea", False),
                    "has_archaeal_xref": bool(u.get("archaeal_xref_taxids"))}
        t = taxo.get(a, {})
        taxid = t.get("taxid", "")
        return {"staxid": taxid, "organism": t.get("organism", ""), "stitle": reps.get(a, (0, [], "", ""))[2],
                "upi": reps.get(a, (0, [], "", ""))[3], "ncbi_protein_acc_mapped": a,
                "archaeal_xref_taxids": taxid if is_arch(taxid) else "",
                "also_in_non_archaea": None,  # not evaluated for NCBI-snapshot sequences
                "has_archaeal_xref": is_arch(taxid)}

    infos = {a: info(a) for a in all_accs}
    for col in ("staxid", "organism", "stitle"):
        long[col] = [infos[a][col] for a in long["saccver"]]
    long_cols = ["subset", "iteration", "saccver", "sacc", "id_source", "evalue", "bitscore", "pident", "length",
                 "qstart", "qend", "sstart", "send", "slen", "staxid", "organism", "stitle", "included",
                 "final_iteration"]
    long_out = long[long_cols].rename(columns={"saccver": "sacc", "sacc": "sacc_unversioned"})

    # hits.tsv: sequences included in ANY iteration (+ archaeal cross-reference).
    inc = long[long["included"]]
    any_inc = sorted(inc["saccver"].unique())
    ref_info = build_class_references()
    ref_class = reference_classes(any_inc, search_db["db"], outdir)
    rows = []
    for acc, g in inc.groupby("saccver", sort=True):
        best = g.sort_values(["evalue", "bitscore"], ascending=[True, False]).iloc[0]
        first = g.groupby("subset")["iteration"].min()
        n, members, _, _ = reps.get(acc, (0, [], "", ""))
        others = [m for m in members if m != acc]
        listed = ";".join(others[:MAX_LISTED_IDENTICAL]) + (f";...(+{len(others) - MAX_LISTED_IDENTICAL})"
                                                            if len(others) > MAX_LISTED_IDENTICAL else "")
        inf = infos[acc]
        rows.append({
            "protein_acc": acc, "found_by_subsets": ";".join(sorted(g["subset"].unique())),
            "n_subsets": g["subset"].nunique(), "best_evalue": best["evalue"], "best_bitscore": best["bitscore"],
            "best_subset": best["subset"], "slen": best["slen"],
            "staxid": inf["staxid"], "organism": inf["organism"], "stitle": inf["stitle"],
            "n_identical_accessions": n, "identical_accessions": listed,
            "id_source": id_source(acc), "upi": inf["upi"],
            "ncbi_protein_acc_mapped": inf["ncbi_protein_acc_mapped"],
            "archaeal_xref_taxids": inf["archaeal_xref_taxids"], "also_in_non_archaea": inf["also_in_non_archaea"],
            "has_archaeal_xref": inf["has_archaeal_xref"],
            "first_iteration_included": ";".join(f"{x}:{int(k)}" for x, k in first.items()),
            "first_iteration_min": int(first.min()),
            "included_final_iteration": ";".join(sorted(g.loc[g["final_iteration"], "subset"].unique())),
            "max_iteration_seen": int(g["iteration"].max()),
            "best_ref_class": ref_class.get(acc, "none"),
            "annotation_class": annot_class(inf["stitle"]),
            "helix_coverage": round(float((best["qend"] - best["qstart"] + 1) / qlen), 3),
            "length": best["slen"],
        })
    allhits = pd.DataFrame(rows)
    hits = allhits[allhits["has_archaeal_xref"]].drop(columns=["has_archaeal_xref"])
    dropped = allhits.loc[~allhits["has_archaeal_xref"], ["protein_acc", "id_source", "staxid", "organism"]].to_dict("records")
    for d in dropped:
        top = tax.get(d["staxid"], {}).get("ranks", {})
        top = top.get("domain") or top.get("superkingdom") or "unknown"
        d["reason"] = (f"excluded: NCBI taxonomy now {top} (taxid {d['staxid']})" if d["id_source"] != "uniparc"
                       else "excluded: no active archaeal UniParc cross-reference")
    if dropped:
        log.warning("%d included sequences without an active archaeal cross-reference were excluded: %s",
                    len(dropped), dropped[:10])
    cov = pd.to_numeric(hits["helix_coverage"])
    if (cov > 1).any():
        sys.exit(f"helix_coverage > 1 for {int((cov > 1).sum())} hits: query span longer than the master")

    # Funnel counts (top of the funnel). USER 2026-11-15: written fresh (no rows of an earlier file are kept);
    # step 07 adds its own rows to this file.
    funnel = pd.DataFrame([
        {"stage": "database_sequences", "n_sequences": search_db["sizes"]["combined"]["sequences"],
         "definition": "non-redundant sequences searched (NCBI txid2157 snapshot + UniParc active, identical "
                       "sequences collapsed)", "script": "03b_local_psiblast.py build"},
        {"stage": "psiblast_reported_any_iteration", "n_sequences": int(long["saccver"].nunique()),
         "definition": f"reported (E <= {PB['evalue']}) in any iteration of the PSI-BLAST seeded with the PI's "
                       f"alignment ({SEED_CFG['alignment']}, master #{seed_info['master_idx_1based']} "
                       f"{seed_info['master_name']})", "script": "03b_local_psiblast.py"},
        {"stage": "psiblast_included_any_iteration", "n_sequences": len(any_inc),
         "definition": f"included (E <= {PB['inclusion_ethresh']}) in any iteration", "script": "03b_local_psiblast.py"},
        {"stage": "psiblast_included_final_iteration", "n_sequences": int(inc.loc[inc["final_iteration"], "saccver"].nunique()),
         "definition": "included in the final iteration", "script": "03b_local_psiblast.py"},
        {"stage": "included_any_iteration_with_archaeal_xref", "n_sequences": len(hits),
         "definition": "included in any iteration and >= 1 active archaeal cross-reference (= data/interim/hits.tsv)",
         "script": "03b_local_psiblast.py"},
        {"stage": "included_final_iteration_with_archaeal_xref",
         "n_sequences": int((hits["included_final_iteration"] != "").sum()),
         "definition": "subset of hits.tsv included in the final iteration", "script": "03b_local_psiblast.py"},
        {"stage": "excluded_no_archaeal_xref", "n_sequences": len(dropped),
         "definition": "included but failing the archaeal definition: "
                       + ("; ".join(f"{d['protein_acc']} ({d['reason']})" for d in dropped[:20]) or "none"),
         "script": "03b_local_psiblast.py"},
    ])

    if production:
        long_path, hits_path = RESULTS / "psiblast" / "psiblast_hits_long.tsv", INTERIM / "hits.tsv"
        f_path = RESULTS / "funnel" / "funnel_counts.tsv"
    else:
        long_path, hits_path, f_path = outdir / "psiblast_hits_long.tsv", outdir / "hits.tsv", outdir / "funnel_counts.tsv"
    for p in (long_path, hits_path, f_path):
        p.parent.mkdir(parents=True, exist_ok=True)
    long_out.to_csv(long_path, sep="\t", index=False)
    hits.to_csv(hits_path, sep="\t", index=False)
    funnel_cols = ["stage", "n_sequences", "definition", "script"]
    funnel[funnel_cols].to_csv(f_path, sep="\t", index=False)

    stats = {
        "database": {k: db_stats.get(k) for k in ("title", "n_unique_sequences", "n_sequences_ncbi_only",
                                                  "n_sequences_both", "n_sequences_uniparc_only", "total_residues",
                                                  "n_unique_accessions", "n_uniparc_active",
                                                  "n_uniparc_inactive_dropped", "fasta_sha256", "ncbi_snapshot",
                                                  "uniparc_snapshot", "presence", "test_build", "built_utc")},
        "search_db": search_db, "seed": {k: v for k, v in seed_info.items() if k != "candidates"},
        "per_subset": per_subset, "class_reference_set": ref_info,
        "funnel": funnel.to_dict("records"),
        "n_hits": len(hits), "hits_by_id_source": hits["id_source"].value_counts().to_dict(),
        "hits_best_ref_class": hits["best_ref_class"].value_counts().to_dict(),
        "hits_annotation_class": hits["annotation_class"].value_counts().to_dict(),
        "hits_also_in_non_archaea": int((hits["also_in_non_archaea"] == True).sum()),  # noqa: E712
        "helix_coverage_min_median_max": [float(cov.min()), float(cov.median()), float(cov.max())],
        "excluded_no_archaeal_xref": dropped,
        "n_long_rows": len(long_out),
    }
    write_step_manifest(
        STEP if production else f"{STEP}_test",
        params={"db": rel(dbdir / DB_NAME), "seed": rel(SEED_AFA), "seed_alignment": SEED_CFG["alignment"],
                "msa_master_idx": seed_info["master_idx_1based"], "master": seed_info["master_name"],
                "master_rule": SEED_CFG["master_rule"], "iterations": iter_desc, "num_iterations_param": n_iter_param,
                "evalue": PB["evalue"], "inclusion_ethresh": PB["inclusion_ethresh"],
                "comp_based_stats": PB["comp_based_stats"],
                "max_target_seqs": "number of sequences in the database (no cap)",
                "outfmt": "7 " + " ".join(FIELDS), "evalue_statistics": "native to the local database",
                "blast+": tool_version("psiblast"), "inclusion": "best HSP E <= inclusion_ethresh",
                "hits_tsv_membership": "included in any iteration AND >= 1 active archaeal cross-reference "
                                       "(NCBI taxid lineage / UniParc active xrefs)",
                "taxid_source": "NCBI Protein esummary (GenPept fallback); UniParc active cross-references",
                "best_ref_class": "blastp E <= 1e-5 vs the published reference set (data/interim/"
                                  "reference_neighbourhood_proteins.fasta; no lab DUF7305/7308 members, USER 2026-11-15)",
                "helix_coverage": f"(qend - qstart + 1) / {qlen} (length of the master sequence) of the best included HSP",
                "lab_list": "not read (USER 2026-11-15): no lab seeds, no lab supplement, no lab class references"},
        inputs=[ROOT / SEED_CFG["alignment"], SEED_AFA, SEED_INFO, dbdir / f"{DB_NAME}.fasta",
                dbdir / "identical_groups.tsv.gz", outdir / s / f"{s}.tsv", outdir / s / "search.json",
                ROOT / cfg["inputs"]["flaHIJ_refs"]],
        outputs=[long_path, hits_path, f_path, REF_TSV, REF_FA, REF_SEARCH_TSV],
        stats=stats, requests=True,
    )
    log.info("tables: %d long rows; %d hits (any iteration, archaeal xref; %s); %d excluded without archaeal xref",
             len(long_out), len(hits), stats["hits_by_id_source"], len(dropped))


def rel(p: Path) -> str:
    try:
        return str(Path(p).resolve().relative_to(ROOT))
    except ValueError:
        return str(p)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("command", choices=["build", "describe-db", "seed", "search", "tables", "all"])
    ap.add_argument("--dbdir", type=Path, default=DEFAULT_DBDIR)
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    ap.add_argument("--max-chunks", type=int, default=None, help="TEST: only the first N NCBI chunk files")
    ap.add_argument("--max-uniparc-parts", type=int, default=None, help="TEST: only the first N UniParc parts")
    ap.add_argument("--no-uniparc", action="store_true", help="build from the NCBI snapshot only")
    ap.add_argument("--allow-incomplete-snapshot", action="store_true", help="TEST: build before downloads finish")
    ap.add_argument("--threads", type=int, default=14, help="psiblast -num_threads")
    args = ap.parse_args()
    dbdir = args.dbdir if args.dbdir.is_absolute() else ROOT / args.dbdir
    outdir = args.outdir if args.outdir.is_absolute() else ROOT / args.outdir
    production = outdir.resolve() == DEFAULT_OUTDIR.resolve() and dbdir.resolve() == DEFAULT_DBDIR.resolve()
    if (args.max_chunks or args.max_uniparc_parts) and production:
        sys.exit("--max-chunks/--max-uniparc-parts are for tests: give a test --dbdir and --outdir")
    log.info("command=%s seed=%s dbdir=%s outdir=%s production=%s",
             args.command, SEED_NAME, rel(dbdir), rel(outdir), production)

    if args.command in ("build", "all"):
        build(dbdir, args.max_chunks, args.allow_incomplete_snapshot, args.max_uniparc_parts, not args.no_uniparc)
    if args.command == "describe-db":
        log.info("manifest: %s", describe_db(dbdir))
    if args.command in ("seed", "all"):
        seed()
    if args.command in ("search", "all"):
        db_arg, sizes = search_db_args(dbdir)
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / "search_db.json").write_text(json.dumps({"db": db_arg, "sizes": sizes}, indent=2), encoding="utf-8")
        log.info("search DB: %s; sizes %s", db_arg, sizes)
        search(db_arg, outdir, sizes["combined"]["sequences"], args.threads)
    if args.command in ("tables", "all"):
        db_stats = json.loads((dbdir / "db_stats.json").read_text(encoding="utf-8"))
        tables(dbdir, outdir, production, db_stats)


if __name__ == "__main__":
    main()
