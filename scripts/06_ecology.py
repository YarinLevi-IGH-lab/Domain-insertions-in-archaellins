"""Step 06: ecological niche annotation of archaellin source organisms from NCBI.

Input : any TSV with a ``protein_acc`` column (default data/interim/hits.tsv).
Output: results/annotation/ecology.tsv            (one row per protein_acc)
        data/interim/biosample_attributes_long.tsv (every BioSample attribute and
                                                    GenPept /source qualifier, raw)
        results/manifests/06_ecology.json
Rules : config/niche_rules.yaml (reviewable; see its header for the procedure).

Data flow (all requests batched, POSTed, cached and logged via lib.common.eutils; batches come from
lib.common.cached_id_batches, which re-requests ids already retrieved in exactly their earlier logged
batch, so a changed input list still reads the cache instead of downloading again, 2026-11-03)
  1. lib.ncbi_helpers.resolve_ipg: protein -> representative CDS (nucleotide acc,
     assembly). Same function and choice rule as step 05, so both steps describe
     the same genome for a protein.
  2. efetch db=protein rettype=gp: organism, taxid, /source qualifiers
     (isolation_source, host, country, ...), DBLINK BioSample, MAG keywords.
  3. Proteins without an IPG assembly: elink nuccore->assembly on the coding
     nucleotide; still none: BioSample from GenPept DBLINK, else elink nuccore->biosample.
  4. esearch+esummary db=assembly: BioSample UID, assembly level, RefSeq category,
     type material, exclusion reasons ('derived from metagenome'), taxid.
  5. efetch db=biosample (by UID; fetching by accession is unsafe because efetch
     maps e.g. SAMEA3138222 to UID 3138222 = SAMN03138222): all attributes.
  6. efetch db=taxonomy: full lineage with ranks (domain, kingdom, phylum, ...).
  7. classify() applies niche_rules.yaml. Work is deduplicated by assembly,
     BioSample and taxid, so thousands of proteins need few requests.

ecology.tsv columns
  protein_acc, organism, taxid, taxid_source{assembly,genpept,biosample}, tax_name, tax_rank,
  domain, kingdom, phylum, class, order, family, genus, species, lineage,
  ipg_status, ipg_protein, nuc_acc, assembly, assembly_source{ipg,elink_nuccore_assembly},
  assembly_level, refseq_category, from_type, assembly_excl_from_refseq,
  genome_source{isolate/other,MAG,SAG,environmental (no assembly),unknown}, genome_source_evidence,
  is_metagenome_derived, biosample, biosample_source{assembly,genpept_dblink,elink_nuccore_biosample},
  biosample_package, biosample_title,
  raw fields (BioSample value, else GenPept /source qualifier): isolation_source, env_broad_scale,
  env_local_scale, env_medium, geo_loc_name, lat_lon, host, temp, salinity, ph, depth,
  metagenome_source, sample_type, collection_date,
  niche_category{Halophile,Thermophile,Halothermophile,Mesophile,Unknown},
  niche_category_4{Halophile,Thermophile,Mesophile,Unknown} (lab vocabulary),
  niche_evidence_level{biosample_numeric,biosample_text,taxonomy,none},
  niche_evidence (field='value' [keyword] | taxonomy rank name), niche_rules (rule ids),
  niche_conflict, signals_thermo/halo/meso (all signals before resolution, L<level>:<rule>),
  signal_temp_numeric, temp_c_parsed, salinity_g_l_parsed, habitat, habitat_evidence.

Run: env\\Scripts\\python.exe scripts\\06_ecology.py [--input TSV] [--out-prefix PREFIX]
     --out-prefix P writes P + 'ecology.tsv' and P + 'biosample_attributes_long.tsv'
     (relative to the project root) and manifest 06_ecology_<basename(P)>.json.
"""
from __future__ import annotations

import argparse
import io
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import (ROOT, INTERIM, RESULTS, cached_id_batches, eutils, get_logger,  # noqa: E402
                        load_config, utcnow, write_step_manifest)
from lib.ncbi_helpers import resolve_ipg  # noqa: E402

STEP = "06_ecology"
RULES_PATH = ROOT / "config" / "niche_rules.yaml"
BATCH = 200
RANKS = ["domain", "kingdom", "phylum", "class", "order", "family", "genus", "species"]
log = get_logger(STEP)


def _jl(text: str):
    """json.loads tolerant of raw control characters in NCBI error strings."""
    return json.loads(text, strict=False)


def norm_name(name: str) -> str:
    return re.sub(r"[\s\-/]+", "_", (name or "").strip().lower())


# --------------------------------------------------------------------------- #
# NCBI retrieval
# --------------------------------------------------------------------------- #
def fetch_genpept(accs: list[str]) -> dict[str, dict]:
    """{queried acc: {organism, taxid, quals{...}, biosample, nuc_acc, keywords, definition}}"""
    from Bio import SeqIO
    out: dict[str, dict] = {}
    for k, chunk in enumerate(cached_id_batches("efetch.fcgi", accs, BATCH, db="protein", rettype="gp",
                                                 retmode="text")):
        log.info("GenPept efetch batch %d (%d ids)", k + 1, len(chunk))
        text = eutils("efetch.fcgi", ext="gp", post=True, db="protein",
                      id=",".join(chunk), rettype="gp", retmode="text")
        recs = {}
        for rec in SeqIO.parse(io.StringIO(text), "genbank"):
            info = {"definition": rec.description, "organism": rec.annotations.get("organism", ""),
                    "keywords": "; ".join(rec.annotations.get("keywords", []) or []),
                    "taxid": "", "quals": {}, "biosample": "", "nuc_acc": ""}
            for x in rec.dbxrefs:
                if x.startswith("BioSample:"):
                    info["biosample"] = x.split(":", 1)[1].split(",")[0].strip()
            m = re.search(r"accession\s+(\S+)", rec.annotations.get("db_source", ""))
            if m:
                info["nuc_acc"] = m.group(1)
            for f in rec.features:
                if f.type == "source":
                    for q, vals in f.qualifiers.items():
                        if q == "db_xref":
                            for v in vals:
                                if v.startswith("taxon:"):
                                    info["taxid"] = v.split(":", 1)[1]
                        else:
                            info["quals"][q] = "; ".join(vals)
                elif f.type == "CDS" and "coded_by" in f.qualifiers:
                    m2 = re.search(r"([A-Z]{1,6}_?\d+\.\d+):", f.qualifiers["coded_by"][0])
                    if m2:
                        info["nuc_acc"] = m2.group(1)
            recs[rec.id] = info
            recs[rec.id.split(".")[0]] = info
            recs[rec.name] = info
        for acc in chunk:
            hit = recs.get(acc) or recs.get(acc.split(".")[0])
            if hit:
                out[acc] = hit
    return {a: out[a] for a in accs if a in out}


def elink_by_id(dbfrom: str, db: str, ids: list[str], linkname: str) -> dict[str, list[str]]:
    """One linkset per input id (elink 'by id' mode; order preserved)."""
    res: dict[str, list[str]] = {}
    for chunk in cached_id_batches("elink.fcgi", ids, 100, dbfrom=dbfrom, db=db, retmode="json"):
        # strict=False: NCBI embeds raw newlines in per-id error messages
        js = _jl(eutils("elink.fcgi", ext="json", post=True, dbfrom=dbfrom, db=db,
                               id=list(chunk), retmode="json"))
        linksets = js.get("linksets", [])
        if len(linksets) != len(chunk):
            log.warning("elink %s->%s returned %d linksets for %d ids; skipping chunk",
                        dbfrom, db, len(linksets), len(chunk))
            continue
        for acc, ls in zip(chunk, linksets):
            links = []
            for lsd in ls.get("linksetdbs", []):
                if lsd.get("linkname") == linkname:
                    links = lsd.get("links", [])
            res[acc] = links
    return res


def fetch_assemblies(asm_accs: list[str]) -> dict[str, dict]:
    """{GCA_/GCF_ accession: esummary docsum} (both synonyms map to the same doc)."""
    docs: dict[str, dict] = {}
    uids: list[str] = []
    for chunk in cached_id_batches("esearch.fcgi", asm_accs, 100, list_param="term",
                                   parse=lambda v: re.findall(r"(\S+)\[Assembly Accession\]", v),
                                   db="assembly", retmode="json", retmax=10000):
        term = " OR ".join(f"{a}[Assembly Accession]" for a in chunk)
        js = _jl(eutils("esearch.fcgi", ext="json", post=True, db="assembly",
                               term=term, retmode="json", retmax=10000))
        uids += js["esearchresult"].get("idlist", [])
    for chunk in cached_id_batches("esummary.fcgi", sorted(set(uids)), BATCH, db="assembly", retmode="json"):
        js = _jl(eutils("esummary.fcgi", ext="json", post=True, db="assembly",
                               id=",".join(chunk), retmode="json"))
        res = js.get("result", {})
        for uid in res.get("uids", []):
            d = res[uid]
            keys = {d.get("assemblyaccession", "")}
            syn = d.get("synonym") or {}
            keys |= {syn.get("genbank", ""), syn.get("refseq", "")}
            for kk in keys - {""}:
                docs[kk] = d
    return docs


def assembly_docs_by_uid(uids: list[str]) -> dict[str, dict]:
    out = {}
    for chunk in cached_id_batches("esummary.fcgi", sorted(set(uids)), BATCH, db="assembly", retmode="json"):
        js = _jl(eutils("esummary.fcgi", ext="json", post=True, db="assembly",
                               id=",".join(chunk), retmode="json"))
        res = js.get("result", {})
        for uid in res.get("uids", []):
            out[uid] = res[uid]
    return out


def biosample_uids_for_accessions(accs: list[str]) -> dict[str, str]:
    out = {}
    for chunk in cached_id_batches("esearch.fcgi", sorted(set(accs)), 100, list_param="term",
                                   parse=lambda v: re.findall(r"(\S+)\[accn\]", v),
                                   db="biosample", retmode="json", retmax=10000):
        term = " OR ".join(f"{a}[accn]" for a in chunk)
        js = _jl(eutils("esearch.fcgi", ext="json", post=True, db="biosample",
                               term=term, retmode="json", retmax=10000))
        uids = js["esearchresult"].get("idlist", [])
        for acc, rec in fetch_biosamples(uids).items():
            out[acc] = rec["uid"]
    return out


_BS_CACHE: dict[str, dict] = {}


def fetch_biosamples(uids: list[str]) -> dict[str, dict]:
    """{biosample accession: {uid, title, organism, taxid, package, attrs:[(name, harmonized, value)]}}"""
    need = [u for u in sorted(set(uids)) if u and u not in _BS_CACHE]
    for k, chunk in enumerate(cached_id_batches("efetch.fcgi", need, BATCH, db="biosample", retmode="xml")):
        log.info("BioSample efetch batch %d (%d uids)", k + 1, len(chunk))
        text = eutils("efetch.fcgi", ext="xml", post=True, db="biosample",
                      id=",".join(chunk), retmode="xml")
        root = ET.fromstring(text)
        for bs in root.iter("BioSample"):
            uid = bs.get("id", "")
            org = bs.find("Description/Organism")
            org_name = ""
            if org is not None:
                on = org.find("OrganismName")
                org_name = on.text if on is not None and on.text else org.get("taxonomy_name", "")
            attrs = []
            for a in bs.iter("Attribute"):
                attrs.append((a.get("attribute_name", ""), a.get("harmonized_name", ""),
                              (a.text or "").strip()))
            comment = " ".join((p.text or "").strip() for p in bs.iter("Paragraph"))
            _BS_CACHE[uid] = {
                "uid": uid, "accession": bs.get("accession", ""),
                "title": (bs.findtext("Description/Title") or "").strip(),
                "organism": org_name, "taxid": org.get("taxonomy_id", "") if org is not None else "",
                "package": (bs.findtext("Package") or "").strip(),
                "access": bs.get("access", ""), "attrs": attrs, "comment": comment,
            }
    return {_BS_CACHE[u]["accession"]: _BS_CACHE[u] for u in uids if u in _BS_CACHE}


def fetch_taxonomy(taxids: list[str]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for k, chunk in enumerate(cached_id_batches("efetch.fcgi", sorted(set(t for t in taxids if t)), BATCH,
                                                 db="taxonomy", retmode="xml")):
        log.info("Taxonomy efetch batch %d (%d taxids)", k + 1, len(chunk))
        root = ET.fromstring(eutils("efetch.fcgi", ext="xml", post=True, db="taxonomy",
                                    id=",".join(chunk), retmode="xml"))
        for tx in root.findall("Taxon"):
            tid = tx.findtext("TaxId")
            rec = {"tax_name": tx.findtext("ScientificName") or "",
                   "tax_rank": tx.findtext("Rank") or "",
                   "lineage": tx.findtext("Lineage") or "",
                   "lineage_ex": [(t.findtext("ScientificName"), t.findtext("Rank"))
                                  for t in tx.findall("LineageEx/Taxon")]}
            rec["lineage_ex"].append((rec["tax_name"], rec["tax_rank"]))
            rec["lineage_full"] = "; ".join(n for n, _ in rec["lineage_ex"])
            for r in RANKS:
                rec[r] = ""
            for n, r in rec["lineage_ex"]:
                r = "domain" if r == "superkingdom" else r
                if r in RANKS and not rec[r]:
                    rec[r] = n
            out[tid] = rec
            for aka in tx.findall("AkaTaxIds/TaxId"):
                out[aka.text] = rec
    return out


# --------------------------------------------------------------------------- #
# Value parsing
# --------------------------------------------------------------------------- #
_NUM = r"[-+]?\d+(?:[.,]\d+)?"


def parse_temp_c(value: str) -> float | None:
    """'85 C', '85°C', '55-60 degrees celsius', '353 K', '37.0' -> degrees C (midpoint of ranges)."""
    v = value.lower().replace("º", "°")
    nums = [float(x.replace(",", ".")) for x in re.findall(_NUM, v)]
    if not nums:
        return None
    rng = re.search(rf"({_NUM})\s*(?:-|–|to)\s*({_NUM})", v)
    t = (abs(float(rng.group(1).replace(",", "."))) + float(rng.group(2).replace(",", "."))) / 2 \
        if rng else nums[0]
    if re.search(r"\bk\b|kelvin", v) and t > 200:
        t -= 273.15
    elif re.search(r"°?\s*f\b|fahrenheit", v) and "c" not in v.replace("fahrenheit", ""):
        t = (t - 32) * 5 / 9
    if t < -30 or t > 130:
        return None
    return round(t, 2)


def parse_salinity_g_l(value: str, rules: dict) -> tuple[float | None, str]:
    v = value.lower()
    m = re.search(_NUM, v)
    if not m:
        return None, ""
    num = float(m.group(0).replace(",", "."))
    rng = re.search(rf"({_NUM})\s*(?:-|–|to)\s*({_NUM})", v)
    if rng:
        num = (float(rng.group(1).replace(",", ".")) + float(rng.group(2).replace(",", "."))) / 2
    rest = v[m.end():] if not rng else v[rng.end():]
    for u in rules["numeric"]["salinity_units"]:
        if re.search(u["pattern"], rest) or re.search(u["pattern"], v):
            return round(num * u["factor"], 2), u["pattern"]
    if num >= rules["numeric"]["halophile_min_salinity_g_l"]:
        return num, "unitless>=threshold (assumed g/L or PSU)"
    return None, "unitless (ambiguous; not used)"


# --------------------------------------------------------------------------- #
# Classification
# --------------------------------------------------------------------------- #
class Rules:
    def __init__(self, path: Path):
        self.raw = yaml.safe_load(path.read_text(encoding="utf-8"))
        r = self.raw
        self.missing = {m.lower() for m in r["missing_values"]}
        c = lambda pats: [re.compile(p, re.I) for p in pats]  # noqa: E731
        kw = r["keywords"]
        self.kw = {k: c(v or []) for k, v in kw.items()}
        self.habitat = [(h["name"], c(h["patterns"]), c(h.get("exclude", [])), h.get("host_field", False))
                        for h in r["habitat"]]
        self.gs = r["genome_source"]
        self.gn = {k: c(v) for k, v in r["taxonomy"]["genus_name_patterns"].items()}

    def is_missing(self, v) -> bool:
        return v is None or str(v).strip().lower() in self.missing


def first_match(pats, text):
    for p in pats:
        m = p.search(text)
        if m:
            return m.group(0)
    return None


def classify(f: dict, tax: dict, R: Rules) -> dict:
    """f: {normalised field name: value} (BioSample + gp_ GenPept qualifiers)."""
    rr = R.raw
    sig = {"thermo": [], "halo": [], "meso": []}   # (level, rule, evidence)
    fields = rr["fields"]
    parsed = {"temp_c_parsed": "", "salinity_g_l_parsed": ""}

    def src(name):
        return f"GenPept:{name[3:]}" if name.startswith("gp_") else f"BioSample:{name}"

    # Level 1 numeric. Temperature: first parseable field in fields.temperature order.
    numeric_temp = None   # (kind, evidence) with kind in thermo/meso/cold/intermediate
    for name in fields["temperature"]:
        if name in f:
            t = parse_temp_c(f[name])
            if t is None:
                continue
            parsed["temp_c_parsed"] = t
            lo, hi = rr["numeric"]["mesophile_temp_c"]
            tmin = rr["numeric"]["thermophile_min_temp_c"]
            if t >= tmin:
                numeric_temp = ("thermo", (1, "N1", f"{src(name)}={f[name]} ({t} C >= {tmin})"))
            elif lo <= t <= hi:
                numeric_temp = ("meso", (1, "N2", f"{src(name)}={f[name]} ({t} C in {lo}-{hi})"))
            elif t < lo:
                numeric_temp = ("cold", (1, "N2c", f"{src(name)}={f[name]} ({t} C < {lo})"))
            else:
                numeric_temp = None   # between mesophile max and thermophile min: undecided
            break
    if numeric_temp and numeric_temp[0] in ("thermo", "meso"):
        sig[numeric_temp[0]].append(numeric_temp[1])
    for name in fields["salinity"]:
        if name in f:
            s, unit = parse_salinity_g_l(f[name], R.raw)
            if s is None:
                continue
            parsed["salinity_g_l_parsed"] = parsed["salinity_g_l_parsed"] or s
            if s >= rr["numeric"]["halophile_min_salinity_g_l"]:
                sig["halo"].append((1, "N3", f"{src(name)}={f[name]} (~{s} g/L >= {rr['numeric']['halophile_min_salinity_g_l']})"))

    # Level 2 text (each distinct value scanned once: harmonized/raw attribute
    # names and GenPept /source copies often repeat the same string)
    text_fields, seen_vals = [], set()
    for n in fields["text"]:
        if n in f and f[n].strip().lower() not in seen_vals:
            seen_vals.add(f[n].strip().lower())
            text_fields.append(n)
    for name in text_fields:
        val = f[name]
        k = first_match(R.kw["thermophile"], val)
        if k and not first_match(R.kw["thermophile_exclude"], val):
            sig["thermo"].append((2, "K-T", f"{src(name)}='{val}' [{k}]"))
        k = first_match(R.kw["halophile"], val)
        if k and not first_match(R.kw.get("halophile_exclude", []), val):
            sig["halo"].append((2, "K-H", f"{src(name)}='{val}' [{k}]"))
        k = first_match(R.kw["mesophile_environment"], val)
        if k:
            sig["meso"].append((2, "K-M", f"{src(name)}='{val}' [{k}]"))
    for name in fields["host"]:
        if name in f:
            k = first_match(R.kw["host_mesophile"], f[name])
            if k:
                sig["meso"].append((2, "K-MH", f"{src(name)}='{f[name]}' [{k}]"))

    # Level 3 taxonomy
    # Names compared without a leading "Candidatus " (e.g. "Candidatus Aciduliprofundum").
    lin = [((n or "").removeprefix("Candidatus "), r) for n, r in (tax.get("lineage_ex", []) if tax else [])]
    for cat, key in (("halo", "halophile"), ("thermo", "thermophile"), ("meso", "mesophile")):
        for rule in rr["taxonomy"][key]:
            for n, r in lin:
                if rule.get("rank", "any") not in ("any", r):
                    continue
                if ("name" in rule and n == rule["name"]) or \
                        ("name_regex" in rule and re.search(rule["name_regex"], n)):
                    sig[cat].append((3, f"TX-{cat[0].upper()}", f"taxonomy {r} {n} ({rule.get('note', '')})"))
                    break
    genus = (tax or {}).get("genus", "").removeprefix("Candidatus ")
    if genus:
        for cat, key in (("thermo", "thermophile"), ("halo", "halophile")):
            if not sig[cat]:   # name heuristic only when nothing else supports this axis
                k = first_match(R.gn[key], genus)
                if k:
                    sig[cat].append((3, "TX-N", f"genus name {genus} [{k}] (name heuristic)"))

    # Decision.
    # Temperature axis: a measured temperature (level 1) decides and overrides all
    # lower-level thermal signals; otherwise any thermophile signal (text or
    # taxonomy) beats mesophile signals (habitat-type keywords, hosts, mesophilic
    # genera are weaker than a statement of heat or a thermophilic lineage).
    # Salinity axis: any halophile signal counts (no negative salinity evidence).
    conflict = []
    thermo, meso = sig["thermo"], sig["meso"]
    policy = rr.get("temperature_policy", "numeric_overrides")
    if numeric_temp and policy == "extremophile_priority" and numeric_temp[0] != "thermo" \
            and any(s[0] > 1 for s in thermo):
        if numeric_temp[0] == "cold":   # a moderate (N2) value is reported by the branch below
            conflict.append(f"thermophile signal kept over measured temperature ({numeric_temp[1][2]})")
        numeric_temp_used = None
    else:
        numeric_temp_used = numeric_temp
    if numeric_temp_used:
        kind, ev = numeric_temp_used
        overridden = [s for s in thermo if s[0] > 1 and kind != "thermo"] + \
                     [s for s in meso if s[0] > 1 and kind != "meso"]
        if overridden:
            conflict.append(f"measured temperature ({ev[2]}) overrides: " + " | ".join(s[2] for s in overridden))
        thermo = [ev] if kind == "thermo" else []
        meso = [ev] if kind == "meso" else []
    elif thermo and meso:
        conflict.append("thermophile signal kept over mesophile signal: " + " | ".join(s[2] for s in meso))
        meso = []
    if numeric_temp and not numeric_temp_used:
        meso = [s for s in meso if s[1] != "N2"]
    halo = sig["halo"]
    if halo and thermo:
        cat, support = "Halothermophile", halo + thermo
    elif halo:
        cat, support = "Halophile", halo
    elif thermo:
        cat, support = "Thermophile", thermo
    elif meso:
        cat, support = "Mesophile", meso
    else:
        cat, support = "Unknown", []
    level_names = {1: "biosample_numeric", 2: "biosample_text", 3: "taxonomy"}
    best = min((s[0] for s in support), default=None)
    support_sorted = sorted(support, key=lambda s: s[0])
    return {
        "niche_category": cat,
        "niche_category_4": rr["category_map_4"][cat],
        "niche_evidence_level": level_names.get(best, "none"),
        "niche_evidence": " | ".join(s[2] for s in support_sorted),
        "niche_rules": ";".join(dict.fromkeys(s[1] for s in support_sorted)),
        "niche_conflict": " ; ".join(conflict),
        # all raw signals before conflict resolution (L<level>:<rule>)
        "signals_thermo": ";".join(f"L{s[0]}:{s[1]}" for s in sig["thermo"]),
        "signals_halo": ";".join(f"L{s[0]}:{s[1]}" for s in sig["halo"]),
        "signals_meso": ";".join(f"L{s[0]}:{s[1]}" for s in sig["meso"]),
        "signal_temp_numeric": numeric_temp[1][1] if numeric_temp else "",
        **parsed,
    }


def assign_habitat(f: dict, R: Rules) -> tuple[str, str]:
    text_fields = [n for n in R.raw["fields"]["text"] if n in f]
    for name, pats, excl, host_field in R.habitat:
        for fn in text_fields:
            k = first_match(pats, f[fn])
            if k and not first_match(excl, f[fn]):
                where = f"GenPept:{fn[3:]}" if fn.startswith("gp_") else f"BioSample:{fn}"
                return name, f"{where}='{f[fn]}' [{k}]"
        if host_field:
            for fn in R.raw["fields"]["host"]:
                if fn in f:
                    where = f"GenPept:{fn[3:]}" if fn.startswith("gp_") else f"BioSample:{fn}"
                    return name, f"{where}='{f[fn]}' [host present]"
    return R.raw["default_habitat"], ""


def genome_source(f: dict, asm: dict | None, bs: dict | None, gp: dict | None, R: Rules) -> tuple[str, str]:
    gs = R.gs
    pkg = (bs or {}).get("package", "")
    ev = []
    excl = "; ".join((asm or {}).get("exclfromrefseq", []) or [])
    for p in gs["sag_biosample_packages"]:
        if re.search(p, pkg, re.I):
            return "SAG", f"BioSample package={pkg}"
    for fld, p in gs["sag_attribute_patterns"]:
        if fld in f and re.search(p, f[fld], re.I):
            return "SAG", f"{fld}={f[fld]}"
    for p in gs["mag_assembly_excl_from_refseq"]:
        if p.lower() in excl.lower():
            ev.append(f"assembly excluded-from-RefSeq: {p}")
    for p in gs["mag_biosample_packages"]:
        if re.search(p, pkg, re.I):
            ev.append(f"BioSample package={pkg}")
            break
    for fld, p in gs["mag_attribute_patterns"]:
        if fld in f and re.search(p, f[fld], re.I):
            ev.append(f"{fld}={f[fld][:60]}")
    if ev:
        return "MAG", "; ".join(dict.fromkeys(ev))
    if asm or bs:
        return "isolate/other", ""
    if gp and "environmental_sample" in gp.get("quals", {}):
        return "environmental (no assembly)", "GenPept /environmental_sample"
    return "unknown", ""


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", default=str(INTERIM / "hits.tsv"))
    ap.add_argument("--out-prefix", default=None,
                    help="prefix for both output TSVs (relative to project root); default = spec paths")
    args = ap.parse_args()
    cfg = load_config()
    R = Rules(RULES_PATH)

    in_path = Path(args.input)
    in_path = in_path if in_path.is_absolute() else ROOT / in_path
    if args.out_prefix:
        pref = Path(args.out_prefix)
        pref = pref if pref.is_absolute() else ROOT / pref
        pref.parent.mkdir(parents=True, exist_ok=True)
        out_eco = Path(str(pref) + "ecology.tsv")
        out_long = Path(str(pref) + "biosample_attributes_long.tsv")
        manifest_step = f"{STEP}_{pref.name.rstrip('_') or 'custom'}"
    else:
        out_eco = RESULTS / "annotation" / "ecology.tsv"
        out_long = INTERIM / "biosample_attributes_long.tsv"
        manifest_step = STEP
    out_eco.parent.mkdir(parents=True, exist_ok=True)

    df_in = pd.read_csv(in_path, sep="\t", dtype=str)
    accs = list(dict.fromkeys(a.strip() for a in df_in["protein_acc"].dropna() if a.strip()))
    log.info("%d unique protein accessions from %s", len(accs), in_path)
    started = utcnow()

    # 1-2. IPG and GenPept
    ipg = resolve_ipg(accs)
    gp = fetch_genpept(accs)
    log.info("IPG ok: %d/%d; GenPept records: %d", sum(v.get("ipg_status") == "ok" for v in ipg.values()),
             len(accs), len(gp))

    # 3. assembly per protein (IPG first, else elink from coding nucleotide)
    prot_asm: dict[str, str] = {}
    prot_asm_src: dict[str, str] = {}
    for a in accs:
        if ipg.get(a, {}).get("assembly"):
            prot_asm[a], prot_asm_src[a] = ipg[a]["assembly"], "ipg"
    asm_docs = fetch_assemblies(sorted(set(prot_asm.values())))
    nuc_for = {a: (ipg.get(a, {}).get("nuc_acc") or gp.get(a, {}).get("nuc_acc", "")) for a in accs}
    need = [a for a in accs if a not in prot_asm and nuc_for[a]]
    if need:
        links = elink_by_id("nuccore", "assembly", sorted({nuc_for[a] for a in need}), "nuccore_assembly")
        by_uid = assembly_docs_by_uid([u for v in links.values() for u in v[:1]])
        for a in need:
            uids = links.get(nuc_for[a], [])
            if uids and uids[0] in by_uid:
                d = by_uid[uids[0]]
                prot_asm[a], prot_asm_src[a] = d["assemblyaccession"], "elink_nuccore_assembly"
                asm_docs[d["assemblyaccession"]] = d
    log.info("assemblies: %d proteins -> %d unique assemblies", len(prot_asm), len(set(prot_asm.values())))

    # 4-5. BioSample per protein
    prot_bs_uid: dict[str, str] = {}
    prot_bs_src: dict[str, str] = {}
    for a, asm in prot_asm.items():
        d = asm_docs.get(asm)
        if d and d.get("biosampleid"):
            prot_bs_uid[a], prot_bs_src[a] = str(d["biosampleid"]), "assembly"
    gp_bs = {a: gp[a]["biosample"] for a in accs if a not in prot_bs_uid and gp.get(a, {}).get("biosample")}
    if gp_bs:
        acc2uid = biosample_uids_for_accessions(list(gp_bs.values()))
        for a, b in gp_bs.items():
            if b in acc2uid:
                prot_bs_uid[a], prot_bs_src[a] = acc2uid[b], "genpept_dblink"
    need = [a for a in accs if a not in prot_bs_uid and nuc_for[a]]
    if need:
        links = elink_by_id("nuccore", "biosample", sorted({nuc_for[a] for a in need}), "nuccore_biosample")
        for a in need:
            if links.get(nuc_for[a]):
                prot_bs_uid[a], prot_bs_src[a] = links[nuc_for[a]][0], "elink_nuccore_biosample"
    biosamples = fetch_biosamples(list(prot_bs_uid.values()))
    bs_by_uid = {v["uid"]: v for v in biosamples.values()}
    log.info("BioSamples: %d proteins -> %d unique BioSamples", len(prot_bs_uid), len(bs_by_uid))

    # 6. taxonomy (genome chosen by IPG/assembly first, else GenPept taxon)
    prot_taxid, prot_taxid_src = {}, {}
    for a in accs:
        d = asm_docs.get(prot_asm.get(a, ""))
        if d and d.get("taxid"):
            prot_taxid[a], prot_taxid_src[a] = str(d["taxid"]), "assembly"
        elif gp.get(a, {}).get("taxid"):
            prot_taxid[a], prot_taxid_src[a] = gp[a]["taxid"], "genpept"
        elif prot_bs_uid.get(a) in bs_by_uid and bs_by_uid[prot_bs_uid[a]]["taxid"]:
            prot_taxid[a], prot_taxid_src[a] = bs_by_uid[prot_bs_uid[a]]["taxid"], "biosample"
    taxa = fetch_taxonomy(list(prot_taxid.values()))
    log.info("taxonomy: %d unique taxids", len(set(prot_taxid.values())))

    # 7. assemble rows + long table
    long_rows = []
    for b in bs_by_uid.values():
        for name, harm, val in b["attrs"]:
            long_rows.append({"source": "biosample", "record_id": b["accession"], "biosample_uid": b["uid"],
                              "biosample_package": b["package"], "attribute_name": name,
                              "harmonized_name": harm, "value": val})
    rows = []
    for a in accs:
        g = gp.get(a, {})
        ip = ipg.get(a, {})
        asm = asm_docs.get(prot_asm.get(a, ""), {})
        bs = bs_by_uid.get(prot_bs_uid.get(a, ""))
        tx = taxa.get(prot_taxid.get(a, ""), {})
        f: dict[str, str] = {}
        if bs:
            for name, harm, val in bs["attrs"]:
                if R.is_missing(val):
                    continue
                for key in {norm_name(harm), norm_name(name)} - {""}:
                    f.setdefault(key, val)
            if bs["organism"]:
                f["biosample_organism"] = bs["organism"]
        for q, v in g.get("quals", {}).items():
            if q not in ("organism",) and not R.is_missing(v):
                f["gp_" + q] = v
            long_rows.append({"source": "genpept_source", "record_id": a, "biosample_uid": "",
                              "biosample_package": "", "attribute_name": q, "harmonized_name": "",
                              "value": v})
        if g.get("keywords"):
            f["gp_keywords"] = g["keywords"]
        if "gp_note" in f and re.search(r"metagenom", f["gp_note"], re.I):
            f["gp_organism_note"] = f["gp_note"]
        cls = classify(f, tx, R)
        hab, hab_ev = assign_habitat(f, R)
        gsrc, gsrc_ev = genome_source(f, asm or None, bs, g or None, R)
        raw = {}
        for col, names in R.raw["fields"]["raw_columns"].items():
            raw[col] = next((f[n] for n in names if n in f), "")
        row = {
            "protein_acc": a,
            "organism": (asm.get("organism", "").rsplit(" (", 1)[0] if asm else "") or ip.get("organism") or g.get("organism", ""),
            "taxid": prot_taxid.get(a, ""), "taxid_source": prot_taxid_src.get(a, ""),
            "tax_name": tx.get("tax_name", ""), "tax_rank": tx.get("tax_rank", ""),
            **{r: tx.get(r, "") for r in RANKS},
            "lineage": tx.get("lineage_full", ""),
            "ipg_status": ip.get("ipg_status", ""), "ipg_protein": ip.get("ipg_protein", ""),
            "nuc_acc": nuc_for.get(a, ""),
            "assembly": prot_asm.get(a, ""), "assembly_source": prot_asm_src.get(a, ""),
            "assembly_level": asm.get("assemblystatus", ""), "refseq_category": asm.get("refseq_category", ""),
            "from_type": asm.get("fromtype", ""),
            "assembly_excl_from_refseq": "; ".join(asm.get("exclfromrefseq", []) or []),
            "genome_source": gsrc, "genome_source_evidence": gsrc_ev,
            "is_metagenome_derived": gsrc == "MAG",
            "biosample": bs["accession"] if bs else "", "biosample_source": prot_bs_src.get(a, "") if bs else "",
            "biosample_package": bs["package"] if bs else "", "biosample_title": bs["title"] if bs else "",
            **raw,
            **cls,
            "habitat": hab, "habitat_evidence": hab_ev,
        }
        rows.append(row)

    eco = pd.DataFrame(rows)
    eco.to_csv(out_eco, sep="\t", index=False)
    pd.DataFrame(long_rows, columns=["source", "record_id", "biosample_uid", "biosample_package",
                                     "attribute_name", "harmonized_name", "value"]
                 ).to_csv(out_long, sep="\t", index=False)

    stats = {
        "n_proteins": len(eco),
        "n_ipg_ok": int((eco.ipg_status == "ok").sum()),
        "n_with_assembly": int((eco.assembly != "").sum()),
        "n_unique_assemblies": int(eco.loc[eco.assembly != "", "assembly"].nunique()),
        "n_with_biosample": int((eco.biosample != "").sum()),
        "n_unique_biosamples": int(eco.loc[eco.biosample != "", "biosample"].nunique()),
        "n_unique_taxids": int(eco.taxid.nunique()),
        "n_metagenome_derived": int(eco.is_metagenome_derived.sum()),
        "niche_category": eco.niche_category.value_counts().to_dict(),
        "niche_category_4": eco.niche_category_4.value_counts().to_dict(),
        "niche_evidence_level": eco.niche_evidence_level.value_counts().to_dict(),
        "habitat": eco.habitat.value_counts().to_dict(),
        "genome_source": eco.genome_source.value_counts().to_dict(),
    }
    log.info("niche_category_4: %s", stats["niche_category_4"])
    log.info("evidence level: %s", stats["niche_evidence_level"])
    log.info("wrote %s (%d rows) and %s (%d rows)", out_eco, len(eco), out_long, len(long_rows))
    write_step_manifest(
        manifest_step,
        params={"input": str(in_path.relative_to(ROOT)) if in_path.is_relative_to(ROOT) else str(in_path),
                "rules_file": "config/niche_rules.yaml", "rules_version": R.raw.get("version"),
                "batch_size": BATCH, "ncbi_tool": cfg["ncbi"]["tool"],
                "retrieval_started_utc": started,
                "data_sources": ["NCBI IPG (efetch db=ipg rettype=ipg)", "NCBI Protein GenPept (efetch db=protein rettype=gp)",
                                 "NCBI Assembly (esearch/esummary db=assembly)", "NCBI BioSample (efetch db=biosample)",
                                 "NCBI Taxonomy (efetch db=taxonomy)", "elink nuccore->assembly / nuccore->biosample (fallback)"],
                "note": "Raw responses cached under data/raw/ncbi_eutils; each first retrieval logged with UTC time in logs/api_calls.jsonl."},
        inputs=[in_path, RULES_PATH],
        outputs=[out_eco, out_long],
        stats=stats, requests=True,
        notes=["niche rules: see config/niche_rules.yaml header (evidence hierarchy numeric > text > taxonomy)."],
    )


if __name__ == "__main__":
    main()
