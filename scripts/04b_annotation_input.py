"""Step 04b: build the protein list annotated by steps 05 (genomic context) and 06 (ecology).

The list is
  * all PSI-BLAST hits (data/interim/hits.tsv), except those that step 07 removes
    from every tree and from the annotation side (lib.common.all_trees_excluded: the
    lab-supplement hits, USER 2026-11-01; the hits failing the sequence-quality filter,
    read from data/interim/hits_sequence_qc.tsv of step 04a, USER 2026-11-15). For UniParc-represented hits the NCBI protein accession
    mapped from UniParc cross-references is used;
  * reference structures whose sequence is among the hits (they appear via hits).
USER 2026-11-03: the lab's Source_data proteins are no longer added (the lab list
is used only for the PSI-BLAST seeds and the DUF7305/7308 class references).

Each row keeps the hit identifier (`hit_id`, as in hits.tsv) next to the NCBI
accession used for annotation (`protein_acc`), so results can be joined back.
Hits without any NCBI accession (UniParc-only with no INSDC/RefSeq mapping)
cannot be placed on a genome; they are listed with protein_acc empty and
counted in the manifest.

Output: data/interim/annotation_input.tsv (protein_acc, hit_id, origin)
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import (CONFIG_PATH, INTERIM, all_trees_excluded, annotation_exclusion_files, load_config,  # noqa: E402
                        write_step_manifest)

STEP = "04b_annotation_input"


def main():
    hits = pd.read_csv(INTERIM / "hits.tsv", sep="\t", dtype=str, keep_default_na=False)
    cfg = load_config()
    excluded = all_trees_excluded(hits, cfg)
    kept = hits[~hits["protein_acc"].isin(excluded)]

    def ncbi_acc(r):
        if r["id_source"] == "uniparc":
            return r["ncbi_protein_acc_mapped"]
        return r["protein_acc"]

    rows = [{"protein_acc": ncbi_acc(r), "hit_id": r["protein_acc"], "origin": "psiblast_hit"}
            for _, r in kept.iterrows()]
    df = pd.DataFrame(rows)

    no_ncbi = df[(df.origin == "psiblast_hit") & (df.protein_acc == "")]
    ann = df[df.protein_acc != ""]
    # One row per NCBI accession; keep every origin/hit id that maps to it.
    ann = (ann.groupby("protein_acc", sort=True)
              .agg(hit_id=("hit_id", lambda s: ";".join(sorted({x for x in s if x}))),
                   origin=("origin", lambda s: ";".join(sorted(set(s)))))
              .reset_index())
    out = INTERIM / "annotation_input.tsv"
    ann.to_csv(out, sep="\t", index=False)
    no_out = INTERIM / "annotation_input_unmappable.tsv"
    no_ncbi[["hit_id"]].to_csv(no_out, sep="\t", index=False)

    stats = {
        "n_hits": len(hits),
        "n_hits_excluded_all_trees_stages": len(excluded),
        "n_hits_uniparc": int((kept.id_source == "uniparc").sum()),
        "n_hits_without_ncbi_accession": len(no_ncbi),
        "n_annotation_accessions": len(ann),
    }
    print(stats)
    write_step_manifest(STEP, params={"uniparc_hits": "ncbi_protein_acc_mapped from UniParc cross-references",
                                      "excluded_hits": sorted(excluded),
                                      "lab_list": "not used (USER 2026-11-03)"},
                        inputs=[INTERIM / "hits.tsv", CONFIG_PATH, *annotation_exclusion_files(cfg)],
                        outputs=[out, no_out], stats=stats)


if __name__ == "__main__":
    main()
