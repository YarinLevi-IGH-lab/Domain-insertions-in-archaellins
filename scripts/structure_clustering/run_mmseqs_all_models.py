"""
Extract amino acid sequences from filtered PDB structures and perform sequence-based
clustering using MMseqs2 (30% sequence identity, 80% bidirectional coverage).
"""

import os
import subprocess
import pandas as pd

# --- Configuration ---
PDB_DIR = "path/to/cut_domains_passed_30"
WORK_DIR = "path/to/mmseqs_initial_all"

AA_3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def extract_seq_from_pdb(pdb_file: str) -> str:
    """Extract standard amino acid sequence from C-alpha atoms in a PDB file."""
    seq = []
    seen = set()
    with open(pdb_file, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                res_key = (line[21], line[22:27].strip())
                if res_key not in seen:
                    seen.add(res_key)
                    res_name = line[17:20].strip()
                    seq.append(AA_3TO1.get(res_name, "X"))
    return "".join(seq)


def main():
    os.makedirs(WORK_DIR, exist_ok=True)
    fasta_path = os.path.join(WORK_DIR, "all_passed30_sequences.fasta")

    # 1. Extract sequences from all PDB files
    pdb_files = sorted(f for f in os.listdir(PDB_DIR) if f.lower().endswith(".pdb"))
    written = 0

    with open(fasta_path, "w", encoding="utf-8") as out_f:
        for fname in pdb_files:
            clean_id = os.path.splitext(fname)[0]
            seq = extract_seq_from_pdb(os.path.join(PDB_DIR, fname))
            if seq:
                out_f.write(f">{clean_id}\n{seq}\n")
                written += 1

    print(f"Extracted {written}/{len(pdb_files)} sequences to {fasta_path}")

    # 2. Run MMseqs2 easy-cluster (30% identity, 80% bidirectional coverage)
    res_prefix = os.path.join(WORK_DIR, "mmseqs_all_res")
    tmp_dir = os.path.join(WORK_DIR, "tmp")
    cmd = [
        "mmseqs", "easy-cluster",
        fasta_path,
        res_prefix,
        tmp_dir,
        "--min-seq-id", "0.3",
        "-c", "0.8",
        "--cov-mode", "0",
    ]
    subprocess.run(cmd, check=True)

    # 3. Generate cluster summary table
    tsv_path = f"{res_prefix}_cluster.tsv"
    res_df = pd.read_csv(tsv_path, sep="\t", names=["Representative", "Member"])

    summary = (
        res_df.groupby("Representative")["Member"]
        .agg(Count="count", Members=lambda x: ",".join(x))
        .reset_index()
        .sort_values(by="Count", ascending=False)
    )
    summary.insert(0, "Cluster_ID", range(1, len(summary) + 1))

    summary_csv = os.path.join(WORK_DIR, "mmseqs_initial_clusters_summary.csv")
    summary.to_csv(summary_csv, index=False)

    singletons = int((summary["Count"] == 1).sum())
    multi_member = int((summary["Count"] > 1).sum())
    print(f"\nDone! {len(res_df)} models clustered into {len(summary)} sequence groups.")
    print(f"Singletons: {singletons}, Multi-member clusters: {multi_member}")
    print(f"Summary table saved to: {summary_csv}")


if __name__ == "__main__":
    main()