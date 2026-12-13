"""
Perform structural clustering on MMseqs2 cluster representatives using Foldseek
(sensitivity 9, 35% bidirectional coverage, TM-score >= 0.5) and merge results
back to the full dataset.
"""

import os
import shutil
import subprocess
import pandas as pd

# --- Configuration ---
PDB_DIR = "path/to/cut_domains_passed_30"
MMSEQS_SUMMARY_PATH = "path/to/mmseqs_initial_clusters_summary.csv"
WORK_DIR = "path/to/foldseek_from_mmseqs_reps"


def main():
    reps_pdb_dir = os.path.join(WORK_DIR, "mmseqs_reps_pdbs")
    os.makedirs(reps_pdb_dir, exist_ok=True)

    # 1. Copy PDB files of MMseqs2 representatives
    mmseqs_df = pd.read_csv(MMSEQS_SUMMARY_PATH)
    reps = mmseqs_df["Representative"].astype(str).str.strip().tolist()

    copied = 0
    for rep_id in reps:
        clean_id = rep_id[:-4] if rep_id.endswith(".pdb") else rep_id
        src = os.path.join(PDB_DIR, f"{clean_id}.pdb")
        dst = os.path.join(reps_pdb_dir, f"{clean_id}.pdb")
        if os.path.exists(src):
            shutil.copy2(src, dst)
            copied += 1
        else:
            print(f"Warning: PDB file not found for {clean_id}")

    print(f"Copied {copied}/{len(reps)} MMseqs2 representative PDBs to {reps_pdb_dir}")

    # 2. Run Foldseek easy-cluster on sequence representatives
    res_prefix = os.path.join(WORK_DIR, "foldseek_mmseqs_reps_res")
    tmp_dir = os.path.join(WORK_DIR, "tmp")

    cmd = [
        "foldseek", "easy-cluster",
        reps_pdb_dir,
        res_prefix,
        tmp_dir,
        "-s", "9",
        "-c", "0.35",
        "--cov-mode", "0",
        "--tmscore-threshold", "0.5",
    ]
    subprocess.run(cmd, check=True)

    # 3. Summarize Foldseek clusters at the representative level
    tsv_path = f"{res_prefix}_cluster.tsv"
    fs_df = pd.read_csv(tsv_path, sep="\t", names=["Foldseek_Rep", "MMseqs_Rep"])

    fs_df["Foldseek_Rep"] = fs_df["Foldseek_Rep"].str.replace(r"\.pdb$", "", regex=True)
    fs_df["MMseqs_Rep"] = fs_df["MMseqs_Rep"].str.replace(r"\.pdb$", "", regex=True)

    fs_summary = (
        fs_df.groupby("Foldseek_Rep")["MMseqs_Rep"]
        .agg(MMseqs_Reps_Count="count", MMseqs_Reps=lambda x: ",".join(x))
        .reset_index()
        .sort_values(by="MMseqs_Reps_Count", ascending=False)
    )
    fs_summary.insert(0, "Structural_Cluster_ID", range(1, len(fs_summary) + 1))

    fs_summary_csv = os.path.join(WORK_DIR, "foldseek_on_mmseqs_reps_summary.csv")
    fs_summary.to_csv(fs_summary_csv, index=False)

    # 4. Merge structural clusters back to all original models
    mmseqs_df["Representative_clean"] = (
        mmseqs_df["Representative"].astype(str).str.replace(r"\.pdb$", "", regex=True)
    )
    merged = pd.merge(
        fs_df, mmseqs_df, left_on="MMseqs_Rep", right_on="Representative_clean", how="left"
    )

    full_summary = (
        merged.groupby("Foldseek_Rep")
        .agg(
            Total_Models_Count=("Count", "sum"),
            MMseqs_Groups_Count=("MMseqs_Rep", "count"),
            All_Members=("Members", lambda x: ",".join(x.dropna())),
        )
        .reset_index()
        .sort_values(by="Total_Models_Count", ascending=False)
    )
    full_summary.insert(0, "Structural_Cluster_ID", range(1, len(full_summary) + 1))

    full_summary_csv = os.path.join(WORK_DIR, "final_merged_clusters_summary.csv")
    full_summary.to_csv(full_summary_csv, index=False)

    singletons = int((fs_summary["MMseqs_Reps_Count"] == 1).sum())
    multi_member = int((fs_summary["MMseqs_Reps_Count"] > 1).sum())
    print(f"\nDone! {len(fs_df)} MMseqs2 representatives clustered into {len(fs_summary)} structural clusters.")
    print(f"Singletons: {singletons}, Multi-member: {multi_member}")
    print(f"Representatives summary saved to: {fs_summary_csv}")
    print(f"Full merged summary saved to: {full_summary_csv}")


if __name__ == "__main__":
    main()