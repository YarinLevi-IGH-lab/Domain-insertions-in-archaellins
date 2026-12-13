"""
Calculate secondary structure content (alpha-helix and beta-strand) for PDB models
using DSSP via MDTraj, and filter structures passing the >= 30% threshold.
"""

import os
import shutil
import mdtraj as md
import pandas as pd

# --- Configuration ---
INPUT_DIR = "path/to/cut_domains_filtered"
PASSED_DIR = "path/to/cut_domains_passed_30"
OUTPUT_CSV = "path/to/ss_summary.csv"
SS_THRESHOLD = 30.0


def main():
    os.makedirs(PASSED_DIR, exist_ok=True)

    results = []
    pdb_files = sorted(f for f in os.listdir(INPUT_DIR) if f.lower().endswith(".pdb"))
    print(f"Found {len(pdb_files)} PDB files. Starting DSSP analysis...")

    for filename in pdb_files:
        filepath = os.path.join(INPUT_DIR, filename)
        try:
            traj = md.load(filepath)
            # Compute simplified DSSP: 'H' (Helix), 'E' (Beta Strand), 'C' (Coil)
            dssp = md.compute_dssp(traj, simplified=True)[0]

            total_res = len(dssp)
            if total_res == 0:
                continue

            ss_res = sum(1 for res in dssp if res in {"H", "E"})
            ss_percent = (ss_res / total_res) * 100.0
            passed = ss_percent >= SS_THRESHOLD

            results.append({
                "filename": filename,
                "total_residues": total_res,
                "ss_residues": ss_res,
                "ss_percent": round(ss_percent, 2),
                "passed_30": passed,
            })

            if passed:
                shutil.copy2(filepath, os.path.join(PASSED_DIR, filename))

        except Exception as e:
            print(f"Error processing {filename}: {e}")

    df = pd.DataFrame(results)
    df.to_csv(OUTPUT_CSV, index=False)

    passed_count = int(df["passed_30"].sum()) if not df.empty else 0
    print(f"\nCompleted! {passed_count}/{len(df)} models passed the {SS_THRESHOLD}% secondary structure threshold.")
    print(f"Summary table saved to: {OUTPUT_CSV}")
    print(f"Filtered PDB files copied to: {PASSED_DIR}")


if __name__ == "__main__":
    main()