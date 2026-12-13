"""
Extract domain sequences from PDB files, compute theoretical isoelectric point (pI)
and acidic residue percentage (Asp + Glu), and map structural cluster assignments
into the supplementary table.
"""

import glob
import os
import re
import pandas as pd
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# --- Configuration ---
EXCEL_PATH = "path/to/SupplementaryTable2.xlsx"
CLUSTERS_CSV_PATH = "path/to/first_seq.csv"
PDB_FOLDER = "path/to/cut_domains_filtered"

SAVED_SEQUENCES_CSV = "path/to/sequences_from_pdb.csv"
OUTPUT_EXCEL_PATH = "path/to/SupplementaryTable2_updated.xlsx"


def main():
    # 1. Extract sequences and compute physicochemical properties from PDB files
    parser = PDBParser(QUIET=True)
    pdb_files = sorted(
        set(glob.glob(os.path.join(PDB_FOLDER, "*.pdb")) + glob.glob(os.path.join(PDB_FOLDER, "*.PDB")))
    )

    upi_to_pi = {}
    upi_to_acidic = {}
    extracted_records = []

    for pdb_path in pdb_files:
        file_name = os.path.basename(pdb_path)
        upi_id = os.path.splitext(file_name)[0].strip().upper()

        try:
            structure = parser.get_structure(upi_id, pdb_path)
            seq_parts = []

            # Iterate over standard residues in the first model
            model = next(structure.get_models())
            for chain in model:
                for residue in chain:
                    if residue.id[0] == " ":  # Exclude water (HOH) and heteroatoms (HETATM)
                        aa = seq1(residue.get_resname(), custom_map={"MSE": "M"})
                        if aa and aa != "X":
                            seq_parts.append(aa)

            clean_seq = "".join(seq_parts).upper()
            if not clean_seq:
                continue

            extracted_records.append({
                "Filename": file_name,
                "UPI_ID": upi_id,
                "Sequence": clean_seq,
            })

            # Compute Isoelectric Point (pI) and acidic residue percentage (D + E)
            analyzed_seq = ProteinAnalysis(clean_seq)
            pi_val = analyzed_seq.isoelectric_point()
            acidic_count = clean_seq.count("D") + clean_seq.count("E")
            acidic_percent = (acidic_count / len(clean_seq)) * 100.0

            upi_to_pi[upi_id] = pi_val
            upi_to_acidic[upi_id] = acidic_percent

        except Exception as e:
            print(f"Error reading {file_name}: {e}")

    df_seq_out = pd.DataFrame(extracted_records)
    df_seq_out.to_csv(SAVED_SEQUENCES_CSV, index=False)
    print(f"Extracted {len(df_seq_out)} sequences from PDB files to: {SAVED_SEQUENCES_CSV}")

    # 2. Load supplementary Excel table and map structural clusters (Column O / index 14)
    df_excel = pd.read_excel(EXCEL_PATH)
    excel_upi_col = df_excel.columns[0]
    normalized_upis = df_excel[excel_upi_col].astype(str).str.strip().str.upper()

    df_clusters = pd.read_csv(CLUSTERS_CSV_PATH)
    uniparc_to_cluster = {}

    for _, row in df_clusters.iterrows():
        cluster_id = row["Cluster_ID"]
        members_raw = str(row["Members"])
        members = re.split(r"[,\s;]+", members_raw.strip())
        for member in members:
            if member and member.lower() != "nan":
                clean_member = os.path.splitext(member)[0].strip().upper()
                uniparc_to_cluster[clean_member] = cluster_id

    mapped_clusters = normalized_upis.map(uniparc_to_cluster)
    df_excel.iloc[:, 14] = mapped_clusters.fillna("SS<30%")

    # 3. Append pI and acidic residue columns and export updated Excel
    df_excel["Isoelectric_Point"] = normalized_upis.map(upi_to_pi)
    df_excel["Acidic_AA_Percent"] = normalized_upis.map(upi_to_acidic)
    df_excel.to_excel(OUTPUT_EXCEL_PATH, index=False)

    matched_clusters = int((df_excel.iloc[:, 14] != "SS<30%").sum())
    matched_pi = int(df_excel["Isoelectric_Point"].notna().sum())

    print(f"\nUpdate completed! Saved Excel file to: {OUTPUT_EXCEL_PATH}")
    print(f"- Mapped clusters for {matched_clusters}/{len(df_excel)} rows (remaining labeled 'SS<30%').")
    print(f"- Computed pI and acidic percentage for {matched_pi}/{len(df_excel)} rows.")


if __name__ == "__main__":
    main()