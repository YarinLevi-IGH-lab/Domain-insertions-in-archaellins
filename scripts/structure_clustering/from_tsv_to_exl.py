"""
Convert raw MMseqs2/Foldseek clustering TSV output into a formatted Excel workbook
with ranked clusters, member counts, and comma-separated member IDs.
"""

import os
import pandas as pd

# --- Configuration ---
TSV_FILE = "path/to/mmseqs_rep_res_cluster.tsv"
OUTPUT_EXCEL = "path/to/clusters_summary.xlsx"


def main():
    if not os.path.exists(TSV_FILE):
        raise FileNotFoundError(f"Input TSV file not found: {TSV_FILE}")

    # Read TSV (Column 0: Representative, Column 1: Cluster Member)
    df = pd.read_csv(TSV_FILE, sep="\t", header=None, names=["Representative", "Member"])

    # Clean file extensions and whitespace
    df["Representative"] = df["Representative"].astype(str).str.replace(r"\.pdb$", "", regex=True).str.strip()
    df["Member"] = df["Member"].astype(str).str.replace(r"\.pdb$", "", regex=True).str.strip()

    # Group by representative while preserving order and removing duplicates
    grouped = (
        df.groupby("Representative", sort=False)["Member"]
        .apply(lambda members: list(dict.fromkeys(members)))
        .reset_index()
    )

    grouped["Count"] = grouped["Member"].apply(len)
    grouped["Members"] = grouped["Member"].apply(lambda m: ", ".join(m))

    # Sort clusters by size (descending) and assign sequential Cluster_ID
    grouped = grouped.sort_values(by=["Count", "Representative"], ascending=[False, True]).reset_index(drop=True)
    grouped.insert(0, "Cluster_ID", range(1, len(grouped) + 1))

    final_df = grouped[["Cluster_ID", "Representative", "Count", "Members"]]

    with pd.ExcelWriter(OUTPUT_EXCEL, engine="openpyxl") as writer:
        final_df.to_excel(writer, index=False, sheet_name="Clusters")

        worksheet = writer.sheets["Clusters"]
        worksheet.column_dimensions["A"].width = 12
        worksheet.column_dimensions["B"].width = 22
        worksheet.column_dimensions["C"].width = 10
        worksheet.column_dimensions["D"].width = 80

    print(f"Excel file successfully created: {OUTPUT_EXCEL}")
    print(f"Total clusters: {len(final_df)} | Total structures: {final_df['Count'].sum()}")


if __name__ == "__main__":
    main()