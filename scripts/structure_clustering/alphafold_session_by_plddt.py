"""
Write a UCSF ChimeraX command file that opens the AlphaFold models of the inserted regions listed in a cluster table,
superimposes them (matchmaker onto the first model), colours them by per-residue confidence (pLDDT, ChimeraX
"alphafold" palette) and saves a session. Used to prepare the model panels of Fig. 2a and Supplementary Figs. 4-5.

Run with any Python that has pandas, then open the .cxc file in ChimeraX:  open path/to/build_session.cxc
Original author: Yarin Levi (cleaned for publication: paths made configurable, comments translated; logic unchanged).
"""

import glob
import os

import pandas as pd

# --- Configuration ---
EXCEL_PATH = "path/to/first_seq.xlsx"            # column A: label shown in ChimeraX, column B: UniParc ID
PDB_FOLDER = "path/to/cut_domains_filtered"       # AlphaFold models of the inserted regions (input/cut_domains_filtered.zip)
CXC_SCRIPT_PATH = "path/to/build_session.cxc"     # ChimeraX command file written by this script
OUTPUT_SESSION_PATH = "path/to/aligned_alphafold_session.cxs"


def main():
    df = pd.read_excel(EXCEL_PATH)
    all_pdbs = glob.glob(os.path.join(PDB_FOLDER, "*.pdb")) + glob.glob(os.path.join(PDB_FOLDER, "*.PDB"))

    commands, loaded_models, missing_ids = [], [], []
    for _, row in df.iterrows():
        label = str(row.iloc[0]).strip()
        uniparc_id = str(row.iloc[1]).strip()
        if pd.isna(row.iloc[1]) or uniparc_id in ("", "nan", "None"):
            continue

        # Exact file name first, else the first file whose name starts with the UniParc ID
        exact = os.path.join(PDB_FOLDER, f"{uniparc_id}.pdb")
        if os.path.exists(exact):
            matched = exact
        else:
            candidates = [f for f in all_pdbs if os.path.basename(f).startswith(uniparc_id)]
            matched = candidates[0] if candidates else None

        if matched:
            commands.append(f'open "{matched.replace(chr(92), "/")}"')
            model_num = len(loaded_models) + 1
            commands.append(f'rename #{model_num} "{label}_{uniparc_id}"')
            loaded_models.append((model_num, label, uniparc_id))
        else:
            missing_ids.append((label, uniparc_id))

    if len(loaded_models) > 1:
        commands.append(f"matchmaker #2-{len(loaded_models)} to #1")
    if loaded_models:
        commands.append("color bfactor palette alphafold")
        commands.append("view")
        commands.append(f'save "{OUTPUT_SESSION_PATH.replace(chr(92), "/")}"')

    with open(CXC_SCRIPT_PATH, "w", encoding="utf-8") as f:
        f.write("\n".join(commands))

    print(f"ChimeraX command file written to: {CXC_SCRIPT_PATH}")
    print(f"{len(loaded_models)} models found from the table.")
    if missing_ids:
        print(f"Note: {len(missing_ids)} IDs from the table were not found in the PDB folder (e.g. {missing_ids[:5]})")


if __name__ == "__main__":
    main()
