"""
List the models in the UCSF ChimeraX sessions in which inserted regions with two (or three) structurally similar
domains were collected by visual inspection, and copy the matching PDB files. The resulting table is the source of
input/duplication_models.csv (columns Session_File, Model_Name), which step 31 reads (step 33 uses it for its sensitivity variant without duplicated models).

Run inside ChimeraX:  runscript path/to/extract_duplicated_models.py
Original author: Yarin Levi (cleaned for publication: paths made configurable, comments translated; logic unchanged).
"""

import csv
import os
import shutil

from chimerax.core.commands import run  # available only inside ChimeraX

# --- Configuration ---
SESSIONS_DIR = "path/to/duplication_sessions"      # .cxs sessions, one per group of duplicated models
PDB_SOURCE_DIR = "path/to/cut_domains_passed_30"   # models that passed the secondary-structure filter
OUTPUT_PDB_DIR = "path/to/filtered_pdbs_from_sessions"
CSV_OUTPUT_PATH = "path/to/extracted_models.csv"

os.makedirs(OUTPUT_PDB_DIR, exist_ok=True)

extracted_data = []
unique_model_names = set()

# 1. Open every session and record the names of its models
for filename in os.listdir(SESSIONS_DIR):
    if filename.endswith(".cxs"):
        run(session, "close all")  # noqa: F821  (``session`` is provided by ChimeraX)
        run(session, f'open "{os.path.join(SESSIONS_DIR, filename)}"')  # noqa: F821
        for model in session.models.list():  # noqa: F821
            clean_name = model.name.replace(".pdb", "").strip()
            extracted_data.append([filename, model.id_string, clean_name])
            unique_model_names.add(clean_name)

run(session, "close all")  # noqa: F821

# 2. Write the table
with open(CSV_OUTPUT_PATH, mode="w", newline="", encoding="utf-8-sig") as f:
    writer = csv.writer(f)
    writer.writerow(["Session_File", "Model_ID", "Model_Name"])
    writer.writerows(extracted_data)
print(f"Table created at: {CSV_OUTPUT_PATH}")

# 3. Copy the matching PDB files
copied_count = 0
for pdb_file in os.listdir(PDB_SOURCE_DIR):
    if pdb_file.endswith(".pdb") and os.path.splitext(pdb_file)[0] in unique_model_names:
        shutil.copy2(os.path.join(PDB_SOURCE_DIR, pdb_file), os.path.join(OUTPUT_PDB_DIR, pdb_file))
        copied_count += 1
print(f"Copied {copied_count} matching PDB files to: {OUTPUT_PDB_DIR}")
