"""Transcribe Source Data 2, 3 and 4 of the paper's Source data file (MOESM7) into one CSV.

Reads sources/41467_2022_34277_MOESM7_ESM.xlsx (the paper's Source data file, see README) and
writes the long-format CSV. Run once; the CSV is committed so replay.py needs only NumPy.
Requires openpyxl (not needed to replay).
"""
import csv
import sys
import openpyxl
from openpyxl.utils import get_column_letter

SRC = "sources/41467_2022_34277_MOESM7_ESM.xlsx"
OUT = sys.argv[1] if len(sys.argv) > 1 else "source_data_2_3_4.csv"
SHEETS = ["Source Data 2", "Source Data 3", "Source Data 4"]

wb = openpyxl.load_workbook(SRC, data_only=True)
rows_out = []
for name in SHEETS:
    ws = wb[name]
    dataset = None
    for c in range(2, ws.max_column + 1):
        if ws.cell(1, c).value is not None:
            dataset = str(ws.cell(1, c).value)
        cond = ws.cell(2, c).value
        if cond is None:
            continue
        letter = get_column_letter(c)
        for r in range(3, ws.max_row + 1):
            rep = ws.cell(r, 1).value
            v = ws.cell(r, c).value
            if rep is None or v is None:
                continue
            rows_out.append([name, dataset, cond, rep, f"{letter}{r}", repr(float(v))])
with open(OUT, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["sheet", "dataset", "condition", "replicate", "cell", "value"])
    w.writerows(rows_out)
print(len(rows_out), "rows written to", OUT)

# Source Data 1 (optimized F1-score per dataset) and Source Data 6 (F1 of 20 stratified samplings),
# used by checks.py to compare with the 50-run columns above.
OUT2 = "source_data_1_6.csv"
other = []
ws = wb["Source Data 1"]
for r in range(2, 8):
    other.append(["Source Data 1", ws.cell(r, 1).value, "F1-score", repr(float(ws.cell(r, 2).value))])
ws = wb["Source Data 6"]
for c in range(2, 8):
    for r in range(2, ws.max_row + 1):
        lab = ws.cell(r, 1).value
        if lab is not None and ws.cell(r, c).value is not None:
            other.append(["Source Data 6", ws.cell(1, c).value, str(lab), repr(float(ws.cell(r, c).value))])
with open(OUT2, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["sheet", "dataset", "replicate", "value"])
    w.writerows(other)
print(len(other), "rows written to", OUT2)
