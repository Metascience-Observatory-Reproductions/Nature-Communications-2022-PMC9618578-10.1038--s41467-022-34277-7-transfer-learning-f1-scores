"""Consistency checks on the published values that need no random-number generator.

Reads source_data_2_3_4.csv (Source Data 2, 3, 4) and source_data_1_6.csv (Source Data 1 and 6)
from the paper's Source data file. Needs only numpy.  Run:  python checks.py
"""
import csv
from collections import OrderedDict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "source_data_2_3_4.csv", encoding="utf-8")))
rows16 = list(csv.DictReader(open(HERE / "source_data_1_6.csv", encoding="utf-8")))
DS = ["Data 1", "Data2", "Data3", "Data4", "Data 5", "Data 6"]      # the paper's own labels

rep, summ = OrderedDict(), OrderedDict()
for r in rows:
    k = (r["sheet"], r["dataset"], r["condition"])
    (rep if r["replicate"].isdigit() else summ).setdefault(k, {})[r["replicate"]] = float(r["value"])
col = {k: np.array([v[str(i)] for i in range(1, 51)]) for k, v in rep.items()}
mean = {k: v.mean() for k, v in col.items()}


def means(sheet, cond):
    return np.array([mean[(sheet, d, cond)] for d in DS])


print("1. Layout: columns per sheet and replicates per column")
for s in ("Source Data 2", "Source Data 3", "Source Data 4"):
    ks = [k for k in col if k[0] == s]
    print(f"   {s}: {len(ks)} columns, {sorted({len(col[k]) for k in ks})} replicates each; "
          f"values in [{min(col[k].min() for k in ks):.3f}, {max(col[k].max() for k in ks):.3f}]")
n_dec = [len(r["value"].split(".")[1]) for r in rows if r["replicate"].isdigit()]
print(f"   digits after the decimal point: min {min(n_dec)}, max {max(n_dec)}; "
      f"{sum(d <= 3 for d in n_dec)} of {len(n_dec)} cells have 3 decimals or fewer")

print("\n2. The 'Mean' and 'SD' rows under each column are typed-in numbers; recompute them")
ok_m = sum(np.isclose(col[k].mean(), summ[k]["Mean"], rtol=0, atol=1e-12) for k in col)
ok_s0 = sum(np.isclose(col[k].std(ddof=0), summ[k]["SD"], rtol=0, atol=1e-12) for k in col)
ok_s1 = sum(np.isclose(col[k].std(ddof=1), summ[k]["SD"], rtol=0, atol=1e-12) for k in col)
print(f"   Mean row = mean of the 50 replicates: {ok_m} of {len(col)} columns")
print(f"   SD row = population SD (ddof=0): {ok_s0} of {len(col)}; sample SD (ddof=1): {ok_s1} of {len(col)}")

print("\n3. Columns repeated across sheets ('With transfer learning' of Source Data 2)")
same3 = sum(np.array_equal(col[("Source Data 3", d, "Use combined GDSC and CCLE")],
                           col[("Source Data 2", d, "With transfer learning")]) for d in DS)
same4 = sum(np.array_equal(col[("Source Data 4", d, "Use DAE + cell type regularization")],
                           col[("Source Data 2", d, "With transfer learning")]) for d in DS)
print(f"   Source Data 3 'Use combined GDSC and CCLE' identical to Source Data 2 'With transfer learning': "
      f"{same3} of 6 datasets")
print(f"   Source Data 4 'Use DAE + cell type regularization' identical to the same column: {same4} of 6 datasets")
nuniq = len({tuple(v) for v in col.values()})
print(f"   distinct columns among the {len(col)}: {nuniq}")

print("\n4. The percentages in the Results text, recomputed from the 50-run column means")
W, WO = means("Source Data 2", "With transfer learning"), means("Source Data 2", "Without transfer learning")
G, C = means("Source Data 3", "Use GDSC only"), means("Source Data 3", "Use CCLE only")
B = means("Source Data 3", "Use combined GDSC and CCLE")
A, D = means("Source Data 4", "Use AE"), means("Source Data 4", "Use DAE")
Rg = means("Source Data 4", "Use DAE + cell type regularization")
def ratio_of_means(label):
    num, den = {"with vs without transfer learning": (W, WO), "GDSC+CCLE vs GDSC only": (B, G),
                "GDSC+CCLE vs CCLE only": (B, C), "DAE+regularization vs AE": (Rg, A),
                "DAE+regularization vs DAE": (Rg, D)}[label]
    return num.mean() / den.mean() - 1


for label, text, ratio in [("with vs without transfer learning", "19%", W / WO),
                           ("GDSC+CCLE vs GDSC only", "130%", B / G),
                           ("GDSC+CCLE vs CCLE only", "69%", B / C),
                           ("DAE+regularization vs AE", "36%", Rg / A),
                           ("DAE+regularization vs DAE", "9%", Rg / D)]:
    print(f"   {label:<36} text {text:>5}; mean of six per-dataset ratios - 1 = {np.mean(ratio) - 1:+.1%}; "
          f"ratio of the six-dataset means - 1 = {ratio_of_means(label):+.1%}")

print("\n5. Same datasets in other source-data sheets: optimized F1 (Source Data 1), "
      "20 stratified samplings (Source Data 6), 50 runs 'With transfer learning' (Source Data 2)")
sd1 = {r["dataset"].replace(" ", ""): float(r["value"]) for r in rows16 if r["sheet"] == "Source Data 1"}
sd6 = {}
for r in rows16:
    if r["sheet"] == "Source Data 6" and r["replicate"].isdigit():
        sd6.setdefault(r["dataset"].replace(" ", ""), []).append(float(r["value"]))
print(f"   {'dataset':<8}{'SD1 F1':>8}{'SD6 mean':>10}{'SD6 min':>9}{'SD6 max':>9} | "
      f"{'SD2 mean':>9}{'SD2 sd':>8}{'SD2 min':>9}{'SD2 max':>9}{'#SD2>=SD1':>11}")
for d in DS:
    key = d.replace(" ", "")
    w = col[("Source Data 2", d, "With transfer learning")]
    s6 = np.array(sd6[key])
    print(f"   {d:<8}{sd1[key]:>8.3f}{s6.mean():>10.3f}{s6.min():>9.3f}{s6.max():>9.3f} | "
          f"{w.mean():>9.3f}{w.std(ddof=1):>8.3f}{w.min():>9.3f}{w.max():>9.3f}{int((w >= sd1[key]).sum()):>8d}/50")
print("   (Fig. 2a / Source Data 1 use 'optimized hyperparameters'; the 50-run columns use 'same parameter "
      "settings'. The paper does not say whether these are the same settings.)")

print("\n6. Source Data 6 summary rows")
lab = {}
for r in rows16:
    if r["sheet"] == "Source Data 6" and not r["replicate"].isdigit():
        lab.setdefault(r["replicate"], {})[r["dataset"].replace(" ", "")] = float(r["value"])
nrev = sum(lab["Max"][d] < lab["Min"][d] for d in lab["Max"])
print(f"   row labelled 'Max' is smaller than the row labelled 'Min' in {nrev} of 6 datasets")
dec6 = [r["value"] for r in rows16 if r["sheet"] == "Source Data 6" and r["replicate"].isdigit()]
print(f"   Source Data 6 replicate cells with 3 decimals or fewer: "
      f"{sum(len(v.split('.')[1]) <= 3 for v in dec6)} of {len(dec6)}")
