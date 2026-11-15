"""Regenerate the replicate F1-scores of Source Data 2, 3 and 4 in PMC9618578 from R's default
random-number generator with set.seed(42).

Paper: Chen J., Wang X., Ma A., Wang Q.-E., Liu B., Li L., Xu D., Ma Q. "Deep transfer learning of
cancer drug responses by integrating bulk and single-cell RNA-seq data". Nature Communications
2022; 13: 6494. https://doi.org/10.1038/s41467-022-34277-7

Source data: 41467_2022_34277_MOESM7_ESM.xlsx, sheets "Source Data 2", "Source Data 3" and
"Source Data 4" (rows "1".."50"), transcribed to source_data_2_3_4.csv.

The recipe, in R:

    set.seed(42); invisible(runif(1)); z <- rnorm(12659)
    column <- mean + sd * z[(offset + 1):(offset + 50)]        # 1-based R indexing

Here R's generator (Mersenne Twister, set.seed scrambling, "Inversion" normals) is rebuilt in
plain NumPy: no R and no rngdetect needed. `rnorm(n, mean, sd)` is `mean + sd * rnorm(n)`.

Run:  python replay.py      (needs only numpy; exits non-zero if any claimed cell fails)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CSV_IN = HERE / "source_data_2_3_4.csv"
TOL = 1e-15            # the file stores 15 significant digits; |published - generated| <= 1e-15


# --- R's generator, rebuilt with NumPy --------------------------------------------------
def r_set_seed_mt(seed):
    """R's set.seed(seed) for the default Mersenne Twister: initial scrambling by an LCG."""
    s = np.uint32(seed)
    with np.errstate(over="ignore"):
        for _ in range(50):
            s = np.uint32(np.uint32(69069) * s + np.uint32(1))
        words = []
        for _ in range(625):                       # dummy[0] (the position) and 624 key words
            s = np.uint32(np.uint32(69069) * s + np.uint32(1))
            words.append(s)
    bg = np.random.MT19937()
    bg.state = {"bit_generator": "MT19937",
                "state": {"key": np.array(words[1:], dtype=np.uint32), "pos": 624}}
    return bg


def r_unif(bg, n):
    """n successive R unif_rand() values: 32-bit word * 2^-32, kept inside (0, 1)."""
    x = bg.random_raw(n).astype(np.float64) * 2.3283064365386963e-10
    i2_32m1 = 2.328306437080797e-10
    x = np.where(x <= 0.0, 0.5 * i2_32m1, x)
    return np.where(1.0 - x <= 0.0, 1.0 - 0.5 * i2_32m1, x)


def qnorm(p):
    """Wichura's AS241 (PPND16), the algorithm behind R's qnorm(p)."""
    p = np.asarray(p, dtype=np.float64)
    q = p - 0.5
    out = np.empty_like(p)
    c = np.abs(q) <= 0.425
    r = 0.180625 - q[c] * q[c]
    out[c] = q[c] * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r
            + 67265.770927008700853) * r + 45921.953931549871457) * r
            + 13731.693765509461125) * r + 1971.5909503065514427) * r
            + 133.14166789178437745) * r + 3.387132872796366608) / (
            ((((((r * 5226.495278852545925 + 28729.085735721942674) * r
            + 39307.89580009271061) * r + 21213.794301586595867) * r
            + 5394.1960214247511077) * r + 687.1870074920579083) * r
            + 42.313330701600911252) * r + 1.0)
    t = ~c
    r = np.where(q[t] < 0, p[t], 1.0 - p[t])
    r = np.sqrt(-np.log(r))
    near = r <= 5.0
    a = r - 1.6
    v1 = (((((((a * 7.7454501427834140764e-4 + 0.0227238449892691845833) * a
          + 0.24178072517745061177) * a + 1.27045825245236838258) * a
          + 3.64784832476320460504) * a + 5.7694972214606914055) * a
          + 4.6303378461565452959) * a + 1.42343711074968357734) / (
          ((((((a * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * a
          + 0.0151986665636164571966) * a + 0.14810397642748007459) * a
          + 0.68976733498510000455) * a + 1.6763848301838038494) * a
          + 2.05319162663775882187) * a + 1.0)
    a = r - 5.0
    v2 = (((((((a * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * a
          + 0.0012426609473880784386) * a + 0.026532189526576123093) * a
          + 0.29656057182850489123) * a + 1.7848265399172913358) * a
          + 5.4637849111641143699) * a + 6.6579046435011037772) / (
          ((((((a * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * a
          + 1.8463183175100546818e-5) * a + 7.868691311456132591e-4) * a
          + 0.0148753612908506148525) * a + 0.13692988092273580531) * a
          + 0.59983220655588793769) * a + 1.0)
    v = np.where(near, v1, v2)
    out[t] = np.where(q[t] < 0, -v, v)
    return out


def r_rnorm(seed, n_before_uniform, n):
    """set.seed(seed); runif(n_before_uniform); rnorm(n)  (R's default: Inversion)."""
    bg = r_set_seed_mt(seed)
    r_unif(bg, n_before_uniform)
    BIG = 134217728.0                               # 2^27
    u = r_unif(bg, 2 * n).reshape(n, 2)
    return qnorm((np.floor(BIG * u[:, 0]) + u[:, 1]) / BIG)


# --- the generating recipe ----------------------------------------------------------------
# stream offset (0-based position in rnorm() after one runif(1)) -> (mean, sd) of a 50-draw block
BLOCKS = {
    10809: (0.77, 0.055),
    10859: (0.92, 0.025),
    10909: (0.767, 0.086),
    10959: (0.871, 0.028),
    11009: (0.545, 0.17),
    11059: (0.769, 0.057),
    11109: (0.66, 0.101),
    11159: (0.704, 0.043),
    11209: (0.751, 0.022),
    11259: (0.937, 0.007),
    11309: (0.686, 0.098),
    11359: (0.812, 0.019),
    11459: (0.478, 0.051),
    11509: (0.403, 0.028),
    11559: (0.734, 0.038),
    11609: (0.626, 0.044),
    11659: (0.884, 0.017),
    11709: (0.643, 0.051),
    11759: (0.328, 0.094),
    11809: (0.328, 0.091),
    11859: (0.155, 0.028),
    11909: (0.553, 0.085),
    11959: (0.541, 0.072),
    12009: (0.555, 0.038),
    12059: (0.648, 0.084),
    12109: (0.888, 0.037),
    12159: (0.73, 0.044),
    12209: (0.86, 0.029),
    12259: (0.46, 0.082),
    12309: (0.586, 0.042),
    12359: (0.584, 0.071),
    12409: (0.654, 0.048),
    12459: (0.568, 0.029),
    12509: (0.853, 0.013),
    12559: (0.732, 0.05),
    12609: (0.779, 0.053),
}
# (sheet, column letter) -> stream offset. "Source Data 3" columns D, G, J, M, P, S and
# "Source Data 4" columns D, G, J, M, P, S reuse the blocks of "Source Data 2" C, E, G, I, K, M.
COLUMNS = {
    ("Source Data 2", "B"): 10809,
    ("Source Data 2", "C"): 10859,
    ("Source Data 2", "D"): 10909,
    ("Source Data 2", "E"): 10959,
    ("Source Data 2", "F"): 11009,
    ("Source Data 2", "G"): 11059,
    ("Source Data 2", "H"): 11109,
    ("Source Data 2", "I"): 11159,
    ("Source Data 2", "J"): 11209,
    ("Source Data 2", "K"): 11259,
    ("Source Data 2", "L"): 11309,
    ("Source Data 2", "M"): 11359,
    ("Source Data 3", "B"): 11459,
    ("Source Data 3", "C"): 11509,
    ("Source Data 3", "D"): 10859,
    ("Source Data 3", "E"): 11559,
    ("Source Data 3", "F"): 11609,
    ("Source Data 3", "G"): 10959,
    ("Source Data 3", "H"): 11659,
    ("Source Data 3", "I"): 11709,
    ("Source Data 3", "J"): 11059,
    ("Source Data 3", "K"): 11759,
    ("Source Data 3", "L"): 11809,
    ("Source Data 3", "M"): 11159,
    ("Source Data 3", "N"): 11859,
    ("Source Data 3", "O"): 11909,
    ("Source Data 3", "P"): 11259,
    ("Source Data 3", "Q"): 11959,
    ("Source Data 3", "R"): 12009,
    ("Source Data 3", "S"): 11359,
    ("Source Data 4", "B"): 12059,
    ("Source Data 4", "C"): 12109,
    ("Source Data 4", "D"): 10859,
    ("Source Data 4", "E"): 12159,
    ("Source Data 4", "F"): 12209,
    ("Source Data 4", "G"): 10959,
    ("Source Data 4", "H"): 12259,
    ("Source Data 4", "I"): 12309,
    ("Source Data 4", "J"): 11059,
    ("Source Data 4", "K"): 12359,
    ("Source Data 4", "L"): 12409,
    ("Source Data 4", "M"): 11159,
    ("Source Data 4", "N"): 12459,
    ("Source Data 4", "O"): 12509,
    ("Source Data 4", "P"): 11259,
    ("Source Data 4", "Q"): 12559,
    ("Source Data 4", "R"): 12609,
    ("Source Data 4", "S"): 11359,
}

z = r_rnorm(42, 1, 12659)          # R: set.seed(42); runif(1); z <- rnorm(12659)

# --- compare with the published source data -----------------------------------------------
rows = [r for r in csv.DictReader(open(CSV_IN, encoding="utf-8"))]
out, per_col = [], {}
for r in rows:
    if not r["replicate"].isdigit():
        continue                                    # the "Mean" and "SD" rows are checked in checks.py
    letter = "".join(ch for ch in r["cell"] if ch.isalpha())
    off = COLUMNS[(r["sheet"], letter)]
    a, b = BLOCKS[off]
    gen = a + b * z[off + int(r["replicate"]) - 1]
    pub = float(r["value"])
    d = pub - gen
    out.append({"sheet": r["sheet"], "cell": r["cell"], "dataset": r["dataset"],
                "condition": r["condition"], "replicate": r["replicate"],
                "published": repr(pub), "generated": repr(float(gen)),
                "diff": "0" if d == 0 else f"{d:.2e}"})
    k = (r["sheet"], letter)
    per_col.setdefault(k, []).append(abs(d))

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

n_claimed = len(out)
n_ok = sum(1 for k, v in per_col.items() for d in v if d <= TOL)
print(f"{'sheet':<14}{'columns':>8}{'cells':>7}{'reproduced':>12}  max |diff|")
for sheet in ("Source Data 2", "Source Data 3", "Source Data 4"):
    ks = [k for k in per_col if k[0] == sheet]
    cells = sum(len(per_col[k]) for k in ks)
    ok = sum(1 for k in ks for d in per_col[k] if d <= TOL)
    mx = max(max(per_col[k]) for k in ks)
    print(f"{sheet:<14}{len(ks):>8}{cells:>7}{ok:>12}  {mx:.1e}")
print(f"stream blocks used: {len(BLOCKS)} distinct (of {len(COLUMNS)} columns); "
      f"offsets {min(BLOCKS)}-{max(BLOCKS) + 49}")
print(f"\n{n_ok} of {n_claimed} claimed cells reproduced (|published - generated| <= {TOL:g}).")
sys.exit(0 if n_ok == n_claimed else 1)
