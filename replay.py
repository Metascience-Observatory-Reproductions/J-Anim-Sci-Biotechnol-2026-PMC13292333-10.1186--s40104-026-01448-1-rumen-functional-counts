"""Regenerate the integer counts of Additional file 4 (40104_2026_1448_MOESM4_ESM.xlsx) of
"Apple pomace and hempseed cake can reduce methane intensity (CH4/DMI) and alter the rumen
microbiome in dairy cows: a shotgun metagenomic approach", J Anim Sci Biotechnol 17:128 (2026),
https://doi.org/10.1186/s40104-026-01448-1, from R's set.seed(42); runif().

The workbook has three sheets (KEGG_functions, COG_functions, CAZy_functions); each lists one
integer per feature for Control, Apple and Hempseed. They are transcribed in
PMC13292333-rumen-functional-counts.csv; the totals row of each sheet is in workbook_totals.csv.
This script regenerates, with NumPy only:

    set.seed(42)
    u <- runif(150)                 # one stream, consumed column by column (see SHEETS, TREATMENTS)
    # for each column of n cells with total T (the sheet's totals row):
    w <- u[block]                   # n consecutive draws
    x <- T * w / sum(w)             # the draws, scaled to sum to T
    count <- round(x)               # the published cell, except one cell per column when
    count[k] <- count[k] + (T - sum(count))     # round() misses T by one (CORRECTION below)

KEGG Hempseed (stream positions 40-59) is the column the screen reported; the other eight columns
follow it in the same stream, in sheet order, with no gap.

R's generator is implemented here from its documented algorithm (set.seed scrambling and the
Mersenne Twister, one 32-bit word per uniform); `Rscript replay.R` gives the same numbers from R.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "PMC13292333-rumen-functional-counts.csv"
TOTALS = HERE / "workbook_totals.csv"
SEED = 42
TREATMENTS = ["Control", "Apple", "Hempseed"]
SHEETS = [("KEGG_functions", 20), ("COG_functions", 20), ("CAZy_functions", 10)]

# In six columns round(T * w / sum(w)) adds up to T - d instead of T (d = +1 or -1), and the
# published cell k is round(...) + d. k (0-based, within the column) was read off the published
# values: it is the only cell for which this correction reproduces the column (checks.py, section 3).
CORRECTION = {
    ("KEGG_functions", "Control"): 7,     # Pentose phosphate pathway
    ("KEGG_functions", "Apple"): 7,       # Pentose phosphate pathway
    ("KEGG_functions", "Hempseed"): 8,    # TCA cycle
    ("COG_functions", "Control"): 15,     # Nucleotide transport & metabolism
    ("COG_functions", "Apple"): 19,       # RNA processing & modification
    ("CAZy_functions", "Apple"): 6,       # PL1: Pectate lyases
}


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's runif(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def read_totals():
    return {(r["Sheet"], r["Column"]): float(r["Stored value (cached)"])
            for r in csv.DictReader(open(TOTALS, encoding="utf-8"))}


def recipe(draws, total, k=None):
    """(unrounded x, counts): x = total * w / sum(w); counts = round(x), cell k corrected so they sum to total."""
    x = total * draws / draws.sum()
    counts = np.floor(x + 0.5)
    if k is not None:
        counts[k] += total - counts.sum()
    return x, counts


def fmt_diff(d):
    return "0" if d == 0 else f"{d:.2e}"


def main():
    rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
    totals = read_totals()
    u = unif_rand(r_set_seed(SEED), sum(n for _, n in SHEETS) * len(TREATMENTS))
    pos = 0
    out, report = {}, []
    ok_plain = n_plain = ok_corr = n_corr = 0
    for sheet, n in SHEETS:
        srows = [r for r in rows if r["Sheet"] == sheet]
        assert len(srows) == n, (sheet, len(srows))
        for t in TREATMENTS:
            T = totals[(sheet, t)]
            k = CORRECTION.get((sheet, t))
            x, counts = recipe(u[pos:pos + n], T, k)
            pub = np.array([float(r[t]) for r in srows])
            for i, r in enumerate(srows):
                rec = out.setdefault((r["Sheet"], r["Sheet row"]),
                                     {"Sheet": sheet, "Sheet row": r["Sheet row"], "Feature": r["Feature"]})
                rec[f"{t}_published"] = r[t]
                rec[f"{t}_generated"] = repr(float(x[i]))
                rec[f"{t}_diff"] = fmt_diff(pub[i] - x[i])
            hit = counts == pub
            plain = np.ones(n, bool)
            if k is not None:
                plain[k] = False
                n_corr += 1
                ok_corr += bool(hit[k])
            ok_plain += int(hit[plain].sum())
            n_plain += int(plain.sum())
            note = "" if k is None else f"; cell {srows[k]['Sheet row']} ('{srows[k]['Feature']}') = round + {int(counts[k] - np.floor(x[k] + 0.5)):+d}"
            report.append(f"{sheet:15s} {t:9s} stream {pos:3d}-{pos + n - 1:3d}  total {T:3.0f}  "
                          f"{int(hit[plain].sum())} of {int(plain.sum())} cells = round(T*u/sum(u)){note}")
            pos += n
    cols = ["Sheet", "Sheet row", "Feature"] + [f"{t}_{k}" for t in TREATMENTS for k in ("published", "generated", "diff")]
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(out.values())
    print("\n".join(report))
    print(f"\n{ok_plain} of {n_plain} claimed cells reproduced; {ok_corr} of {n_corr} further cells reproduced "
          f"after the one-unit sum correction (cell chosen from the data).")
    return 0 if (ok_plain == n_plain and ok_corr == n_corr) else 1


if __name__ == "__main__":
    sys.exit(main())
