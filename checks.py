"""Consistency checks on the Additional-file-4 counts. They use the seed-42 stream only to place the
columns in it. Run:  python checks.py

1. Where the nine columns sit in the seed-42 stream (rank correlation at every offset).
2. How many cells of each column equal round(T * u / sum(u)) at every offset of the stream.
3. The six columns whose rounded values miss the column total by one: which cell absorbs the unit.
4. Is a free scale and offset needed? Exact fit round(a + b*u) at every offset (linear programme).
5. The sheet totals: stored values vs the sum of the listed cells vs Fig. 5 and the text.
6. The transcription against the values the screen parsed (when the replay kit is present).
"""
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.stats import spearmanr

from replay import CORRECTION, DATA, SEED, SHEETS, TREATMENTS, r_set_seed, read_totals, unif_rand

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
totals = read_totals()
N_STREAM = 3000
u = unif_rand(r_set_seed(SEED), N_STREAM)

COLS, pos = {}, 0          # (sheet, treatment) -> (stream offset, values, sheet rows, features)
for sheet, n in SHEETS:
    srows = [r for r in rows if r["Sheet"] == sheet]
    for t in TREATMENTS:
        COLS[(sheet, t)] = (pos, np.array([float(r[t]) for r in srows]), [int(r["Sheet row"]) for r in srows],
                            [r["Feature"] for r in srows])
        pos += n
label = lambda sheet, t: f"{sheet.split('_')[0]} {t}"

print("== 1. position of each column in the seed-42 stream (|Spearman rho| of the column with n consecutive draws)")
print(f"{'column':22s}{'offset':>7s}{'rho there':>11s}{'best elsewhere':>16s}{'(at offset)':>13s}")
for (sheet, t), (p0, v, _, _) in COLS.items():
    n = len(v)
    rho = [abs(spearmanr(v, u[o:o + n])[0]) for o in range(N_STREAM - n)]
    here = rho[p0]
    rho[p0] = -1
    j = int(np.argmax(rho))
    print(f"{label(sheet, t):22s}{p0:7d}{here:11.4f}{rho[j]:16.4f}{j:13d}")
print(f"(offsets 0-{N_STREAM - 1}; the columns sit at 0, 20, 40, ... 140, the order of the sheets)")

print("\n== 2. cells equal to round(T*u/sum(u)), T = sum of the published column, at every offset 0-%d" % (N_STREAM - 1))
print(f"{'column':22s}{'n':>3s}{'T':>5s}{'cells at true offset':>22s}{'best at another offset':>24s}{'(offset)':>10s}")
for (sheet, t), (p0, v, _, _) in COLS.items():
    n, T = len(v), v.sum()
    m = []
    for o in range(N_STREAM - n):
        g = u[o:o + n]
        m.append(int((np.floor(T * g / g.sum() + 0.5) == v).sum()))
    here = m[p0]
    m[p0] = -1
    j = int(np.argmax(m))
    print(f"{label(sheet, t):22s}{n:3d}{T:5.0f}{here:22d}{m[j]:24d}{j:10d}")

print("\n== 3. columns whose rounded values do not add up to T")
print(f"{'column':22s}{'T':>5s}{'sum(round)':>11s}{'d':>4s}  cells k where round(x)[k] + d reproduces the column")
for (sheet, t), (p0, v, srows, feats) in COLS.items():
    n, T = len(v), v.sum()
    g = u[p0:p0 + n]
    x = T * g / g.sum()
    r = np.floor(x + 0.5)
    d = int(T - r.sum())
    ks = []
    for k in range(n):
        w = r.copy()
        w[k] += d
        if np.all(w == v):
            ks.append(k)
    if d == 0:
        print(f"{label(sheet, t):22s}{T:5.0f}{r.sum():11.0f}{d:4d}  none needed ({int((r == v).sum())} of {n} cells equal round(x))")
    else:
        k = ks[0]
        print(f"{label(sheet, t):22s}{T:5.0f}{r.sum():11.0f}{d:+4d}  {[srows[i] for i in ks]} (sheet rows) '{feats[k]}': "
              f"x = {x[k]:.3f}, round = {r[k]:.0f}, published {v[k]:.0f}; replay.py uses k={CORRECTION[(sheet, t)]}: {ks == [CORRECTION[(sheet, t)]]}")

print("\n== 4. exact fit round(a + b*u) = value for every cell with a free offset a and scale b, at every offset 0-%d" % (N_STREAM - 1))


def fits(g, v):
    A = np.vstack([-np.c_[np.ones(len(v)), g], np.c_[np.ones(len(v)), g]])
    B = np.r_[-(v - 0.5), v + 0.5 - 1e-9]
    return linprog([0, 0], A_ub=A, b_ub=B, bounds=[(None, None)] * 2, method="highs").success


for (sheet, t), (p0, v, _, _) in COLS.items():
    n = len(v)
    ok = [o for o in range(N_STREAM - n) if fits(u[o:o + n], v)]
    print(f"{label(sheet, t):22s} fits at the true offset {p0:3d}: {p0 in ok!s:5s}  fits at {len([o for o in ok if o != p0])} other offsets")

print("\n== 5. sheet totals: stored value of =SUM(...), sum of the listed cells, Fig. 5 (read off the PDF), text range")
fig5 = {"KEGG_functions": (445, 465, 455), "COG_functions": (175, 185, 180), "CAZy_functions": (87, 95, 92)}
print(f"{'sheet':16s}{'column':10s}{'stored':>8s}{'sum of cells':>14s}{'Fig. 5':>8s}")
for sheet, _ in SHEETS:
    for k, t in enumerate(TREATMENTS):
        print(f"{sheet:16s}{t:10s}{totals[(sheet, t)]:8.0f}{COLS[(sheet, t)][1].sum():14.0f}{fig5[sheet][k]:8d}")
print('text: "445–465 KEGG pathways, 175–185 COG categories, and 87–95 CAZy enzyme families" (Results, Overall functional redundancy)')
print("listed cells per sheet:", {s: n for s, n in SHEETS}, "(the text counts 445-465 pathways, 175-185 categories)")
print("totals that are multiples of 5:", [int(x) for x in totals.values() if x % 5 == 0], "of", len(totals), "totals")

kit = HERE / "rngdetect_replay_kit" / "published_values.csv"
if kit.exists():
    kv = [float(r["published"]) for r in csv.DictReader(open(kit, encoding="utf-8"))]
    print("\n== 6. transcription equals the screen's parsed KEGG Hempseed values:", kv == list(COLS[("KEGG_functions", "Hempseed")][1]))
