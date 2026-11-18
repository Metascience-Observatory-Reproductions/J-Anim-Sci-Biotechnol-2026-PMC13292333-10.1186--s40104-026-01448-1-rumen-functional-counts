# Reproducing data in "Apple pomace and hempseed cake can reduce methane intensity (CH₄/DMI) and alter the rumen microbiome in dairy cows: a shotgun metagenomic approach" with a random number generator

**Summary**

- All 150 integer cells of Additional file 4 (KEGG, COG and CAZy sheets, each with Control, Apple and Hempseed columns) are the 150 consecutive draws of R's `set.seed(42); runif(150)`, read column by column in sheet order. The screen flagged only the KEGG `Hempseed` column (stream positions 40–59); the other eight columns continue the same stream without a gap.
- Recipe: each column's draws are scaled to the column's total T (the sheet's totals row) and rounded, `round(T * u / sum(u))`. 144 cells equal this exactly. The other 6 cells, one in each of six columns, equal it ±1, the unit that makes the column add up to T.
- The paper does not say these values were generated. The sheets are headed "The total number of identified functional features…", and Fig. 5 shows their column totals (445/465/455, 175/185/180, 87/95/92; the sheet's CAZy Apple total is 96) as the numbers of functional features found in the rumen metagenomes.
- The recipe has no fitted scale or offset: its inputs are the seed and each column's published total. At other offsets of the stream (0–2999) a column matches at most 6 cells.

## Paper

Abdolvahab Ebrahimpour Gorji, Benchu Xue, Tianhai Yan, Tomasz Sadkowski, Xianjiang Chen, Omar Cristobal-Carballo, Steven Morrison, Vahid Razban, Laurence Smith, Sokratis Stergiadis, Katerina Theodoridou, Masoud Shirali. "Apple pomace and hempseed cake can reduce methane intensity (CH₄/DMI) and alter the rumen microbiome in dairy cows: a shotgun metagenomic approach". *Journal of Animal Science and Biotechnology* 17, article 128 (2026). DOI: [10.1186/s40104-026-01448-1](https://doi.org/10.1186/s40104-026-01448-1). Europe PMC: [PMC13292333](https://europepmc.org/article/PMC/PMC13292333).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Additional file 4, "Overall Functional Redundancy" (`40104_2026_1448_MOESM4_ESM.xlsx`), has three sheets: `KEGG_functions` and `COG_functions` (20 rows each) and `CAZy_functions` (10), with one integer per diet and a totals row `=SUM(...)`. The KEGG sheet is headed "The total number of identified functional features across three annotation databases KEGG (Kyoto Encyclopedia of Genes and Genomes) pathways" (COG, CAZy likewise). The values are in `PMC13292333-rumen-functional-counts.csv`, the totals row in `workbook_totals.csv`.

What the paper says about them:

- Results, *Overall functional redundancy*: "A total of 445–465 KEGG pathways, 175–185 COG categories, and 87–95 CAZy enzyme families were identified across treatments."
- Fig. 5 caption: "Bar graph comparing the total number of identified functional features across three annotation databases"; "Numbers above bars indicate absolute counts of detected functions."
- Methods, *Bioinformatics analysis*: "functional annotation involved Prodigal [25] for open reading frame prediction and eggNOG-mapper/DIAMOND [26] for alignment against eggNOG; KEGG [27], COG [28], and CAZy via dbCAN [29] databases."
- Data availability: "The datasets are included in this article and available from the corresponding author on reasonable request."

The text names no simulation, random generation or seed: "simulat" and "synthetic" do not occur, and "random" occurs only in "random forest", an analysis the paper says it did not include.

## Finding

```r
set.seed(42)
u <- runif(150)                     # KEGG Control u[1:20], Apple u[21:40], Hempseed u[41:60],
                                    # COG u[61:120], CAZy u[121:150] (10 each)
for each column with n cells and sheet total T:
    w <- u[its n draws]
    count <- round(T * w / sum(w))
    count[k] <- count[k] + (T - sum(count))     # only in six columns, one cell k
```

- Every column is a block of consecutive draws, in the order KEGG Control, Apple, Hempseed (positions 0–19, 20–39, 40–59), COG (60–119), CAZy (120–149), with no unused draw between blocks.
- T is 445, 465, 455 (KEGG), 175, 185, 180 (COG), 87, 96, 92 (CAZy), the stored value of each `=SUM(...)` cell, which equals the sum of the listed cells in every column (`checks.py`, section 5).
- In six columns `round(T*u/sum(u))` adds up to T±1, and the published cell k carries the difference. k is the only cell for which this change reproduces the column (`checks.py`, section 3); it is read off the published values, not predicted (see "Not explained"). The paper does not say the values were simulated.
**Run:** `python replay.py` ends with:

```
144 of 144 claimed cells reproduced; 6 of 6 further cells reproduced after the one-unit sum correction (cell chosen from the data).
```

`Rscript replay.R` gives the same in base R.

## Published vs generated values

Generated = T·u/Σu, unrounded; the published cell is its rounded value. † marks the cells with the one-unit sum correction. First two and last rows of each sheet and the corrected rows; all 150 cells are in `compare.csv`.

**KEGG_functions** (sheet rows 3–22)

<table>
<tr><th rowspan="2">Row</th><th rowspan="2">Feature</th><th colspan="2">Control</th><th colspan="2">Apple</th><th colspan="2">Hempseed</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>3</td><td>Glycolysis / Gluconeogenesis</td><td>33</td><td>33.20</td><td>37</td><td>37.05</td><td>16</td><td>16.28</td></tr>
<tr><td>4</td><td>ABC transporters</td><td>34</td><td>34.00</td><td>6</td><td>5.68</td><td>19</td><td>18.69</td></tr>
<tr><td colspan="8">…</td></tr>
<tr><td>10</td><td>Pentose phosphate pathway</td><td>6†</td><td>4.89</td><td>38†</td><td>37.12</td><td>27</td><td>27.45</td></tr>
<tr><td>11</td><td>TCA cycle</td><td>24</td><td>23.84</td><td>18</td><td>18.32</td><td>41†</td><td>41.65</td></tr>
<tr><td colspan="8">…</td></tr>
<tr><td>22</td><td>Flagellar assembly</td><td>20</td><td>20.33</td><td>25</td><td>25.07</td><td>22</td><td>22.06</td></tr>
</table>

**COG_functions** (sheet rows 3–22)

<table>
<tr><th rowspan="2">Row</th><th rowspan="2">Feature</th><th colspan="2">Control</th><th colspan="2">Apple</th><th colspan="2">Hempseed</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>3</td><td>Carbohydrate transport &amp; metabolism</td><td>14</td><td>13.51</td><td>11</td><td>11.35</td><td>10</td><td>10.35</td></tr>
<tr><td>4</td><td>Energy production &amp; conversion</td><td>20</td><td>19.65</td><td>3</td><td>3.08</td><td>4</td><td>3.59</td></tr>
<tr><td colspan="8">…</td></tr>
<tr><td>18</td><td>Nucleotide transport &amp; metabolism</td><td>13†</td><td>14.38</td><td>14</td><td>14.33</td><td>9</td><td>8.89</td></tr>
<tr><td colspan="8">…</td></tr>
<tr><td>22</td><td>RNA processing &amp; modification</td><td>0</td><td>0.03</td><td>11†</td><td>12.08</td><td>14</td><td>13.71</td></tr>
</table>

**CAZy_functions** (sheet rows 3–12)

<table>
<tr><th rowspan="2">Row</th><th rowspan="2">Feature</th><th colspan="2">Control</th><th colspan="2">Apple</th><th colspan="2">Hempseed</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>3</td><td>GH5: Cellulases</td><td>5</td><td>5.27</td><td>13</td><td>12.70</td><td>3</td><td>2.98</td></tr>
<tr><td>4</td><td>GH10: Xylanases</td><td>6</td><td>6.07</td><td>8</td><td>8.48</td><td>2</td><td>1.61</td></tr>
<tr><td colspan="8">…</td></tr>
<tr><td>9</td><td>PL1: Pectate lyases</td><td>14</td><td>13.59</td><td>11†</td><td>11.55</td><td>3</td><td>3.42</td></tr>
<tr><td colspan="8">…</td></tr>
<tr><td>12</td><td>CBM2: Cellulose-binding modules</td><td>11</td><td>10.71</td><td>9</td><td>8.77</td><td>3</td><td>2.99</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Placement in the stream.** Each column has |Spearman ρ| 0.985–0.998 with the seed-42 stream at its offset (0, 20, … 140); the best other offset in 0–2999 gives at most 0.78 (20-cell columns) or 0.979 (10-cell CAZy columns) (section 1).
2. **Counts equal to `round(T*u/sum(u))`.** At its own offset a column matches 19 of 20 cells (KEGG ×3, COG Control, COG Apple), 20 of 20 (COG Hempseed), 10 of 10 (CAZy Control, Hempseed) or 9 of 10 (CAZy Apple); at any other offset in 0–2999 the best is 4–6 cells (section 2).
3. **The one-unit correction.** In six columns the rounded values sum to T∓1 (444, 464, 456, 176, 186, 97 against 445, 465, 455, 175, 185, 96). Putting the missing unit on one cell reproduces the column, and exactly one cell works in each (section 3; the cells are marked † in the table below, e.g. KEGG Control row 10 'Pentose phosphate pathway': published 6, unrounded 4.887). COG Hempseed, CAZy Control and CAZy Hempseed need no correction.
4. **Free fits.** An exact `round(a + b*u)` fit with free offset and scale exists at the true offset for five columns (KEGG Hempseed, COG Hempseed, CAZy ×3) and at no other offset in 0–2999 for any column (section 4); the four other columns fit only with one cell set aside.
5. **Totals.** The stored value of each `=SUM(...)` cell equals the sum of the listed cells in all nine columns. Fig. 5 (read off the PDF) shows eight of the nine totals, and 95 instead of 96 for CAZy Apple (the text's "87–95" agrees with the figure). Six totals are multiples of 5 (section 5).
6. **Screen on the nine columns.** `screen/columns/` holds `rngdetect screen` run on a CSV of the nine columns (CPU, default settings). It reports six columns as `r_mt:uniform`, seed 42, at the offsets above (KEGG Hempseed 54.8 excess bits; COG and KEGG Control/Apple as partial blocks around the corrected cell). The CAZy columns are too short to be reported alone.

## Not explained

- **The corrected cells.** Which cell takes the ±1 in each of the six columns, and why that one, is not known; they were identified only from the published values.
- **How the totals T were chosen.** Six are multiples of 5 (445, 465, 455, 175, 185, 180); 87, 96, 92 are not. Their origin is not known.
- **CAZy Apple.** The sheet total is 96, Fig. 5 and the text show 95.
- **Counts versus pathways.** The sheets list 20 KEGG pathways, 20 COG categories and 10 CAZy families, while the text reports 445–465, 175–185 and 87–95 of them; the workbook does not show how a per-pathway count relates to a number of pathways.
- **One value per diet.** The sheets give one count per feature and diet; the study has 45 cows (n = 15 per group), and no per-cow counts are in these sheets. The article computes no statistic from the counts beyond the Fig. 5 totals.
- **Other additional files.** `screen/other_files/` has the `rngdetect screen` output for Additional files 2, 3, 5, 6, 7 and 8 (default CPU settings). No hits: files 2 and 3 contain no numeric sequence of the length the screen tests, files 6, 7 and 8 contain a few; file 5 (144 sequences) timed out after 600 s with no hit found, so it is not fully screened. File 1 is an image and was not screened.
## Open checks

- Compare the cells with the underlying annotation tables (offered "on reasonable request"; not available here).
- Whether Fig. 5 was plotted from these sums (its bar labels equal them; bar heights were not measured).
- Whether a rule selects the six corrected cells.
- Finish screening Additional file 5 (effect-size tables).

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Technical notes

- R's default generator is a Mersenne Twister: `set.seed(42)` scrambles the seed (50 steps of `s = 69069*s + 1`), fills the state with 625 more steps and resets the first word to 624; `runif` takes one 32-bit word per draw times 2⁻³². `replay.py` rebuilds this with NumPy's `RandomState`; the screen calls it `r_mt:uniform`.
- The screen reported KEGG Hempseed (positions 40–59) with the affine fit `round(0.2 + 42.5 * u)`, which gives the same 20 integers; `replay.py` uses the proportional recipe because it covers all nine columns with no fitted constants.
- `compare.csv` holds `<diet>_published`, `<diet>_generated` (unrounded `T*u/sum(u)`, `repr(float)`) and `<diet>_diff` (published − generated).

## Related reproductions

None. Two authors share a name with authors of other flagged papers (Xianjiang Chen, Tianhai Yan), but those articles' affiliations differ from this paper's, so no overlap is claimed.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 40104_2026_1448_MOESM4_ESM.xlsx [KEGG_functions], column 'Hempseed' | — (R's generator) | R: `set.seed(42)`, then `runif(60, 0.2, 42.7)` | 40–59 | 20 of 20 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `PMC13292333-rumen-functional-counts.csv` | the 50 feature rows of the three sheets, transcribed from `40104_2026_1448_MOESM4_ESM.xlsx` |
| `workbook_totals.csv` | each sheet's totals row: formula and stored value |
| `replay.py` | regenerates the 150 counts with NumPy only and compares every cell; writes `compare.csv` |
| `replay.R` | the same recipe in base R |
| `checks.py` | the supporting observations above |
| `compare.csv` | published, generated and difference for every cell |
| `screen/columns/` | `rngdetect screen` input (the nine columns) and its output |
| `screen/other_files/` | `rngdetect screen` output, other additional files |
| `requirements.txt` | `numpy`, `scipy` |
| `sources/` | downloaded workbooks (not committed) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "The animal trial of this research was financially supported by the Biotechnology and Biological Sciences Research Council (BBSRC) [grant number BB/T008776/1] through the Doctoral Training Partnership FoodBioSystems: Biological Processes Across the Agri-Food System from Pre-Farm to Post-Fork. Support for metagenomic data generation, bioinformatics processing, and data analysis was generously provided by the Agri-Food Bioscience Institute (AFBI) via funding from the Northern Ireland Farm Animal Biobank (Project No. 21/5/01), funded by the Department of Agriculture, Environment and Rural Affairs (DAERA)."
