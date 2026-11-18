# Reproducing data in "Deep transfer learning of cancer drug responses by integrating bulk and single-cell RNA-seq data" with a random number generator

**Summary**

- All 48 replicate columns of Source Data 2, 3 and 4 (2,400 cells, 50 replicates per column; 36 distinct columns, because 12 are copies) are reproduced to 15 significant digits by Gaussian draws from R's default generator, `set.seed(42)`, one column per consecutive block of 50 draws.
- Each column is `mean + SD * draw` with its own round-number mean and SD (for example `0.77 + 0.055 * draw` for Data 1 "Without transfer learning").
- The paper presents these columns as "F1-score of 50 repeated experiments" of the scDEAL model, and builds its percentage claims from them. It does not say they were generated.
- The percentages quoted in the Results text (19%, 130%, 69%, 36%, 9%) are recomputed from these columns (`checks.py`, item 4).
- The other numeric sheets of the same file are not stream matches, and for three of six datasets the 50-run means disagree with the paper's own Source Data 1 and 6 (item 5).

## Paper

Chen J., Wang X., Ma A., Wang Q.-E., Liu B., Li L., Xu D., Ma Q. "Deep transfer learning of cancer drug responses by integrating bulk and single-cell RNA-seq data". *Nature Communications* 2022; 13: 6494 (published 30 October 2022).
DOI: [10.1038/s41467-022-34277-7](https://doi.org/10.1038/s41467-022-34277-7) · Europe PMC: [PMC9618578](https://europepmc.org/article/PMC/PMC9618578) (PMID 36310235).

## Dataset

The paper's Source data file (`41467_2022_34277_MOESM7_ESM.xlsx`) has ten sheets. Sheets "Source Data 2", "Source Data 3" and "Source Data 4" each hold 50 rows ("Replicates" 1 to 50) of F1-scores, one column per dataset ("Data 1", "Data2", "Data3", "Data4", "Data 5", "Data 6") and condition, followed by typed-in "Mean" and "SD" rows. What the paper says (Results, "Benchmarking single-cell drug response predictions in scDEAL"; Fig. 2 legend):

> "Source data are provided as Source Data 2: F1-score of 50 repeated experiments comparing with and without transfer learning in six datasets."

> "The bar plot shows the mean F1-scores of each data (n = 50; same parameter settings for each data; different seeds), with error bars representing +/− standard deviations."

> "For each data, the experiment was repeated 50 times (n = 50). Noted that the result of scDEAL is fully reproducible if use the same seed for the same data training."

Source Data 3 compares GDSC only, CCLE only and both databases; Source Data 4 compares AE, DAE and DAE with cell-type regularization. The Data availability statement says only "Source data from each figure are provided in this paper." The Methods describe Python tools (scikit-learn, SCANPY, imbalanced-learn); the only mention of R found is the igraph package used in Louvain clustering. No sentence in the article mentions simulated or generated F1-scores ("synthetic" occurs only for SMOTE oversampling).

## Finding

```r
set.seed(42)
invisible(runif(1))          # one uniform draw first
z <- rnorm(12659)            # R default: Mersenne Twister, Inversion
# every replicate column is one block of 50 consecutive draws:
col <- mean + sd * z[(offset + 1):(offset + 50)]
# e.g. Source Data 2, Data 1 "Without transfer learning": 0.77 + 0.055 * z[10810:10859]
```

- **Distribution.** Normal draws with a different mean and SD per column (means 0.155 to 0.937, SDs 0.007 to 0.17). All 36 distinct blocks use round parameters (at most three decimals).
- **Stream positions.** The 36 blocks lie back to back from position 10809 to 12658 (0-based, counted in normal draws after the first uniform): Source Data 2's 12 columns at 10809 to 11408, Source Data 3's 12 new columns at 11459 to 12058, Source Data 4's 12 new columns at 12059 to 12658, each in sheet column order. Source Data 3 and 4 reuse six Source Data 2 blocks (the "With transfer learning" column, which they label "Use combined GDSC and CCLE" and "Use DAE + cell type regularization"): the values are identical, not re-drawn.
- **Derived values.** None needed: the replicate cells are the draws themselves, stored at 15 significant digits. The "Mean" and "SD" rows are the mean and population SD of the 50 replicates (48 of 48 columns, item 2).
- **Not stated.** The paper does not say the F1-scores were generated or simulated.

`python replay.py` rebuilds R's generator in NumPy (no R, no `rngdetect`) and compares every cell; `Rscript replay.R` does the same in base R. Both end with:

```
2400 of 2400 claimed cells reproduced (|published - generated| <= 1e-15).
```

(`replay.R` ends "... reproduced in R ...".) The largest difference is 5.6e-16.

## Published vs generated values

Source Data 2, selected columns (all 2,400 cells, with exact `generated` values and `diff`, are in `compare.csv`; the mean, SD and offset of every block are in `BLOCKS` and `COLUMNS` in `replay.py`):

<table>
<tr><th rowspan="2">Replicates</th><th colspan="2">Data 1<br>Without transfer learning</th><th colspan="2">Data 1<br>With transfer learning</th><th colspan="2">Data 6<br>With transfer learning</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>0.715735280726492</td><td>0.715735280726492</td><td>0.880453452029401</td><td>0.880453452029401</td><td>0.802977696445972</td><td>0.802977696445972</td></tr>
<tr><td>2</td><td>0.780996661776579</td><td>0.780996661776579</td><td>0.906875553062032</td><td>0.906875553062032</td><td>0.802361707784073</td><td>0.802361707784073</td></tr>
<tr><td>3</td><td>0.709505149950067</td><td>0.709505149950067</td><td>0.886311942830341</td><td>0.886311942830341</td><td>0.826547083574524</td><td>0.826547083574524</td></tr>
<tr><td>…</td><td colspan="2" align="center">…</td><td colspan="2" align="center">…</td><td colspan="2" align="center">…</td></tr>
<tr><td>49</td><td>0.687449522944030</td><td>0.687449522944030</td><td>0.839208921516597</td><td>0.839208921516597</td><td>0.843345191853133</td><td>0.843345191853133</td></tr>
<tr><td>50</td><td>0.926571589316199</td><td>0.926571589316199</td><td>0.911677208933784</td><td>0.911677208933784</td><td>0.849954634432811</td><td>0.849954634432811</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Layout.** 12, 18 and 18 columns of 50 replicates; all values lie between 0.099 and 0.975; every cell has 12 to 16 decimals.
2. **Typed-in summaries.** The "Mean" row equals the mean of the 50 replicates in 48 of 48 columns, and the "SD" row equals the population SD in 48 of 48 (the sample SD in 0).
3. **Repeated columns.** "Use combined GDSC and CCLE" (Source Data 3) and "Use DAE + cell type regularization" (Source Data 4) are identical to Source Data 2's "With transfer learning" in 6 of 6 datasets each: 36 distinct columns among 48.
4. **Text percentages come from these columns.** The mean over the six datasets of the per-dataset ratio minus 1 is +19.4% (text: 19%), +129.8% (130%), +68.6% (69%), +36.1% (36%) and +9.1% (9%).
5. **Other sheets disagree with the 50-run means.** Fig. 2a (Source Data 1, "optimized hyperparameters") gives F1 of 0.969 (Data3), 0.904 (Data4) and 0.968 (Data 6), against 50-run "With transfer learning" means of 0.765, 0.701 and 0.811, and maxima of 0.860, 0.784 and 0.870; no run reaches the Source Data 1 value. The 20-sampling means in Source Data 6 (0.889, 0.874, 0.953) agree with Source Data 1, not with the 50-run columns. For Data 1, Data2 and Data 5, all 50 runs are at or above the Source Data 1 value. The paper does not say whether the same hyperparameters were used.
6. **Source Data 6 labels.** The row labelled "Max" is smaller than the row labelled "Min" in 6 of 6 datasets.

## Earlier version

A bioRxiv preprint of the work (10.1101/2021.08.01.454654, posted 2 August 2021) was read. No comparison of with and without transfer learning, of GDSC and CCLE, or of AE and DAE was found in its text, and it has no source-data tables; it reports "an average F1 score of 0.78" over six datasets (the published article: 0.892). So there is no earlier version of these columns to compare. The PDF is kept only under `sources/`.

## Not explained

- The 10,808 normal draws plus one uniform draw before position 10809 are not matched by any published column.
- Positions 11409 to 11458 (exactly one 50-draw block, between Source Data 2's and Source Data 3's first new column) match no published column.
- Nothing after position 12658 was found. The other numeric sheets (Source Data 1, 5, 6, 7, 8, 9, 10) are not stream matches: the original screen tested 239 sequences in the workbook and its hits are only the 48 columns above (`screen/original_screen_run_meta.json`), and a separate run on the Source Data 6 columns found no match (`screen/`).
- Why each column has its mean and SD, and how a generator seeded with 42 came to supply columns described as runs with "different seeds". Possible explanations (a placeholder or illustration left in the source data, a plotting test, or a different procedure than the one described) cannot be separated with the files available.
- Whether the published bar plots (Fig. 2b to d) are drawn from these columns was not checked against the figure images.

## Open checks

- The scDEAL code on Zenodo (10.5281/zenodo.7130333) and GitHub was not downloaded; whether it contains any random generation of F1-scores, or an R script with `set.seed(42)`, is not known.
- The authors' raw per-run results, if they exist, would show whether the 50-run columns differ from them.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-14).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Related reproductions

- Related flagged paper (no reproduction repo yet): Wang J., Li J., Kramer S. T., Su L., Chang Y., Xu C., Eadon M. T., Kiryluk K., Ma Q., Xu D. "Dimension-agnostic and granularity-based spatially variable gene identification using BSP". *Nature Communications* 2023, [10.1038/s41467-023-43256-5](https://doi.org/10.1038/s41467-023-43256-5); shared authors Qin Ma and Dong Xu (same ORCIDs in both articles). Its flagged values are R Mersenne Twister draws (seeds 0, 1, 2) in simulated spatial patterns, which the paper discloses as simulation; no repository was made for it.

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

## Technical notes

- R's `set.seed(42)` scrambles the seed with `seed = 69069 * seed + 1` (50 times, then 625 more to fill the Mersenne Twister state). `replay.py` loads that state into NumPy's `MT19937` and takes raw 32-bit words.
- `rnorm` uses R's default "Inversion": each normal needs two uniforms, `u = floor(2^27 * u1) + u2`, then `qnorm(u / 2^27)` (Wichura's AS241, written out in `replay.py`).
- The stream is "odd-aligned": 1 + 2 × 10,809 = 21,619 uniform draws (an odd number) precede the first block. The recipe gets the odd phase with one `runif(1)`; how the earlier draws were actually made is unknown. In the detector's naming this is `r_mt:normal:odd`, seed 42.
- Cell values have 15 significant digits (an Excel limit), so the comparison tolerance is 1e-15.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 2], column 'Data 1' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(10859, 0.77, 0.055)` | 10809–10858 | 50 of 50 |
| F1B2 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 2], column 'With transfer learning' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(10909, 0.92, 0.025)` | 10859–10908 | 50 of 50 |
| F1B3 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 2], column 'Data2' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(10959, 0.767, 0.086)` | 10909–10958 | 50 of 50 |
| F1B4 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 2], column 'With transfer learning' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11009, 0.871, 0.028)` | 10959–11008 | 50 of 50 |
| F1B5 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 2], column 'Data3' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11059, 0.545, 0.17)` | 11009–11058 | 50 of 50 |
| F1B6 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 2], column 'With transfer learning' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11109, 0.769, 0.057)` | 11059–11108 | 50 of 50 |
| F1B7 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 2], column 'Data4' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11159, 0.66, 0.101)` | 11109–11158 | 50 of 50 |
| F1B8 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 2], column 'With transfer learning' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11209, 0.704, 0.043)` | 11159–11208 | 50 of 50 |
| F1B9 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 2], column 'Data 5' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11259, 0.751, 0.022)` | 11209–11258 | 50 of 50 |
| F1B10 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 2], column 'With transfer learning' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11309, 0.937, 0.007)` | 11259–11308 | 50 of 50 |
| F1B11 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 2], column 'Data 6' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11359, 0.686, 0.098)` | 11309–11358 | 50 of 50 |
| F1B12 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 2], column 'With transfer learning' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11409, 0.812, 0.019)` | 11359–11408 | 50 of 50 |
| F2B1 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Data 1' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11509, 0.478, 0.051)` | 11459–11508 | 50 of 50 |
| F2B2 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Use CCLE only' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11559, 0.403, 0.028)` | 11509–11558 | 50 of 50 |
| F2B3 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Use combined GDSC and CCLE' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(10909, 0.92, 0.025)` | 10859–10908 | 50 of 50 |
| F2B4 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Data2' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11609, 0.734, 0.038)` | 11559–11608 | 50 of 50 |
| F2B5 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Use CCLE only' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11659, 0.626, 0.044)` | 11609–11658 | 50 of 50 |
| F2B6 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Use combined GDSC and CCLE' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11009, 0.871, 0.028)` | 10959–11008 | 50 of 50 |
| F2B7 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Data3' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11709, 0.884, 0.017)` | 11659–11708 | 50 of 50 |
| F2B8 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Use CCLE only' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11759, 0.643, 0.051)` | 11709–11758 | 50 of 50 |
| F2B9 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Use combined GDSC and CCLE' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11109, 0.769, 0.057)` | 11059–11108 | 50 of 50 |
| F2B10 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Data4' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11809, 0.328, 0.094)` | 11759–11808 | 50 of 50 |
| F2B11 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Use CCLE only' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11859, 0.328, 0.091)` | 11809–11858 | 50 of 50 |
| F2B12 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Use combined GDSC and CCLE' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11209, 0.704, 0.043)` | 11159–11208 | 50 of 50 |
| F2B13 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Data 5' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11909, 0.155, 0.028)` | 11859–11908 | 50 of 50 |
| F2B14 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Use CCLE only' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11959, 0.553, 0.085)` | 11909–11958 | 50 of 50 |
| F2B15 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Use combined GDSC and CCLE' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11309, 0.937, 0.007)` | 11259–11308 | 50 of 50 |
| F2B16 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Data 6' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12009, 0.541, 0.072)` | 11959–12008 | 50 of 50 |
| F2B17 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Use CCLE only' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12059, 0.555, 0.038)` | 12009–12058 | 50 of 50 |
| F2B18 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 3], column 'Use combined GDSC and CCLE' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11409, 0.812, 0.019)` | 11359–11408 | 50 of 50 |
| F3B1 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Data 1' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12109, 0.648, 0.084)` | 12059–12108 | 50 of 50 |
| F3B2 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Use DAE' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12159, 0.888, 0.037)` | 12109–12158 | 50 of 50 |
| F3B3 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Use DAE + cell type regularization' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(10909, 0.92, 0.025)` | 10859–10908 | 50 of 50 |
| F3B4 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Data2' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12209, 0.73, 0.044)` | 12159–12208 | 50 of 50 |
| F3B5 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Use DAE' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12259, 0.86, 0.029)` | 12209–12258 | 50 of 50 |
| F3B6 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Use DAE + cell type regularization' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11009, 0.871, 0.028)` | 10959–11008 | 50 of 50 |
| F3B7 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Data3' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12309, 0.46, 0.082)` | 12259–12308 | 50 of 50 |
| F3B8 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Use DAE' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12359, 0.586, 0.042)` | 12309–12358 | 50 of 50 |
| F3B9 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Use DAE + cell type regularization' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11109, 0.769, 0.057)` | 11059–11108 | 50 of 50 |
| F3B10 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Data4' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12409, 0.584, 0.071)` | 12359–12408 | 50 of 50 |
| F3B11 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Use DAE' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12459, 0.654, 0.048)` | 12409–12458 | 50 of 50 |
| F3B12 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Use DAE + cell type regularization' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11209, 0.704, 0.043)` | 11159–11208 | 50 of 50 |
| F3B13 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Data 5' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12509, 0.568, 0.029)` | 12459–12508 | 50 of 50 |
| F3B14 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Use DAE' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12559, 0.853, 0.013)` | 12509–12558 | 50 of 50 |
| F3B15 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Use DAE + cell type regularization' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11309, 0.937, 0.007)` | 11259–11308 | 50 of 50 |
| F3B16 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Data 6' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12609, 0.732, 0.05)` | 12559–12608 | 50 of 50 |
| F3B17 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Use DAE' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(12659, 0.779, 0.053)` | 12609–12658 | 50 of 50 |
| F3B18 | 41467_2022_34277_MOESM7_ESM.xlsx [Source Data 4], column 'Use DAE + cell type regularization' | — (R's generator) | R: `set.seed(42)`, then `runif(1)`, then `rnorm(11409, 0.812, 0.019)` | 11359–11408 | 50 of 50 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `source_data_2_3_4.csv` | Source Data 2, 3, 4 transcribed: sheet, dataset, condition, replicate (1 to 50, Mean, SD), cell, value |
| `source_data_1_6.csv` | Source Data 1 (F1-score) and Source Data 6 transcribed, used by `checks.py` |
| `replay.py` | NumPy-only regeneration of R's stream; writes `compare.csv`; exits non-zero on a mismatch |
| `replay.R` | the same recipe in base R |
| `checks.py` | summaries and consistency checks that need no generator |
| `compare.csv` | published, generated (exact) and diff for all 2,400 replicate cells |
| `transcribe.py` | rebuilds both CSVs from the Source data file (needs `openpyxl` and the file in `sources/`) |
| `screen/` | saved `rngdetect` output: the original run's metadata and a run on the Source Data 6 columns |
| `requirements.txt` | `numpy` |
| `sources/` | not committed: the Source data file and the preprint PDF |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "This work was supported by funding from the National Institutes of Health (R01-GM131399 Q.M. and R35-GM126985 D.X.). The work was also supported by the award NSF1945971 (Q.M.) from the National Science Foundation. This work was supported by the Pelotonia Institute of Immuno-Oncology (PIIO). The content is solely the responsibility of the authors and does not necessarily represent the official views of the PIIO."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
