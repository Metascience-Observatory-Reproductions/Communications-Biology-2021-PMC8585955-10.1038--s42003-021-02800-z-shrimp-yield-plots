# Reproducing data in "A convenient polyculture system that controls a shrimp viral disease with a high transmission rate" with a random number generator

**Summary**

- The heights of 202 dots in Figure 3 (panels b and e: total yield in kg/ha of individual shrimp ponds at Farm 1 and Farm 2) equal `mean + sd * scale(z)` for the standard normals `z` of R's `set.seed(123); rnorm(2774)`. They form seven groups of 18-57 consecutive draws, one per pond. `python replay.py` reproduces all 202.
- For the four Farm 1 groups the mean and SD are whole numbers; the plotted mean of every Farm 1 group equals the mean printed in Supplementary Table 19, and two of the four SDs equal the printed SD too.
- The paper presents the dots as harvest yields ("yields were measured") and never says they were simulated. No per-pond yields for Figures 3b and 3e are given anywhere (Figure 3f's are in the spreadsheet, and its dots equal them).
- These are dot positions in a vector figure, so the match is to the figure's resolution (largest difference 1.28 kg/ha, about 0.009 pt). Four dots inside the groups differ from their draws (two by about 1000 kg/ha) and are not claimed; two Farm 2 groups are not reproduced.

## Paper

Wang M, Chen Y, Zhao Z, Weng S, Yang J, Liu S, Liu C, Yuan F, Ai B, Zhang H, Zhang M, Lu L, Yuan K, Yu Z, Mo B, Liu X, Gai C, Li Y, Lu R, Zhong Z, Zheng L, Feng G, Li SC, He J. "A convenient polyculture system that controls a shrimp viral disease with a high transmission rate". *Communications Biology* 2021; 4: 1276.
DOI: [10.1038/s42003-021-02800-z](https://doi.org/10.1038/s42003-021-02800-z) · Europe PMC: [PMC8585955](https://europepmc.org/article/PMC/PMC8585955)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Figure 3 shows box plots with one dot per pond. Panel b is Farm 1 (Maoming, 46 ponds, 2011 and 2012), panel e Farm 2 (Qinzhou, 95 ponds), panel f Farm 1 from 2013 to 2019. What the paper says:

- Caption: "b Total yield of shrimp production in ponds with (red) or without grass carp (blue) at Farm 1." and "e Total yield of shrimp production in ponds with (red) or without catfish (blue) at Farm 2."
- Methods, "Validation of coculturing shrimp and African sharptooth catfish for controlling WSS in L. vanmamei farming": "If WSS outbreak occurred, shrimps were harvested immediately; if not, shrimps were harvested after 110 days of cultivation, and yields were measured."
- Results: "We did not observe WSS outbreaks in 17 ponds and harvested 7,332 ± 2,059 kg/ha of shrimp in 110 days of culture"; "A total of 20 ponds in zone B had WSS outbreaks, resulting in an average yield of 1844 ± 1034 kg/ha."
- Data availability: "All data is available in the main text or the Supplementary Materials." The Supplementary Information has group summaries (Supplementary Tables 19 and 20: total ponds, mean ± SD per group); Supplementary Data 1 has per-pond yields for Farm 1, 2013-2019 only.
- The paper names no software; its simulations concern Models 2 and 3, not the pond yields.

## Finding

```r
set.seed(123)
z <- rnorm(2774)                       # standard normals, in stream order

# n consecutive draws (the first `first` draws of z are skipped), rescaled to an exact sample mean and SD
group <- function(first, n, m, s) {
  x <- z[first + seq_len(n)]
  m + s * (x - mean(x)) / sd(x)        # = m + s * scale(x)
}

# Figure 3b, Farm 1: yield (kg/ha) of each pond
fig3b_A2011 <- group(2,    18, 7332, 2059)
fig3b_B2011 <- group(188,  28, 1844, 1304)
fig3b_A2012 <- group(1530, 18, 1953, 1488)
fig3b_B2012 <- group(2746, 28, 8587, 1655)

# Figure 3e, Farm 2
fig3e_B2011  <- group(1313, 57, 1498, 840)
fig3e_B12012 <- group(1370, 25, 6542, 1024)
fig3e_B22012 <- group(1491, 32, 1959, 1127)

print(round(c(mean(fig3b_A2011), sd(fig3b_A2011), mean(fig3e_B12012), sd(fig3e_B12012)), 1))
```

- Each group is consecutive draws in drawing order (the row order of the plotted data), one per pond, rescaled so that the group's sample mean and SD are exactly the stated numbers (R's `scale()`). Without the rescaling the fitted constants are not round (for example 6920.89 + 2042.28 z for the first group, 734.98 + 2382.60 z for Farm 1's A-2012); with it they are whole numbers (checks.py, item 3).
- Draws used: 2-19, 188-215, 1313-1394 (two groups back to back), 1491-1522, 1530-1547 and 2746-2773 (0-based). The groups are not in plot order: Farm 2's B-2011, B1-2012 and B2-2012 come from draws 1313-1522, Farm 1's A-2012 from 1530, B-2012 from 2746.
- Group sizes equal the ponds of Supplementary Tables 19 and 20. Farm 1's constants are those printed in Table 19, except two SDs (item 4); Farm 2's differ from Table 20 (for example 1,450 ± 820 for B-2011).
- The paper does not say the yields were simulated.

**Tolerance.** `extract_figure_points.py` reads each dot's centre from the PDF's vector graphics and converts it to kg/ha with the tick marks of its y axis. A dot position has no printed digits, so `replay.py` uses TOL = 1.5 kg/ha (about 0.01 pt). Reading the 213 dots of Figure 3f the same way agrees with the spreadsheet's whole-number yields to 0.35 kg/ha (item 2).

`python replay.py` (NumPy only; R's generator written out from its documented algorithm) and `Rscript replay.R` (R's own `rnorm`) both end with:

```
202 of 202 claimed dots (Figures 3b and 3e) within 1.5 kg/ha of set.seed(123) rnorm() draws
```

## Published vs generated values

First, second and last dot of each group (`compare.csv` has all 202). `published` is read off the y axis; `generated` is `mean + sd * scale(z)`; `draw` is the 0-based stream position.

<table>
<tr><th rowspan="2">panel</th><th rowspan="2">group</th><th rowspan="2">dot</th><th rowspan="2">draw</th><th colspan="3">yield (kg/ha)</th></tr>
<tr><th>published</th><th>generated</th><th>diff</th></tr>
<tr><td>Fig. 3b</td><td>A-2011</td><td>1</td><td>2</td><td>10104.2</td><td>10104.2</td><td>+0.07</td></tr>
<tr><td>Fig. 3b</td><td>A-2011</td><td>2</td><td>3</td><td>7065.2</td><td>7064.9</td><td>+0.23</td></tr>
<tr><td>Fig. 3b</td><td>A-2011</td><td>18</td><td>19</td><td>5955.1</td><td>5955.4</td><td>-0.27</td></tr>
<tr><td>Fig. 3b</td><td>B-2011</td><td>1</td><td>188</td><td>2702.2</td><td>2702.5</td><td>-0.31</td></tr>
<tr><td>Fig. 3b</td><td>B-2011</td><td>2</td><td>189</td><td>1087.3</td><td>1087.6</td><td>-0.23</td></tr>
<tr><td>Fig. 3b</td><td>B-2011</td><td>28</td><td>215</td><td>3890.1</td><td>3890.0</td><td>+0.11</td></tr>
<tr><td>Fig. 3b</td><td>A-2012</td><td>1</td><td>1530</td><td>4933.2</td><td>4933.6</td><td>-0.41</td></tr>
<tr><td>Fig. 3b</td><td>A-2012</td><td>3</td><td>1532</td><td>702.1</td><td>702.4</td><td>-0.31</td></tr>
<tr><td>Fig. 3b</td><td>A-2012</td><td>18</td><td>1547</td><td>2198.0</td><td>2198.0</td><td>-0.02</td></tr>
<tr><td>Fig. 3b</td><td>B-2012</td><td>1</td><td>2746</td><td>8508.1</td><td>8508.3</td><td>-0.20</td></tr>
<tr><td>Fig. 3b</td><td>B-2012</td><td>2</td><td>2747</td><td>6729.1</td><td>6729.7</td><td>-0.66</td></tr>
<tr><td>Fig. 3b</td><td>B-2012</td><td>28</td><td>2773</td><td>9718.2</td><td>9718.5</td><td>-0.23</td></tr>
<tr><td>Fig. 3e</td><td>B-2011</td><td>1</td><td>1313</td><td>950.7</td><td>950.9</td><td>-0.25</td></tr>
<tr><td>Fig. 3e</td><td>B-2011</td><td>2</td><td>1314</td><td>1156.6</td><td>1156.9</td><td>-0.28</td></tr>
<tr><td>Fig. 3e</td><td>B-2011</td><td>57</td><td>1369</td><td>1882.7</td><td>1882.8</td><td>-0.06</td></tr>
<tr><td>Fig. 3e</td><td>B1-2012</td><td>1</td><td>1370</td><td>6147.2</td><td>6147.8</td><td>-0.60</td></tr>
<tr><td>Fig. 3e</td><td>B1-2012</td><td>2</td><td>1371</td><td>5265.3</td><td>5265.9</td><td>-0.59</td></tr>
<tr><td>Fig. 3e</td><td>B1-2012</td><td>25</td><td>1394</td><td>7510.4</td><td>7510.1</td><td>+0.31</td></tr>
<tr><td>Fig. 3e</td><td>B2-2012</td><td>1</td><td>1491</td><td>424.0</td><td>423.6</td><td>+0.38</td></tr>
<tr><td>Fig. 3e</td><td>B2-2012</td><td>2</td><td>1492</td><td>813.4</td><td>813.4</td><td>-0.07</td></tr>
<tr><td>Fig. 3e</td><td>B2-2012</td><td>32</td><td>1522</td><td>1050.2</td><td>1049.7</td><td>+0.48</td></tr>
</table>

## Figure overlays

Red ring: a published dot the generator reproduces. Black `+`: the generated value, at the dot's own x position. Grey ring: a dot that is not reproduced (`python make_overlays.py`).

![Figure 3: 202 of 495 dots reproduced](overlays/figure_3_overlay.png)
Figure 3 of Wang et al. 2021 (CC BY 4.0), with markers added.

## Supporting observations (`python checks.py`)

1. **Reading the PDF.** 495 dots on page 5: 92 in panel b, 190 in e, 213 in f. Panel b's 12000 tick sits 0.065 pt off the line of its other four and is left out of the calibration.
2. **Figure 3f is plotted from the spreadsheet.** Sorted dot values equal sorted whole-number yields of Supplementary Data 1 for all 14 groups (213 of 213 within 0.5 kg/ha, largest 0.35). Figure 3b and 3e dots are not whole numbers (27% and 23% within 0.1 kg/ha of one, against 46% in 3f; the differences to the draws reach 1.28 kg/ha).
3. **Unconstrained fit** of each group to its standardised draws gives means and SDs within 0.3 of whole numbers, apart from B2-2012's SD (1126.60 against 1127).
4. **Plotted summaries against Supplementary Table 19.** Plotted means of all four Farm 1 groups are 7332.0, 1843.7, 1952.7, 8586.7 (printed 7,332; 1,844; 1,953; 8,587). SDs of A-2011 and B-2012 are 2059.0 and 1655.1 (printed 2,059; 1,655). B-2011's plotted SD is 1304.0 and A-2012's 1554.5, against printed 1,034 and 1,188. The text gives 7,332 ± 2,059 for "17 ponds"; the 18 plotted dots give it, the 17 highest 7592 ± 1791. Farm 2 plotted means are 2.6-4.1% above Table 20's (for example B1-2012: 6542.0 against 6,375), four of the five plotted SDs 2.1-2.4% above (1024.2 against 1,000), and B2-2012's plotted SD is 1111.7 against 1,500.
5. **Controls.** At the recipe's start position all dots are within tolerance; at any of the other ~40,000 start positions of the stream at most 3 are. Correlation with the draws is 1.0000 there and 0.56-0.83 at the best other position.
6. **Not reproduced groups.** Farm 2 A-2011 and A-2012 (38 dots each) correlate at most 0.643 and 0.616 with 38 consecutive draws anywhere in the first 40,000. Figure 3f's longer groups reach 0.72-0.84.
7. **The four exceptions.** Farm 1 A-2012 dots 2 and 10 are published -1000.2 and +999.1 kg/ha from their draws (the group mean is unchanged, the SD is 1554.5 instead of 1488.0); Farm 2 B-2011 dot 9 is +77.4 and B2-2012 dot 21 +266.1 (its draw is -120.4 kg/ha).
8. **Stream layout.** Gaps between groups: 168, 1097, 0, 96, 7 and 1198 draws; draws 0-1 precede the first group.

`screen/` holds the input and output of an independent `rngdetect screen` (default matchers, all indexed generators and seeds) of the two Farm 2 columns that are not reproduced (A-2011 and A-2012, 38 dots each): no hit on either column.

## Not explained

- **Farm 2, A-2011 and A-2012 (76 dots)** and **Figure 3f**: not reproduced (items 2 and 6). They may be measured values.
- **Four dots** inside matched groups (item 7): why they differ from their draws is unknown. Two of them are shifted by 1000 kg/ha in opposite directions.
- **Printed SDs 1,034 and 1,188** (Farm 1 B-2011, A-2012) differ from the plotted 1304.0 and 1554.5 and from the generated 1304 and 1488; Farm 2's printed means and SDs differ from the plotted ones. Why is unknown.
- **Draws 0-1, 20-187, 216-1312, 1395-1490, 1523-1529, 1548-2745** and everything after 2773: what, if anything, used them is unknown.
- **Residuals up to 1.28 kg/ha**, against 0.35 kg/ha in Figure 3f: cause unknown.

## Technical notes

- R's `rnorm` (inversion) uses two uniform words per normal; `z[first + k]` is the (first + k + 1)-th normal after `set.seed(123)`. The detector labelled the stream `r_mt:normal:even`, seed 123.
- The screen reported 13 overlapping blocks (247 values, panels b and e) and not Farm 1 A-2012. Its replay kit compares PDF coordinates with a float32-sized tolerance (about 1e-8) that a dot position cannot meet, so it reports 0 reproduced and 179 "within the screen's fit tolerance"; its constants are fitted without the rescaling. All 249 coordinates it lists are among the y coordinates extracted here (`checks.py`, item 9).

## Open checks

- The authors' per-pond yields for Figures 3b and 3e (not in the Supplementary Information), or their analysis script, would show whether these groups are measurements.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access PDF figure screen, 2026-11-28).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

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
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam1' | — (R's generator) | R: `set.seed(123)`, then `279.3679095996505 + -5.0283877459383275 * rnorm(1370)` | 1313–1369 | 0 of 54 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam0' | — (R's generator) | R: `set.seed(123)`, then `134.6688359510363 + -9.327836903611253 * rnorm(216)` | 188–215 | 0 of 27 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam0' | — (R's generator) | R: `set.seed(123)`, then `84.1171179549406 + -11.193137362289162 * rnorm(2774)` | 2746–2773 | 0 of 28 |
| F1B4 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam1' | — (R's generator) | R: `set.seed(123)`, then `245.26445927226254 + -7.05378330236015 * rnorm(1395)` | 1370–1394 | 0 of 23 |
| F1B5 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam1' | — (R's generator) | R: `set.seed(123)`, then `277.7491576024717 + -8.010664192150935 * rnorm(1511)` | 1491–1510 | 0 of 18 |
| F1B6 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam0' | — (R's generator) | R: `set.seed(123)`, then `97.09421795849241 + -14.78428026948595 * rnorm(20)` | 2–19 | 0 of 17 |
| F1B7 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam1' | — (R's generator) | R: `set.seed(123)`, then `277.74838551375683 + -8.010555160176896 * rnorm(1523)` | 1512–1522 | 0 of 10 |
| F1B8 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam1' | — (R's generator) | R: `set.seed(123)`, then `279.3677597741976 + -5.0294630161576155 * rnorm(1358)` | 1347–1357 | 0 of 10 |
| F1B9 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam1' | — (R's generator) | R: `set.seed(123)`, then `279.3689922995537 + -5.028494498374423 * rnorm(1370)` | 1359–1369 | 0 of 9 |
| F1B10 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam1' | — (R's generator) | R: `set.seed(123)`, then `277.74839131848944 + -8.011054273421728 * rnorm(1508)` | 1497–1507 | 0 of 9 |
| F1B11 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam1' | — (R's generator) | R: `set.seed(123)`, then `279.36856688104626 + -5.02829846428455 * rnorm(1343)` | 1333–1342 | 0 of 10 |
| F1B12 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam1' | — (R's generator) | R: `set.seed(123)`, then `279.36679885369347 + -5.028109729567774 * rnorm(1325)` | 1315–1324 | 0 of 8 |
| F1B13 | https://pmc-oa-opendata.s3.amazonaws.com/PMC8585955.1/PMC8585955.1.pdf [page 5], y 'p5-fam1' | — (R's generator) | R: `set.seed(123)`, then `279.36754511494314 + -5.026486005627637 * rnorm(1333)` | 1324–1332 | 0 of 8 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `Communications-Biology-2021-PMC8585955-10.1038--s42003-021-02800-z-shrimp-yield-plots.csv` | the 495 dots of Figure 3b, 3e, 3f read from the PDF (PDF coordinates and kg/ha) |
| `axes.csv` | tick marks used for the axis calibration |
| `extract_figure_points.py` | reads the dots from `sources/10.1038--s42003-021-02800-z.pdf` |
| `replay.py`, `replay.R` | regenerate the 202 dots (NumPy; base R) and compare |
| `compare.csv`, `exceptions.csv` | published, generated and difference for the 202 claimed dots; the four exceptions |
| `checks.py` | the supporting observations |
| `make_overlays.py`, `overlays/figure_3_overlay.png` | the overlay figure |
| `screen/` | input and output of an independent `rngdetect screen` |
| `rngdetect_replay_kit/` | the screen's own replay kit (see "Generator details") |
| `sources/` | downloaded open-access material (PDF, Supplementary Information, Supplementary Data 1); not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python extract_figure_points.py   # needs sources/10.1038--s42003-021-02800-z.pdf
python replay.py
python checks.py
python make_overlays.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "This research was supported by the Chinese Agriculture Research System (No. CARS-47), and the National Natural Science Foundation of China (No. U1131002), the National Key Technology R&D Program (2012BAD17B03), the Special Fund for Agro-scientific Research in the Public Interest (No. 201103034), and the National Basic Research Program of China (No. 2012CB114401). The funders had no role in study design, data collection and analysis, decision to publish, or preparation of the paper."
