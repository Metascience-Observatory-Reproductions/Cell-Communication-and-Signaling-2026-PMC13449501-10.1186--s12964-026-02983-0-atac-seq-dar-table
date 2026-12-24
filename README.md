# Reproducing data in "COVID-19 is associated with epigenetic dysregulation in regulatory B cells linked to recurrent pregnancy loss" with a random number generator

**Summary**

- Every cell of Supplementary Material 5, a 50-row table of ATAC-seq "differentially accessible regions" (DARs), equals the output of one short R program seeded with `set.seed(123)`: 300 of 300 drawn cells (chromosome, start, end, log2 fold change, FDR, nearest gene) reproduce exactly, and the other two columns are a row number and a fixed GO term per gene.
- The recipe is `sample()` for the chromosome, start position, region width and gene, `rnorm(50, -1.2, 0.8)` for the log2 fold change and `sort(runif(50, 0, 0.04))` for the FDR, drawn in that order from one stream.
- The article presents the DARs as results of ATAC-seq on patients' regulatory B cells, analysed with DESeq2. We found no statement that the table was simulated.
- Supplementary Figure S9, the histogram of "the top 50 DARs", has the same bar heights as the histogram of the file's 50 log2 fold changes (15 of 15 bars).
- 26 of the 50 regions lie beyond the end of their chromosome in hg38, and the three gene values given in the Results (IL10, PRDM1, PD-L1) are not in the file.

## Paper

Fei Ma, Qing Xu, Xiaoyang Feng, Lingzhi Xu, Yuanyi Zhang, Shan He, Pingchang Yang, Yan Ning. "COVID-19 is associated with epigenetic dysregulation in regulatory B cells linked to recurrent pregnancy loss." *Cell Communication and Signaling* 24, 432 (2026). [doi:10.1186/s12964-026-02983-0](https://doi.org/10.1186/s12964-026-02983-0) · [Europe PMC PMC13449501](https://europepmc.org/article/PMC/PMC13449501)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article ([doi:10.1186/s12964-026-02983-0](https://doi.org/10.1186/s12964-026-02983-0)), go to "Supplementary Information" and download "Supplementary Material 5", the file `12964_2026_2983_MOESM5_ESM.csv` (also at [Europe PMC](https://europepmc.org/articles/PMC13449501/bin/12964_2026_2983_MOESM5_ESM.csv)). It has one table: header row 1, data rows 2-51, columns A-H (`Rank`, `Chromosome`, `Start_Position`, `End_Position`, `log2_Fold_Change`, `FDR`, `Nearest_Gene`, `GO_Term`). `Cell-Communication-and-Signaling-2026-PMC13449501-10.1186--s12964-026-02983-0-atac-seq-dar-table.csv` in this repository is a byte-for-byte copy of that file, so you can check it against the original.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Cell-Communication-and-Signaling-2026-PMC13449501-10.1186--s12964-026-02983-0-atac-seq-dar-table.git
   cd Cell-Communication-and-Signaling-2026-PMC13449501-10.1186--s12964-026-02983-0-atac-seq-dar-table
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   `replay.py` needs only NumPy: it implements R's default generator (Mersenne-Twister with R's `set.seed` scrambling, rejection sampling for `sample()`, inversion for `rnorm()`) from its documented algorithm. `replay.R` needs R 3.6 or later (base R only).
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Supplementary Material 5: 50 rows, R set.seed(123), one stream
     column             reproduced   uniforms used
     Chromosome           50 of 50   0-72
     Start_Position       50 of 50   73-188
     End_Position         50 of 50   189-270
     log2_Fold_Change     50 of 50   271-370
     FDR                  50 of 50   371-420
     Nearest_Gene         50 of 50   421-473
     GO_Term              50 of 50   (fixed term per gene)
     Rank                 50 of 50   (1 to 50)
   All 8 columns: 400 of 400 cells equal the program's output.
   300 of 300 drawn cells reproduced by R set.seed(123).
   ```
   Success is the last line `300 of 300 ...` and exit status 0. It writes `compare.csv` with the published value, the generator's exact output and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into any R session (3.6 or later):
   ```r
   set.seed(123)
   chr <- sample(paste0("chr", c(1:22, "X")), 50, replace = TRUE)
   start <- sample(1:250000000, 50, replace = TRUE)
   end <- start + sample(200:500, 50, replace = TRUE)
   fc <- round(rnorm(50, mean = -1.2, sd = 0.8), 2)
   print(data.frame(chr, start, end, fc)[1:4, ])
   ```
   It prints:
   ```
       chr     start       end    fc
   1 chr15   2652591   2653016 -3.20
   2 chr19 140075324 140075571 -1.98
   3 chr14 215898640 215898916 -0.70
   4  chr3 208879198 208879480 -1.27
   ```
   These are cells B2:E5 of `12964_2026_2983_MOESM5_ESM.csv`: row 2 is `chr15, 2652591, 2653016, -3.2`; row 3 `chr19, 140075324, 140075571, -1.98`; row 4 `chr14, 215898640, 215898916, -0.7`; row 5 `chr3, 208879198, 208879480, -1.27`.
6. **The other language.** `Rscript replay.R` runs the complete program below in R and compares every cell; its last line is `400 of 400 cells reproduced in R by set.seed(123).`

## Dataset

Supplementary Material 5 has the caption "Supplementary Material 5." and no other description. Supplementary Materials 2-4 hold Tables S1-S3, so this file takes the place of the "Supplementary Table S4" that the Results cite for the DAR analysis (Results, the paragraph after Fig. 3 under "COVID-19 is associated with epigenetic repression of IL-10 transcription in Bregs"):

> "ATAC-seq of sorted CD19⁺CD24hiCD38hi Bregs identified 1,243 differentially accessible regions (DARs) between post-COVID-19 RPL patients and fertile controls (F < 0.05; DESeq2). Of these, 786 DARs were downregulated (closed chromatin) and 457 were upregulated (open chromatin) in RPL Bregs."
>
> "Key Breg regulatory genes with reduced chromatin accessibility included IL10 (log2FC = -2.3, FDR = 1.2 × 10⁻⁸), PRDM1 (log2FC = -1.9, FDR = 3.4 × 10⁻⁶), and PD-L1 (CD274; log2FC = -1.5, FDR = 2.1 × 10⁻⁵) (Supplementary Fig. S9, Supplementary Table S4)."

Methods ("ATAC-seq and analysis of chromatin accessibility"): "Reads were aligned to the human genome (hg38) or murine genome (mm10) using Bowtie2 [ 13 ], and peak calling was performed with MACS2 [ 14 ]. Differential accessibility at the IL10 locus was analyzed with DESeq2 [ 15 ]." Statistical analysis: "Statistical analyses were performed in R v4.5.1 (R Core Team)". Data availability: "Data are available upon request. Raw sequence data are deposited in public databases: PRJNA1112352, PROJN1291257 (NCBI), PRJCA041646 and PRJCA041647 (NGDC)."

The legend of Supplementary Figure S9 (in Supplementary Material 1) says: "This histogram depicts the log2 fold change (RPL vs. fertile control) distribution of the top 50 DARs identified by ATAC-seq in CD19⁺CD24hiCD38hi Bregs from post-COVID-19 RPL patients."

## Finding

```r
# Supplementary Material 5: the "top 50 DARs" table, from R's default generator seeded with 123
set.seed(123)
n <- 50

# Chromosome: drawn with replacement from chr1-chr22 and chrX
chromosomes <- paste0("chr", c(1:22, "X"))
Chromosome <- sample(chromosomes, n, replace = TRUE)

# Start_Position: a whole number from 1 to 250,000,000
Start_Position <- sample(1:250000000, n, replace = TRUE)

# End_Position: the start plus a width of 200 to 500
End_Position <- Start_Position + sample(200:500, n, replace = TRUE)

# log2_Fold_Change: normal, mean -1.2, SD 0.8, rounded to 2 decimals
log2_Fold_Change <- round(rnorm(n, mean = -1.2, sd = 0.8), 2)

# FDR: uniform on 0-0.04, sorted ascending, 2 significant digits
FDR <- signif(sort(runif(n, min = 0, max = 0.04)), 2)

# Nearest_Gene: drawn with replacement from 15 genes
genes <- c("IL10", "PRDM1", "CD274", "TNF", "NFKB1", "STAT3", "IL6", "FOXP3",
           "TGFB1", "BCL2", "CD40", "IL4", "IFNG", "IRF4", "CXCR4")
Nearest_Gene <- sample(genes, n, replace = TRUE)

# GO_Term: one fixed term per gene
go_terms <- c(IL10 = "IL-10 signaling (GO:0032640)",
              PRDM1 = "B cell activation (GO:0042113)",
              CD274 = "Immune regulation (GO:0050776)",
              TNF = "NF-\u03baB signaling (GO:0007249)",
              NFKB1 = "NF-\u03baB signaling (GO:0007249)",
              STAT3 = "Immune regulation (GO:0050776)",
              IL6 = "Proinflammatory response (GO:0006954)",
              FOXP3 = "T cell regulation (GO:0042110)",
              TGFB1 = "TGF-\u03b2 signaling (GO:0007179)",
              BCL2 = "B cell survival (GO:0043389)",
              CD40 = "B cell activation (GO:0042113)",
              IL4 = "B cell differentiation (GO:0030183)",
              IFNG = "Proinflammatory response (GO:0006954)",
              IRF4 = "B cell maturation (GO:0042114)",
              CXCR4 = "Leukocyte migration (GO:0050900)")
GO_Term <- unname(go_terms[Nearest_Gene])

dars <- data.frame(Rank = 1:n, Chromosome, Start_Position, End_Position,
                   log2_Fold_Change, FDR, Nearest_Gene, GO_Term)
write.csv(dars, "generated_dars.csv", row.names = FALSE, fileEncoding = "UTF-8")
```

- **Ranges and distributions.** Chromosome: uniform over 23 names. Start: uniform whole numbers 1-250,000,000, whatever the chromosome. Width: uniform whole numbers 200-500. log2 fold change: normal, mean -1.2, SD 0.8, 2 decimals. FDR: uniform on 0-0.04, sorted, 2 significant digits (printed as `1.10E-03`). Gene: uniform over 15 names.
- **One stream, drawn in column order.** The six drawn columns use consecutive stretches of the `set.seed(123)` stream (uniforms 0-473), with nothing skipped between them. The screen found only the log2 fold change column (normal draws 135-184 of an odd-aligned stream, which is the same position: uniform 271).
- **Derived columns.** `End_Position` is the generated start plus a generated width. `Rank` is the row number. `GO_Term` is a lookup from the gene. The table is ordered by FDR only because the FDR draws were sorted; the other columns are in draw order.
- The article does not say that this table, or Figure S9, was simulated.
- See "How to reproduce" for running and checking it.

## Published vs generated values

First four rows, one middle row and the last three rows (all 50 are in `compare.csv`). Generated values are rounded as printed.

<table>
<tr><th rowspan="2">Rank</th><th colspan="2">Chromosome</th><th colspan="2">Start_Position</th><th colspan="2">End_Position</th><th colspan="2">log2_Fold_Change</th><th colspan="2">FDR</th><th colspan="2">Nearest_Gene</th></tr>
<tr><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th><th>pub.</th><th>gen.</th></tr>
<tr><td>1</td><td>chr15</td><td>chr15</td><td>2652591</td><td>2652591</td><td>2653016</td><td>2653016</td><td>-3.2</td><td>-3.2</td><td>1.10E-03</td><td>0.0011</td><td>IFNG</td><td>IFNG</td></tr>
<tr><td>2</td><td>chr19</td><td>chr19</td><td>140075324</td><td>140075324</td><td>140075571</td><td>140075571</td><td>-1.98</td><td>-1.98</td><td>3.30E-03</td><td>0.0033</td><td>NFKB1</td><td>NFKB1</td></tr>
<tr><td>3</td><td>chr14</td><td>chr14</td><td>215898640</td><td>215898640</td><td>215898916</td><td>215898916</td><td>-0.7</td><td>-0.7</td><td>3.80E-03</td><td>0.0038</td><td>CD40</td><td>CD40</td></tr>
<tr><td>4</td><td>chr3</td><td>chr3</td><td>208879198</td><td>208879198</td><td>208879480</td><td>208879480</td><td>-1.27</td><td>-1.27</td><td>4.00E-03</td><td>0.004</td><td>IL10</td><td>IL10</td></tr>
<tr><td>25</td><td>chr11</td><td>chr11</td><td>138567319</td><td>138567319</td><td>138567625</td><td>138567625</td><td>-0.35</td><td>-0.35</td><td>1.80E-02</td><td>0.018</td><td>BCL2</td><td>BCL2</td></tr>
<tr><td>48</td><td>chr6</td><td>chr6</td><td>64526375</td><td>64526375</td><td>64526863</td><td>64526863</td><td>-0.57</td><td>-0.57</td><td>3.90E-02</td><td>0.039</td><td>IL10</td><td>IL10</td></tr>
<tr><td>49</td><td>chr21</td><td>chr21</td><td>188040154</td><td>188040154</td><td>188040538</td><td>188040538</td><td>-2.88</td><td>-2.88</td><td>3.90E-02</td><td>0.039</td><td>IL4</td><td>IL4</td></tr>
<tr><td>50</td><td>chr15</td><td>chr15</td><td>8972743</td><td>8972743</td><td>8973195</td><td>8973195</td><td>-1.23</td><td>-1.23</td><td>4.00E-02</td><td>0.04</td><td>PRDM1</td><td>PRDM1</td></tr>
</table>

## Figure S9 compared with Supplementary Material 5

Supplementary Figure S9 ("Distribution of log2 Fold Change in Top 50 Differentially Accessible Regions (DARs)", a raster image in Supplementary Material 1) is a histogram with 15 bars. `make_overlays.py` recomputes the histogram from the file's `log2_Fold_Change` (15 equal bins, the first and last centred on the smallest and largest value), and measures each published bar's height at its bin centre, with the axis calibrated on the figure's own ticks `0.0` and `7.5` (bar heights read to about ±0.02).

| panel | published bars | file values | bars whose height equals the file's count (±0.1) |
|---|---|---|---|
| Fig. S9 | 15 | 50 (all reproduced by the generator) | 15 of 15 |

- Fig. S9 plots the file's values: every bar height equals the number of file values in its bin (counts 3, 1, 2, 1, 4, 7, 4, 9, 1, 6, 6, 2, 1, 2, 1; total 50), and the two pink "Upregulated" bars hold the file's three positive values.

## Figure overlays

The article is licensed CC BY-NC-ND 4.0, which does not allow sharing adapted material, so the overlay on the published figure is kept locally and not committed. Instead the image below replots the file's histogram (bars) with the bar heights measured on the published Figure S9 as red dashes; no published pixels are reproduced.

![Fig. S9: replotted from Supplementary Material 5, with the published bar heights as red dashes](overlays/figure_S9_replot.png)

Fig. S9 of Ma et al. 2026 (CC BY-NC-ND 4.0), replotted from the Supplementary Material 5 values, with bar heights measured on the published figure.

## Supporting observations

From `python checks.py`:

1. **The gene values in the Results are not in the file.** The text gives IL10 log2FC -2.3 (FDR 1.2 × 10⁻⁸), PRDM1 -1.9 (3.4 × 10⁻⁶) and CD274 -1.5 (2.1 × 10⁻⁵). The file has 5 rows for each of these genes, none with those log2FC values, and its smallest FDR is 1.1 × 10⁻³.
2. **Direction.** 47 of the 50 rows have log2FC < 0 and 3 have log2FC > 0. The text reports 786 down and 457 up among all 1,243 DARs.
3. **Upregulated rows.** The three positive rows are IRF4 (0.41, B cell maturation), CXCR4 (0.28, Leukocyte migration) and FOXP3 (0.56, T cell regulation). The Results say "Upregulated DARs were enriched for proinflammatory pathways (e.g., NF-κB signaling, GO:0007249)"; all 5 rows with that GO term have log2FC < 0, including both NFKB1 rows (-1.98, -1.41).
4. **Coordinates beyond the chromosome.** 26 of 50 regions end beyond the length of their chromosome in hg38 (UCSC hg38 chromosome sizes), e.g. rank 37 at chr21:191,748,339 (chr21 is 46,709,983 bp) and rank 12 at chr22:133,527,423 (chr22 is 50,818,468 bp). Start positions run from 837,701 to 238,444,363 on every chromosome alike.
5. **One gene, several chromosomes.** All 15 genes are the "nearest gene" to regions on more than one chromosome, e.g. PRDM1 on 5 (chr3, chr4, chr5, chr15, chr22) and IL10 on 4 (chr3, chr5, chr6, chr14).
6. **Fixed annotation.** `GO_Term` is one fixed term per gene (15 genes, 11 terms).
7. **Format.** Widths are 209-491 bp. FDR is sorted ascending and every printed value has 2 significant digits (all 50 mantissas end in 0); all 50 FDRs lie between 0.0011 and 0.04.
8. **Figure S9.** 15 of 15 published bar heights equal the histogram of the file's log2 fold changes (see above).
9. **Peer review.** The journal publishes no peer-review reports for this article (checked on the Springer peer-review page). The Discussion mentions "the reviewer’s concern about the utility of this approach" for the ATAC-seq analysis; the reviewer's request itself is not public.

## Not explained

- Nothing in the file is left unreproduced. The order of the 15 genes in the `genes` vector is not printed anywhere; it was read off the file (the draws fix which gene each index stands for, and one order fits all 50 rows).
- Why the 50 regions, the text's three gene values and the "1,243 DARs" differ (observations 1-3) is not known.

## Open checks

- Tables S1-S3 (Supplementary Materials 2-4: 60 participants' demographic, obstetric and health data) were screened with `rngdetect screen` (standard mode; the deep CPU screen stopped at its 600 s limit) on six numeric columns (age, BMI, gestational age, caffeine, time since last pregnancy, total pregnancies), transcribed in `screen/tables_S1-S3_numeric_columns.csv`: no match (`screen/*.screen.json`). `Rscript screen/age_sample_test.R` tests the ages as `sample(lo:hi, 60, replace = TRUE)` from 123 common seeds: the best fit is 11 of 60 ages. Other recipes were not tried.
- The raw sequence accessions named in the Data availability statement (PRJNA1112352, PROJN1291257, PRJCA041646, PRJCA041647) were not opened.
- Figures 3 and S8 (ATAC-seq tracks and bars) were not compared with any file.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-24).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- R's default generator since R 3.6.0: Mersenne-Twister, `sample.kind = "Rejection"`, `normal.kind = "Inversion"`. The article names R v4.5.1.
- `sample()` with replacement calls `R_unif_index(n)`: it draws `ceil(log2 n)` bits in 16-bit chunks (one uniform per chunk) and rejects values ≥ n. So the 50 chromosome draws use 73 uniforms (5 bits, rejections), the start positions 116 (28 bits, two uniforms per try), the widths 82 and the genes 53.
- Each `rnorm()` value uses two uniforms (`BIG = 2^27`) and R's `qnorm`. The log2 fold changes start at uniform 271, an odd position, which the screen recorded as `r_mt:normal:odd`, normals 135-184. The kit below writes this as `runif(1)` followed by `rnorm(185)`, keeping the last 50; that puts the block at the same uniforms (271-370) as the 271 uniforms the `sample()` calls use in the program above.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | , column 'log2_Fold_Change' | — (R's generator) | R: `set.seed(123)`, then `runif(1)`, then `rnorm(185, -1.2, 0.8)` | 135–184 | 50 of 50 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `Cell-Communication-and-Signaling-2026-PMC13449501-10.1186--s12964-026-02983-0-atac-seq-dar-table.csv` | Supplementary Material 5 as published (copy) |
| `replay.py` | regenerates every cell with NumPy (R's generator reimplemented); writes `compare.csv` |
| `replay.R` | the same program in base R, with the cell-by-cell comparison |
| `compare.csv` | published, generated (exact) and difference for every cell |
| `checks.py` | checks against the article text, hg38 chromosome lengths and Figure S9 |
| `make_overlays.py` | measures Figure S9's bars and writes `figure_comparison.csv` and the replot |
| `figure_comparison.csv` | per-bar comparison of Figure S9 with the file |
| `overlays/figure_S9_replot.png` | Figure S9 replotted from the file, with the measured published bar heights |
| `screen/` | `rngdetect screen` output for the numeric columns of Tables S1-S3 |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
python make_overlays.py   # needs the article's Supplementary Material 1 in sources/
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This research was supported by National Nature and Science Foundation of China (82104576); Foundation and Applied Basic Research Fund project of Guangdong Province (2023A1515012513); Science, Technology and Innovation Bureau of Shenzhen Municipality (JCYJ20250604182535045, JCYJ20250604185408011); Sanming Project of Medicine in Shenzhen (SZZYSM202311010); Scientific research project of Guangdong Bureau of Traditional Chinese Medicine (20231280, 20261333); Shenzhen Maternity Child Healthcare Hospital Intra-Hospital Fund Project (FYB2002005 and FYB2002003); Science incubation projects of Sanming Project of Medicine in Shenzhen (TCM20240201); Shenzhen Key Laboratory of Maternal and Child Health and Diseases (ZDSYS20230626091559006); and Scientific research project of Shenzhen City Association of Traditional Chinese Medicine (2024136 F)."
