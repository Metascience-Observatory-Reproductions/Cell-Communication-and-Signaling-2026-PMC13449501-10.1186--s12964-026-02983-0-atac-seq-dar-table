"""Consistency checks on Supplementary Material 5 of PMC13449501 that need no random-number generator.

Compares the 50-row table with the article's own statements (quoted in README.md), with the length of
each chromosome in the human genome build the article names (hg38), and with Supplementary Figure S9
(figure_comparison.csv, written by make_overlays.py).

Run:  python checks.py
"""

import csv
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "Cell-Communication-and-Signaling-2026-PMC13449501-10.1186--s12964-026-02983-0-atac-seq-dar-table.csv"

# GRCh38 / hg38 chromosome lengths in bp (UCSC hg38.chrom.sizes). The Methods say reads "were aligned
# to the human genome (hg38)".
HG38 = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555, "chr5": 181538259,
    "chr6": 170805979, "chr7": 159345973, "chr8": 145138636, "chr9": 138394717, "chr10": 133797422,
    "chr11": 135086622, "chr12": 133275309, "chr13": 114364328, "chr14": 107043718, "chr15": 101991189,
    "chr16": 90338345, "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468, "chrX": 156040895,
}

# Values the article text gives for three genes (Results; also the Figure S8 legend in Supplementary
# Material 1): gene -> (log2FC, FDR)
TEXT_VALUES = {"IL10": (-2.3, 1.2e-8), "PRDM1": (-1.9, 3.4e-6), "CD274": (-1.5, 2.1e-5)}


def main():
    with open(DATA, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    n = len(rows)
    fc = [float(r["log2_Fold_Change"]) for r in rows]
    fdr = [float(r["FDR"]) for r in rows]
    k = 0

    def obs(text):
        nonlocal k
        k += 1
        print(f"{k}. {text}")

    # 1. text values vs the file
    lines = []
    for g, (lfc, q) in TEXT_VALUES.items():
        sub = [r for r in rows if r["Nearest_Gene"] == g]
        same = [r for r in sub if float(r["log2_Fold_Change"]) == lfc]
        lines.append(f"{g}: text log2FC {lfc}, FDR {q:.1e}; file has {len(sub)} rows for {g}, "
                     f"log2FC {', '.join(r['log2_Fold_Change'] for r in sub)}, smallest FDR "
                     f"{min(float(r['FDR']) for r in sub):.1e}; rows with log2FC {lfc}: {len(same)}")
    obs("The three gene values stated in the Results are not in the file.\n   " + "\n   ".join(lines)
        + f"\n   Smallest FDR in the file: {min(fdr):.1e} (text: IL10 FDR 1.2e-08).")

    # 2. direction counts
    down = sum(v < 0 for v in fc)
    up = sum(v > 0 for v in fc)
    obs(f"Direction: {down} of {n} rows have log2FC < 0 and {up} have log2FC > 0 "
        f"(text, for all 1,243 DARs: 786 down, 457 up, {457 / 1243:.1%} up; file: {up / n:.1%} up).")

    # 3. upregulated rows vs the text's statement about them
    ups = [r for r in rows if float(r["log2_Fold_Change"]) > 0]
    nfkb = [r for r in rows if "GO:0007249" in r["GO_Term"]]
    obs("Upregulated rows: " + "; ".join(f"{r['Nearest_Gene']} ({r['log2_Fold_Change']}, {r['GO_Term']})" for r in ups)
        + f".\n   None is annotated NF-\u03baB signaling (GO:0007249); all {len(nfkb)} rows with that term "
        f"have log2FC < 0: {all(float(r['log2_Fold_Change']) < 0 for r in nfkb)}. "
        f"NFKB1 rows: {', '.join(r['log2_Fold_Change'] for r in rows if r['Nearest_Gene'] == 'NFKB1')}.")

    # 4. coordinates vs chromosome length
    beyond = [r for r in rows if int(r["End_Position"]) > HG38[r["Chromosome"]]]
    ex = sorted(beyond, key=lambda r: int(r["Start_Position"]) / HG38[r["Chromosome"]], reverse=True)[:4]
    obs(f"{len(beyond)} of {n} regions lie beyond the end of their chromosome in hg38, for example "
        + "; ".join(f"rank {r['Rank']} {r['Chromosome']}:{int(r['Start_Position']):,} "
                    f"({r['Chromosome']} is {HG38[r['Chromosome']]:,} bp)" for r in ex) + ".")
    obs(f"Start positions range from {min(int(r['Start_Position']) for r in rows):,} to "
        f"{max(int(r['Start_Position']) for r in rows):,}, on every chromosome alike "
        f"(the longest human chromosome, chr1, is {HG38['chr1']:,} bp).")

    # 5. one gene on several chromosomes
    where = defaultdict(set)
    for r in rows:
        where[r["Nearest_Gene"]].add(r["Chromosome"])
    multi = {g: sorted(c, key=lambda s: (len(s), s)) for g, c in where.items() if len(c) > 1}
    obs(f"{len(multi)} of {len(where)} genes are the nearest gene to regions on more than one chromosome: "
        + "; ".join(f"{g} on {len(c)} ({', '.join(c)})" for g, c in sorted(multi.items(), key=lambda x: -len(x[1]))[:4])
        + ".")

    # 6. GO term is a fixed label per gene
    go = defaultdict(set)
    for r in rows:
        go[r["Nearest_Gene"]].add(r["GO_Term"])
    obs(f"GO_Term is one fixed term per gene: {all(len(v) == 1 for v in go.values())} "
        f"({len(go)} genes, {len({t for v in go.values() for t in v})} distinct terms).")

    # 7. widths, ranks, FDR format
    widths = [int(r["End_Position"]) - int(r["Start_Position"]) for r in rows]
    obs(f"Region widths (End - Start) range from {min(widths)} to {max(widths)} bp; Rank runs 1 to {n}: "
        f"{[int(r['Rank']) for r in rows] == list(range(1, n + 1))}.")
    mant = [r["FDR"].split("E")[0] for r in rows]
    obs(f"FDR is sorted ascending: {fdr == sorted(fdr)}; all {sum(m.endswith('0') for m in mant)} of {n} "
        f"printed mantissas (x.yz) end in 0, i.e. 2 significant digits; range {min(fdr)} to {max(fdr)}; "
        f"rows below 0.05: {sum(q < 0.05 for q in fdr)}.")

    # 8. Figure S9
    fp = HERE / "figure_comparison.csv"
    with open(fp, newline="") as fh:
        bars = list(csv.DictReader(fh))
    agree = sum(b["agree_within_0.1"] == "True" for b in bars)
    obs(f"Supplementary Figure S9 (histogram of the top 50 DARs' log2FC): {agree} of {len(bars)} published bar "
        f"heights equal the histogram of the file's log2_Fold_Change in 15 bins (\u00b10.1); counts "
        f"{', '.join(b['file_count'] for b in bars)} (total {sum(int(b['file_count']) for b in bars)}).")


if __name__ == "__main__":
    main()
