"""Compare Supplementary Figure S9 with the log2_Fold_Change column of Supplementary Material 5.

Figure S9 ("Distribution of log2 Fold Change in Top 50 Differentially Accessible Regions (DARs)") is a
raster image (word/media/image9.tiff, 1270 x 635 px) inside Supplementary Material 1
(sources/12964_2026_2983_MOESM1_ESM.docx). It is a histogram with 15 bars.

This script
  1. recomputes the histogram from the 50 log2_Fold_Change values of the file: 15 equal bins whose
     first and last bins are centred on the smallest and largest value (ggplot2's geom_histogram(bins
     = 15) rule), right-closed;
  2. measures the height of each published bar at the centre of its bin (top edge of the black bar
     outline), using an axis calibration taken from the figure's own labelled ticks (constants below);
  3. writes figure_comparison.csv (one row per bar) and
       overlays/figure_S9_replot.png       - the file's histogram replotted, with the measured
                                            published bar heights as markers (no published pixels);
       sources/overlays_local/figure_S9_overlay.png - published figure | published figure with the
                                            recomputed bars outlined (kept locally: the article is
                                            CC BY-NC-ND, so no adapted figure is committed).

Run after replay.py (it reads compare.csv).  Needs numpy, matplotlib, pillow.
"""

import csv
import io
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from PIL import Image  # noqa: E402

HERE = Path(__file__).resolve().parent
DOCX = HERE / "sources" / "12964_2026_2983_MOESM1_ESM.docx"
IMAGE = "word/media/image9.tiff"        # the image placed above the "Figure S9." caption

# Axis calibration from the figure's own labelled ticks (pixel centres of the tick marks).
Y_TICK_0_PX, Y_TICK_75_PX = 540.5, 152.0       # y ticks "0.0" and "7.5"
X_TICK_M3_PX, X_TICK_0_PX = 188.5, 802.0       # x ticks "-3" and "0"
PLOT_TOP_PX = 52                                # inside the panel frame
BINS = 15


def y_px(v):
    return Y_TICK_0_PX + (Y_TICK_75_PX - Y_TICK_0_PX) * v / 7.5


def x_px(v):
    return X_TICK_0_PX + (X_TICK_0_PX - X_TICK_M3_PX) * v / 3.0


def px_to_count(py):
    return (Y_TICK_0_PX - py) * 7.5 / (Y_TICK_0_PX - Y_TICK_75_PX)


def load():
    vals, reproduced = [], []
    with open(HERE / "compare.csv", newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            vals.append(float(r["log2_Fold_Change_published"]))
            g = float(r["log2_Fold_Change_generated"])
            reproduced.append(round(g, 2) == vals[-1])
    return np.array(vals), np.array(reproduced)


def histogram(vals):
    lo, hi = vals.min(), vals.max()
    width = (hi - lo) / (BINS - 1)
    edges = lo - width / 2 + width * np.arange(BINS + 1)
    counts = np.zeros(BINS, int)
    for v in vals:                                   # right-closed bins, first bin closed on both sides
        k = max(0, int(np.ceil((v - edges[0]) / width - 1e-9)) - 1)
        counts[k] += 1
    return edges, counts


def measure(img, edges):
    """Top of the black outline of each published bar, at the bin centre (median over 5 columns)."""
    a = np.asarray(img.convert("L")).astype(int)
    heights = []
    for c in (edges[:-1] + edges[1:]) / 2:
        tops = []
        for dx in (-6, -3, 0, 3, 6):
            col = a[PLOT_TOP_PX:int(Y_TICK_0_PX) + 3, int(round(x_px(c))) + dx]
            dark = np.where(col < 80)[0]
            run = [dark[0]]
            for d in dark[1:]:
                if d != run[-1] + 1:
                    break
                run.append(d)
            tops.append(PLOT_TOP_PX + (run[0] + run[-1]) / 2)
        heights.append(px_to_count(float(np.median(tops))))
    return np.array(heights)


def main():
    vals, reproduced = load()
    with zipfile.ZipFile(DOCX) as z:
        img = Image.open(io.BytesIO(z.read(IMAGE))).convert("RGB")
    edges, counts = histogram(vals)
    measured = measure(img, edges)

    rows = []
    for k in range(BINS):
        in_bin = (vals > edges[k]) & (vals <= edges[k + 1]) if k else (vals >= edges[0]) & (vals <= edges[1])
        rows.append({"bar": k + 1, "bin_from": f"{edges[k]:.4f}", "bin_to": f"{edges[k + 1]:.4f}",
                     "file_count": int(counts[k]), "file_count_reproduced_cells": int((in_bin & reproduced).sum()),
                     "published_height_measured": f"{measured[k]:.2f}",
                     "agree_within_0.1": abs(measured[k] - counts[k]) <= 0.1})
    with open(HERE / "figure_comparison.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    n_agree = sum(r["agree_within_0.1"] for r in rows)
    title = f"Fig. S9: {n_agree} of {BINS} bar heights equal the histogram of the file's 50 log2FC values (\u00b10.1)"
    print(title)

    centres = (edges[:-1] + edges[1:]) / 2
    width = edges[1] - edges[0]

    # committed replot: the file's histogram + measured published heights (no published pixels)
    (HERE / "overlays").mkdir(exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 4.8), dpi=120)
    # bar colour as in the published legend: "Downregulated" if the bar's values are < 0
    colours = []
    for k in range(BINS):
        in_bin = vals[(vals > edges[k]) & (vals <= edges[k + 1])] if k else vals[vals <= edges[1]]
        colours.append("#5b93b5" if (in_bin < 0).all() else "#a54d7a")
    ax.bar(centres, counts, width=width, color=colours, edgecolor="black", alpha=0.85,
           label="histogram of the file's log2_Fold_Change (all 50 cells reproduced)")
    ax.scatter(centres, measured, marker="_", s=500, color="red", linewidths=2.5, zorder=5,
               label="bar height measured on the published Figure S9")
    ax.set_xlim((X_TICK_0_PX - 79) / -(X_TICK_0_PX - X_TICK_M3_PX) * 3, (984 - X_TICK_0_PX) / (X_TICK_0_PX - X_TICK_M3_PX) * 3)
    ax.set_ylim(px_to_count(563.5), px_to_count(51))
    ax.set_yticks([0, 2.5, 5, 7.5])
    ax.set_xlabel("log2 Fold Change (RPL vs Control)")
    ax.set_ylabel("Number of DARs")
    ax.set_title(f"Fig. S9 replotted from Supplementary Material 5:\n{n_agree} of {BINS} published bar heights "
                 f"equal the file's histogram (\u00b10.1)", fontsize=10)
    ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
    fig.tight_layout()
    fig.savefig(HERE / "overlays" / "figure_S9_replot.png")
    plt.close(fig)

    # local overlay on the published pixels (not committed)
    out = HERE / "sources" / "overlays_local"
    out.mkdir(parents=True, exist_ok=True)
    a = np.asarray(img)
    fig, axs = plt.subplots(1, 2, figsize=(2 * a.shape[1] / 110, a.shape[0] / 110 + 0.6), dpi=110)
    for ax in axs:
        ax.imshow(a)
        ax.axis("off")
    axs[0].set_title("Figure S9 as published", fontsize=9)
    for k in range(BINS):
        x0, x1 = x_px(edges[k]), x_px(edges[k + 1])
        axs[1].plot([x0, x0, x1, x1], [y_px(0), y_px(counts[k]), y_px(counts[k]), y_px(0)], color="red", lw=1.4)
    axs[1].plot([], [], color="red", lw=1.4, label="histogram recomputed\nfrom the file\n(reproduced cells)")
    axs[1].legend(fontsize=8, loc="lower left", bbox_to_anchor=(0.79, 0.12))
    axs[1].set_title(title, fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "figure_S9_overlay.png")
    plt.close(fig)


if __name__ == "__main__":
    main()
