"""Regenerate Supplementary Material 5 of PMC13449501 from R's set.seed(123), using NumPy only.

Paper: Ma F, et al. "COVID-19 is associated with epigenetic dysregulation in regulatory B cells linked
to recurrent pregnancy loss." Cell Communication and Signaling 24:432 (2026).
https://doi.org/10.1186/s12964-026-02983-0

Supplementary Material 5 (12964_2026_2983_MOESM5_ESM.csv, transcribed in the .csv next to this file)
is a 50-row table of "differentially accessible regions" with 8 columns. This script regenerates
every cell with R's default generator (Mersenne-Twister, "Inversion" normals, "Rejection" sampling),
drawing in this order from one stream:

    set.seed(123)
    Chromosome       <- sample(paste0("chr", c(1:22, "X")), 50, replace = TRUE)
    Start_Position   <- sample(1:250000000, 50, replace = TRUE)
    End_Position     <- Start_Position + sample(200:500, 50, replace = TRUE)
    log2_Fold_Change <- round(rnorm(50, -1.2, 0.8), 2)
    FDR              <- signif(sort(runif(50, 0, 0.04)), 2)
    Nearest_Gene     <- sample(genes, 50, replace = TRUE)     # 15 genes, order in GENES below
    GO_Term          <- one fixed term per gene; Rank <- 1:50

R's generator is implemented here from its documented algorithm (set.seed scrambling, Mersenne
Twister, R_unif_index rejection sampling on 16-bit chunks, two uniforms per normal, Wichura's AS241
inverse normal). `Rscript replay.R` gives the same table from R itself.

Run:  python replay.py   (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "Cell-Communication-and-Signaling-2026-PMC13449501-10.1186--s12964-026-02983-0-atac-seq-dar-table.csv"
SEED = 123
N = 50

CHROMOSOMES = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
GENES = ["IL10", "PRDM1", "CD274", "TNF", "NFKB1", "STAT3", "IL6", "FOXP3",
         "TGFB1", "BCL2", "CD40", "IL4", "IFNG", "IRF4", "CXCR4"]
GO_TERMS = {
    "IL10": "IL-10 signaling (GO:0032640)",
    "PRDM1": "B cell activation (GO:0042113)",
    "CD274": "Immune regulation (GO:0050776)",
    "TNF": "NF-\u03baB signaling (GO:0007249)",
    "NFKB1": "NF-\u03baB signaling (GO:0007249)",
    "STAT3": "Immune regulation (GO:0050776)",
    "IL6": "Proinflammatory response (GO:0006954)",
    "FOXP3": "T cell regulation (GO:0042110)",
    "TGFB1": "TGF-\u03b2 signaling (GO:0007179)",
    "BCL2": "B cell survival (GO:0043389)",
    "CD40": "B cell activation (GO:0042113)",
    "IL4": "B cell differentiation (GO:0030183)",
    "IFNG": "Proinflammatory response (GO:0006954)",
    "IRF4": "B cell maturation (GO:0042114)",
    "CXCR4": "Leukocyte migration (GO:0050900)",
}


# ---------------------------------------------------------------- R's RNG, in NumPy -------
class RStream:
    """R's default generator after set.seed(seed): one uniform at a time, as unif_rand()."""

    def __init__(self, seed):
        s = seed & 0xFFFFFFFF
        for _ in range(50):                      # set.seed() scrambling
            s = (69069 * s + 1) & 0xFFFFFFFF
        words = []
        for _ in range(625):
            s = (69069 * s + 1) & 0xFFFFFFFF
            words.append(s)
        key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's mti slot, reset to 624
        self.rs = np.random.RandomState()
        self.rs.set_state(("MT19937", key, 624, 0, 0.0))
        self.used = 0

    def unif(self):
        w = float(self.rs.randint(0, 2**32, dtype=np.uint64))
        u = w * 2.3283064365386963e-10
        self.used += 1
        i32 = 2.328306437080797e-10
        if u <= 0.0:
            return 0.5 * i32
        if 1.0 - u <= 0.0:
            return 1.0 - 0.5 * i32
        return u

    def unif_index(self, dn):
        """R_unif_index(dn) (R >= 3.6 'Rejection'): rbits(ceil(log2 dn)) until below dn."""
        bits = int(np.ceil(np.log2(dn)))
        while True:
            v = 0
            n = 0
            while n <= bits:                     # one 16-bit chunk per uniform
                v = 65536 * v + int(np.floor(self.unif() * 65536))
                n += 16
            v &= (1 << bits) - 1
            if v < dn:
                return v

    def sample(self, x, size):
        """sample(x, size, replace = TRUE)."""
        return [x[self.unif_index(len(x))] for _ in range(size)]

    def norm(self):
        """rnorm() 'Inversion': two uniforms, BIG = 2^27, then qnorm."""
        big = 134217728.0
        u = self.unif()
        u = (int(big * u) + self.unif()) / big
        return float(qnorm(u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


# ---------------------------------------------------------------- the recipe ---------------
def generate():
    r = RStream(SEED)
    pos = {}
    pos["Chromosome"] = r.used
    chrom = r.sample(CHROMOSOMES, N)
    pos["Start_Position"] = r.used
    start = [1 + i for i in (r.unif_index(250000000) for _ in range(N))]
    pos["End_Position"] = r.used
    width = [200 + i for i in (r.unif_index(301) for _ in range(N))]
    end = [s + w for s, w in zip(start, width)]
    pos["log2_Fold_Change"] = r.used
    fc = [-1.2 + 0.8 * r.norm() for _ in range(N)]
    pos["FDR"] = r.used
    fdr = sorted(0.0 + 0.04 * r.unif() for _ in range(N))
    pos["Nearest_Gene"] = r.used
    gene = r.sample(GENES, N)
    pos["end"] = r.used
    go = [GO_TERMS[g] for g in gene]
    return dict(Chromosome=chrom, Start_Position=start, End_Position=end, log2_Fold_Change=fc,
                FDR=fdr, Nearest_Gene=gene, GO_Term=go), pos


def signif2(x):
    """R's signif(x, 2) for these positive values."""
    return float(f"{x:.1e}")


def main():
    with open(DATA, newline="", encoding="utf-8") as fh:
        pub = list(csv.DictReader(fh))
    gen, pos = generate()

    rows, ok = [], {}
    columns = ["Chromosome", "Start_Position", "End_Position", "log2_Fold_Change", "FDR",
               "Nearest_Gene", "GO_Term"]
    for c in columns:
        ok[c] = 0
    for i, p in enumerate(pub):
        out = {"Rank": p["Rank"], "csv_row": i + 2}
        for c in columns:
            g = gen[c][i]
            if c in ("Chromosome", "Nearest_Gene", "GO_Term"):
                out[f"{c}_published"], out[f"{c}_generated"], out[f"{c}_diff"] = p[c], g, ""
                hit = p[c] == g
            elif c in ("Start_Position", "End_Position"):
                d = int(p[c]) - g
                out[f"{c}_published"], out[f"{c}_generated"] = p[c], str(g)
                out[f"{c}_diff"] = "0" if d == 0 else f"{d:.2e}"
                hit = d == 0
            else:
                v = float(p[c])
                d = v - g
                out[f"{c}_published"], out[f"{c}_generated"] = p[c], repr(g)
                out[f"{c}_diff"] = "0" if d == 0 else f"{d:.2e}"
                printed = round(g, 2) if c == "log2_Fold_Change" else signif2(g)
                hit = printed == v
            ok[c] += hit
        rows.append(out)

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    rank_ok = sum(int(p["Rank"]) == i + 1 for i, p in enumerate(pub))
    print(f"Supplementary Material 5: {len(pub)} rows, R set.seed({SEED}), one stream")
    print(f"  {'column':<18} {'reproduced':>10}   uniforms used")
    for k, c in enumerate(columns):
        nxt = pos[columns[k + 1]] if k + 1 < len(columns) - 1 else pos["end"]
        span = "(fixed term per gene)" if c == "GO_Term" else f"{pos[c]}-{nxt - 1}"
        print(f"  {c:<18} {ok[c]:>4} of {len(pub):<4} {span}")
    print(f"  {'Rank':<18} {rank_ok:>4} of {len(pub):<4} (1 to 50)")
    drawn = ["Chromosome", "Start_Position", "End_Position", "log2_Fold_Change", "FDR", "Nearest_Gene"]
    n_ok = sum(ok[c] for c in drawn)
    n_all = sum(ok.values()) + rank_ok
    print(f"All 8 columns: {n_all} of {8 * len(pub)} cells equal the program's output.")
    print(f"{n_ok} of {6 * len(pub)} drawn cells reproduced by R set.seed({SEED}).")
    return 0 if n_ok == 6 * len(pub) and n_all == 8 * len(pub) else 1


if __name__ == "__main__":
    sys.exit(main())
