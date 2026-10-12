#!/usr/bin/env python3
"""
06_cluster_profiles.py - group hit RNAs by their DMS reactivity "signature".

WHAT IT DOES
  1. Reads every ShapeMapper *_profile.txt in one run folder.
  2. Builds the working set: RNAs with >= --min-frac of nucleotides at >= --min-depth reads in
     BOTH modified and control (default: 50% at 2,000).
  3. For each RNA in the working set, summarizes its A/C reactivities (HQ positions only) into a
     few numbers (features, below). G/U are left out: their DMS signal here is ~5-10x weaker.
  4. Z-scores the features and clusters the RNAs (hierarchical, Ward linkage). The number of
     clusters is picked by silhouette score unless you set --k.
  5. Optional: --cm-table adds Infernal CM classes, cross-tabulated against the clusters.

WHY FEATURES INSTEAD OF COMPARING PROFILES POSITION BY POSITION
  The RNAs have different sequences and lengths (179-1,838 nt), so position 50 of one RNA has
  nothing to do with position 50 of another. Position-by-position comparison needs a shared
  coordinate system, e.g. aligning RNAs of the same CM family with Infernal's cmalign. That is a
  later step. Here each RNA is described by length-independent properties of its reactivity.

FEATURES (A/C nucleotides at HQ positions)
  mean_rate     mean(modified rate - control rate): absolute DMS signal. Comparable across RNAs
                because it is not normalized per RNA.
  gini          Gini index of normalized reactivity (negatives set to 0). High = a few very
                reactive positions and many protected ones (more structured); low = reactivity
                spread evenly (less structured). Used for this in DMS-MaPseq (Rouskin 2014).
  frac_high     fraction with normalized reactivity > 0.85 (conventional "high" cutoff)
  frac_low      fraction with normalized reactivity < 0.40 (conventional "low" cutoff)
  log2_A_over_C log2(median A / median C), normalized reactivity
  lag1_corr     Spearman correlation between each A/C position and the next A/C position along
                the RNA. Positive = reactive and protected stretches come in runs (as in helices
                and loops), not scattered.

USAGE
  python3 06_cluster_profiles.py \
      --profiles <ShapeMapper output folder with *_profile.txt> \
      --out <output folder> \
      [--min-depth 2000] [--min-frac 0.5] [--k N] [--cm-table rna_cm.tsv]

  --cm-table: TSV with columns 'rna' (the name in the profile file, after the run name) and
  'cm_class'. RNAs missing from it are labeled 'none'.

OUTPUTS (in --out)
  working_set.tsv     all RNAs: length, fraction covered, in_working_set
  clusters.tsv        working-set RNAs: features + cluster
  cluster_summary.tsv median of each feature per cluster, and size
  silhouette.tsv      silhouette score for each k tried
  clusters_pca.png    RNAs on the first two principal components, colored by cluster
  clusters_heatmap.png  z-scored features, RNAs ordered by the clustering tree
  cm_vs_cluster.tsv   (with --cm-table) counts of CM class x cluster
  run_info.txt        the settings used

REQUIRES  python3 with numpy, pandas, scipy, matplotlib
"""
import argparse, glob, os, re, sys
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import pdist, squareform
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FEATURES = ["mean_rate", "gini", "frac_high", "frac_low", "log2_A_over_C", "lag1_corr"]
# categorical colors, fixed order (validated for color-vision deficiency)
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"]
INK, INK2, MUTED, SURF = "#0b0b0b", "#52514e", "#898781", "#fcfcfb"


def gini(x):
    x = np.sort(np.clip(np.asarray(x, float), 0, None))
    if x.sum() == 0:
        return np.nan
    n = len(x)
    return (2 * np.sum(np.arange(1, n + 1) * x) / (n * x.sum())) - (n + 1) / n


def rna_name(path):
    # <run name>_<rna>_profile.txt -> <rna>; the run name is the folder name
    run = os.path.basename(os.path.dirname(path))
    return re.sub(rf"^{re.escape(run)}_(.*)_profile\.txt$", r"\1", os.path.basename(path))


def features_for(p, min_depth):
    seq = p.Sequence.str.upper().str.replace("T", "U")
    ok = (p.Modified_effective_depth >= min_depth) & (p.Untreated_effective_depth >= min_depth)
    hq = ok & p.Norm_profile.notna()
    ac = hq & seq.isin(["A", "C"])
    norm = p.Norm_profile[ac]
    rate = (p.Modified_rate - p.Untreated_rate)[ac]
    a = p.Norm_profile[hq & (seq == "A")]; c = p.Norm_profile[hq & (seq == "C")]
    lag = spearmanr(norm.values[:-1], norm.values[1:])[0] if len(norm) >= 20 else np.nan
    a_c = np.log2(a.median() / c.median()) if len(a) and len(c) and a.median() > 0 and c.median() > 0 else np.nan
    return dict(n_AC=int(ac.sum()), mean_rate=rate.mean(), gini=gini(norm),
                frac_high=(norm > 0.85).mean(), frac_low=(norm < 0.40).mean(),
                log2_A_over_C=a_c, lag1_corr=lag)


def silhouette(D, labels):
    s = []
    for i in range(len(labels)):
        same = labels == labels[i]
        if same.sum() <= 1:
            s.append(0.0); continue
        a = D[i, same].sum() / (same.sum() - 1)
        b = min(D[i, labels == k].mean() for k in set(labels) if k != labels[i])
        s.append((b - a) / max(a, b))
    return float(np.mean(s))


def style():
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK2,
        "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
        "figure.facecolor": SURF, "axes.facecolor": SURF, "axes.titlesize": 10,
        "axes.titleweight": "bold", "axes.titlecolor": INK, "axes.titlelocation": "left"})


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--profiles", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-depth", type=int, default=2000)
    ap.add_argument("--min-frac", type=float, default=0.5)
    ap.add_argument("--k", type=int, default=None, help="number of clusters (default: best silhouette, 2-8)")
    ap.add_argument("--cm-table", default=None)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    files = sorted(glob.glob(os.path.join(args.profiles, "*_profile.txt")))
    if not files:
        sys.exit(f"No *_profile.txt files in {args.profiles}")

    # 1-2. working set
    ws, feats = [], []
    for f in files:
        p = pd.read_csv(f, sep="\t")
        ok = (p.Modified_effective_depth >= args.min_depth) & (p.Untreated_effective_depth >= args.min_depth)
        rna = rna_name(f)
        keep = ok.mean() >= args.min_frac
        ws.append(dict(rna=rna, length=len(p), frac_covered=round(float(ok.mean()), 4), in_working_set=keep))
        if keep:
            feats.append(dict(rna=rna, length=len(p), frac_covered=float(ok.mean()), **features_for(p, args.min_depth)))
    ws = pd.DataFrame(ws); ws.to_csv(f"{args.out}/working_set.tsv", sep="\t", index=False)
    X = pd.DataFrame(feats).set_index("rna")
    dropped = X[X[FEATURES].isna().any(axis=1)].index.tolist()
    X = X.dropna(subset=FEATURES)
    print(f"{len(files)} RNAs; working set {int(ws.in_working_set.sum())} "
          f"(>= {args.min_frac:.0%} of nts at >= {args.min_depth} reads in mod and ctl)")
    if dropped:
        print(f"  {len(dropped)} left out for too few A/C positions to compute features: {', '.join(dropped)}")

    # 3-4. cluster
    Z = (X[FEATURES] - X[FEATURES].mean()) / X[FEATURES].std(ddof=0)
    link = linkage(Z.values, method="ward")
    D = squareform(pdist(Z.values))
    sil = {k: silhouette(D, fcluster(link, k, "maxclust")) for k in range(2, 9)}
    pd.Series(sil, name="silhouette").rename_axis("k").to_csv(f"{args.out}/silhouette.tsv", sep="\t")
    k = args.k or max(sil, key=sil.get)
    X["cluster"] = fcluster(link, k, "maxclust")
    print("silhouette by k: " + ", ".join(f"{kk}:{v:.2f}" for kk, v in sil.items()) + f"  -> using k={k}")

    if args.cm_table:
        cm = pd.read_csv(args.cm_table, sep="\t", dtype=str).set_index("rna")["cm_class"]
        X["cm_class"] = cm.reindex(X.index).fillna("none")
        tab = pd.crosstab(X.cm_class, X.cluster)
        tab.to_csv(f"{args.out}/cm_vs_cluster.tsv", sep="\t")
        print("\nCM class x cluster:\n" + tab.to_string())

    X.reset_index().to_csv(f"{args.out}/clusters.tsv", sep="\t", index=False, float_format="%.4g")
    summ = X.groupby("cluster")[FEATURES].median()
    summ.insert(0, "n_rna", X.groupby("cluster").size())
    summ.to_csv(f"{args.out}/cluster_summary.tsv", sep="\t", float_format="%.3g")
    print("\nPer-cluster medians:\n" + summ.round(3).to_string())

    # figures
    style()
    U, S, Vt = np.linalg.svd(Z.values, full_matrices=False)
    pcs = U[:, :2] * S[:2]; var = S ** 2 / np.sum(S ** 2)
    fig, ax = plt.subplots(figsize=(6.5, 5))
    for c in sorted(X.cluster.unique()):
        m = (X.cluster == c).values
        ax.scatter(pcs[m, 0], pcs[m, 1], s=28, color=COLORS[(c - 1) % len(COLORS)], edgecolor=SURF,
                   linewidth=0.8, label=f"cluster {c} (n={m.sum()})")
    sx = 0.75 * np.abs(pcs[:, 0]).max() / np.abs(Vt[0]).max()
    sy = 0.75 * np.abs(pcs[:, 1]).max() / np.abs(Vt[1]).max()
    for j, f in enumerate(FEATURES):   # feature loadings, scaled to fit inside the plot
        vx, vy = Vt[0, j] * sx, Vt[1, j] * sy
        ax.annotate("", xy=(vx, vy), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=MUTED, lw=1))
        ax.text(vx * 1.08, vy * 1.08, f, fontsize=8, color=INK2, ha="left" if vx >= 0 else "right",
                va="bottom" if vy >= 0 else "top", bbox=dict(boxstyle="round,pad=0.15", fc=SURF, ec="none", alpha=0.85))
    tips = np.c_[Vt[0] * sx, Vt[1] * sy] * 1.25
    allx = np.r_[pcs[:, 0], tips[:, 0]]; ally = np.r_[pcs[:, 1], tips[:, 1]]
    ax.set_xlim(allx.min() - 0.3, allx.max() + 0.3); ax.set_ylim(ally.min() - 0.3, ally.max() + 0.3)
    ax.set_xlabel(f"PC1 ({var[0]:.0%} of variance)"); ax.set_ylabel(f"PC2 ({var[1]:.0%} of variance)")
    ax.set_title(f"{len(X)} RNAs by A/C reactivity features (k={k})")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK2, loc="best")
    fig.tight_layout(); fig.savefig(f"{args.out}/clusters_pca.png", dpi=200); plt.close(fig)

    fig = plt.figure(figsize=(8, 9))
    axd = fig.add_axes([0.06, 0.08, 0.16, 0.84]); axh = fig.add_axes([0.24, 0.08, 0.6, 0.84])
    axc = fig.add_axes([0.86, 0.3, 0.025, 0.4])
    dn = dendrogram(link, orientation="left", no_labels=True, ax=axd, color_threshold=0,
                    above_threshold_color=MUTED)
    axd.axis("off")
    order = dn["leaves"]
    im = axh.imshow(Z.values[order][::-1], aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5,
                    interpolation="nearest")
    axh.set_xticks(range(len(FEATURES))); axh.set_xticklabels(FEATURES, rotation=30, ha="right")
    axh.set_yticks([])
    cl = X.cluster.values[order][::-1]
    for i, c in enumerate(cl):
        axh.add_patch(plt.Rectangle((-1.0, i - 0.5), 0.45, 1, color=COLORS[(c - 1) % len(COLORS)], clip_on=False))
    axh.set_title(f"Features (z-scored), RNAs ordered by clustering; color bar = cluster")
    fig.colorbar(im, cax=axc, label="z-score")
    fig.savefig(f"{args.out}/clusters_heatmap.png", dpi=200); plt.close(fig)

    with open(f"{args.out}/run_info.txt", "w") as fh:
        fh.write(f"profiles\t{os.path.abspath(args.profiles)}\nmin_depth\t{args.min_depth}\n"
                 f"min_frac\t{args.min_frac}\nk\t{k}\nk_chosen_by\t{'user' if args.k else 'silhouette'}\n"
                 f"features\t{','.join(FEATURES)}\nlinkage\tward on z-scored features\n"
                 f"cm_table\t{args.cm_table}\nn_rna\t{len(X)}\n")
    print(f"\nWrote results to {args.out}")


if __name__ == "__main__":
    main()
