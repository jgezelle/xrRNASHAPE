#!/usr/bin/env python3
"""
06b_stall_windows.py - DMS reactivity in the xrRNA window at each Xrn1 stall site.

IDEA
  Xrn1 degrades 5'->3' and stops at the 5' edge of an xrRNA fold, so the structure should sit at
  the mapped stall site and ~80 nt downstream. This script takes that window for every passing
  stall, checks that it is covered, asks whether it looks more structured than the rest of the
  same RNA, and clusters windows by their reactivity pattern position by position from the stall.

STEPS
  1. Stalls: rows of the peak table with empty `fail_reasons` whose `accession` has a profile.
     `stall_position` is a 0-based index into the reference, i.e. profile Nucleotide =
     stall_position + 1 (checked against `downstream_seq`). Stalls closer than --merge-within nt
     in the same reference are merged (the one with the highest meta_z is kept).
  2. Window: offsets -upstream .. +downstream from the stall (default 0..80 = 81 nt).
     Kept if >= --min-window-cov of its positions have >= --min-depth reads in BOTH modified and
     control. Positions past the end of the reference count as uncovered.
  3. Features (A/C, HQ positions; same definitions as 06_cluster_profiles.py) inside the window and,
     for comparison, over the rest of the same RNA outside all its windows.
  4. Landscape: normalized A/C reactivity at each offset (G/U and low-depth positions empty),
     smoothed with a centered running mean of --smooth nt. Distance between two windows =
     1 - Pearson correlation over offsets where both have values (at least 30). Average-linkage
     hierarchical clustering; k from silhouette (2-8) unless --k is given.
  5. CM class: the Infernal class with the smallest E-value among the window's peak rows
     (`*.cm_hit` columns hold E-values; empty = no hit), else 'none'.
  6. CM similarity: for each CM class, the mean landscape distance between its windows, compared
     with the same number of windows drawn at random (--permutations shuffles of the CM labels).
     A low p means windows of that class share a reactivity pattern. This does not depend on the
     clustering.

USAGE
  python3 06b_stall_windows.py --profiles <ShapeMapper run folder> --peaks <peak table .xlsx/.csv/.tsv> \
      --out <folder> [--min-depth 2000] [--min-window-cov 0.7] [--upstream 0] [--downstream 80] \
      [--merge-within 10] [--smooth 5] [--k N] [--permutations 2000] [--seed 1]

OUTPUTS (in --out)
  windows.tsv            every stall window: RNA, stall, Nucleotide range (1-based), coverage,
                         CM class/E-value, kept or not and why
  window_features.tsv    kept windows: features inside the window and outside it (same RNA)
  window_clusters.tsv    kept windows: cluster, CM class, window features
  landscapes.tsv         smoothed A/C reactivity per window (rows) and offset (columns)
  cm_vs_cluster.tsv      CM class x cluster counts
  cm_similarity.tsv      per CM class: within-class landscape distance vs permutation null
  window_vs_outside.tsv  paired comparison of features, window vs rest of RNA
  silhouette.tsv         silhouette score per k
  window_vs_outside.png  window vs rest-of-RNA, per feature
  landscape_heatmap.png  windows (rows, clustered) x offset from stall, with cluster and CM bars
  cluster_landscapes.png median landscape per cluster
  cm_landscapes.png      median landscape per CM class, with the shared-pattern p-value
  run_info.txt           settings used

REQUIRES  python3 with numpy, pandas, scipy, matplotlib (+ openpyxl to read .xlsx)
"""
import argparse, glob, os, re, sys
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import squareform
from scipy.stats import spearmanr, wilcoxon
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

FEATURES = ["mean_rate", "gini", "frac_high", "frac_low", "log2_A_over_C", "lag1_corr"]
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"]
CM_COLORS = {"Class1a": "#e87ba4", "Class1b": "#008300", "Class2": "#4a3aa7", "cl3": "#e34948",
             "cl4": "#eda100", "none": "#e4e3df"}
INK, INK2, MUTED, SURF = "#0b0b0b", "#52514e", "#898781", "#fcfcfb"


def short_cm(col):
    m = re.search(r"Class_(\w+?)_xrRNA", col)
    if m:
        return "Class" + m.group(1)
    return col.split(".")[0].split("_")[0]


def gini(x):
    x = np.sort(np.clip(np.asarray(x, float), 0, None))
    if len(x) == 0 or x.sum() == 0:
        return np.nan
    n = len(x)
    return (2 * np.sum(np.arange(1, n + 1) * x) / (n * x.sum())) - (n + 1) / n


def features(p, mask, min_depth):
    """Features over the rows of profile p selected by boolean mask."""
    seq = p.Sequence.str.upper().str.replace("T", "U")
    ok = (p.Modified_effective_depth >= min_depth) & (p.Untreated_effective_depth >= min_depth)
    hq = mask & ok & p.Norm_profile.notna()
    ac = hq & seq.isin(["A", "C"])
    norm = p.Norm_profile[ac]
    rate = (p.Modified_rate - p.Untreated_rate)[ac]
    a = p.Norm_profile[hq & (seq == "A")]; c = p.Norm_profile[hq & (seq == "C")]
    lag = spearmanr(norm.values[:-1], norm.values[1:])[0] if len(norm) >= 15 else np.nan
    a_c = np.log2(a.median() / c.median()) if len(a) and len(c) and a.median() > 0 and c.median() > 0 else np.nan
    return dict(n_AC=int(ac.sum()), mean_rate=rate.mean() if len(rate) else np.nan, gini=gini(norm),
                frac_high=(norm > 0.85).mean() if len(norm) else np.nan,
                frac_low=(norm < 0.40).mean() if len(norm) else np.nan,
                log2_A_over_C=a_c, lag1_corr=lag)


def nan_running_mean(v, w):
    if w <= 1:
        return v.copy()
    out = np.full_like(v, np.nan); h = w // 2
    for i in range(len(v)):
        seg = v[max(0, i - h): i + h + 1]
        if np.isfinite(seg).any():
            out[i] = np.nanmean(seg)
    return out


def corr_distance(L, min_overlap=30):
    n = len(L); D = np.ones((n, n))
    for i in range(n):
        D[i, i] = 0.0
        for j in range(i + 1, n):
            m = np.isfinite(L[i]) & np.isfinite(L[j])
            if m.sum() >= min_overlap and np.std(L[i][m]) > 0 and np.std(L[j][m]) > 0:
                D[i, j] = D[j, i] = 1 - np.corrcoef(L[i][m], L[j][m])[0, 1]
    return D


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


def read_table(path):
    if path.endswith((".xlsx", ".xls")):
        return pd.read_excel(path)
    return pd.read_csv(path, sep="\t" if path.endswith(".tsv") else ",")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--profiles", required=True)
    ap.add_argument("--peaks", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-depth", type=int, default=2000)
    ap.add_argument("--min-window-cov", type=float, default=0.7)
    ap.add_argument("--upstream", type=int, default=0)
    ap.add_argument("--downstream", type=int, default=80)
    ap.add_argument("--merge-within", type=int, default=10)
    ap.add_argument("--smooth", type=int, default=5)
    ap.add_argument("--k", type=int, default=None)
    ap.add_argument("--permutations", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    W = args.upstream + args.downstream + 1
    offsets = np.arange(-args.upstream, args.downstream + 1)

    # profiles
    run = os.path.basename(os.path.normpath(args.profiles))
    files = glob.glob(os.path.join(args.profiles, "*_profile.txt"))
    names = {re.sub(rf"^{re.escape(run)}_(.*)_profile\.txt$", r"\1", os.path.basename(f)): f for f in files}
    if not names:
        sys.exit(f"No *_profile.txt files in {args.profiles}")

    # 1. stalls
    pk = read_table(args.peaks)
    pk = pk[pk["fail_reasons"].isna()].copy()
    pk["rna"] = pk["accession"].str.replace("|", "_", regex=False)
    n_pass = len(pk); pk = pk[pk.rna.isin(names)]
    cm_cols = [c for c in pk.columns if c.endswith(".cm_hit")]
    E = pk[cm_cols].apply(pd.to_numeric, errors="coerce")
    pk["cm_evalue"] = E.min(axis=1)
    pk["cm_class"] = [short_cm(E.columns[np.nanargmin(r)]) if np.isfinite(r).any() else "none"
                      for r in E.to_numpy(dtype=float)]
    pk = pk.sort_values("meta_z", ascending=False)
    stalls = []
    for rna, g in pk.groupby("rna"):
        kept = []
        for _, r in g.iterrows():          # strongest first
            if all(abs(r.stall_position - k["stall_position"]) > args.merge_within for k in kept):
                rows = g[(g.stall_position - r.stall_position).abs() <= args.merge_within]
                cmr = rows.loc[rows.cm_evalue.idxmin()] if rows.cm_evalue.notna().any() else None
                kept.append(dict(rna=rna, stall_position=int(r.stall_position), meta_z=r.meta_z,
                                 n_peak_rows=len(rows),
                                 cm_class=cmr.cm_class if cmr is not None else "none",
                                 cm_evalue=cmr.cm_evalue if cmr is not None else np.nan))
        stalls += kept
    st = pd.DataFrame(stalls)
    print(f"{n_pass} passing peak rows; {len(st)} distinct stall windows in {st.rna.nunique()} RNAs with profiles "
          f"(stalls within {args.merge_within} nt merged)")

    # 2-4. windows
    recs, land, feat_rows = [], {}, []
    profiles = {}
    for rna, g in st.groupby("rna"):
        p = pd.read_csv(names[rna], sep="\t"); profiles[rna] = p
        L = len(p); idx = np.arange(L)
        ok = ((p.Modified_effective_depth >= args.min_depth) & (p.Untreated_effective_depth >= args.min_depth)).values
        in_any = np.zeros(L, bool)
        for _, s in g.iterrows():
            lo, hi = s.stall_position - args.upstream, s.stall_position + args.downstream
            in_any |= (idx >= lo) & (idx <= hi)
        outside = features(p, pd.Series(~in_any), args.min_depth)
        seq = p.Sequence.str.upper().str.replace("T", "U").values
        for _, s in g.iterrows():
            lo, hi = s.stall_position - args.upstream, s.stall_position + args.downstream
            pos = np.arange(lo, hi + 1)
            inside = (pos >= 0) & (pos < L)
            cov = ok[pos[inside]].sum() / W
            wid = f"{rna}@{s.stall_position}"
            rec = dict(window=wid, rna=rna, stall_position=s.stall_position,
                       nt_start=max(lo, 0) + 1, nt_end=min(hi, L - 1) + 1, truncated=bool((~inside).any()),
                       frac_covered=round(float(cov), 3), meta_z=s.meta_z, cm_class=s.cm_class,
                       cm_evalue=s.cm_evalue, kept=cov >= args.min_window_cov,
                       reason="" if cov >= args.min_window_cov else f"coverage {cov:.2f} < {args.min_window_cov}")
            recs.append(rec)
            if not rec["kept"]:
                continue
            mask = pd.Series((idx >= lo) & (idx <= hi))
            fin = features(p, mask, args.min_depth)
            feat_rows.append({"window": wid, "rna": rna, "cm_class": s.cm_class,
                              **{f"win_{k}": v for k, v in fin.items()},
                              **{f"out_{k}": v for k, v in outside.items()}})
            v = np.full(W, np.nan)
            for j, q in enumerate(pos):
                if 0 <= q < L and ok[q] and seq[q] in ("A", "C") and np.isfinite(p.Norm_profile.iat[q]):
                    v[j] = p.Norm_profile.iat[q]
            land[wid] = nan_running_mean(v, args.smooth)
    win = pd.DataFrame(recs).sort_values(["rna", "stall_position"])
    win.to_csv(f"{args.out}/windows.tsv", sep="\t", index=False, float_format="%.4g")
    F = pd.DataFrame(feat_rows)
    F.to_csv(f"{args.out}/window_features.tsv", sep="\t", index=False, float_format="%.4g")
    print(f"windows kept (>= {args.min_window_cov:.0%} of {W} nt at >= {args.min_depth} reads): "
          f"{int(win.kept.sum())} of {len(win)}, in {F.rna.nunique()} RNAs")
    print("CM class of kept windows: " + ", ".join(f"{k} {v}" for k, v in F.cm_class.value_counts().items()))

    # window vs outside
    print("\nWindow vs rest of the same RNA (paired, windows with enough A/C outside):")
    cmp_rows = []
    for f in ["gini", "frac_low", "frac_high", "mean_rate"]:
        m = F[[f"win_{f}", f"out_{f}"]].dropna()
        m = m[F.loc[m.index, "out_n_AC"] >= 20]
        stat = wilcoxon(m[f"win_{f}"], m[f"out_{f}"]) if len(m) >= 10 else None
        diff = (m[f"win_{f}"] - m[f"out_{f}"]).median()
        cmp_rows.append(dict(feature=f, n=len(m), median_window=m[f"win_{f}"].median(),
                             median_outside=m[f"out_{f}"].median(), median_diff=diff,
                             frac_window_higher=(m[f"win_{f}"] > m[f"out_{f}"]).mean(),
                             wilcoxon_p=stat.pvalue if stat else np.nan))
    cmp_df = pd.DataFrame(cmp_rows)
    cmp_df.to_csv(f"{args.out}/window_vs_outside.tsv", sep="\t", index=False, float_format="%.4g")
    print(cmp_df.to_string(index=False, formatters={"wilcoxon_p": "{:.2e}".format,
          **{c: "{:.3f}".format for c in ["median_window", "median_outside", "median_diff", "frac_window_higher"]}}))

    # cluster landscapes
    ids = list(land); Lm = np.vstack([land[i] for i in ids])
    pd.DataFrame(Lm, index=ids, columns=[f"o{o:+d}" for o in offsets]).to_csv(
        f"{args.out}/landscapes.tsv", sep="\t", float_format="%.4g")
    D = corr_distance(Lm)
    link = linkage(squareform(D, checks=False), method="average")
    sil = {k: silhouette(D, fcluster(link, k, "maxclust")) for k in range(2, 9)}
    pd.Series(sil, name="silhouette").rename_axis("k").to_csv(f"{args.out}/silhouette.tsv", sep="\t")
    k = args.k or max(sil, key=sil.get)
    cl = fcluster(link, k, "maxclust")
    print("\nsilhouette by k: " + ", ".join(f"{kk}:{v:.2f}" for kk, v in sil.items()) + f"  -> using k={k}")
    if sil[k] < 0.25:
        print("  note: best silhouette < 0.25 = no clear cluster structure; treat clusters as a way to "
              "order the heatmap, not as distinct groups. See cm_similarity.tsv.")
    C = F.set_index("window").loc[ids].copy(); C["cluster"] = cl

    # do windows of the same CM class have similar landscapes? (permutation test, no clustering needed)
    rng = np.random.default_rng(args.seed); lab = C.cm_class.values
    def within(labels, c):
        ii = np.where(labels == c)[0]
        return D[np.ix_(ii, ii)][np.triu_indices(len(ii), 1)].mean()
    sim = []
    for c in sorted(set(lab)):
        nc = int((lab == c).sum())
        if nc < 3:
            continue
        obs = within(lab, c)
        null = np.array([within(rng.permutation(lab), c) for _ in range(args.permutations)])
        sim.append(dict(cm_class=c, n_windows=nc, mean_within_distance=obs, null_mean=null.mean(),
                        p_value=((null <= obs).sum() + 1) / (len(null) + 1)))
    sim = pd.DataFrame(sim)
    sim.to_csv(f"{args.out}/cm_similarity.tsv", sep="\t", index=False, float_format="%.4g")
    print("\nSame-CM-class windows more similar than random? (distance = 1 - r; lower = more similar)")
    print(sim.to_string(index=False, formatters={"mean_within_distance": "{:.3f}".format,
          "null_mean": "{:.3f}".format, "p_value": "{:.4f}".format}))
    C.reset_index().to_csv(f"{args.out}/window_clusters.tsv", sep="\t", index=False, float_format="%.4g")
    tab = pd.crosstab(C.cm_class, C.cluster); tab.to_csv(f"{args.out}/cm_vs_cluster.tsv", sep="\t")
    print("\nCM class x cluster:\n" + tab.to_string())

    # figures
    style()
    # (a) window vs outside
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.6))
    for ax, f in zip(axes, ["gini", "frac_low", "frac_high", "mean_rate"]):
        m = F[(F.out_n_AC >= 20)].dropna(subset=[f"win_{f}", f"out_{f}"])
        hit = m.cm_class != "none"
        ax.scatter(m.loc[~hit, f"out_{f}"], m.loc[~hit, f"win_{f}"], s=16, color=COLORS[1], edgecolor=SURF,
                   linewidth=0.5, label="no CM hit")
        ax.scatter(m.loc[hit, f"out_{f}"], m.loc[hit, f"win_{f}"], s=16, color=COLORS[0], edgecolor=SURF,
                   linewidth=0.5, label="CM hit")
        lo = min(m[f"out_{f}"].min(), m[f"win_{f}"].min()); hi = max(m[f"out_{f}"].max(), m[f"win_{f}"].max())
        ax.plot([lo, hi], [lo, hi], color=MUTED, lw=1, ls="--")
        r = cmp_df.set_index("feature").loc[f]
        ax.set_title(f); ax.set_xlabel("rest of RNA"); ax.set_ylabel("stall window")
        ax.text(0.03, 0.97, f"window higher in {r.frac_window_higher:.0%}\np = {r.wilcoxon_p:.1e}",
                transform=ax.transAxes, va="top", fontsize=8, color=INK2,
                bbox=dict(boxstyle="round,pad=0.2", fc=SURF, ec="none", alpha=0.9), zorder=5)
    axes[0].legend(frameon=False, fontsize=8, loc="lower right", labelcolor=INK2)
    fig.suptitle("Stall window vs the rest of the same RNA (A/C, HQ positions); dashed = equal",
                 x=0.01, ha="left", fontsize=11, fontweight="bold", color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig(f"{args.out}/window_vs_outside.png", dpi=200); plt.close(fig)

    # (b) heatmap
    dn = dendrogram(link, no_plot=True); order = dn["leaves"]
    fig = plt.figure(figsize=(10, max(6, 0.06 * len(ids) + 2)))
    axd = fig.add_axes([0.02, 0.08, 0.11, 0.84]); axh = fig.add_axes([0.24, 0.08, 0.62, 0.84])
    axc = fig.add_axes([0.88, 0.35, 0.015, 0.3])
    dendrogram(link, orientation="left", no_labels=True, ax=axd, color_threshold=0, above_threshold_color=MUTED)
    axd.axis("off")
    M = Lm[order][::-1]
    cmap = plt.get_cmap("YlOrRd").copy(); cmap.set_bad("#e4e3df")
    im = axh.imshow(np.ma.masked_invalid(M), aspect="auto", cmap=cmap, vmin=0, vmax=1.5,
                    extent=(offsets[0] - 0.5, offsets[-1] + 0.5, len(ids) - 0.5, -0.5), interpolation="nearest")
    axh.set_yticks([]); axh.set_xlabel("offset from stall site (nt)")
    rows_cl = [cl[j] for j in order[::-1]]
    for i, j in enumerate(order[::-1]):
        band = "#d7d6d1" if sorted(set(cl)).index(cl[j]) % 2 == 0 else "#9a9893"
        axh.add_patch(plt.Rectangle((offsets[0] - 9.5, i - 0.5), 3.5, 1, color=band, clip_on=False))
        axh.add_patch(plt.Rectangle((offsets[0] - 5.5, i - 0.5), 3.5, 1, color=CM_COLORS.get(C.cm_class.iat[j], MUTED), clip_on=False))
    for c in sorted(set(cl)):             # cluster number at the middle of its band
        ii = [i for i, x in enumerate(rows_cl) if x == c]
        axh.text(offsets[0] - 11, np.mean(ii), str(c), ha="right", va="center", fontsize=8, color=INK2)
    axh.text(offsets[0] - 7.75, -1.5, "cluster", rotation=90, ha="center", va="bottom", fontsize=7, color=INK2)
    axh.text(offsets[0] - 3.75, -1.5, "CM", rotation=90, ha="center", va="bottom", fontsize=7, color=INK2)
    axh.set_title(f"{len(ids)} stall windows, smoothed A/C reactivity (gray = no data)")
    fig.colorbar(im, cax=axc, label="normalized reactivity")
    handles = [plt.Rectangle((0, 0), 1, 1, color=CM_COLORS[c]) for c in CM_COLORS if c in set(C.cm_class)]
    labs = [c for c in CM_COLORS if c in set(C.cm_class)]
    axh.legend(handles, labs, title="CM class", frameon=False, fontsize=7, title_fontsize=7,
               loc="upper left", bbox_to_anchor=(1.01, 1.0), labelcolor=INK2)
    fig.savefig(f"{args.out}/landscape_heatmap.png", dpi=200); plt.close(fig)

    # (c) mean landscape per cluster
    ks = sorted(set(cl)); ncol = min(4, len(ks)); nrow = int(np.ceil(len(ks) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 2.6 * nrow), sharey=True, squeeze=False)
    for ax, c in zip(axes.flat, ks):
        sub = Lm[cl == c]
        med = np.nanmedian(sub, axis=0); q1, q3 = np.nanpercentile(sub, [25, 75], axis=0)
        ax.fill_between(offsets, q1, q3, color=COLORS[(c - 1) % 8], alpha=0.25, lw=0)
        ax.plot(offsets, med, color=COLORS[(c - 1) % 8], lw=2)
        comp = C[C.cluster == c].cm_class.value_counts()
        ax.set_title(f"cluster {c} (n={len(sub)})")
        ax.text(0.98, 0.97, "\n".join(f"{i}: {v}" for i, v in comp.items()), transform=ax.transAxes,
                ha="right", va="top", fontsize=7, color=INK2)
        ax.set_xlabel("offset from stall (nt)")
    for ax in axes.flat[len(ks):]:
        ax.axis("off")
    for ax in axes[:, 0]:
        ax.set_ylabel("A/C reactivity\n(median, IQR)")
    fig.tight_layout(); fig.savefig(f"{args.out}/cluster_landscapes.png", dpi=200); plt.close(fig)

    # (d) median landscape per CM class
    classes = [c for c in CM_COLORS if c in set(C.cm_class)]
    simd = sim.set_index("cm_class") if len(sim) else None
    fig, axes = plt.subplots(1, len(classes), figsize=(3.2 * len(classes), 2.8), sharey=True, squeeze=False)
    for ax, c in zip(axes[0], classes):
        sub = Lm[C.cm_class.values == c]
        col = CM_COLORS[c] if c != "none" else MUTED
        if len(sub) >= 2:
            q1, q3 = np.nanpercentile(sub, [25, 75], axis=0)
            ax.fill_between(offsets, q1, q3, color=col, alpha=0.25, lw=0)
        ax.plot(offsets, np.nanmedian(sub, axis=0), color=col, lw=2)
        txt = f"n={len(sub)}"
        if simd is not None and c in simd.index:
            txt += f"\nshared pattern p={simd.loc[c, 'p_value']:.3g}"
        ax.text(0.98, 0.97, txt, transform=ax.transAxes, ha="right", va="top", fontsize=8, color=INK2)
        ax.set_title(c); ax.set_xlabel("offset from stall (nt)")
    axes[0][0].set_ylabel("A/C reactivity\n(median, IQR)")
    fig.suptitle("Stall-window reactivity by Infernal CM class", x=0.01, ha="left", fontsize=11,
                 fontweight="bold", color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.9)); fig.savefig(f"{args.out}/cm_landscapes.png", dpi=200); plt.close(fig)

    with open(f"{args.out}/run_info.txt", "w") as fh:
        for kk, vv in vars(args).items():
            fh.write(f"{kk}\t{vv}\n")
        fh.write(f"window_nt\t{W}\nk_used\t{k}\nn_windows_kept\t{len(ids)}\n")
    print(f"\nWrote results to {args.out}")


if __name__ == "__main__":
    main()
