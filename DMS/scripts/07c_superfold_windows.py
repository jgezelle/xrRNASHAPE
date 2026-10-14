#!/usr/bin/env python3
"""07c_superfold_windows.py - step 07c: stall windows vs background, from SuperFold whole-RNA folds.

For every RNA folded in 07b, reads the per-nucleotide Shannon entropy (results/shannon_*.txt), the
A/C reactivity that went in (maps/<rna>.map), and SuperFold's low-SHAPE/low-entropy regions
(results/regions/region_*_<i>_<j>.ct). The stall windows come from step 06b (windows.tsv, kept ones;
window = stall site .. +80 nt).

Low reactivity / low entropy ("lowSS"), as in SuperFold (Siegfried et al. 2014): reactivity and
entropy each smoothed with a centered 51-nt median (missing data ignored), both below that RNA's
median, in runs >= 40 nt. Computed here as well as read from SuperFold, because SuperFold treats
missing (G/U) positions as high reactivity, which can break up its regions when G/U are masked.

Main comparison: each stall window vs the rest of the same RNA (paired Wilcoxon), for
    mean_entropy     window mean Shannon entropy (lower = better-defined structure)
    mean_entropy_covered  the same, only within the RNA's data span (first to last nt with reactivity)
    frac_lowSS       fraction of the window in low-reactivity/low-entropy regions (own call)
    frac_sf_region   fraction in SuperFold's (expanded) regions
    mean_reactivity  mean A/C reactivity (pulled up by a few very reactive nts)
    median_reactivity, frac_low_reactivity (A/C below 0.3): less sensitive to outliers
All windows count as Xrn1 hits; CM hit vs none is reported as a secondary split.
(Background 2, library RNAs that were not Xrn1 hits, needs profiles for those RNAs; not yet.)

Outputs in --out:
    window_summary.tsv          per window: inside/outside values, CM class, taxonomy
    window_vs_outside.tsv       paired tests, all windows and by CM hit / no hit
    cm_vs_none.tsv              window values, CM hit vs no hit (Mann-Whitney)
    per_nt.tsv                  per nt: reactivity, entropy, smoothed values, lowSS, in_window, in_sf_region
    rna_summary.tsv             per RNA: folded?, n windows, median entropy, fraction lowSS
    entropy_drop.tsv, entropy_drop_per_window.tsv   with --nodata: how much the DMS data lower
                                entropy in each window vs the rest of its RNA, paired Wilcoxon
    run_info.txt
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import warnings
warnings.filterwarnings("ignore", message="Mean of empty slice")     # windows without A/C data
import pandas as pd
from scipy.stats import mannwhitneyu, wilcoxon

SMOOTH = 51       # centered window for the medians (SuperFold: movingWindow degree 25)
MIN_RUN = 40      # minimum lowSS region length (SuperFold: selectCutsites minlength=40)


def read_two_col(f):
    d = pd.read_csv(f, sep=r"\s+", header=None, usecols=[0, 1], names=["nt", "v"], comment="#")
    return d.set_index("nt").v


def runs_at_least(mask, n):
    out = np.zeros_like(mask)
    i = 0
    while i < len(mask):
        if mask[i]:
            j = i
            while j < len(mask) and mask[j]:
                j += 1
            if j - i >= n:
                out[i:j] = True
            i = j
        else:
            i += 1
    return out


def load_rna(rna, s07):
    res = os.path.join(s07, "superfold", rna, "results")
    sh = glob.glob(os.path.join(res, "shannon_*.txt"))
    if not sh:
        return None
    m = pd.read_csv(os.path.join(s07, "maps", f"{rna}.map"), sep="\t", header=None,
                    names=["nt", "react", "err", "base"])
    ent = read_two_col(sh[0])
    d = pd.DataFrame({"nt": m.nt, "base": m.base,
                      "reactivity": m.react.where(m.react > -500)})
    d["entropy"] = ent.reindex(d.nt).values
    d["react_smooth"] = d.reactivity.rolling(SMOOTH, center=True, min_periods=5).median()
    d["entropy_smooth"] = d.entropy.rolling(SMOOTH, center=True, min_periods=5).median()
    low = ((d.react_smooth < d.reactivity.median()) & (d.entropy_smooth < d.entropy.median())).values
    d["lowSS"] = runs_at_least(low, MIN_RUN)
    # SuperFold's region step finished only if it wrote region files (see 07b; its crash happens
    # exactly when an RNA has no region, and the shannonShape pdf can exist even after a crash)
    sf_regions_ok = bool(glob.glob(os.path.join(res, "regions", "region_*.ct")))
    d["in_sf_region"] = 0.0 if sf_regions_ok else np.nan     # 1 = inside a SuperFold region
    for f in (glob.glob(os.path.join(res, "regions", "region_*.ct")) if sf_regions_ok else []):
        mm = re.search(r"_(\d+)_(\d+)\.ct$", f)
        if mm:
            i, j = int(mm.group(1)), int(mm.group(2))
            d.loc[(d.nt >= i) & (d.nt <= j), "in_sf_region"] = 1.0
    d.insert(0, "rna", rna)
    return d


def summarize(x):
    cov = x[x.in_data_span]
    return dict(mean_entropy=x.entropy.mean(), mean_entropy_covered=cov.entropy.mean(), frac_lowSS=x.lowSS.mean(),
                frac_sf_region=x.in_sf_region.astype(float).mean(), mean_reactivity=x.reactivity.mean(),
                median_reactivity=x.reactivity.median(), frac_low_reactivity=(x.reactivity.dropna() < 0.3).mean(),
                n_nt=len(x), n_react=int(x.reactivity.notna().sum()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--s07", required=True, help="step 07 folder (maps/, rnas.txt, superfold/)")
    ap.add_argument("--windows", required=True, help="06b windows.tsv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--upstream", type=int, default=0)
    ap.add_argument("--downstream", type=int, default=80)
    ap.add_argument("--nodata", default=None,
                    help="window_summary.tsv of the sequence-only run (07c on the md2000_nodata folder); "
                         "adds entropy_drop.tsv: how much the data lower entropy in each window vs the rest")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    rnas = [r.strip() for r in open(os.path.join(args.s07, "rnas.txt")) if r.strip()]
    W = pd.read_csv(args.windows, sep="\t")
    W = W[W.kept.astype(str).str.lower() == "true"].reset_index(drop=True)

    per_nt, rsum, missing = [], [], []
    for rna in rnas:
        d = load_rna(rna, args.s07)
        if d is None:
            missing.append(rna); rsum.append(dict(rna=rna, folded=False)); continue
        d["in_window"] = False
        # data span: first to last nucleotide with reactivity. Outside it (RNA ends without reads)
        # the fold is unconstrained, so entropy there says nothing about the data.
        has = d.nt[d.reactivity.notna()]
        d["in_data_span"] = (d.nt >= has.min()) & (d.nt <= has.max()) if len(has) else False
        for w in W[W.rna == rna].itertuples():
            nt0 = int(w.stall_position) + 1                     # stall_position is 0-based
            d.loc[(d.nt >= nt0 - args.upstream) & (d.nt <= nt0 + args.downstream), "in_window"] = True
        per_nt.append(d)
        rsum.append(dict(rna=rna, folded=True, sf_regions_ok=bool(d.in_sf_region.notna().all()),
                         length=len(d), n_windows=int((W.rna == rna).sum()),
                         median_entropy=d.entropy.median(), frac_lowSS=d.lowSS.mean(),
                         frac_sf_region=d.in_sf_region.mean()))
    if not per_nt:
        sys.exit("No SuperFold results found (results/shannon_*.txt) - run 07b first")
    P = pd.concat(per_nt, ignore_index=True)
    folded = set(P.rna)

    rows = []
    for w in W[W.rna.isin(folded)].itertuples():
        d = P[P.rna == w.rna]
        nt0 = int(w.stall_position) + 1
        inside = d[(d.nt >= nt0 - args.upstream) & (d.nt <= nt0 + args.downstream)]
        outside = d[~d.in_window]
        r = dict(window=w.window, rna=w.rna, stall_position=w.stall_position, cm_class=w.cm_class)
        for col in ("family", "genus", "species"):
            if col in W.columns:
                r[col] = getattr(w, col)
        for k, v in summarize(inside).items():
            r[f"win_{k}"] = v
        for k, v in summarize(outside).items():
            r[f"out_{k}"] = v
        rows.append(r)
    S = pd.DataFrame(rows)

    feats = ["mean_entropy", "mean_entropy_covered", "frac_lowSS", "frac_sf_region", "mean_reactivity", "median_reactivity",
             "frac_low_reactivity"]
    tests = []
    for subset, sel in (("all", S.index == S.index), ("CM hit", S.cm_class != "none"),
                        ("no CM hit", S.cm_class == "none")):
        x = S[sel & (S.out_n_nt >= 40)]
        for f in feats:
            a, b = x[f"win_{f}"], x[f"out_{f}"]
            ok = a.notna() & b.notna()
            diff = (a - b)[ok]
            p = wilcoxon(a[ok], b[ok]).pvalue if ok.sum() >= 5 and (diff != 0).any() else np.nan
            tests.append(dict(subset=subset, feature=f, n=int(ok.sum()), median_window=a[ok].median(),
                              median_outside=b[ok].median(), median_diff=diff.median(),
                              frac_window_higher=(diff > 0).mean(), wilcoxon_p=p))
    T = pd.DataFrame(tests)

    cm = []
    for f in feats:
        a = S.loc[S.cm_class != "none", f"win_{f}"].dropna(); b = S.loc[S.cm_class == "none", f"win_{f}"].dropna()
        p = mannwhitneyu(a, b).pvalue if len(a) >= 3 and len(b) >= 3 else np.nan
        cm.append(dict(feature=f, n_cm_hit=len(a), n_no_hit=len(b), median_cm_hit=a.median(),
                       median_no_hit=b.median(), mannwhitney_p=p))
    C = pd.DataFrame(cm)

    R = pd.DataFrame(rsum)
    S.to_csv(os.path.join(args.out, "window_summary.tsv"), sep="\t", index=False)
    T.to_csv(os.path.join(args.out, "window_vs_outside.tsv"), sep="\t", index=False)
    C.to_csv(os.path.join(args.out, "cm_vs_none.tsv"), sep="\t", index=False)
    P.to_csv(os.path.join(args.out, "per_nt.tsv"), sep="\t", index=False)
    R.to_csv(os.path.join(args.out, "rna_summary.tsv"), sep="\t", index=False)
    with open(os.path.join(args.out, "run_info.txt"), "w") as fh:
        for k, v in vars(args).items():
            fh.write(f"{k}\t{v}\n")
        fh.write(f"smooth\t{SMOOTH}\nmin_run\t{MIN_RUN}\n")

    print(f"{len(folded)} of {len(rnas)} RNAs folded"
          + (f" ({len(missing)} without results, e.g. {missing[0]})" if missing else ""))
    print(f"{len(S)} stall windows in folded RNAs; SuperFold regions available for "
          f"{int((R['sf_regions_ok'] == True).sum()) if 'sf_regions_ok' in R else 0} RNAs "
          f"(frac_sf_region uses only those; frac_lowSS uses all)\n")
    with pd.option_context("display.width", 200, "display.float_format", "{:.3g}".format):
        print("Stall window vs rest of the same RNA (paired):")
        print(T.to_string(index=False))
        print("\nWindows, CM hit vs no CM hit (secondary):")
        print(C.to_string(index=False))
    if args.nodata:
        N = pd.read_csv(args.nodata, sep="\t").set_index("window")
        Sw = S.set_index("window")
        x = pd.DataFrame({"cm_class": Sw.cm_class,
                          "drop_window": N.win_mean_entropy - Sw.win_mean_entropy,
                          "drop_rest": N.out_mean_entropy - Sw.out_mean_entropy}).dropna()
        x.reset_index().to_csv(os.path.join(args.out, "entropy_drop_per_window.tsv"), sep="\t", index=False)
        rows = []
        for lab, sel in (("all", x.index == x.index), ("CM hit", x.cm_class != "none"), ("no CM hit", x.cm_class == "none")):
            y = x[sel]
            p = wilcoxon(y.drop_window, y.drop_rest).pvalue if len(y) >= 5 else np.nan
            rows.append(dict(subset=lab, n=len(y), median_drop_window=y.drop_window.median(),
                             median_drop_rest=y.drop_rest.median(),
                             frac_window_larger=(y.drop_window > y.drop_rest).mean(), wilcoxon_p=p))
        D = pd.DataFrame(rows)
        D.to_csv(os.path.join(args.out, "entropy_drop.tsv"), sep="\t", index=False)
        with pd.option_context("display.width", 200, "display.float_format", "{:.3g}".format):
            print("\nEntropy drop with data (sequence-only run minus this run), window vs rest of its RNA:")
            print(D.to_string(index=False))
    print(f"\nWrote results to {args.out}")


if __name__ == "__main__":
    main()
