#!/usr/bin/env python3
"""
06c_shannon_entropy.py - Shannon entropy of base pairing in each stall window, with and without
DMS restraints, compared between windows with and without an Infernal CM hit.

IDEA
  For each nucleotide, Shannon entropy summarizes how spread out its pairing options are across
  the folding ensemble: S_i = -sum_j p_ij * log10(p_ij), over all partners j (Siegfried et al. 2014,
  Nat Methods). Low entropy = one well-defined pairing state. Low reactivity + low entropy marks
  confidently folded regions. If the stall windows with a CM hit are real xrRNA folds, they should
  have lower entropy than windows without one, especially with the DMS data included.

STEPS (per kept window from 06b's windows.tsv)
  1. Fold region = the window plus --flank nt on each side (clipped to the reference), so the
     window's edges aren't folded in isolation.
  2. Two partition-function calculations with RNAstructure:
       seq  - sequence only
       dms  - with the DMS reactivities as restraints (--restraint dms -> `partition -dms`;
              --restraint shape -> `partition -sh`, the option the earlier ShapeKnots folds used)
     Restraint file: normalized reactivity at A/C positions with >= --min-depth reads in DMS and
     control; every other position -999 (no data).
  3. `ProbabilityPlot <pfs> <txt> -t` writes pair probabilities; entropy is computed per position
     and averaged over the window (the flank is not counted).
  4. Per window: mean/median entropy (seq and dms), and Spearman correlation between entropy and
     reactivity across the window's A/C positions (dms run).
  5. CM hit vs no hit: Mann-Whitney test on window mean entropy, for seq and dms separately.

USAGE
  # needs RNAstructure on PATH (or --rnastructure-bin) and DATAPATH set to its data_tables
  conda activate rnastruct
  export DATAPATH="$CONDA_PREFIX/share/rnastructure/data_tables"
  python3 06c_shannon_entropy.py --profiles <ShapeMapper run folder> \\
      --windows <06b output>/windows.tsv --out <folder> [--threads 8] [--limit 3]

  Test first with --limit 3, then check entropy_per_nt.tsv and one *.prob.txt in work/ before the
  full run.

OPTIONS
  --flank 20          nt folded on each side of the window
  --restraint dms     dms | shape (which RNAstructure restraint option to use)
  --min-depth 2000    depth for a reactivity to be used as a restraint
  --threads 8         windows folded in parallel
  --limit N           only the first N windows (for testing)
  --keep-work         keep the per-window RNAstructure files (default: keep only the .prob.txt)

OUTPUTS (in --out)
  entropy_windows.tsv      per window: CM class, mean/median entropy (seq, dms), entropy-reactivity rho
  entropy_per_nt.tsv       per window and offset from stall: base, reactivity, entropy (seq, dms)
  entropy_cm_vs_none.tsv   CM hit vs no hit: medians and Mann-Whitney p (seq, dms)
  entropy_by_cm.png        window mean entropy by CM class, seq vs dms
  entropy_vs_reactivity.png  per-window entropy vs mean A/C reactivity
  work/                    per window: region.seq, restraints.txt, *.prob.txt, rnastructure.log
  run_info.txt             settings used

REQUIRES  python3 with numpy, pandas, scipy, matplotlib; RNAstructure (partition, ProbabilityPlot)
"""
import argparse, os, re, glob, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CM_ORDER = ["Class1a", "Class1b", "Class2", "cl3", "cl4", "none"]
CM_COLORS = {"Class1a": "#e87ba4", "Class1b": "#008300", "Class2": "#4a3aa7", "cl3": "#e34948",
             "cl4": "#eda100", "none": "#898781"}
INK, INK2, MUTED, SURF = "#0b0b0b", "#52514e", "#898781", "#fcfcfb"


def read_probs(path, n):
    """ProbabilityPlot -t text: header lines, then 'i j -log10(P)'. Returns n x n matrix of P."""
    P = np.zeros((n, n))
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) != 3:
                continue
            try:
                i, j, v = int(parts[0]), int(parts[1]), float(parts[2])
            except ValueError:
                continue                     # header line
            p = 10 ** (-v)
            P[i - 1, j - 1] = P[j - 1, i - 1] = p
    return P


def entropy_from_P(P):
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(P > 0, -P * np.log10(P), 0.0)
    return t.sum(axis=1)


def run(cmd, log):
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    with open(log, "a") as fh:
        fh.write("$ " + " ".join(cmd) + "\n" + r.stdout + "\n")
    if r.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd)} failed (exit {r.returncode}); see {log}")


def fold_window(w, prof, args, bin_dir):
    p = prof
    L = len(p)
    seq = "".join(p.Sequence.str.upper().str.replace("T", "U"))
    stall = int(w.stall_position)
    w_lo, w_hi = stall - args.upstream, stall + args.downstream          # 0-based, inclusive
    f_lo, f_hi = max(0, w_lo - args.flank), min(L - 1, w_hi + args.flank)
    sub = seq[f_lo:f_hi + 1]; n = len(sub)
    ok = ((p.Modified_effective_depth >= args.min_depth) & (p.Untreated_effective_depth >= args.min_depth)).values
    react = np.full(n, -999.0)
    for k in range(n):
        q = f_lo + k
        v = p.Norm_profile.iat[q]
        if ok[q] and sub[k] in "AC" and np.isfinite(v):
            react[k] = max(float(v), 0.0)
    tag = re.sub(r"[^A-Za-z0-9_.-]", "_", w.window)
    wd = os.path.join(args.out, "work", tag); os.makedirs(wd, exist_ok=True)
    log = os.path.join(wd, "rnastructure.log"); open(log, "w").close()
    fa = os.path.join(wd, "region.seq")          # RNAstructure .seq: ;comment / title / sequence ending in 1
    with open(fa, "w") as fh:
        fh.write(f";{w.window} nt {f_lo + 1}-{f_hi + 1}\n{tag}\n{sub}1\n")
    rfile = os.path.join(wd, "restraints.txt")
    with open(rfile, "w") as fh:
        for k, v in enumerate(react, 1):
            fh.write(f"{k}\t{v:.4f}\n")
    exe = lambda name: os.path.join(bin_dir, name) if bin_dir else name
    ent = {}
    for mode in ("seq", "dms"):
        pfs = os.path.join(wd, f"{mode}.pfs"); txt = os.path.join(wd, f"{mode}.prob.txt")
        cmd = [exe("partition"), fa, pfs]
        if mode == "dms":
            cmd += ["-dms" if args.restraint == "dms" else "-sh", rfile]
        run(cmd, log)
        run([exe("ProbabilityPlot"), pfs, txt, "-t"], log)
        ent[mode] = entropy_from_P(read_probs(txt, n))
        if not args.keep_work:
            os.remove(pfs)
    # window positions only
    k_lo, k_hi = w_lo - f_lo, w_hi - f_lo
    rows = []
    for k in range(max(k_lo, 0), min(k_hi, n - 1) + 1):
        rows.append(dict(window=w.window, offset=f_lo + k - stall, base=sub[k],
                         reactivity=react[k] if react[k] != -999 else np.nan,
                         entropy_seq=ent["seq"][k], entropy_dms=ent["dms"][k]))
    nt = pd.DataFrame(rows)
    ac = nt.dropna(subset=["reactivity"])
    rho = spearmanr(ac.reactivity, ac.entropy_dms)[0] if len(ac) >= 10 else np.nan
    summ = dict(window=w.window, rna=w.rna, stall_position=stall, cm_class=w.cm_class,
                fold_start_nt=f_lo + 1, fold_end_nt=f_hi + 1, n_restrained=int((react != -999).sum()),
                mean_entropy_seq=nt.entropy_seq.mean(), mean_entropy_dms=nt.entropy_dms.mean(),
                median_entropy_seq=nt.entropy_seq.median(), median_entropy_dms=nt.entropy_dms.median(),
                mean_reactivity_AC=ac.reactivity.mean() if len(ac) else np.nan,
                rho_entropy_reactivity=rho)
    return summ, nt


def style():
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK2,
        "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
        "figure.facecolor": SURF, "axes.facecolor": SURF, "axes.titlesize": 10,
        "axes.titleweight": "bold", "axes.titlecolor": INK, "axes.titlelocation": "left"})


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--profiles", required=True)
    ap.add_argument("--windows", required=True, help="windows.tsv from 06b_stall_windows.py")
    ap.add_argument("--out", required=True)
    ap.add_argument("--flank", type=int, default=20)
    ap.add_argument("--upstream", type=int, default=0)
    ap.add_argument("--downstream", type=int, default=80)
    ap.add_argument("--restraint", choices=["dms", "shape"], default="dms")
    ap.add_argument("--min-depth", type=int, default=2000)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--rnastructure-bin", default=None, help="folder with partition/ProbabilityPlot (default: PATH)")
    ap.add_argument("--keep-work", action="store_true")
    args = ap.parse_args()
    os.makedirs(os.path.join(args.out, "work"), exist_ok=True)

    bin_dir = args.rnastructure_bin
    for prog in ("partition", "ProbabilityPlot"):
        found = os.path.exists(os.path.join(bin_dir, prog)) if bin_dir else shutil.which(prog)
        if not found:
            sys.exit(f"{prog} not found (activate the rnastruct env or pass --rnastructure-bin)")
    if not os.environ.get("DATAPATH"):
        sys.exit('DATAPATH is not set. export DATAPATH="$CONDA_PREFIX/share/rnastructure/data_tables"')

    run_name = os.path.basename(os.path.normpath(args.profiles))
    W = pd.read_csv(args.windows, sep="\t")
    W = W[W.kept.astype(str).str.lower() == "true"].reset_index(drop=True)
    if args.limit:
        W = W.head(args.limit)
    print(f"{len(W)} windows to fold (window {-args.upstream:+d}..{args.downstream:+d} nt, flank {args.flank} nt, "
          f"restraint {args.restraint}, {args.threads} threads)")
    profs = {}
    for rna in W.rna.unique():
        f = os.path.join(args.profiles, f"{run_name}_{rna}_profile.txt")
        if not os.path.exists(f):
            sys.exit(f"Missing profile for {rna}: {f}")
        profs[rna] = pd.read_csv(f, sep="\t")

    summ, nts, failed = [], [], []
    with ThreadPoolExecutor(max_workers=args.threads) as ex:
        futs = {ex.submit(fold_window, w, profs[w.rna], args, bin_dir): w.window for w in W.itertuples()}
        for i, fut in enumerate(futs, 1):
            try:
                s, nt = fut.result(); summ.append(s); nts.append(nt)
            except Exception as e:
                failed.append(futs[fut]); print(f"  FAILED {futs[fut]}: {e}")
            if i % 20 == 0 or i == len(futs):
                print(f"  {i}/{len(futs)} done")
    if not summ:
        sys.exit("No windows folded successfully.")
    S = pd.DataFrame(summ); NT = pd.concat(nts)
    S.to_csv(f"{args.out}/entropy_windows.tsv", sep="\t", index=False, float_format="%.4g")
    NT.to_csv(f"{args.out}/entropy_per_nt.tsv", sep="\t", index=False, float_format="%.4g")

    # CM hit vs none
    S["has_cm"] = S.cm_class != "none"
    rows = []
    for mode in ("seq", "dms"):
        a = S.loc[S.has_cm, f"mean_entropy_{mode}"].dropna(); b = S.loc[~S.has_cm, f"mean_entropy_{mode}"].dropna()
        p = mannwhitneyu(a, b).pvalue if len(a) >= 3 and len(b) >= 3 else np.nan
        rows.append(dict(fold=mode, n_cm_hit=len(a), n_no_hit=len(b), median_cm_hit=a.median(),
                         median_no_hit=b.median(), mannwhitney_p=p))
    T = pd.DataFrame(rows); T.to_csv(f"{args.out}/entropy_cm_vs_none.tsv", sep="\t", index=False, float_format="%.4g")
    print("\nWindow mean Shannon entropy, CM hit vs no hit:")
    print(T.to_string(index=False, formatters={"median_cm_hit": "{:.3f}".format, "median_no_hit": "{:.3f}".format,
                                               "mannwhitney_p": "{:.2e}".format}))
    d = (S.mean_entropy_dms - S.mean_entropy_seq).dropna()
    print(f"\nAdding DMS restraints changed window entropy by median {d.median():+.3f} "
          f"(lower in {(d < 0).mean():.0%} of windows)")
    print(f"Entropy vs reactivity within windows (dms fold): median Spearman rho {S.rho_entropy_reactivity.median():.2f}")
    if failed:
        print(f"\n{len(failed)} windows failed: see work/<window>/rnastructure.log")

    # figures
    style()
    classes = [c for c in CM_ORDER if c in set(S.cm_class)]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    rng = np.random.default_rng(0)
    for ax, mode, title in zip(axes, ("seq", "dms"), ("sequence only", "with DMS restraints")):
        for i, c in enumerate(classes):
            v = S.loc[S.cm_class == c, f"mean_entropy_{mode}"].dropna().values
            ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=14, color=CM_COLORS[c], alpha=0.8,
                       edgecolor=SURF, linewidth=0.5)
            if len(v):
                ax.hlines(np.median(v), i - 0.3, i + 0.3, color=INK, lw=1.5)
        ax.set_xticks(range(len(classes))); ax.set_xticklabels([f"{c}\n(n={(S.cm_class == c).sum()})" for c in classes])
        r = T.set_index("fold").loc[mode]
        ax.set_title(f"{title}: CM hit vs none p = {r.mannwhitney_p:.1e}")
    axes[0].set_ylabel("window mean Shannon entropy")
    fig.tight_layout(); fig.savefig(f"{args.out}/entropy_by_cm.png", dpi=200); plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.5, 4.2))
    for c in classes:
        m = S.cm_class == c
        ax.scatter(S.loc[m, "mean_reactivity_AC"], S.loc[m, "mean_entropy_dms"], s=18, color=CM_COLORS[c],
                   edgecolor=SURF, linewidth=0.5, label=c)
    ax.set_xlabel("window mean A/C reactivity"); ax.set_ylabel("window mean entropy (DMS fold)")
    ax.set_title("Low reactivity + low entropy = well-defined fold")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK2)
    fig.tight_layout(); fig.savefig(f"{args.out}/entropy_vs_reactivity.png", dpi=200); plt.close(fig)

    with open(f"{args.out}/run_info.txt", "w") as fh:
        for k, v in vars(args).items():
            fh.write(f"{k}\t{v}\n")
        fh.write(f"n_windows_folded\t{len(S)}\nn_failed\t{len(failed)}\n"
                 "entropy\tS_i = -sum_j p_ij log10 p_ij over pair probabilities from ProbabilityPlot -t\n")
    print(f"\nWrote results to {args.out}")


if __name__ == "__main__":
    main()
