#!/usr/bin/env python3
"""08a_group_extract.py - step 08a: export a group of no-CM stall windows for alignment / a new CM.

Picks the kept stall windows of one group (by default: windows with no CM hit in one viral genus,
e.g. Sinaivirus) and writes, for each window, the region stall - 10 .. stall + 110 nt:
  <out>/<group>/seqs.fa            sequences (RNA alphabet), one per window
  <out>/<group>/reactivity/<id>.shape   A/C reactivity, RNAstructure SHAPE format (pos  value;
                                   -999 = no data), positions relative to the exported region
  <out>/<group>/windows.tsv        window, RNA, stall, exported range (RNA coordinates), taxonomy
  <out>/<group>/identity.tsv       pairwise sequence identity (global alignment, Biopython if
                                   installed; skipped otherwise)
These are the inputs for a structure-aware alignment of the group (with the reactivities as
restraints), covariation analysis, and cmbuild (see viromelib_DMS.md, step 08).

Usage:
  python3 08a_group_extract.py --windows <06b windows.tsv> \
      --profiles <md2000 ShapeMapper folder> --genus Sinaivirus --out work/08_groups/virome/260903-260930/md2000
  (--cm-class none is the default; --window-list FILE takes explicit window ids instead of --genus)
"""
import argparse
import os
import re
import sys

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--windows", required=True, help="06b windows.tsv")
    ap.add_argument("--profiles", required=True, help="ShapeMapper output folder with *_profile.txt (md2000)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--genus", default=None)
    ap.add_argument("--cm-class", default="none", help="CM class to take (default none = no CM hit)")
    ap.add_argument("--window-list", default=None, help="file with window ids, one per line (overrides --genus)")
    ap.add_argument("--name", default=None, help="group name for the output folder (default: genus)")
    ap.add_argument("--up", type=int, default=10)
    ap.add_argument("--down", type=int, default=110)
    ap.add_argument("--min-depth", type=int, default=2000)
    args = ap.parse_args()

    W = pd.read_csv(args.windows, sep="\t")
    W = W[W.kept.astype(str).str.lower() == "true"]
    if args.window_list:
        ids = [l.strip() for l in open(args.window_list) if l.strip()]
        G = W[W.window.isin(ids)]
    elif args.genus:
        G = W[(W.genus == args.genus) & (W.cm_class == args.cm_class)]
    else:
        sys.exit("give --genus or --window-list")
    if G.empty:
        sys.exit("no windows selected")
    name = args.name or args.genus or "group"
    out = os.path.join(args.out, re.sub(r"[^A-Za-z0-9_.-]", "_", name))
    os.makedirs(os.path.join(out, "reactivity"), exist_ok=True)

    run = os.path.basename(os.path.normpath(args.profiles))
    rows, seqs = [], {}
    with open(os.path.join(out, "seqs.fa"), "w") as fa:
        for w in G.itertuples():
            f = os.path.join(args.profiles, f"{run}_{w.rna}_profile.txt")
            p = pd.read_csv(f, sep="\t")
            s0 = int(w.stall_position) + 1
            lo, hi = max(1, s0 - args.up), min(len(p), s0 + args.down)
            x = p[(p.Nucleotide >= lo) & (p.Nucleotide <= hi)]
            seq = "".join(x.Sequence.str.upper().str.replace("T", "U"))
            ok = ((x.Modified_effective_depth >= args.min_depth) & (x.Untreated_effective_depth >= args.min_depth)
                  & x.Sequence.str.upper().isin(["A", "C"]) & np.isfinite(x.Norm_profile))
            react = np.where(ok, x.Norm_profile.clip(lower=0), -999.0)
            sid = re.sub(r"[^A-Za-z0-9_.-]", "_", w.window)
            fa.write(f">{sid}\n{seq}\n")
            with open(os.path.join(out, "reactivity", f"{sid}.shape"), "w") as fh:
                for k, r in enumerate(react, 1):
                    fh.write(f"{k}\t{r:.4f}\n")
            seqs[sid] = seq
            rows.append(dict(id=sid, window=w.window, rna=w.rna, stall_nt=s0, region_from=lo, region_to=hi,
                             length=len(seq), frac_AC_with_data=round(ok.sum() / max(1, x.Sequence.str.upper().isin(["A", "C"]).sum()), 2),
                             family=getattr(w, "family", ""), genus=getattr(w, "genus", ""), species=getattr(w, "species", "")))
    pd.DataFrame(rows).to_csv(os.path.join(out, "windows.tsv"), sep="\t", index=False)

    try:
        from Bio import Align
        al = Align.PairwiseAligner(mode="global", match_score=1, mismatch_score=0, open_gap_score=-1, extend_gap_score=-0.5)
        ids = list(seqs); M = []
        for a in ids:
            for b in ids:
                if a < b:
                    aln = al.align(seqs[a], seqs[b])[0]
                    same = sum(1 for (x, y) in zip(*aln[:2]) if x == y and x != "-")
                    M.append(dict(a=a, b=b, identity=round(same / min(len(seqs[a]), len(seqs[b])), 3)))
        pd.DataFrame(M).to_csv(os.path.join(out, "identity.tsv"), sep="\t", index=False)
        med = np.median([m["identity"] for m in M]) if M else float("nan")
        print(f"pairwise identity: median {med:.2f}")
    except ImportError:
        print("Biopython not installed: identity.tsv skipped")
    print(f"{len(rows)} windows of {name} -> {out}")


if __name__ == "__main__":
    main()
