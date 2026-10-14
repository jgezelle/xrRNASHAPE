#!/usr/bin/env python3
"""07a_make_maps.py - step 07a: one SuperFold .map file per RNA from the ShapeMapper profiles.

SuperFold reads a .map file: 4 tab-separated columns, no header
    nucleotide   reactivity   std_err   base
with -999 for "no data". This writes, for each RNA:
    reactivity = ShapeMapper Norm_profile, A and C only,
                 where modified AND untreated effective depth >= --min-depth (default 2000)
    -999       = G and U (weak DMS signal, not pairing-specific) and low-depth positions
These are the same restraints as 06c. SuperFold then folds them in its default (SHAPE-style
pseudo-energy) mode.

Outputs in --out:
    maps/<rna>.map      one per RNA (RNA name = ShapeMapper target name)
    rnas.txt            list of RNA names, one per line (the sbatch array reads this)
    maps_summary.tsv    per RNA: length, n restrained, n of the chosen bases, fraction restrained

Usage:
    python3 07a_make_maps.py --profiles <ShapeMapper output folder> --out <07 folder>
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--profiles", required=True, nargs="+",
                    help="ShapeMapper output folder(s) with *_profile.txt (several for chunked runs, e.g. 05c)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-depth", type=int, default=2000)
    ap.add_argument("--bases", default="AC", help="bases that keep their reactivity (default AC)")
    args = ap.parse_args()

    files = []                                   # (run_name, file)
    for prof in args.profiles:
        run_name = os.path.basename(os.path.normpath(prof))
        fs = sorted(glob.glob(os.path.join(prof, f"{run_name}_*_profile.txt")))
        if not fs:
            sys.exit(f"No {run_name}_*_profile.txt files in {prof}")
        files += [(run_name, f) for f in fs]
    os.makedirs(os.path.join(args.out, "maps"), exist_ok=True)

    rows = []
    for run_name, f in files:
        rna = os.path.basename(f)[len(run_name) + 1:-len("_profile.txt")]
        p = pd.read_csv(f, sep="\t")
        seq = p.Sequence.str.upper().str.replace("T", "U")
        ok = ((p.Modified_effective_depth >= args.min_depth) & (p.Untreated_effective_depth >= args.min_depth)
              & seq.isin(list(args.bases)) & np.isfinite(p.Norm_profile))
        react = np.where(ok, p.Norm_profile.clip(lower=0), -999.0)
        err = np.where(ok & np.isfinite(p.Norm_stderr), p.Norm_stderr, 0.0)
        with open(os.path.join(args.out, "maps", f"{rna}.map"), "w") as fh:
            for n, r, e, b in zip(p.Nucleotide, react, err, seq):
                fh.write(f"{n}\t{r:.4f}\t{e:.4f}\t{b}\n")
        n_ac = int(seq.isin(list(args.bases)).sum())
        rows.append(dict(rna=rna, length=len(p), n_restrained=int(ok.sum()), n_bases=n_ac,
                         frac_restrained=round(ok.sum() / max(n_ac, 1), 3)))

    S = pd.DataFrame(rows)
    S.to_csv(os.path.join(args.out, "maps_summary.tsv"), sep="\t", index=False)
    S.rna.to_csv(os.path.join(args.out, "rnas.txt"), index=False, header=False)
    with open(os.path.join(args.out, "maps_run_info.txt"), "w") as fh:
        for k, v in vars(args).items():
            fh.write(f"{k}\t{v}\n")
    print(f"{len(S)} .map files in {args.out}/maps (bases {args.bases}, depth >= {args.min_depth}); "
          f"median {S.frac_restrained.median():.0%} of {'/'.join(args.bases)} positions restrained, lengths {S.length.min()}-{S.length.max()} nt")


if __name__ == "__main__":
    main()
