#!/usr/bin/env python3
"""07d_cm_map.py - step 07d: put each stall window on its covariance model (CM), for structure figures.

For every kept stall window with a CM class (06b windows.tsv), searches the window region
(stall - 20 .. stall + 130 nt) with that class's CM (Infernal cmsearch, top strand) and keeps
the best hit. The hit alignment maps every consensus position of the CM to a nucleotide of the
RNA, so reactivities from different RNAs can be compared position by position (group figures),
and the CM's consensus structure can be drawn on each RNA next to the SuperFold structure.

Also exports the SuperFold structure of every folded RNA (pairs and pairing probabilities) so the
figures can be drawn locally without the large SuperFold folders.

Inputs
  --s07       step 07 folder: maps/<rna>.map (07a), superfold/<rna>/results/ (07b), windows/per_nt.tsv (07c)
  --windows   06b windows.tsv
  --cm-dir    folder with the CM files; class -> file is set by --cms (defaults below)
Outputs in --out (default <s07>/cm)
  cm_hits.tsv          per window: class, E-value, score, hit start/end in RNA coordinates
  cm_positions.tsv     per window x consensus position: RNA nt, base, reactivity, entropy, paired in
                       SuperFold MFE, paired in CM consensus
  cm_consensus.tsv     per class x consensus position: consensus base, WUSS SS_cons, dot-bracket,
                       pairing partner
  cm_pairs.tsv         CM consensus structure projected on each RNA: rna, window, i, j (RNA coordinates)
  superfold_pairs.tsv  per RNA: SuperFold pairs i, j with pairing probability (>= 0.1) and MFE flag
  run_info.txt
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

DEFAULT_CMS = ("Class1a=CL_Class_1a_xrRNA_final.cm,Class1b=CL_Class_1b_xrRNA_final.cm,"
               "Class2=CL_Class_2_xrRNA_final.cm,"
               "cl3=cl3_NAR_2025.align.mpkadded.edited.confident.dedup.IDcurated.SS_cons.cm,"
               "cl4=class4_cl4_v9_20260824.cm")
OPEN, CLOSE = "<([{", ">)]}"


def wuss_pairs(ss):
    """WUSS consensus structure -> {i: j} (0-based), nested brackets and pseudoknot letters Aa."""
    pairs, stacks = {}, {}
    for i, c in enumerate(ss):
        if c in OPEN:
            stacks.setdefault(c, []).append(i)
        elif c in CLOSE:
            o = OPEN[CLOSE.index(c)]
            if stacks.get(o):
                j = stacks[o].pop(); pairs[i] = j; pairs[j] = i
        elif c.isalpha() and c.isupper():
            stacks.setdefault(c, []).append(i)
        elif c.isalpha() and c.islower():
            if stacks.get(c.upper()):
                j = stacks[c.upper()].pop(); pairs[i] = j; pairs[j] = i
    return pairs


def to_dotbracket(ss, pairs):
    out = []
    for i, c in enumerate(ss):
        if i in pairs:
            pk = c.isalpha()
            out.append(("[" if pk else "(") if pairs[i] > i else ("]" if pk else ")"))
        else:
            out.append(".")
    return "".join(out)


def read_stockholm(f):
    seqs, gc = {}, {}
    for line in open(f):
        line = line.rstrip("\n")
        if not line or line.startswith("# STOCKHOLM") or line == "//":
            continue
        if line.startswith("#=GC"):
            _, tag, s = line.split(None, 2); gc[tag] = gc.get(tag, "") + s
        elif line.startswith("#"):
            continue
        else:
            name, s = line.split(None, 1); seqs[name] = seqs.get(name, "") + s.strip()
    return seqs, gc


def read_ct_pairs(f):
    lines = open(f).read().split("\n")
    n = int(lines[0].split()[0])
    pairs = []
    for l in lines[1:n + 1]:
        p = l.split()
        if len(p) >= 5 and int(p[4]) > int(p[0]):
            pairs.append((int(p[0]), int(p[4])))
    return pairs


def read_dp(f, min_p):
    rows = []
    for l in open(f):
        p = l.split()
        if len(p) >= 3:
            try:
                i, j, x = int(p[0]), int(p[1]), float(p[2])
            except ValueError:
                continue
            prob = 10 ** (-x)
            if prob >= min_p:
                rows.append((i, j, prob))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--s07", required=True)
    ap.add_argument("--windows", required=True)
    ap.add_argument("--cm-dir", required=True)
    ap.add_argument("--cms", default=DEFAULT_CMS, help="class=file,... (default: %(default)s)")
    ap.add_argument("--out", default=None)
    ap.add_argument("--up", type=int, default=20, help="nt searched upstream of the stall (default 20)")
    ap.add_argument("--down", type=int, default=130, help="nt searched downstream of the stall (default 130)")
    ap.add_argument("--evalue", type=float, default=1.0, help="max E-value of the kept hit (default 1)")
    ap.add_argument("--min-prob", type=float, default=0.1, help="min pairing probability exported (default 0.1)")
    ap.add_argument("--infernal-bin", default="", help="folder with cmsearch (default: PATH)")
    args = ap.parse_args()
    out = args.out or os.path.join(args.s07, "cm")
    os.makedirs(os.path.join(out, "work"), exist_ok=True)
    cmsearch = os.path.join(args.infernal_bin, "cmsearch") if args.infernal_bin else shutil.which("cmsearch")
    if not cmsearch or not os.path.exists(cmsearch):
        sys.exit("cmsearch not found: activate an env with Infernal or pass --infernal-bin")
    cms = dict(kv.split("=", 1) for kv in args.cms.split(","))

    W = pd.read_csv(args.windows, sep="\t")
    W = W[(W.kept.astype(str).str.lower() == "true") & (W.cm_class != "none")]
    per_nt = pd.read_csv(os.path.join(args.s07, "windows", "per_nt.tsv"), sep="\t")
    nt_idx = per_nt.set_index(["rna", "nt"])

    # SuperFold structures (all folded RNAs)
    sf_pairs, sf_mfe = [], {}
    for rna in per_nt.rna.unique():
        res = os.path.join(args.s07, "superfold", rna, "results")
        ct = glob.glob(os.path.join(res, "merged_*.ct")); dp = glob.glob(os.path.join(res, "merged_*.dp"))
        mfe = set(read_ct_pairs(ct[0])) if ct else set()
        sf_mfe[rna] = {k for p in mfe for k in p}
        probs = {(i, j): p for i, j, p in read_dp(dp[0], args.min_prob)} if dp else {}
        for (i, j) in sorted(set(probs) | mfe):
            sf_pairs.append(dict(rna=rna, i=i, j=j, prob=probs.get((i, j), np.nan), in_mfe=(i, j) in mfe))
    pd.DataFrame(sf_pairs).to_csv(os.path.join(out, "superfold_pairs.tsv"), sep="\t", index=False)

    hits, pos_rows, cons_rows, cm_pair_rows = [], [], [], []
    for cls, sub in W.groupby("cm_class"):
        if cls not in cms:
            print(f"  no CM given for class {cls} ({len(sub)} windows) - skipped"); continue
        cmfile = os.path.join(args.cm_dir, cms[cls])
        if not os.path.exists(cmfile):
            print(f"  CM file missing for {cls}: {cmfile} - skipped"); continue
        fa = os.path.join(out, "work", f"{cls}.fa")
        offs = {}
        with open(fa, "w") as fh:
            for w in sub.itertuples():
                d = per_nt[per_nt.rna == w.rna]
                if d.empty:
                    continue
                seq = "".join(d.sort_values("nt").base.astype(str))
                stall_nt = int(w.stall_position) + 1
                lo = max(1, stall_nt - args.up); hi = min(len(seq), stall_nt + args.down)
                tag = re.sub(r"[^A-Za-z0-9_.-]", "_", w.window)
                offs[tag] = (w.window, w.rna, lo)
                fh.write(f">{tag}\n{seq[lo - 1:hi]}\n")
        sto = os.path.join(out, "work", f"{cls}.sto"); tbl = os.path.join(out, "work", f"{cls}.tbl")
        r = subprocess.run([cmsearch, "--toponly", "-E", str(args.evalue), "--incE", str(args.evalue),
                            "-A", sto, "--tblout", tbl, cmfile, fa],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        open(os.path.join(out, "work", f"{cls}.cmsearch.txt"), "w").write(r.stdout)
        if r.returncode != 0:
            sys.exit(f"cmsearch failed for {cls}; see {out}/work/{cls}.cmsearch.txt")
        # best hit per window from the table
        T = []
        for l in open(tbl):
            if l.startswith("#"):
                continue
            p = l.split()
            T.append(dict(tag=p[0], seq_from=int(p[7]), seq_to=int(p[8]), score=float(p[14]), evalue=float(p[15])))
        T = pd.DataFrame(T)
        if T.empty or not os.path.exists(sto):
            print(f"  {cls}: no hits"); continue
        best = T.sort_values("evalue").drop_duplicates("tag")
        seqs, gc = read_stockholm(sto)
        ss, rf = gc.get("SS_cons", ""), gc.get("RF", "")
        cons_cols = [k for k, c in enumerate(rf) if c not in ".~"]
        cpairs_col = wuss_pairs(ss)
        col2cons = {c: n + 1 for n, c in enumerate(cons_cols)}
        ss_c = "".join(ss[c] for c in cons_cols)
        cpairs = {n: col2cons.get(cpairs_col[c]) for n, c in enumerate(cons_cols, 1) if c in cpairs_col}
        db = to_dotbracket(ss_c, {k - 1: v - 1 for k, v in cpairs.items() if v})
        for n, c in enumerate(cons_cols, 1):
            cons_rows.append(dict(cm_class=cls, cons_pos=n, cons_base=rf[c], ss_wuss=ss[c], dot_bracket=db[n - 1],
                                  partner=cpairs.get(n)))
        for b in best.itertuples():
            name = f"{b.tag}/{b.seq_from}-{b.seq_to}"
            if name not in seqs:
                continue
            window, rna, lo = offs[b.tag]
            aln = seqs[name]
            nt = lo - 1 + b.seq_from - 1          # RNA nt of the residue before the first aligned one
            colnt = {}
            for k, ch in enumerate(aln):
                if ch.isalpha():
                    nt += 1; colnt[k] = nt
            t_from, t_to = lo - 1 + b.seq_from, lo - 1 + b.seq_to
            hits.append(dict(window=window, rna=rna, cm_class=cls, evalue=b.evalue, score=b.score,
                             hit_from=t_from, hit_to=t_to))
            mfe_paired = sf_mfe.get(rna, set())
            for n, c in enumerate(cons_cols, 1):
                tnt = colnt.get(c)
                row = dict(window=window, rna=rna, cm_class=cls, cons_pos=n, nt=tnt,
                           cm_paired=n in cpairs and cpairs[n] is not None)
                if tnt is not None and (rna, tnt) in nt_idx.index:
                    x = nt_idx.loc[(rna, tnt)]
                    row.update(base=x.base, reactivity=x.reactivity, entropy=x.entropy,
                               superfold_paired=tnt in mfe_paired)
                pos_rows.append(row)
            for i_col, j_col in cpairs_col.items():
                if i_col < j_col and i_col in colnt and j_col in colnt:
                    cm_pair_rows.append(dict(rna=rna, window=window, cm_class=cls, i=colnt[i_col], j=colnt[j_col]))
        print(f"  {cls}: {len(best)} of {len(offs)} windows hit (E <= {args.evalue})")

    pd.DataFrame(hits).to_csv(os.path.join(out, "cm_hits.tsv"), sep="\t", index=False)
    pd.DataFrame(pos_rows).to_csv(os.path.join(out, "cm_positions.tsv"), sep="\t", index=False)
    pd.DataFrame(cons_rows).to_csv(os.path.join(out, "cm_consensus.tsv"), sep="\t", index=False)
    pd.DataFrame(cm_pair_rows).to_csv(os.path.join(out, "cm_pairs.tsv"), sep="\t", index=False)
    with open(os.path.join(out, "run_info.txt"), "w") as fh:
        for k, v in vars(args).items():
            fh.write(f"{k}\t{v}\n")
    print(f"Wrote results to {out}")


if __name__ == "__main__":
    main()
