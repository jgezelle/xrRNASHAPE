#!/usr/bin/env python3
"""
fill_primer_sites.py

Fill the internal primer-site gaps of a combined (two-amplicon) ShapeMapper profile with
reactivity from the single-amplicon runs, on the combined normalization scale.

Why: with both primer pairs listed in --primers, ShapeMapper blanks every primer site in the
combined profile, including the two internal ones. Those sites are covered with reads by the
other amplicon, and each single-amplicon run excludes only its own primers, so:
    part2 forward site  -> measured in the part1 run
    part1 reverse site  -> measured in the part2 run

For each position where the combined profile has no value, the donor profiles are tried in the
order given. A donor value is used when its modified and untreated effective depths are both at
or above --min-depth. The donor's un-normalized Reactivity_profile is divided by the combined
run's own per-nucleotide normalization factor (taken as the median of
Reactivity_profile / Norm_profile over the combined profile), so filled and original values are
on one scale.

Outputs (prefix from -o):
    <prefix>_profile.txt   the combined profile with Norm_profile / Norm_stderr filled, plus a
                           'Source' column (combined / p1 / p2 / none)
    <prefix>.map           nt, reactivity, stderr, base   (-999 = no data; SuperFold input)
    <prefix>.shape         nt, reactivity                 (ShapeKnots / RNAstructure -sh input)

Usage:
  python3 fill_primer_sites.py COMBINED_profile.txt \
      --donor p1=P1_profile.txt --donor p2=P2_profile.txt \
      -o usuv3utr_primerfill

Standard library only.
"""

import argparse
import statistics


def read_profile(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]
    return head, rows


def num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return None if x != x else x          # drop nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("combined")
    ap.add_argument("--donor", action="append", required=True,
                    help="LABEL=path to a single-amplicon profile; may be repeated, tried in order")
    ap.add_argument("--min-depth", type=float, default=5000)
    ap.add_argument("-o", "--out", required=True, help="output prefix")
    a = ap.parse_args()

    head, rows = read_profile(a.combined)
    for c in ("Nucleotide", "Sequence", "Reactivity_profile", "Norm_profile", "Norm_stderr"):
        if c not in head:
            raise SystemExit(f"column {c} missing from {a.combined}")

    donors = []
    for spec in a.donor:
        label, _, path = spec.partition("=")
        if not path:
            raise SystemExit(f"--donor {spec}: expected LABEL=path")
        _, drows = read_profile(path)
        if len(drows) != len(rows):
            raise SystemExit(f"{path} has {len(drows)} rows, combined has {len(rows)}; "
                             "both must come from the same reference")
        donors.append((label, {int(r["Nucleotide"]): r for r in drows}))

    # per-nucleotide normalization factor of the combined run
    ratios = {}
    for r in rows:
        raw, nrm = num(r["Reactivity_profile"]), num(r["Norm_profile"])
        if raw is not None and nrm not in (None, 0.0):
            ratios.setdefault(r["Sequence"].upper(), []).append(raw / nrm)
    factor = {b: statistics.median(v) for b, v in ratios.items() if v}
    print("combined normalization factors (median raw/normalized):")
    for b in sorted(factor):
        print(f"  {b}: {factor[b]:.5g}  (n = {len(ratios[b])})")

    filled = {}
    for r in rows:
        r["Source"] = "combined" if num(r["Norm_profile"]) is not None else "none"
        if r["Source"] == "combined":
            continue
        nt = int(r["Nucleotide"])
        base = r["Sequence"].upper()
        if base not in factor:
            continue
        for label, d in donors:
            s = d.get(nt)
            if s is None or s["Sequence"].upper() != base:
                continue
            raw, err = num(s["Reactivity_profile"]), num(s.get("Std_err"))
            dm, du = num(s.get("Modified_effective_depth")), num(s.get("Untreated_effective_depth"))
            if raw is None or dm is None or du is None:
                continue
            if dm < a.min_depth or du < a.min_depth:
                continue
            r["Norm_profile"] = f"{raw / factor[base]:.6f}"
            r["Norm_stderr"] = f"{(err / factor[base]):.6f}" if err is not None else "0"
            r["Source"] = label
            filled.setdefault(label, []).append(nt)
            break

    def runs(xs):
        xs = sorted(xs); out = []
        for x in xs:
            if out and x == out[-1][1] + 1:
                out[-1][1] = x
            else:
                out.append([x, x])
        return ", ".join(f"{i}-{j}" if i != j else str(i) for i, j in out)

    print()
    for label, nts in filled.items():
        print(f"filled from {label}: {len(nts)} positions  ({runs(nts)})")
    still = [int(r["Nucleotide"]) for r in rows if r["Source"] == "none"]
    print(f"still without data: {len(still)} positions  ({runs(still)})")
    print(f"with data: {len(rows) - len(still)} of {len(rows)}")

    with open(f"{a.out}_profile.txt", "w") as fh:
        cols = head + ["Source"]
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

    with open(f"{a.out}.map", "w") as fm, open(f"{a.out}.shape", "w") as fs:
        for r in rows:
            nt = r["Nucleotide"]
            b = r["Sequence"].upper().replace("T", "U")
            v = num(r["Norm_profile"])
            e = num(r["Norm_stderr"]) or 0.0
            if v is None:
                fm.write(f"{nt}\t-999\t0\t{b}\n")
                fs.write(f"{nt}\t-999\n")
            else:
                fm.write(f"{nt}\t{v:.6f}\t{e:.6f}\t{b}\n")
                fs.write(f"{nt}\t{v:.6f}\n")

    print(f"\nwrote {a.out}_profile.txt, {a.out}.map, {a.out}.shape")


if __name__ == "__main__":
    main()
