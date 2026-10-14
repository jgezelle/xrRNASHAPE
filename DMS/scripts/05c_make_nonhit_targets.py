#!/usr/bin/env python3
"""05c_make_nonhit_targets.py - step 05c: targets for the non-hit library features (background).

"Non-hit" here = every library feature that is not in the Xrn1-passing set and is not a whole
genome (the simple definition; see viromelib_DMS.md 05c for the stricter one, not yet made).

Writes, in --out:
  nonhit_all.safe.fa            all non-hit features, names with '|' -> '_' (ShapeMapper can't take '|')
  chunk_NN.safe.fa              the same split into --chunks parts (one ShapeMapper run each)
  chunk_NN.features.txt         original names (with '|') of each chunk, for samtools view on the
                                triage BAMs (aligned to the full library)
  nonhit_namemap.tsv            original name <-> safe name, chunk
Usage:
  python3 05c_make_nonhit_targets.py --full <full library .fa> --passing <passing .safe.fa> --out <dir>
"""
import argparse
import os


def read_fa(f):
    seqs, name = {}, None
    for line in open(f):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", required=True, help="full library FASTA (pilot_library_20260319.uniqueIDs.fa)")
    ap.add_argument("--passing", required=True, help="passing targets (..._passing_nogenomes.safe.fa)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--chunks", type=int, default=16,
                    help="number of ShapeMapper runs (default 16, ~160 features each; with ~640 targets "
                         "ShapeMapper fails with 'Argument list too long')")
    ap.add_argument("--min-len", type=int, default=50, help="skip features shorter than this (default 50 nt)")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    full, passing = read_fa(args.full), set(read_fa(args.passing))
    safe = lambda k: k.replace("|", "_")
    keep = [k for k in full if "genome" not in k and safe(k) not in passing and len(full[k]) >= args.min_len]
    skipped_short = sum(1 for k in full if "genome" not in k and safe(k) not in passing and len(full[k]) < args.min_len)
    n_genome = sum("genome" in k for k in full)
    dup = len(keep) - len({safe(k) for k in keep})
    if dup:
        raise SystemExit(f"{dup} names collide after '|' -> '_'; fix before running ShapeMapper")

    # balance chunks by total length
    keep.sort(key=lambda k: -len(full[k]))
    bins = [[] for _ in range(args.chunks)]; tot = [0] * args.chunks
    for k in keep:
        i = tot.index(min(tot)); bins[i].append(k); tot[i] += len(full[k])

    with open(os.path.join(args.out, "nonhit_all.safe.fa"), "w") as fa_all, \
         open(os.path.join(args.out, "nonhit_namemap.tsv"), "w") as nm:
        nm.write("name\tsafe_name\tchunk\tlength\n")
        for i, b in enumerate(bins, 1):
            b.sort()
            with open(os.path.join(args.out, f"chunk_{i:02d}.safe.fa"), "w") as fa, \
                 open(os.path.join(args.out, f"chunk_{i:02d}.features.txt"), "w") as ft:
                for k in b:
                    rec = f">{safe(k)}\n{full[k]}\n"
                    fa.write(rec); fa_all.write(rec); ft.write(k + "\n")
                    nm.write(f"{k}\t{safe(k)}\t{i:02d}\t{len(full[k])}\n")
    print(f"full library: {len(full)} entries ({n_genome} genomes, {len(passing)} passing)")
    print(f"non-hit features: {len(keep)} (skipped {skipped_short} shorter than {args.min_len} nt), "
          f"{sum(tot)} nt, in {args.chunks} chunks of {', '.join(str(len(b)) for b in bins)} features")


if __name__ == "__main__":
    main()
