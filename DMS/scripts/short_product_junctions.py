#!/usr/bin/env python3
"""
short_product_junctions.py

Classify R1 reads of an amplicon library and locate internal deletions in short products.

For each R1 read (Azenta-trimmed, so a read shorter than the read length = the whole insert):
  1. Place the first and last SEED nt of the read on the reference (exact match).
  2. Classify:
       full_length   read length >= FULL_MIN (insert longer than the read)
       primer_dimer  read length < DIMER_MAX
       contiguous    first/last seeds placed and ref span == read length (no deletion)
       deletion      first/last seeds placed and ref span > read length
       insertion     first/last seeds placed and ref span < read length
       unplaced      a seed is not found in the reference
  3. For deletions: find the split point in the read that minimizes mismatches of
     read[:i] vs ref(left block) plus read[i:] vs ref(right block). Point mutations
     (e.g. DMS-induced) only add mismatches; they do not move the best split.
     The deleted reference segment is reported in reference coordinates (1-based).
     Deletions flanked by identical sequence (microhomology) have several equally
     good split points; the leftmost is reported and the homology length is given.

Usage:
  python3 short_product_junctions.py REF.fa READS_R1.fastq.gz [--max-reads N]

Output (stdout): class counts, read-length summary per class, and the most common
deletions with counts, deleted segment, deletion length, microhomology and flanking sequence.

Standard library only.
"""

import argparse
import gzip
from collections import Counter

SEED = 15         # nt used to place read ends on the reference
FULL_MIN = 280    # R1 length at or above this = full-length insert (reads are ~300 nt)
DIMER_MAX = 60    # R1 length below this = primer dimer
TOP_N = 20        # number of deletions to report


def read_fasta(path):
    seq = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip().upper())
    return "".join(seq)


def read_fastq_seqs(path, max_reads):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for n, line in enumerate(fh):
            if n % 4 == 1:
                yield line.strip().upper()
                if max_reads and (n // 4 + 1) >= max_reads:
                    return


def best_split(read, ref, left_start, right_end):
    """
    left block:  read[:i]  aligned to ref[left_start : left_start + i]
    right block: read[i:]  aligned to ref[right_end - (len(read) - i) : right_end]
    Return (i, mismatches, number_of_equally_good_splits).
    left_start: 0-based start of left block; right_end: 0-based exclusive end of right block.
    """
    L = len(read)
    # cumulative mismatches of the left block for each i
    left_mm = [0] * (L + 1)
    for k in range(L):
        r = left_start + k
        mm = 1 if (r >= len(ref) or read[k] != ref[r]) else 0
        left_mm[k + 1] = left_mm[k] + mm
    # cumulative mismatches of the right block, from the read end backwards
    right_mm = [0] * (L + 1)
    for k in range(L - 1, -1, -1):
        r = right_end - (L - k)
        mm = 1 if (r < 0 or read[k] != ref[r]) else 0
        right_mm[k] = right_mm[k + 1] + mm
    totals = [left_mm[i] + right_mm[i] for i in range(L + 1)]
    best = min(totals)
    best_is = [i for i, t in enumerate(totals) if t == best]
    return best_is[0], best, len(best_is)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref")
    ap.add_argument("reads")
    ap.add_argument("--max-reads", type=int, default=0, help="0 = all reads")
    args = ap.parse_args()

    ref = read_fasta(args.ref)
    classes = Counter()
    lengths = {}
    deletions = Counter()   # (del_start, del_end) 1-based inclusive -> count
    del_info = {}

    for read in read_fastq_seqs(args.reads, args.max_reads):
        L = len(read)
        if L >= FULL_MIN:
            cls = "full_length"
        elif L < DIMER_MAX:
            cls = "primer_dimer"
        else:
            first = ref.find(read[:SEED])
            last = ref.find(read[-SEED:])
            if first < 0 or last < 0:
                cls = "unplaced"
            else:
                span = (last + SEED) - first
                if span == L:
                    cls = "contiguous"
                elif span < L:
                    cls = "insertion"
                else:
                    cls = "deletion"
                    i, mm, n_equal = best_split(read, ref, first, last + SEED)
                    del_start0 = first + i                  # 0-based first deleted ref position
                    del_len = span - L
                    key = (del_start0 + 1, del_start0 + del_len)   # 1-based inclusive
                    deletions[key] += 1
                    if key not in del_info:
                        del_info[key] = {
                            "len": del_len,
                            "microhomology": n_equal - 1,
                            "left_flank": ref[max(0, del_start0 - 10):del_start0],
                            "deleted_5p": ref[del_start0:del_start0 + 10],
                            "deleted_3p": ref[del_start0 + del_len - 10:del_start0 + del_len],
                            "right_flank": ref[del_start0 + del_len:del_start0 + del_len + 10],
                            "mismatches": mm,
                        }
        classes[cls] += 1
        lengths.setdefault(cls, []).append(L)

    total = sum(classes.values())
    print(f"reference length: {len(ref)}")
    print(f"reads: {total}")
    print("\nclass\tcount\tpercent\tmedian_len\tmin_len\tmax_len")
    for cls in ["full_length", "contiguous", "deletion", "insertion", "primer_dimer", "unplaced"]:
        n = classes.get(cls, 0)
        if n:
            ls = sorted(lengths[cls])
            print(f"{cls}\t{n}\t{100 * n / total:.1f}\t{ls[len(ls) // 2]}\t{ls[0]}\t{ls[-1]}")

    print(f"\ntop {TOP_N} deletions (reference coordinates, 1-based inclusive)")
    print("count\tpct_of_reads\tdel_start\tdel_end\tdel_len\tmicrohomology_nt\t"
          "left_flank|deleted_5p...deleted_3p|right_flank")
    for (s, e), n in deletions.most_common(TOP_N):
        d = del_info[(s, e)]
        print(f"{n}\t{100 * n / total:.1f}\t{s}\t{e}\t{d['len']}\t{d['microhomology']}\t"
              f"{d['left_flank']}|{d['deleted_5p']}...{d['deleted_3p']}|{d['right_flank']}")


if __name__ == "__main__":
    main()
