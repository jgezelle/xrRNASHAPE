#!/usr/bin/env python3
"""
transfer_pairs.py

Replace the structure of one region of a base model with the structure of the same region
from a donor model (e.g. a manually edited dot-bracket), and write the combined dot-bracket.

  1. All base pairs of the base model with at least one end inside the region are removed
     (their partners outside the region become unpaired; these are listed).
  2. All donor pairs with both ends inside the region are added, including pseudoknot
     brackets ([], {}, <>), at donor position + offset.
  3. Donor pairs that cross the region boundary are reported and not transferred.
  4. The sequences of base and donor must match over the region (U/T treated as equal).

Output: dot-bracket file (header, sequence, structure). Pseudoknot pairs keep their bracket type.

Usage:
  python3 transfer_pairs.py BASE.dbn DONOR.dbn --start 142 --end 220 [--offset 0] -o OUT.dbn

  --start/--end : region in base-model coordinates (1-based, inclusive)
  --offset      : base position = donor position + offset (0 if the donor starts at base position 1)

Standard library only.
"""

import argparse

BRACKETS = [("(", ")"), ("[", "]"), ("{", "}"), ("<", ">")]


def read_dbn(path):
    lines = [l.strip() for l in open(path) if l.strip()]
    header = lines[0] if lines[0].startswith(">") else ">structure"
    body = [l for l in lines if not l.startswith(">")]
    return header, body[0], body[1]


def pairs_with_type(struct):
    """Return {(i, j): open_bracket} with 1-based i < j."""
    stacks = {o: [] for o, _ in BRACKETS}
    closer = {c: o for o, c in BRACKETS}
    out = {}
    for k, ch in enumerate(struct, 1):
        if ch in stacks:
            stacks[ch].append(k)
        elif ch in closer:
            i = stacks[closer[ch]].pop()
            out[(i, k)] = closer[ch]
    return out


def to_dbn(n, pairs):
    s = ["."] * n
    for (i, j), o in pairs.items():
        c = dict(BRACKETS)[o]
        s[i - 1], s[j - 1] = o, c
    return "".join(s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("base")
    ap.add_argument("donor")
    ap.add_argument("--start", type=int, required=True)
    ap.add_argument("--end", type=int, required=True)
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()

    bh, bseq, bstr = read_dbn(a.base)
    dh, dseq, dstr = read_dbn(a.donor)
    norm = lambda s: s.upper().replace("T", "U")

    # sequence check over the region
    seg_b = norm(bseq[a.start - 1:a.end])
    seg_d = norm(dseq[a.start - 1 - a.offset:a.end - a.offset])
    if seg_b != seg_d:
        raise SystemExit(f"Sequence mismatch in region {a.start}-{a.end}:\nbase  {seg_b}\ndonor {seg_d}")

    inside = lambda x: a.start <= x <= a.end
    base = pairs_with_type(bstr)
    donor = {(i + a.offset, j + a.offset): o for (i, j), o in pairs_with_type(dstr).items()}

    removed = {p: o for p, o in base.items() if inside(p[0]) or inside(p[1])}
    kept = {p: o for p, o in base.items() if p not in removed}
    added = {p: o for p, o in donor.items() if inside(p[0]) and inside(p[1])}
    donor_crossing = [p for p in donor if inside(p[0]) != inside(p[1])]

    combined = dict(kept)
    combined.update(added)
    out_str = to_dbn(len(bstr), combined)

    # if a nested pair of the region now crosses a kept pair, it must use a different bracket type
    check = pairs_with_type(out_str)
    if set(check) != set(combined):
        raise SystemExit("Bracket conflict: a transferred '()' pair crosses a kept pair. "
                         "Change that helix to '[]' in the donor and rerun.")

    with open(a.out, "w") as fh:
        fh.write(f">{bh.lstrip('>')} | region {a.start}-{a.end} from {a.donor}\n{bseq}\n{out_str}\n")

    print(f"base pairs: {len(base)}  removed (end in region): {len(removed)}  "
          f"added from donor: {len(added)}  total: {len(combined)}")
    lost = sorted(p for p in removed if not (inside(p[0]) and inside(p[1])))
    if lost:
        print("base pairs crossing the region boundary (removed; outside partner now unpaired):",
              ", ".join(f"{i}-{j}" for i, j in lost))
    if donor_crossing:
        print("donor pairs crossing the region boundary (not transferred):",
              ", ".join(f"{i}-{j}" for i, j in sorted(donor_crossing)))
    pk = sorted(p for p, o in added.items() if o != "(")
    if pk:
        print("pseudoknot pairs transferred:", ", ".join(f"{i}-{j}" for i, j in pk))
    print(f"region {a.start}-{a.end}")
    print("  base     ", bstr[a.start - 1:a.end])
    print("  combined ", out_str[a.start - 1:a.end])
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
