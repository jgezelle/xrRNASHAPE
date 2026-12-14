#!/usr/bin/env python3
"""
add_pseudoknot.py

Edit a dot-bracket structure: add helices (usually pseudoknots) and/or remove pairs at
chosen positions. Added helices displace whatever occupied those positions.

For each --pair i-j:n , the n base pairs (i, j), (i+1, j-1), ... (i+n-1, j-n+1) are added.
Every existing pair with an end at one of those positions is removed first; its partner
becomes unpaired and is reported. Each added helix gets its own bracket type, chosen so that
the written dot-bracket parses back to exactly the intended pair set.

Sequence complementarity of each added pair is checked (Watson-Crick and GU) and reported;
a non-complementary pair is a warning, not an error (manual structures may include one).

Usage:
  python3 add_pseudoknot.py IN.dbn --pair 329-332:349-352 -o OUT.dbn
  python3 add_pseudoknot.py IN.dbn --unpair 14-20 --unpair 305-307 -o OUT.dbn

  --pair A-B:C-D   pair A with D, A+1 with D-1, ... B with C. B-A must equal D-C.
                   The two sides may be given in either order.
  --unpair A-B     remove every pair with an end in A..B (a single position may be given
                   as A). Applied before --pair.
  Either option may be repeated; at least one is required.

Standard library only.
"""

import argparse

BRACKETS = [("(", ")"), ("[", "]"), ("{", "}"), ("<", ">"),
            ("A", "a"), ("B", "b"), ("C", "c"), ("D", "d")]
OPENERS = {o: c for o, c in BRACKETS}
CLOSERS = {c: o for o, c in BRACKETS}
WC = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")}


def read_dbn(path):
    lines = [l.rstrip("\n") for l in open(path) if l.strip()]
    header = lines[0] if lines[0].startswith(">") else ">structure"
    body = [l.strip() for l in lines if not l.startswith(">")]
    return header, body[0], body[1]


def parse_pairs(struct):
    """Return a set of (i, j) with 1-based i < j."""
    stacks = {o: [] for o in OPENERS}
    out = set()
    for k, ch in enumerate(struct, 1):
        if ch in OPENERS:
            stacks[ch].append(k)
        elif ch in CLOSERS:
            out.add((stacks[CLOSERS[ch]].pop(), k))
    return out


def helices(pairs):
    """Group a pair set into stacked helices, each a list of (i, j)."""
    out, cur = [], []
    for i, j in sorted(pairs):
        if cur and i == cur[-1][0] + 1 and j == cur[-1][1] - 1:
            cur.append((i, j))
        else:
            if cur:
                out.append(cur)
            cur = [(i, j)]
    if cur:
        out.append(cur)
    return out


def crosses(h1, h2):
    i1, j1 = h1[0][0], h1[0][1]
    i2, j2 = h2[0][0], h2[0][1]
    return (i1 < i2 < j1 < j2) or (i2 < i1 < j2 < j1)


def write_dbn(n, pairs):
    """Assign bracket types by greedy coloring of the helix crossing graph."""
    hs = helices(pairs)
    colors = {}
    for a, h in enumerate(hs):
        used = {colors[b] for b in range(a) if b in colors and crosses(h, hs[b])}
        c = next((k for k in range(len(BRACKETS)) if k not in used), None)
        if c is None:
            raise SystemExit("More crossing helices than bracket types available.")
        colors[a] = c
    s = ["."] * n
    for a, h in enumerate(hs):
        o, c = BRACKETS[colors[a]]
        for i, j in h:
            s[i - 1], s[j - 1] = o, c
    return "".join(s), [hs[a] for a in colors if colors[a] != 0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("infile")
    ap.add_argument("--pair", action="append", default=[],
                    help="A-B:C-D, e.g. 329-332:349-352")
    ap.add_argument("--unpair", action="append", default=[],
                    help="A-B or A: remove every pair with an end in this range")
    ap.add_argument("-o", "--out", required=True)
    args = ap.parse_args()

    if not args.pair and not args.unpair:
        raise SystemExit("give at least one --pair or --unpair")

    header, seq, struct = read_dbn(args.infile)
    s = seq.upper().replace("T", "U")
    pairs = parse_pairs(struct)
    n_start = len(pairs)

    # --unpair first
    strip = set()
    for spec in args.unpair:
        lo, _, hi = spec.partition("-")
        lo, hi = int(lo), int(hi or lo)
        if not (1 <= lo <= hi <= len(s)):
            raise SystemExit(f"--unpair {spec}: positions outside 1-{len(s)}")
        strip |= set(range(lo, hi + 1))
    unpaired = {p for p in pairs if p[0] in strip or p[1] in strip}
    pairs = pairs - unpaired

    new = set()
    for spec in args.pair:
        left, right = spec.split(":")
        a, b = (int(x) for x in left.split("-"))
        c, d = (int(x) for x in right.split("-"))
        if b - a != d - c:
            raise SystemExit(f"--pair {spec}: the two sides have different lengths")
        if a > c:                       # sides given 3' first; swap so a..b is the 5' side
            a, b, c, d = c, d, a, b
        if not (1 <= a <= b < c <= d <= len(s)):
            raise SystemExit(f"--pair {spec}: positions outside 1-{len(s)} or the sides overlap")
        for k in range(b - a + 1):
            new.add((a + k, d - k))

    ends = {x for p in new for x in p}
    removed = {p for p in pairs if p[0] in ends or p[1] in ends}
    orphaned = sorted(x for p in removed for x in p if x not in ends)

    kept = pairs - removed
    combined = kept | new
    out_struct, pk_helices = write_dbn(len(s), combined)
    if parse_pairs(out_struct) != combined:
        raise SystemExit("Internal error: written dot-bracket does not parse back to the pair set.")

    note = " ".join([f"-{u}" for u in args.unpair] + [f"+{p}" for p in args.pair])
    with open(args.out, "w") as fh:
        fh.write(f"{header} | {note}\n{seq}\n{out_struct}\n")

    print(f"pairs: {n_start} in, {len(unpaired) + len(removed)} removed, "
          f"{len(new)} added, {len(combined)} out")
    if unpaired:
        print("removed by --unpair:", ", ".join(f"{i}-{j}" for i, j in sorted(unpaired)))
    if removed:
        print("removed (displaced by --pair):", ", ".join(f"{i}-{j}" for i, j in sorted(removed)))
    if orphaned:
        print("now unpaired (partners of removed pairs):", ", ".join(map(str, orphaned)))
    bad = [(i, j) for i, j in sorted(new) if (s[i - 1], s[j - 1]) not in WC]
    if new:
        print("added:", ", ".join(f"{i}{s[i-1]}-{j}{s[j-1]}" for i, j in sorted(new)))
    if bad:
        print("WARNING, not complementary:", ", ".join(f"{i}-{j}" for i, j in bad))
    if pk_helices:
        print("crossing (pseudoknot) helices in the output:",
              "; ".join(f"{h[0][0]}-{h[-1][0]}/{h[-1][1]}-{h[0][1]}" for h in pk_helices))
    touched = {x for p in new | unpaired | removed for x in p}
    lo = min(touched) - 6
    hi = max(touched) + 6
    lo, hi = max(1, lo), min(len(s), hi)
    print(f"region {lo}-{hi}")
    print("  seq ", seq[lo - 1:hi])
    print("  in  ", struct[lo - 1:hi])
    print("  out ", out_struct[lo - 1:hi])
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
