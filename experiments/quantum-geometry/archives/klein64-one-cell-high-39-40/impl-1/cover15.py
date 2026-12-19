#!/usr/bin/env python3
"""Exact check that the archived cert15 records cover each rectangle without a gap.

Usage (from impl-1/):  python3 -I cover15.py params17_copy.txt runs/cert

PARAMS rows: name ca cb kappa xlo W LamW Theta g, each as numerator denominator.
Every file *.out in CERTDIR must be one passing cert15 record named RECT_an o ad_bn o bd.out.
For each record the check requires:
  - the c range in the header equals the one in the file name, and lies in the rectangle RECT;
  - kappa, Theta, g (printed as rho), xlo, W and LamW in the header equal the PARAMS row of RECT;
  - "fine (P') check on" and "box contraction on" are printed; no mutation, sub-box, half-u,
    l-piece or counterexample-search line is printed;
  - the l range of the initial box is exactly [0, W/4];
  - the result line reads "failed 0, ... -> PASS" and the last line is "rc=0".
Per rectangle, the c ranges sorted by their left end must start at c_a, end at c_b, and each must
begin where the previous one ends. All comparisons use fractions.Fraction.
The last line is COVER15 PASS or COVER15 FAIL.
"""
import os
import re
import sys
from fractions import Fraction as F

HEAD = re.compile(r'^c in \[(\d+)/(\d+),(\d+)/(\d+)\] k=(\d+)/(\d+) TH=(\d+)/(\d+) rho=(\d+)/(\d+) '
                  r'xlo=(\d+)/(\d+) W=(\d+)/(\d+) LW=(\d+)/(\d+)$')
NAME = re.compile(r'^(Q\d{3})_(\d+)o(\d+)_(\d+)o(\d+)\.out$')
RES = re.compile(r'^  boxes evaluated (\d+), leaves verified \d+ \(of which V2 skipped by gap \d+\), '
                 r'leaves empty \d+, max depth (\d+), failed 0, (\d+)s -> PASS$')
FORBIDDEN = ('MUTATION', 'SUBBOX', 'USIDE', 'CEX', 'COUNTEREXAMPLE', 'l piece', 'FAIL', 'TIMEOUT', 'side FAIL')


def read_params(fn):
    rows = {}
    for line in open(fn):
        t = line.split()
        if not t:
            continue
        v = list(map(int, t[1:]))
        q = [F(v[2 * i], v[2 * i + 1]) for i in range(8)]
        rows[t[0]] = dict(ca=q[0], cb=q[1], k=q[2], xlo=q[3], W=q[4], LW=q[5], TH=q[6], g=q[7])
    return rows


def check_record(path, fn, rows):
    """Return (rect, a, b, boxes, depth, seconds) or raise ValueError with the reason."""
    m = NAME.match(fn)
    if not m:
        raise ValueError('file name')
    rect = m.group(1)
    if rect not in rows:
        raise ValueError('unknown rectangle')
    r = rows[rect]
    a, b = F(int(m.group(2)), int(m.group(3))), F(int(m.group(4)), int(m.group(5)))
    lines = open(path).read().split('\n')
    if lines[-1] == '':
        lines.pop()
    for w in FORBIDDEN:
        if any(w in x for x in lines):
            raise ValueError(f'line with {w!r}')
    if "  fine (P') check on" not in lines or '  box contraction on' not in lines:
        raise ValueError('fine check or contraction not on')
    hs = [x for x in lines if x.startswith('c in [')]
    if len(hs) != 1 or not HEAD.match(hs[0]):
        raise ValueError('header')
    v = list(map(int, HEAD.match(hs[0]).groups()))
    q = [F(v[2 * i], v[2 * i + 1]) for i in range(8)]
    if (q[0], q[1]) != (a, b):
        raise ValueError('c range in header differs from file name')
    if not (r['ca'] <= a < b <= r['cb']):
        raise ValueError('c range not inside the rectangle')
    if (q[2], q[3], q[4], q[5], q[6], q[7]) != (r['k'], r['TH'], r['g'], r['xlo'], r['W'], r['LW']):
        raise ValueError('constants differ from PARAMS')
    ib = [x for x in lines if x.startswith('  initial box:')]
    iv = re.findall(r'\[([-0-9.e+]+),([-0-9.e+]+)\]', ib[0]) if len(ib) == 1 else []
    if len(iv) != 7 or (F(iv[1][0]), F(iv[1][1])) != (0, r['W'] / 4):
        raise ValueError('l range of the initial box is not [0, W/4]')
    res = [RES.match(x) for x in lines if x.startswith('  boxes evaluated')]
    if len(res) != 1 or res[0] is None:
        raise ValueError('result line')
    if lines[-1] != 'rc=0':
        raise ValueError('last line is not rc=0')
    g = res[0]
    return rect, a, b, int(g.group(1)), int(g.group(2)), int(g.group(3))


def main():
    rows = read_params(sys.argv[1])
    d = sys.argv[2]
    ok = True
    pieces = {name: [] for name in rows}
    for fn in sorted(os.listdir(d)):
        if not fn.endswith('.out'):
            continue
        try:
            rect, a, b, nb, dep, sec = check_record(os.path.join(d, fn), fn, rows)
        except ValueError as e:
            print(f'REJECTED {fn}: {e}')
            ok = False
            continue
        pieces[rect].append((a, b, nb, dep, sec))
    tot = dict(pieces=0, boxes=0, sec=0, depth=0)
    rels = {}
    for name, r in rows.items():
        P = sorted(pieces[name])
        width = r['cb'] - r['ca']
        joined = bool(P) and P[0][0] == r['ca'] and P[-1][1] == r['cb'] and all(
            P[i][1] == P[i + 1][0] for i in range(len(P) - 1))
        ok = ok and joined
        nb = sum(p[2] for p in P)
        sec = sum(p[4] for p in P)
        dep = max((p[3] for p in P), default=0)
        rel = min(((p[1] - p[0]) / width for p in P), default=F(0))
        rels[name] = rel
        tot['pieces'] += len(P)
        tot['boxes'] += nb
        tot['sec'] += sec
        tot['depth'] = max(tot['depth'], dep)
        print(f"{name} [{r['ca']}, {r['cb']}] pieces {len(P)} {'JOINED' if joined else 'NOT JOINED'} "
              f"narrowest {rel} of the rectangle, boxes {nb} sec {sec} maxdepth {dep}")
    least = min(rels.values())
    print(f"total: {len(rows)} rectangles, {tot['pieces']} pieces, boxes {tot['boxes']}, sec {tot['sec']}, "
          f"maxdepth {tot['depth']}, narrowest piece {least} of its rectangle "
          f"({', '.join(n for n in rels if rels[n] == least)})")
    print('COVER15', 'PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
