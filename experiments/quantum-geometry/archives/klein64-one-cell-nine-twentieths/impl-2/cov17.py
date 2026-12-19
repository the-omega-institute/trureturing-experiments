"""r17: coverage check of the certificate runs in runs/*.out with exact rationals.
Each run covers c in [c_k, c_{k+1}] with c_k = (cn*hd*(N-k) + hn*cd*k)/(cd*hd*N) (the program's own formula).
For each design and each of R1, R2, R3, START, the PASS runs (no failures, no open boxes, exit 0, mut=none)
must tile the design's segment exactly: d1 [21/50, 11/25], d2 [11/25, 9/20]."""
import re, glob, sys
from fractions import Fraction as F

SEG = {1: (F(21, 50), F(11, 25)), 2: (F(11, 25), F(9, 20))}
runs = []
bad = 0
for fn in sorted(glob.glob('runs/*.out')):
    t = open(fn).read()
    h = re.search(r'^R(\S+) design=d(\d) mut=(\S+) c in \[(\d+)/(\d+),(\d+)/(\d+)\] piece (\d+)/(\d+)', t, re.M)
    r = re.search(r'boxes evaluated (\d+), leaves verified (\d+), leaves empty (\d+), failed (\d+), open (\d+), max depth (\d+), min leaf score (\S+), (\d+)s -> (\w+)', t)
    ex = re.search(r'^exit (\d+)', t, re.M)
    if not h or not r or not ex:
        print('unparsed', fn); bad += 1; continue
    reg, des, mut = h.group(1), int(h.group(2)), h.group(3)
    cn, cd, hn, hd, k, n = map(int, h.groups()[3:9])
    a = F(cn * hd * (n - k) + hn * cd * k, cd * hd * n); b = F(cn * hd * (n - k - 1) + hn * cd * (k + 1), cd * hd * n)
    ok = (r.group(9) == 'PASS' and int(r.group(4)) == 0 and int(r.group(5)) == 0 and int(ex.group(1)) == 0 and mut == 'none'
          and 'split var' not in t)
    runs.append(dict(fn=fn, reg=reg, des=des, a=a, b=b, ok=ok, boxes=int(r.group(1)), depth=int(r.group(6)), sec=int(r.group(8)), res=r.group(9)))
tot_boxes = tot_sec = 0; maxdep = 0
for des in (1, 2):
    for reg in ('1', '2', '3', 'S'):
        rs = sorted([x for x in runs if x['des'] == des and x['reg'] == reg and x['ok']], key=lambda x: (x['a'], x['b']))
        lo, hi = SEG[des]
        cur = lo; gap = None
        for x in rs:
            if x['a'] > cur:
                gap = (cur, x['a']); break
            cur = max(cur, x['b'])
        covered = gap is None and cur >= hi and (not rs or rs[0]['a'] <= lo)
        nb = sum(x['boxes'] for x in rs); ns = sum(x['sec'] for x in rs); md = max([x['depth'] for x in rs] or [0])
        tot_boxes += nb; tot_sec += ns; maxdep = max(maxdep, md)
        print(f"d{des} R{reg}: {len(rs)} PASS runs, covered [{lo},{hi}]: {'YES' if covered else 'NO'}"
              f"{'' if covered else f' (first gap {gap}, reached {cur})'}; boxes {nb:,}, max depth {md}, {ns} s")
        if not covered:
            bad += 1
print(f"total over PASS runs used: {tot_boxes:,} boxes, {tot_sec} s, max depth {maxdep}")
others = [x for x in runs if not x['ok']]
print(f"runs not used (timeout/fail/mutation): {len(others)}")
for x in others:
    print(f"   {x['fn']}: {x['res']}")
print("COVERAGE OK" if bad == 0 else f"COVERAGE PROBLEMS: {bad}")
sys.exit(1 if bad else 0)
