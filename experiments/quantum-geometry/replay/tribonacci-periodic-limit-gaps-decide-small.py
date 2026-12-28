#!/usr/bin/env python3
"""The labels for which the binary64 scan gives a small or no lower bound, recomputed in ball arithmetic
(note tribonacci-periodic-limit-gaps.md, Section 4.4).

usage: tribonacci-periodic-limit-gaps-decide-small.py SCAN THR
SCAN is the output of tribonacci-periodic-limit-gaps-chat-scan.c run with the threshold THR.  Its lines "CAND a b lower upper" list every label
whose lower bound is below THR, and its last line says how many of them have the lower bound 0; the program checks that number, so that a
truncated file is refused.  Reads SCAN, writes no file.  Needs python-flint."""
import sys
sys.dont_write_bytecode = True
from tribonacci_periodic_limit_gaps_chat_bounds import bounds, arb, fmt, nu_float, self_test, outward
self_test()
thr=float(sys.argv[2]); rows=[]; bad=0; left=None
for l in open(sys.argv[1]):
    p=l.split()
    if l.startswith("RESULT: |c| > 0 for every label, except "): left=int(p[8])
    if p and p[0]=="CAND":
        a,b=int(p[1]),int(p[2]); lo0,hi0=float(p[3]),float(p[4])
        n,m,tail,c=bounds(a,b,rel=arb(10)**(-20))
        lo=(abs(m)-tail).lower(); hi=(abs(m)+tail).upper()
        ok = lo>0; inside = float(lo)>=lo0*(1-1e-5) and float(hi)<=hi0*(1+1e-5)
        if not ok or not inside: bad+=1; print("PROBLEM",a,b,lo,hi,lo0,hi0)
        rows.append((float(lo),a,b,arb(lo),arb(hi),n,lo0==0))
rows.sort(); assert left==sum(r[6] for r in rows), "the scan output is incomplete"
print(f"{len(rows)} candidate labels (a>=0 half) with binary64 lower bound < {thr:g}; undecided there: {sum(r[6] for r in rows)}")
print(f"ball arithmetic: strictly positive for {sum(1 for r in rows if r[3]>0)}; problems {bad}")
print("the smallest ones (complete below %g):"%thr)
for r in rows[:12]:
    print(f"  +-({r[1]},{r[2]})  nu = {fmt(nu_float(r[1],r[2]),12)}  {outward(r[3],12,False)} <= |c| <= {outward(r[4],12,True)}  level {r[5]}")
good=bad==0 and all(r[3]>0 for r in rows)
print("RESULT:","all strictly positive" if good else "PROBLEM"); sys.exit(0 if good else 1)
