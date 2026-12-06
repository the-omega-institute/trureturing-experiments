"""Check every hard-bin prefix in the recorded Odlyzko zeros1 table."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys

from flint import arb, ctx

table = Path(sys.argv[1]).read_bytes()
assert sha256(table).hexdigest() == "3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632"
rows = table.splitlines()
perm = [5,7,1,3,4,6,0,2]
def permute(cell):
    return 8*perm[cell//8]+perm[cell%8]
def limit_sign(cell):
    if permute(cell) == cell:
        return 0
    i,j = divmod(cell,8)
    return 1 if j in (2,5) or (i in (2,5) and j not in (0,7)) else -1

ctx.prec = 125
rates = [4*arb(p).log()/arb.pi() for p in (2,3)]
counts = [0]*64
limit = [limit_sign(i) for i in range(64)]
mismatches = {i for i in range(64) if limit[i]}
total_matches = 0
start = None
runs = []
for n, row in enumerate(rows, 1):
    record = arb(row.strip().decode(), "0.000000003")
    bins = [(rate*record).floor() for rate in rates]
    assert all(b.is_exact() for b in bins),(n,bins)
    # Verify both endpoints of each positive interval avoid a bin boundary.
    # Sign reflection then sends each zero-based octant index to 7-i.
    for rate,positive in zip(rates,bins):
        negative=(-rate*record).floor()
        assert negative.is_exact() and int(positive.unique_fmpz())+int(negative.unique_fmpz())==-1
    i,j=(int(b.unique_fmpz())%8 for b in bins)
    for cell in (8*i+j,8*(7-i)+7-j):
        moved=permute(cell)
        counts[cell]+=1
        counts[moved]-=1
        for x in (cell,moved):
            sign=(counts[x]>0)-(counts[x]<0)
            if sign == limit[x]:mismatches.discard(x)
            else:mismatches.add(x)
    if not mismatches:
        total_matches+=1
        if start is None:start=n
    elif start is not None:
        runs.append((start,n-1)); start=None
    if n in (10000,10001,20000,50000,100000):
        print('prefix',n,'number of sign disagreements',len(mismatches),'cells',sorted(divmod(k,8) for k in mismatches))
if start is not None:runs.append((start,len(rows)))
print("Rows, matching prefixes, strict-sign runs:",len(rows),total_matches,len(runs))
print("First and last runs:",runs[:3],runs[-3:])
print("Longest run:",max(runs,key=lambda v:v[1]-v[0]))
print("Final finite gain:",Fraction(sum(abs(v) for v in counts),8*len(rows)))
wrong = [(divmod(k,8),counts[k],limit[k]) for k in range(64) if counts[k]*limit[k]<0]
regret = Fraction(sum(abs(v) for _,v,_ in wrong),4*len(rows))
print('Final strict reversals and frozen-rule regret:',wrong,regret)
print('Run containing 10,000:',[r for r in runs if r[0]<=10000<=r[1]])
assert (len(rows),total_matches,len(runs))==(100000,6807,30)
assert max(runs,key=lambda v:v[1]-v[0])==(13904,16598)
assert runs[-1]==(22824,22828)


assert [(i,d) for i,d,_ in wrong] == [((2,0),55),((5,7),55)]
assert regret == Fraction(11,40000)
assert Fraction(sum(abs(v) for v in counts),8*len(rows)) == Fraction(9539,200000)
assert [r for r in runs if r[0]<=10000<=r[1]] == [(9954,10060)]
