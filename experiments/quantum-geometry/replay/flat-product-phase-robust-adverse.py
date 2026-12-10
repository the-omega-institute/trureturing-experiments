import json
import sys
from collections import Counter
from itertools import product
from fractions import Fraction as F
from math import comb
from hashlib import sha256

N, D = 279, 4_000_000
TARGET = F(1,20)
if not __debug__:
    raise SystemExit("Run with Python assertions enabled.")
if len(sys.argv) != 2:
    raise SystemExit("Supply the cap-15 --adverse-56 Bellman JSONL.")

with open(sys.argv[1]) as data:
    meta, *rows = map(json.loads, data)
assert meta == {
    "caps": [15]*6,
    "geometryStates": 1800511,
    "states": 28808176,
    "horizon": N,
}
grid = 2**27
expected_initial = {277: 120527157, 278: 120658735, 279: 120789092}
assert [(row["h"], row["initial"]) for row in rows] == list(expected_initial.items())
for row in rows:
    h, initial = row["h"], row["initial"]
    coarse_error = 5*h + 1
    risk_lo = grid - initial - coarse_error
    risk_hi = grid - initial + coarse_error
    assert row["denominator"] == 2*grid and row["error"] == coarse_error
    assert (row["riskLo"], row["riskHi"]) == (risk_lo, risk_hi)
    assert row["strictPass"] == (10*risk_hi < grid)
    assert row["strictFail"] == (10*risk_lo > grid)
    digest = sha256(str(10*initial-9*grid).encode("ascii")).hexdigest()
    assert row["sha256"] == digest
row = rows[-1]
# The floor deficits across at most four hits sum to at most 74/25 units.
CENSORED = F((grid-row["initial"])*25-(N*99+25),50*grid)
assert CENSORED == F(167844127,3355443200)

# One integer per ten remaining-horizon layers. Each unit is 1/(16*10^9) TV-risk.
PRICE = [0,0,0,0,0,0,0,0,1,3,7,12,21,32,66,104,158,208,257,302,348,455,561,646,725,785,840,884]
PRICE_DEN = 16*10**9
assert len(PRICE) == 28 and min(PRICE) == 0

def priced_edge(mult, check):
    # State indices 0..28 represent scores -14..14. Index 29 is wrong freeze.
    # Correct freeze has value zero. A mismatch pays one immediately.
    H, L = 224000-mult*56, 96000+mult*56
    hit, miss, stay = 2*H, 2*L, D-640000
    failure = hit-miss
    old = [0]*30
    denominator = 2*PRICE_DEN
    power = 1
    for h in range(1,N+1):
        price = PRICE[(h-1)//10] if check else 0
        penalty = price*mult*power
        nxt = []
        for i in range(29):
            up = 0 if i == 28 else old[i+1]
            down = old[29] if i == 0 else old[i-1]
            nxt.append(max(D*old[i], hit*up+miss*down+stay*old[i]-D*penalty))
        nxt.append(max(D*old[29], failure*denominator+(D-failure)*old[29]-D*penalty))
        assert 0 <= min(nxt) <= max(nxt) <= D*denominator
        old = nxt
        denominator *= D
        power *= D
    return F(old[14],denominator)

def unpriced_forward(mult):
    hit, miss = 448000-112*mult, 192000+112*mult
    stay, bad = D-hit-miss, hit-miss
    live = {0:1}
    wrong = safe = failed = 0
    for h in range(1,N+1):
        wrong, safe, failed = (D-bad)*wrong, D*safe, D*failed+bad*wrong
        nxt = {}
        for i, w in live.items():
            for j, p in ((i+1,hit),(i-1,miss),(i,stay)):
                if j == 15:
                    safe += w*p
                elif j == -15:
                    wrong += w*p
                else:
                    nxt[j] = nxt.get(j,0)+w*p
        live = nxt
        assert sum(live.values())+wrong+safe+failed == D**h
    return F(failed,D**N)

for mult in (1,2):
    assert priced_edge(mult,False) == unpriced_forward(mult)
fee = F(sum(PRICE[(h-1)//10] for h in range(1,N+1)),PRICE_DEN)
charge = fee + 2*priced_edge(1,True) + 4*priced_edge(2,True)
lower = CENSORED-charge
assert F(9160864983507,10**18) < charge < F(9160864983508,10**18)
assert F(50012286972369,10**15) < lower < F(50012286972370,10**15)

def transfer(units, a, b):
    # m is in units of 1/10^8. Choose an independent-singleton cutoff
    # obtained by taking a agreeing and b disagreeing outcomes.
    U = 10**8
    A0,B0,Z = 14*U//125-units,6*U//125+units,105*U//125
    A1,B1 = 14*U//125-5600,6*U//125+5600
    assert A0+B0+Z == A1+B1+Z == U
    powers = [[p**i for i in range(N+1)] for p in (A0,B0,A1,B1,Z)]
    ah,bh,ar,br,stay = powers
    ha = [ar[i]*ah[N-i] for i in range(N+1)]
    hb = [br[i]*bh[N-i] for i in range(N+1)]
    numcut = ha[a]*hb[b]
    k = F(numcut,ah[N]*bh[N])
    p0 = p1 = 0
    mass0 = mass1 = 0
    for i in range(N+1):
        for j in range(N-i+1):
            c = comb(N,i)*comb(N-i,j)*stay[N-i-j]
            m0,m1 = c*ah[i]*bh[j],c*ar[i]*br[j]
            mass0 += m0
            mass1 += m1
            if ha[i]*hb[j] > numcut:
                p0 += m0
                p1 += m1
    assert mass0 == mass1 == U**N
    p0,p1 = F(p0,U**N),F(p1,U**N)
    return p1+k*(TARGET-p0), p0, k

# Exact 54.74 ppm witness, reusing the checked 56 ppm censored Bellman row.
bound, p0, cutoff = transfer(5474,27,19)
assert F(500122611044,10**13) < bound < F(500122611045,10**13)
assert F(2586,10**11) < lower-bound < F(2587,10**11)
assert (lower-bound)/cutoff > F(2585,10**11)
for name,value in (
    ('price_sum',fee),('priced_charge',charge),('risk_lower_56',lower),
    ('transfer_at_target',bound),('risk_margin_54_74',(lower-bound)/cutoff)
):
    print(name,format(float(value),'.17g'),sha256(str(value).encode()).hexdigest())


# Audit the raw physical label model for both channels.
edges = ((1,2),(0,3),(1,3),(0,2),(2,3),(0,1))
active = {(4,0):(0,1),(2,3):(2,),(1,2):(3,),(0,1):(4,),(3,4):(5,)}
def ports(mid):
    pairs = [(tuple(sorted(((mid-r)%5,(mid+r)%5))),d) for r,d in product((1,2),(-1,1))]
    return [((mid,),0)] + pairs

count = 0
for i,j in product(range(5),repeat=2):
    rows = []
    for (p,u),(q,v) in product(ports(i),ports(j)):
        matches = [e for e,(a,b) in enumerate(edges) if p==(a,b) and q==(a+1,b+1)]
        assert len(matches) <= 1
        rows.append((matches[0],-u*v) if matches else (-1,0))
    observed = Counter(e for e,s in rows if e>=0)
    assert observed == Counter({e:4 for e in active.get((i,j),())})
    k = len(observed)
    for x,y,c,z in product((-1,1),repeat=4):
        signs = (x,y,x*c,y*c,c,z)
        nominal = [F(5+2*s*signs[e],125) if e>=0 else F(1,25) for e,s in rows]
        assert sum(nominal) == 1
        for m in (F(5474,10**8),F(56,10**6)):
            keep = 1-m*125/(4*k) if k else F(1)
            actual = [keep*r+(1-keep)/25 for r in nominal]
            assert sum(actual) == 1
            assert sum(abs(r-t) for r,t in zip(nominal,actual))/2 == (m if k else 0)
            for e in active.get((i,j),()):
                assert sum(r for r,(ee,_) in zip(actual,rows) if e==ee) == F(20,125)
                for score in (-1,1):
                    prob = (5+2*keep*score*signs[e])/125
                    assert sum(1 for r,es in zip(actual,rows) if es==(e,score) and r==prob) == 2
            count += 1
assert count == 800
print('800 exact physical setting, fixture, radius rows')
