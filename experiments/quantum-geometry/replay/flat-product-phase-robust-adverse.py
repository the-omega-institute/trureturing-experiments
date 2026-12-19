import json
import sys
from collections import Counter
from itertools import combinations_with_replacement, product
from fractions import Fraction as F
from math import comb, lcm, prod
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

def transfer(units, a, b, U=10**8):
    # Choose an independent-singleton cutoff at a agreeing and b
    # disagreeing outcomes, with the target radius in units of 1/U.
    A0,B0,Z = 14*U//125-units,6*U//125+units,105*U//125
    reference = 56*U//10**6
    A1,B1 = 14*U//125-reference,6*U//125+reference
    assert A0+B0+Z == A1+B1+Z == U
    powers = [[p**i for i in range(N+1)] for p in (A0,B0,A1,B1,Z)]
    ah,bh,ar,br,stay = powers
    ha = [ar[i]*ah[N-i] for i in range(N+1)]
    hb = [br[i]*bh[N-i] for i in range(N+1)]
    numcut = ha[a]*hb[b]
    k = F(numcut,ah[N]*bh[N])
    p0 = p1 = tie0 = 0
    mass0 = mass1 = 0
    for i in range(N+1):
        for j in range(N-i+1):
            c = comb(N,i)*comb(N-i,j)*stay[N-i-j]
            m0,m1 = c*ah[i]*bh[j],c*ar[i]*br[j]
            mass0 += m0
            mass1 += m1
            ratio_num = ha[i]*hb[j]
            if ratio_num > numcut:
                p0 += m0
                p1 += m1
            elif ratio_num == numcut:
                tie0 += m0
    assert mass0 == mass1 == U**N
    p0,p1 = F(p0,U**N),F(p1,U**N)
    return p1+k*(TARGET-p0), p0, k, F(tie0,U**N)

# Exact 54.74 ppm witness, reusing the checked 56 ppm censored Bellman row.
bound, _, cutoff, _ = transfer(5474,27,19)
assert F(500122611044,10**13) < bound < F(500122611045,10**13)
assert F(2586,10**11) < lower-bound < F(2587,10**11)
assert (lower-bound)/cutoff > F(2585,10**11)
for name,value in (
    ('price_sum',fee),('priced_charge',charge),('risk_lower_56',lower),
    ('transfer_at_target',bound),('risk_margin_54_74',(lower-bound)/cutoff)
):
    print(name,format(float(value),'.17g'),sha256(str(value).encode()).hexdigest())



# At 56 ppm, bound first-mismatch probability with two priced groups.
# A shot queries both shared edges, queries one singleton, or does neither.
GRID = PRICE_DEN*10**6
GROUP_PRICE = [(105*p+50)//100 for p in PRICE]
FEES = [GROUP_PRICE[(h-1)//10]*10**6 for h in range(1,N+1)]
TRANSFER_DEN = 10**10
NEW_RADIUS_NUM = 546866


def grouped_charge(size, shared, mult):
    states = list(combinations_with_replacement(range(-15,16), size))
    assert len(states) == (496 if shared else 46376)
    index = {s: i for i,s in enumerate(states)}
    hit, miss = 448000-112*mult, 192000+112*mult
    actions = []
    for s in states:
        # Identical singleton scores give identical actions in sorted coordinates.
        queries = [range(size)] if shared else [
            (e,) for e in range(size) if e == 0 or s[e] != s[e-1]
        ]
        state_actions = []
        for query in queries:
            mismatch = 0
            hits = []
            for e in query:
                if s[e] == -15:
                    mismatch += hit-miss
                elif s[e] != 15:
                    for step, weight in ((1,hit),(-1,miss)):
                        new_score = s[:e] + (s[e]+step,) + s[e+1:]
                        hits.append((index[tuple(sorted(new_score))], weight))
            stay = D - mismatch - sum(weight for _,weight in hits)
            assert stay >= 0
            if mismatch or hits:
                state_actions.append((mismatch*GRID, stay, hits))
        actions.append(state_actions)

    old = [0]*len(states)
    for fee in FEES:
        next_values = old.copy()  # Waiting is free and leaves the scores unchanged.
        for i, state_actions in enumerate(actions):
            best = old[i]
            for reward, stay, hits in state_actions:
                numerator = reward + stay*old[i] - D*fee
                for target, weight in hits:
                    numerator += weight*old[target]
                best = max(best, (numerator+D-1)//D)
            next_values[i] = best
        old = next_values
    return old[index[(0,)*size]]


# Ceiling each query makes the group potentials upper bounds. Before the first
# mismatch, at most one group pays the shot price. Summing their Bellman
# inequalities bounds the mismatch probability by both roots plus all fees.
shared_root = grouped_charge(2, True, 1)
singleton_root = grouped_charge(4, False, 2)
assert (sum(FEES), shared_root, singleton_root) == (66412000000,31690779927,40558388411)
grouped = F(sum(FEES)+shared_root+singleton_root, GRID)
assert grouped == F(69330584169,8000000000000000)
new_lower = CENSORED-grouped
assert new_lower == F(204852353082702347,4096000000000000000)
new_bound, _, new_cutoff, _ = transfer(NEW_RADIUS_NUM, 27, 19, TRANSFER_DEN)
new_margin = (new_lower-new_bound)/new_cutoff
assert F(717057,10**15) < new_margin < F(717058,10**15)
print('grouped_charge', grouped)
print('grouped_risk_lower_56', new_lower)
print('risk_margin_54_6866 floor_1e15', new_margin*10**15//1,
      sha256(str(new_margin).encode()).hexdigest())

NONUNIFORM_RADIUS = F(544078, TRANSFER_DEN)
SINGLETON_SHIFT = F(1, 4_000_000_000)
REFERENCE_RADIUS = F(56, 10**6)


def channel_parameters(k, radius, shift):
    shift = shift if k == 1 else F(0)
    if k == 0:
        return F(0), F(1,25), F(1,25)
    redraw = (radius-shift/2)*F(125,4*k)
    active = F(1,25) + shift/(4*k*redraw)
    neutral = F(1,25) - shift/((25-4*k)*redraw)
    assert 0 < redraw < 1 and min(active, neutral) > 0
    assert 4*k*active + (25-4*k)*neutral == 1
    return redraw, active, neutral


def erasure_rates(shift):
    singleton = F(11,5_000_000)
    neutral_excess = (shift + F(4,25)*singleton)/(F(21,25)-shift)
    return (F(0), singleton, F(17,8)*neutral_excess)


ERASURE = erasure_rates(SINGLETON_SHIFT)
assert ERASURE[2] == F(23953,26879999992)


def target_masses(k, radius, shift):
    return (F(14*k,125)-radius+shift, F(6*k,125)+radius,
            1-F(4*k,25)-shift)


def reference_masses(k, erasure):
    agree, disagree, neutral = target_masses(k, REFERENCE_RADIUS, F(0))
    return ((1-erasure)*agree, (1-erasure)*disagree,
            neutral+erasure*F(4*k,25))


def tv(left, right):
    return sum(abs(p-q) for p,q in zip(left,right))/2


def audit_nonuniform_row(k, rows, signs, nominal):
    redraw, active_mass, neutral_mass = channel_parameters(k, NONUNIFORM_RADIUS, SINGLETON_SHIFT)
    active_labels = [edge >= 0 for edge,_ in rows]
    target = [(1-redraw)*mass + redraw*(active_mass if active else neutral_mass)
              for mass,active in zip(nominal,active_labels)]
    assert sum(target) == 1 and min(target) > 0
    assert tv(nominal,target) == (NONUNIFORM_RADIUS if k else 0)
    alice_ports = [slice(i,i+5) for i in range(0,25,5)]
    bob_ports = [slice(i,25,5) for i in range(5)]
    expected_wing_tv = F(1,5600000000) if k == 1 else F(0)
    for ports in (alice_ports,bob_ports):
        nominal_wing = [sum(nominal[port]) for port in ports]
        target_wing = [sum(target[port]) for port in ports]
        assert nominal_wing == [F(1,5)]*5
        assert tv(nominal_wing,target_wing) == expected_wing_tv
    if k == 0:
        assert target == nominal
        return
    shift = SINGLETON_SHIFT if k == 1 else F(0)
    # A common branch coin selects keep, uniform reset, or a reset on the
    # active product of two local port pairs.
    active_reset = F(25,21)*shift
    assert 0 <= active_reset <= redraw
    assert all(redraw*(active_mass if active else neutral_mass)
               == (redraw-active_reset)/25 + (active_reset/4 if active else 0)
               for active in active_labels)
    erasure = ERASURE[k]
    assert 0 < erasure < 1
    ref_redraw = REFERENCE_RADIUS*F(125,4*k)
    original = [(1-ref_redraw)*mass+ref_redraw/25 for mass in nominal]
    erased_mass = erasure*sum(m for m,a in zip(original, active_labels) if a)
    assert erased_mass == erasure*F(4*k,25)
    reference = [(1-erasure)*mass if a else mass + erased_mass/(25-4*k)
                 for mass,a in zip(original,active_labels)]
    assert sum(reference) == 1 and min(reference) > 0

    q = target_masses(k, NONUNIFORM_RADIUS, shift)
    p = reference_masses(k, erasure)
    for (e,score), ideal, actual, ref in zip(rows,nominal,target,reference):
        group = 2 if e < 0 else int(score*signs[e] < 0)
        width = 25-4*k if group == 2 else 2*k
        assert (actual*width, ref*width) == (q[group], p[group])
        assert actual-ideal == (-(NONUNIFORM_RADIUS-shift)/(2*k),
                                NONUNIFORM_RADIUS/(2*k),
                                -shift/(25-4*k))[group]


# Local-setting-only realization. The same fresh hidden branch distribution
# is used for every fixture, setting pair and preceding transcript.
U5 = F(1,5)
SINGLETON_ALPHA = F(25,21)*SINGLETON_SHIFT
rho1, _, _ = channel_parameters(1, NONUNIFORM_RADIUS, SINGLETON_SHIFT)
rho2, _, _ = channel_parameters(2, NONUNIFORM_RADIUS, SINGLETON_SHIFT)
local_weights = (SINGLETON_ALPHA, rho2-SINGLETON_ALPHA, rho1-rho2, 1-rho1)
assert all(w > 0 for w in local_weights) and sum(local_weights) == 1
assert local_weights == (F(1,3360000000), F(5712817,6720000000),
                         F(1088151,1280000000), F(1277823693,1280000000))
branch_den = lcm(*(w.denominator for w in local_weights))
assert branch_den == 26880000000
assert tuple(w*branch_den for w in local_weights) == (8,22851268,22851171,26834297553)


def local_matrices(reset_ports):
    # These four local stochastic matrices use only one setting and raw port.
    # Given the common branch, the two wings draw independently.
    keep = tuple(tuple(F(u == v) for v in range(5)) for u in range(5))
    uniform = ((U5,)*5,)*5
    reset = (tuple(F(1,len(reset_ports)) if v in reset_ports else F(0)
                   for v in range(5)),)*5
    matrices = (reset, uniform, keep if len(reset_ports)==5 else uniform, keep)
    assert all(sum(row)==1 and min(row)>=0 for matrix in matrices for row in matrix)
    return matrices


alice_supports = ((3,4),(1,2),(1,2),(3,4),tuple(range(5)))
bob_supports = (tuple(range(5)),(3,4),(1,2),(1,2),(3,4))
alice_matrices = tuple(map(local_matrices, alice_supports))
bob_matrices = tuple(map(local_matrices, bob_supports))


def local_kernel(i,j,rows,k):
    A, B = alice_matrices[i], bob_matrices[j]
    kernel = []
    for a,b in product(range(5),repeat=2):
        kernel.append(tuple(sum(w*left[a][u]*right[b][v]
                                for w,left,right in zip(local_weights,A,B))
                            for u,v in product(range(5),repeat=2)))
    assert all(sum(row)==1 and min(row)>=0 for row in kernel)
    if k:
        redraw, active_mass, neutral_mass = channel_parameters(
            k, NONUNIFORM_RADIUS, SINGLETON_SHIFT)
        # Compare all raw-input/output entries with the pair-aware kernel.
        for raw,row in enumerate(kernel):
            assert row == tuple((1-redraw)*(raw==out) +
                                redraw*(active_mass if e>=0 else neutral_mass)
                                for out,(e,_) in enumerate(rows))
    return kernel


def audit_local_row(nominal,kernel,k,i,j):
    actual = tuple(sum(p*row[out] for p,row in zip(nominal,kernel))
                   for out in range(25))
    assert sum(actual)==1 and min(actual)>0
    pa, pb = alice_supports[i], bob_supports[j]
    if k:
        expected_tv = NONUNIFORM_RADIUS
    else:
        # The nominal idle ports are independent and uniform. The three
        # non-reset branches preserve U25, and the first resets to pa x pb.
        assert nominal == [F(1,25)]*25
        expected_tv = SINGLETON_ALPHA*(1-F(len(pa)*len(pb),25))
        assert actual == tuple((1-SINGLETON_ALPHA)/25 +
                               (SINGLETON_ALPHA/(len(pa)*len(pb))
                                if u in pa and v in pb else 0)
                               for u,v in product(range(5),repeat=2))
        assert expected_tv > 0
    assert tv(actual,nominal)==expected_tv<=NONUNIFORM_RADIUS
    # For each wing the marginal depends only on its own setting.
    for support,indices in ((pa,[slice(u*5,u*5+5) for u in range(5)]),
                            (pb,[slice(v,25,5) for v in range(5)])):
        marginal = tuple(sum(actual[indices[u]]) for u in range(5))
        expected = tuple((1-SINGLETON_ALPHA)*U5 +
                         (SINGLETON_ALPHA/len(support) if u in support else 0)
                         for u in range(5))
        assert marginal == expected
        assert tv(marginal,[U5]*5) == (F(5,7)*SINGLETON_SHIFT
                                         if len(support)==2 else 0)
    return expected_tv


# Audit the raw physical label model for the reference and target trials.
sharp_trials = ((544170, '54_4170', 729818), (544169, '54_4169', -243199))
prior_radii = (F(5474,10**8), F(56,10**6), F(NEW_RADIUS_NUM,TRANSFER_DEN))
sharp_radii = tuple(F(units,TRANSFER_DEN) for units, _, _ in sharp_trials)
edges = ((1,2),(0,3),(1,3),(0,2),(2,3),(0,1))
active = {(4,0):(0,1),(2,3):(2,),(1,2):(3,),(0,1):(4,),(3,4):(5,)}


product_trials = (
    (F(5440777602, 10**14), 105591, '9d7011fded88942a93dc0bbbec10b678f7f9616b5d4cfae0de6b1a00f4d08eaf'),
    (F(5440777600, 10**14), -87857, '00e6949891273d2d1fa1d45702a878d22f3bd17900e27f28f601d2069516d5c2'),
)


def ports(mid):
    pairs = [(tuple(sorted(((mid-r)%5,(mid+r)%5))),d) for r,d in product((1,2),(-1,1))]
    return [((mid,),0)] + pairs

counts = Counter()
product_rows = Counter()
nonuniform_rows = 0
local_tvs = Counter()
local_kernel_cells = 0
for i,j in product(range(5),repeat=2):
    rows = []
    for (p,u),(q,v) in product(ports(i),ports(j)):
        matches = [e for e,(a,b) in enumerate(edges) if p==(a,b) and q==(a+1,b+1)]
        assert len(matches) <= 1
        rows.append((matches[0],-u*v) if matches else (-1,0))
    observed = Counter(e for e,s in rows if e>=0)
    assert observed == Counter({e:4 for e in active.get((i,j),())})
    k = len(observed)
    if k == 1:
        # The four active labels form the product of two local port pairs.
        active_pairs = {(r//5,r%5) for r,(e,_) in enumerate(rows) if e >= 0}
        assert len({a for a,b in active_pairs}) == len({b for a,b in active_pairs}) == 2
    kernel = local_kernel(i,j,rows,k)
    local_kernel_cells += sum(map(len,kernel))
    for x,y,c,z in product((-1,1),repeat=4):
        signs = (x,y,x*c,y*c,c,z)
        nominal = [F(5+2*s*signs[e],125) if e>=0 else F(1,25) for e,s in rows]
        assert sum(nominal) == 1
        audit_nonuniform_row(k, rows, signs, nominal)
        nonuniform_rows += 1
        local_tvs[audit_local_row(nominal,kernel,k,i,j)] += 1
        # Apply the Alice-only channel with Bob's nominal port fixed.
        bob_marginal = [sum(nominal[v::5]) for v in range(5)]
        assert bob_marginal == [U5]*5
        alice_marginal = [sum(nominal[u:u+5]) for u in range(0,25,5)]
        assert alice_marginal == [U5]*5
        local_width = 2 if i == 4 else 1
        assert k in (0, local_width)
        for radius, _, _ in product_trials:
            redraw = 125*radius/(4*local_width)
            assert 0 < redraw < 1
            recorded = [(1-redraw)*mass + redraw*bob_marginal[n % 5]/5
                        for n,mass in enumerate(nominal)]
            assert sum(recorded) == 1 and tv(nominal,recorded) == (radius if k else 0)
            grouped_masses = target_masses(k,radius,F(0)) if k else (0,0,1)
            for (edge,score),ideal,mass in zip(rows,nominal,recorded):
                group = 2 if edge < 0 else int(score*signs[edge] < 0)
                group_width = 25-4*k if group == 2 else 2*k
                assert mass*group_width == grouped_masses[group]
                if group == 1:
                    assert mass-ideal == radius/(2*k)
            product_rows[radius,k] += 1
        for m in prior_radii + sharp_radii:
            keep = 1-m*125/(4*k) if k else F(1)
            assert 0 <= keep <= 1
            actual = [keep*r+(1-keep)/25 for r in nominal]
            assert sum(actual) == 1 and all(r > 0 for r in actual)
            assert sum(abs(r-t) for r,t in zip(nominal,actual))/2 == (m if k else 0)
            for e in active.get((i,j),()):
                assert sum(r for r,(ee,_) in zip(actual,rows) if e==ee) == F(20,125)
                for score in (-1,1):
                    prob = (5+2*keep*score*signs[e])/125
                    assert sum(1 for r,es in zip(actual,rows) if es==(e,score) and r==prob) == 2
            counts[m] += 1
assert all(counts[m] == 400 for m in prior_radii + sharp_radii)
print('1200 exact physical setting, fixture, radius rows')
print('800 additional exact physical setting, fixture, radius rows')
assert local_kernel_cells == 15625
assert local_tvs == Counter({NONUNIFORM_RADIUS:80, SINGLETON_SHIFT:192,
                             F(5,7)*SINGLETON_SHIFT:128})
print('local-setting-only instrument',local_kernel_cells,'kernel cells,',
      sum(local_tvs.values()),'conditional fixture and setting rows')
print('local-setting-only TV counts', sorted((str(r),n) for r,n in local_tvs.items()))

# Each exact hit weight dominates its grid weight. At most 74/(25*grid)
# is moved to stay, whose exact mass is at least 17/25.
beta = F(17*grid,17*grid+74)
rounded_lower = beta**N * F(grid-row["initial"]-(N+1),2*grid)
sharp_censored = F(50024071685689369,10**18)
assert sharp_censored < rounded_lower < sharp_censored + F(1,10**18)
sharp_lower = sharp_censored-grouped
assert sharp_lower == F(12503851340667061,250000000000000000)
print('multiplicative_censored_risk_lower_56', sharp_censored)
print('multiplicative_grouped_risk_lower_56', sharp_lower)
for units, label, floor in sharp_trials:
    bound, tail, cutoff, tie = transfer(units, 27, 19, TRANSFER_DEN)
    assert tail < TARGET < tail+tie
    margin = (sharp_lower-bound)/cutoff
    assert F(floor,10**15) < margin < F(floor+1,10**15)
    print(f'risk_margin_{label} floor_1e15', margin*10**15//1,
          sha256(str(margin).encode()).hexdigest())


def call_gap(radius, shift):
    q1 = target_masses(1, radius, shift)
    q2 = target_masses(2, radius, F(0))
    _, erase1, erase2 = erasure_rates(shift)
    p1, p2 = reference_masses(1, erase1), reference_masses(2, erase2)
    a1,b1,n1 = (p/q for p,q in zip(p1,q1))
    a2,b2,n2 = (p/q for p,q in zip(p2,q2))
    assert n1 == n2
    assert all(sum(masses) == 1 and min(masses) > 0 for masses in (q1,q2,p1,p2))
    # The call difference is affine between these breakpoints.
    gaps = {}
    for t in {a1,a2,b1,b2,n1,F(1)}:
        singleton = sum(max(0,p-t*q) for p,q in zip(p1,q1))
        shared = sum(max(0,p-t*q) for p,q in zip(p2,q2))
        gaps[t] = singleton-shared
    if shift:
        assert a1 < a2 < 1 < n1 < b2 < b1
        assert min(gaps.values()) == 0
    return q1, p1, n1, gaps


def trinomial_transfer(target, reference, cut):
    target_den = lcm(*(mass.denominator for mass in target))
    reference_den = lcm(*(mass.denominator for mass in reference))
    tq = [[int(mass*target_den)**i for i in range(N+1)] for mass in target]
    rp = [[int(mass*reference_den)**i for i in range(N+1)] for mass in reference]
    cut_q = prod(powers[i] for powers,i in zip(tq,cut))
    cut_p = prod(powers[i] for powers,i in zip(rp,cut))
    total_q, total_p = target_den**N, reference_den**N
    tail_q = tail_p = tie_q = mass_q = mass_p = strict_types = ties = 0
    for i in range(N+1):
        for j in range(N-i+1):
            k = N-i-j
            q = tq[0][i]*tq[1][j]*tq[2][k]
            p = rp[0][i]*rp[1][j]*rp[2][k]
            multiplicity = comb(N,i)*comb(N-i,j)
            mass_q += multiplicity*q
            mass_p += multiplicity*p
            comparison = p*cut_q - q*cut_p
            if comparison > 0:
                tail_q += multiplicity*q
                tail_p += multiplicity*p
                strict_types += 1
            elif comparison == 0:
                assert (i,j,k) == cut
                tie_q += multiplicity*q
                ties += 1
    assert (mass_q,mass_p) == (total_q,total_p) and ties == 1
    qtail, qtie, ptail = F(tail_q,total_q), F(tie_q,total_q), F(tail_p,total_p)
    assert qtail < TARGET < qtail+qtie
    cutoff = F(cut_p*total_q,cut_q*total_p)
    bound = ptail+cutoff*(TARGET-qtail)
    return (sharp_lower-bound)/cutoff, strict_types


assert nonuniform_rows == 400
print('400 nonuniform physical setting and fixture rows, 10000 fine labels')
_, _, neutral, gaps = call_gap(NONUNIFORM_RADIUS, F(0))
assert gaps[neutral] == -F(11,150000000000)

# The new reduced rationals have up to about 6000 decimal digits per integer.
if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(8000)
for radius, label, floor, digest in (
    (NONUNIFORM_RADIUS, '54_4078', 170628,
     'ad32c95934ddbe44d9d830ec47b515563892b206160fe1138d667a342db99e4d'),
    (NONUNIFORM_RADIUS-F(1,TRANSFER_DEN), '54_4077', -796615,
     '29286aaad6db07f090dce06370ad033cb4cd656bb6051fcd051f0dbf74ccabc3'),
):
    target, reference, neutral, gaps = call_gap(radius, SINGLETON_SHIFT)
    if radius == NONUNIFORM_RADIUS:
        assert gaps[neutral] == F(3574441077,2099999999375000000000)
    margin, strict_types = trinomial_transfer(target, reference, (36,24,219))
    if radius == NONUNIFORM_RADIUS:
        assert strict_types == 24567
    assert F(floor,10**15) < margin < F(floor+1,10**15)
    observed_digest = sha256(str(margin).encode('ascii')).hexdigest()
    assert observed_digest == digest
    print(f'risk_margin_{label} floor_1e15', floor, observed_digest)


# Independent private local product readout and exact convex-order transfer.
PRODUCT_SHIFT = F(346853, 10**12)
for radius, floor, digest in product_trials:
    assert tuple(product_rows[radius,k] for k in range(3)) == (320,64,16)
    q1, q2 = (target_masses(k, radius, F(0)) for k in (1, 2))
    erase1 = PRODUCT_SHIFT / F(4, 25)
    erase2 = PRODUCT_SHIFT * F(17, 21) / F(8, 25)
    p1, p2 = reference_masses(1, erase1), reference_masses(2, erase2)
    neutral = p1[2] / q1[2]
    assert neutral == p2[2] / q2[2]

    def call(q, p, threshold):
        return sum(max(0, v-threshold*u) for u, v in zip(q, p))

    defect = call(q2, p2, neutral) - call(q1, p1, neutral)
    assert defect == PRODUCT_SHIFT / 4800
    comparator = (p1[0]-defect, p1[1]+defect, p1[2])
    laws = ((q1, comparator), (q1, p1), (q2, p2), ((F(1),), (F(1),)))
    assert all(sum(q) == sum(p) == 1 and min(q+p) > 0 for q, p in laws)
    knots = {v/u for q, p in laws for u, v in zip(q, p)}
    assert all(call(q1, comparator, t) >= call(q, p, t)
               for q, p in laws for t in knots)
    assert call(q1, comparator, neutral) == call(q2, p2, neutral)
    margin, strict = trinomial_transfer(q1, comparator, (36, 24, 219))
    assert strict == 24583
    assert F(floor, 10**18) < margin < F(floor+1, 10**18)
    assert sha256(str(margin).encode('ascii')).hexdigest() == digest
    print('independent_product', radius, 'margin_floor_1e18', floor, digest)
print(sum(product_rows.values()), 'independent-product setting, fixture, radius rows')
