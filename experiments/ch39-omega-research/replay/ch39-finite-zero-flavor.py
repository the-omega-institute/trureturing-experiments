"""Certify the first positive-zero prefixes supporting the four flavor windows."""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

root = Path(__file__).parent
flavor = run_path(str(root / "ch39-chiral-neutral-flavor-phase.py"))
harmonics = run_path(str(root / "ch39-six-face-flavor-degree.py"))
ctx.prec = 160
evaluate = flavor["reference_readout"]()
clock_rate = flavor["geom"]["b"] - flavor["geom"]["a"]
C = harmonics["C"]
windows = [(arb(a)**2, arb(b)**2) for a,b in (
    (".003731",".003733"), (".04182",".04184"), (".22500",".22502"))]
windows.append((arb(".00003079"), arb(".00003081")))
umax, jmin = windows[0][1], windows[3][0]


def readings(x):
    phase = acb(0,(C*x).acos()/3).exp()
    s12, s23, s13, j = evaluate(phase)
    return (s13**2, s23**2*(1-s13**2), s12**2*(1-s13**2), j)


def inside(row):
    if all(lo < v < hi for (lo,hi),v in zip(windows,row,strict=True)):
        return True
    assert any(v < lo or hi < v for (lo,hi),v in zip(windows,row,strict=True))
    return False


# The cubic approximant is strictly decreasing on [-1,1]. Its uniform
# error bounds the exact probability even without a derivative bound on it.
a,b,c,d = (arb(v)*(1 if k == 0 else 2) for k,v in enumerate(harmonics["U"][:4]))
def up_enclosure(x):
    return ((4*d*x+2*c)*x+b-3*d)*x+a-c + arb(0,arb(harmonics["u_err"]))

assert b+abs(12*d)+abs(4*c)+abs(3*d)<0
left, right = arb(".98881427"), arb(".98883065")
assert up_enclosure(left)>umax and up_enclosure(right)<windows[0][0]
for i in range(64):
    cell = (left+(right-left)*i/64).union(left+(right-left)*(i+1)/64)
    j = harmonics["cp"](C*cell)
    assert arb(".0000311597") < j < arb(".0000311802")
print("one phase entering ub forces signed CP above .0000311597")

rows = []
total = [arb(0) for _ in windows]
accepted = 0
hits = []
lo_cos, hi_cos = arb(".192473576975").cos(), arb(".102434071722").cos()
previous = arb(0)
for first in range(1,4097,64):
    zeros = acb.zeta_zeros(first,64)
    assert len(zeros) == 64
    for n,zero in enumerate(zeros,first):
        assert zero.real == arb(1)/2 and previous < zero.imag
        previous = zero.imag
        x = (clock_rate*zero.imag).cos()
        admit = lo_cos < x < hi_cos
        if not admit:
            assert x < lo_cos or hi_cos < x
        if n <= 1754 or admit:
            row = readings(x)
            if n <= 1754:
                rows.append(row)
        if admit:
            accepted += 1
            total = [v+y for v,y in zip(total,row,strict=True)]
        if accepted and inside([v/accepted for v in total]):
            hits.append(n)
            if n == 1754:
                assert accepted == 45
                print("first fixed-gate prefix",n,accepted,
                      [(v/accepted).sqrt().str(16) for v in total[:3]],
                      (total[3]/accepted).str(16))
assert accepted == 112 and hits == list(range(1754,1758))

# A pointwise affine upper bound excludes the entire convex hull through 163.
assert all(j-jmin-arb("1.4")*(up-umax) < -arb(".00000067")
           for up,_,_,j in rows[:163])


def mixed(indices,weights):
    assert sum(weights).contains(1)
    return [sum(w*rows[n-1][k] for n,w in zip(indices,weights,strict=True))
            for k in range(4)]

weights = [arb(i)/100000 for i in (21892,1678,76430)]
assert inside(mixed([37,162,164],weights))

# For each segment compute an outward enclosure of the allowable mixing
# weights. Distinct ordinates need not have distinct observables in general.
for s,t in combinations(rows[:237],2):
    lower,upper = arb(0),arb(1)
    for (lo,hi),x,y in zip(windows,s,t,strict=True):
        if (x < lo and y < lo) or (x > hi and y > hi):
            lower,upper = arb(1),arb(0)
            break
        slope = y-x
        assert not slope.contains(0)
        l,r = (lo-x)/slope,(hi-x)/slope
        if slope < 0:
            l,r = r,l
        lower,upper = lower.max(l),upper.min(r)
        if lower > upper:
            break
    assert lower > upper
p = arb(237)/10000
assert inside(mixed([97,238],[p,1-p]))
print("first unrestricted mixture 164; first two-point mixture 238")


def optimal_acceptance(n,fractional,strict_indices,strict_weights):
    # Costs are U-u_max and j_min-J. At the two fractional samples the
    # affine dual score vanishes, determining both positive multipliers.
    costs = [(v[0]-umax,jmin-v[3]) for v in rows[:n]]
    matrix = arb_mat([list(costs[i-1]) for i in fractional])
    lam = matrix.solve(arb_mat([[1],[1]])).entries()
    assert min(lam)>0
    full = []
    for i,(cu,cj) in enumerate(costs,1):
        if i in fractional:
            continue
        score = 1-lam[0]*cu-lam[1]*cj
        assert not score.contains(0)
        if score>0:
            full.append(i)
    target = arb_mat([[-sum(costs[i-1][k] for i in full)] for k in range(2)])
    partial = matrix.transpose().solve(target).entries()
    assert all(0<w<1 for w in partial)
    mass = len(full)+sum(partial)
    indices = full + list(fractional)
    probabilities = [w/mass for w in [arb(1)]*len(full) + partial]
    moment = mixed(indices,probabilities)
    assert moment[0].contains(umax.mid()) and moment[3].contains(jmin.mid())
    assert moment[0]>windows[0][0] and moment[3]<windows[3][1]
    for k in (1,2):
        assert windows[k][0] < moment[k] < windows[k][1]
    # A strictly feasible gate exists on this prefix. Mixing it with the
    # boundary optimizer gives the same supremum for the open windows.
    assert all(1 <= i <= n for i in strict_indices)
    assert all(0 <= w <= 1 for w in strict_weights)
    assert inside(mixed(strict_indices,strict_weights))
    return mass/n


small = optimal_acceptance(164,(34,37),[37,162,164],weights)
large = optimal_acceptance(1754,(1143,1339),[97,238],[p,1-p])
assert arb(".00938511043") < small < arb(".00938511044")
assert arb(".02600566670") < large < arb(".02600566671")
print("optimal acceptance for prefixes 164 and 1754", small.str(16), large.str(16))
