"""Exact Fourier onset at 24 stations, and same-table 23-station coverage."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path
import sys

if not __debug__ or len(sys.argv) != 3:
    raise SystemExit("Use python3 -I -B verify_fourier24.py STATION_DIR KERNEL")
s,k=(Path(arg).resolve() for arg in sys.argv[1:])
prior = s / "verify_common_table_bound.py"
sys.argv = [str(prior), str(k)]
frozen = run_path(str(prior))
known = frozen["known"]
base=known["base"]
I,cosine=base["I"],base["cosine"]
nodes=tuple(map(Q, """1/41 1/15 2/29 4/37 1/9 5/33 2/13 8/41 1/5 6/25 7/29
11/39 2/7 13/40 1/3 10/27 13/35 7/17 12/29 5/11 16/35 1/2""".split()))
assert len(nodes)==len(set(nodes))==22 and list(nodes)==sorted(nodes)
frequencies=base["frequencies"][1:]
assert set(nodes)<=set(frequencies)
polynomial=[I(-1),I(1)]
for q in nodes:
    polynomial=base["multiply_linear"](polynomial,-cosine(q),1)
normal=[-value for value in polynomial[1:]]
assert len(normal)==23 and normal[-1].hi<0
ramp=-sum((j*c for j,c in enumerate(normal,1)),I(0))
assert ramp.lo>0
normal=[c/ramp for c in normal]
floor=min(base["separator_lower"](normal,q) for q in frequencies if q not in nodes)
assert floor>0
lo,hi=Q("0.006212"),Q("0.006214")
ramp=-sum((j*c for j,c in enumerate(normal,1)),I(0))
derivative_error=Q(2,41)*sum(j*j*base["abs_upper"](c) for j,c in enumerate(normal,1))
f=lambda span:base["pairing"](normal,span,span)
print("monotonic",float(ramp.lo/(2*hi)-derivative_error),"facet gaps",float(floor))
print("value bounds",[[float(x.lo),float(x.hi)] for x in [f(lo),f(hi),f(Q("0.00619")),f(Q("0.00624"))]])
assert ramp.lo/(2*hi)>derivative_error
assert f(lo).hi<0<f(hi).lo
inverse,error,_=base["inverse_enclosure"](nodes)
bounds=base["fourier_weights"](inverse,error,lo,hi)
assert min(weight.lo for weight in bounds)>0
assert sum(weight.hi for weight in bounds)*hi/(41*base["M"].lo)<1
print("Root face minimum weight",float(min(weight.lo for weight in bounds)))
selected=[i for i,q in enumerate(nodes) if q.denominator==41]
assert [nodes[i] for i in selected]==[Q(1,41),Q(8,41)]
assert sum(bounds[i].lo for i in selected)>0
q=Q(1,40)
assert q in frequencies and q not in nodes
inverse,error,_=base["inverse_enclosure"]((*nodes,q))
after=Q("0.006220")
assert ramp.lo / (2 * after) > derivative_error
bounds=base["fourier_weights"](inverse,error,lo,after)
assert min(weight.lo for weight in bounds[:-1])>0
assert sum(max(value.hi,0) for value in bounds)*after/(41*base["M"].lo)<1
print(f"The 24-station Fourier relaxation first matches in ({lo},{hi}) and then through {after}.")
data=known["groups"][1]
lo=Q("0.00620")
assert Q(data["span"][1])==lo
basis=data["corner_bases"][-1]
family=known["families"][1]
cycles=known["cycles"]
inverse=base["checked_inverse"]([[base["deficit"](cycles[family[i]],j) for i in basis] for j in range(1,23)])
native_stop = Q("0.0071")
minimum_weight = None
for i in range(620, 710):
    left, right = Q(i,100000), Q(i+1,100000)
    values = [base["pairing"](row, left, right) for row in inverse]
    floor_weight = min(value.lo for value in values)
    assert floor_weight > 0
    assert sum(value.hi for value in values)*right/(41*base["M"].lo) < 1
    minimum_weight = floor_weight if minimum_weight is None else min(minimum_weight, floor_weight)
assert lo == Q(620,100000) and native_stop == Q(710,100000)
print("Minimum same-table 23-station weight", float(minimum_weight))
print(f"Same-table native matching at 23 stations continues through {native_stop}.")

# The inherited Galois leakage inequality works for either pair selection.
# Interpolate a readout of the two selected masses on the root face.
inverse, error, norm = base["inverse_enclosure"](nodes)
selected = [i for i, q in enumerate(nodes) if q.denominator == 41]
radius = len(selected) * error * norm
readout = [
    I(sum(inverse[i][j] for i in selected)) + I(-radius, radius)
    for j in range(len(nodes))
]
bracket_lo, bracket_hi = Q("0.006212"), Q("0.006214")
assert base["pairing"](readout, bracket_lo, bracket_hi).lo > Q(1, 32)
readout_size = sum(map(base["abs_upper"], readout))
eta = Q(1, (4 * 41**2)**80)
assert 2 * readout_size * eta < 1
assert floor > Q(1, 250)

# For a native deficit U, let s be selected and e be off-face mass.
# e >= eta*s, L(U) <= s + 2*||L||_1*e, and normal.U >= e/250.
# Thus normal - (eta/500)*L is nonnegative on its whole native closure.
# Bound normal.b(T) above near its root using the derivative enclosure.
upper_derivative = ramp.hi / (2 * bracket_lo) + derivative_error
assert upper_derivative < 100
small_width = eta / 10**7
assert f(bracket_hi).lo > 100 * small_width
assert 100 * small_width < eta / (500 * 32)
print("The full native closure excludes 24 stations through the Fourier onset plus eta/10^7.")


# The unchanged ordered table admits a stronger lower bound than the full class.
# A rational normal was found by numerical search and is tested below exactly.
numerators = (
    1933510244323, 384521850396, -1707080291275, 1647151079041,
    -394484458819, 553550874955, -1082709639095, 2097410435278,
    -1380600745362, 652040441270, 335830290656, 1274212707622,
    -757198276489, -76425128841, 2175710701696, -2202054586789,
    -143320959007, 942798526815, 2349222719418, -3526430364324,
    911970417785, 4087545137514, -5304607384532,
)
fixed_normal = [Q(a, 10**13) for a in numerators]
identity = frozen["identity"]
letters = frozen["letters"]
checked = 0
for word in known["blocks"]:
    prefixes = [identity]
    spaces = set()
    for _ in range(1, 41 // len(word) + 1):
        for gate in word:
            prefixes.append(frozen["compose"](letters[gate], prefixes[-1]))
        space = frozen["fixed_basis"](prefixes[-1])
        assert space
        if space in spaces:
            continue
        spaces.add(space)
        orbit = [[frozen["push"](column, w) for column in space] for w in prefixes[:-1]]
        d = len(space)
        period = len(orbit)
        dual = [[0] * d for _ in range(d)]
        for j, coefficient in enumerate(numerators, 1):
            for t, before in enumerate(orbit):
                after = orbit[(t+j) % period]
                differences = [tuple(v-u for u, v in zip(a, b)) for a, b in zip(before, after)]
                for r in range(d):
                    for q in range(d):
                        dual[r][q] += coefficient * sum(x*y for x, y in zip(differences[r], differences[q]))
        for size in range(1, d+1):
            for subset in combinations(range(d), size):
                assert frozen["determinant"](dual, subset) >= 0
                checked += 1
assert checked == 1182
fixed_stop = native_stop
fixed_ramp = -sum(j*a for j, a in enumerate(fixed_normal, 1))
fixed_error = Q(2, 41)*sum(j*j*abs(a) for j, a in enumerate(fixed_normal, 1))
assert fixed_ramp/(2*fixed_stop) > fixed_error
assert base["pairing"](fixed_normal, fixed_stop, fixed_stop).hi < 0
print("The unchanged 1,929-row table excludes 24 stations through", fixed_stop)
