"""Replay the primitive order-11 exclusion at the 24-station crossing."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path
import sys

if not __debug__ or len(sys.argv) != 3:
    raise SystemExit("Use python3 -I -B verify_order11_leakage.py STATION_DIR KERNEL")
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

# The primitive-band generalization applies to the one selected order-11 pair.
# Interpolate a readout of the selected order-11 mass on the root face.
inverse, error, norm = base["inverse_enclosure"](nodes)
selected = [i for i, q in enumerate(nodes) if q.denominator == 11]
assert [nodes[i] for i in selected] == [Q(5, 11)]
radius = len(selected) * error * norm
readout = [
    I(sum(inverse[i][j] for i in selected)) + I(-radius, radius)
    for j in range(len(nodes))
]
bracket_lo, bracket_hi = Q("0.006212"), Q("0.006214")
assert base["pairing"](readout, bracket_lo, bracket_hi).lo > Q(1, 100)
readout_size = sum(map(base["abs_upper"], readout))
assert [p for p in range(1,42) if p%11==0] == [11,22,33]
eta = Q(1, (4 * 33**2)**20)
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
assert 100 * small_width < eta / (500 * 100)
print("Order-11 readout floor", float(base["pairing"](readout, bracket_lo, bracket_hi).lo))
print("Width > 10^-80:", small_width > Q(1,10**80))
assert small_width > Q(1,10**80)
print("Native 24-station exclusion with primitive order-11 leakage.")
