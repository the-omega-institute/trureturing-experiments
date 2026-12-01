"""Four-edge shell actions, shortest biased readout and the eleventh cosine test."""
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path

from flint import arb, arb_series

native = run_path(str(Path(__file__).with_name("ch39-native-three-face-flavor.py")))
angular, fourth = native["angular"], native["fourth"]
shell, edges = native["sites"], native["edges"]
up = angular["up"]
cp = angular["cp"]
arc_mean = angular["arc_mean"]
u_error = angular["up_error"]
u_max = angular["up_ceiling"]
j_min = angular["cp_floor"]
checks = native["checks"]


def biased_cycles(length):
    """Choose the unique orientation with charges (-1,+1) and start at the least vertex."""
    for vertices in combinations(range(len(shell)), length):
        for tail in permutations(vertices[1:]):
            walk = (vertices[0], *tail, vertices[0])
            if walk[1] > walk[-2]:
                continue
            keys = [tuple(sorted(edge)) for edge in zip(walk, walk[1:])]
            if any(edge not in edges for edge in keys):
                continue
            phase, charges = native["closed_phase"](walk)
            if charges == (1,-1):
                walk = walk[::-1]
                phase = (phase[0], -phase[1])
                charges = (-1,1)
            if charges == (-1,1):
                yield walk, phase, tuple(sorted(edges[edge] for edge in keys))


def check_readings(name, read):
    for observable, f, error, low, high, rms in checks:
        value = read(f, observable) + arb(0,error)
        if rms:
            value = value.sqrt()
        assert arb(low) < value < arb(high)
        print(name, observable, value.str(14))


triangle_phases = Counter(phase for _,phase,_ in biased_cycles(3))
assert triangle_phases == {(816,23):3,(816,-23):3,(-1581,115):3,(-1581,-115):3}
for centre in (arb(0), native["alpha"], arb.pi()-(arb(115)*arb(3).sqrt()/1581).atan()):
    def surplus(t):
        return cp(t)-arb("1.34")*(up(t)-u_error-u_max)-j_min
    assert surplus(centre)<0
    angular["certify_prefix"](lambda t:(surplus(centre+t)+surplus(centre-t))/2,arb.pi(),8192)

quadrilaterals = [(walk,phase) for walk,phase,lens in biased_cycles(4) if lens == (52,172,724,804)]
assert Counter(phase for _,phase in quadrilaterals) == {(953,-85):6,(953,85):6}
assert ((0,8,15,7,0),(953,-85)) in quadrilaterals
offset = (arb(85)*arb(3).sqrt()/953).atan()


def three_arc_mean(f, _):
    widths = (arb(".00001"),arb(".00001"),arb(".014"))
    components = zip((47,820,133),(arb(0),offset,offset),widths,(4,4,256))
    return sum(w*arc_mean(f,centre,width,n)/1000 for w,centre,width,n in components)


check_readings("shortest biased loop", three_arc_mean)

# The full orbit has an even action: x=cos(phi) is the orbit-averaged
# Wilson trace divided by cos(offset). The coefficients below are calibrated.
x0 = arb(953)/(953**2+3*arb(85)**2).sqrt()
beta, tilt = arb(42200), arb(-5)
samples, width = 4096, arb(".01")
strip_bound = (beta*width.sinh()**2 + tilt**2/(4*beta)).exp()
alias = 2*strip_bound/((samples*width).exp()-1)
totals = {key:arb(0) for key,*_ in checks}
normalization = arb(0)
for i in range(samples//2+1):
    phi = 2*i*arb.pi()/samples
    dx = phi.cos()-x0
    w = (-beta*dx**2+tilt*dx).exp()*(1 if i in (0,samples//2) else 2)
    normalization += w
    for name,f,*_ in checks:
        totals[name] += w*f(phi)
normalization = normalization/samples + arb(0,alias)
assert normalization>0
cubic_rows = {
    "up":[91523392902452,-91143526741350,-6115759418,-223792],
    "charm":[97695580352502,78143873795638,6754972068,396001],
    "strange":native["cubic"],
}
for row in cubic_rows.values():
    assert sum(arb(abs(c))*(k*width).cosh() for k,c in enumerate(row))/10**17 < 1


def symmetric_mean(_, name):
    sup = arb(".00029") if name=="signed CP" else arb(1)
    return (totals[name]/samples + arb(0,alias*sup))/normalization


check_readings("full geometric orbit", symmetric_mean)

# This dual bound uses the up window and the signed CP window only.
ceiling = arb(".000030555")
multiplier = arb(".71")
coefficient = arb(".00000845")
def fourier_surplus(t):
    return cp(t)-multiplier*(up(t)-u_error-u_max)+coefficient*(11*t).cos()-ceiling
angular["certify_pointwise"](fourier_surplus,arb.pi(),8192)
moment_bound = (ceiling-j_min)/coefficient
assert moment_bound < arb("-.0278")
print("required upper bound for mean cos(11 phi)",moment_bound.str(14))
