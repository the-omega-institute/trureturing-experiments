from fractions import Fraction as F
from itertools import combinations
from math import isqrt
import hashlib
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Replay requires assertions.")

root = Path(__file__).resolve().parent
inputs = {
    'diagonal_box': '../correlated-sector-floors.replay.json',
    'landed_receipt': '../transverse-coherence.replay.json',
    'synthetic_caps': 'wrong-weight-bounds.json',
}
expected_pins = {
    'diagonal_box': 'ac18b3e95473b4c68053cfb246cd41af3ffc91fc97a5108a6310018bc79e18e2',
    'landed_receipt': 'a300feaeb5f3654add85928c5ea4ff499b4b9b76fbcaeb76bd1424a04d9672d8',
    'synthetic_caps': '8fb516838383e817388eeafe5fe0da8bdb06f33cb29898d295f66f8900c73b08',
}
raw = {name: (root / filename).read_bytes() for name, filename in inputs.items()}
assert {name: hashlib.sha256(data).hexdigest() for name, data in raw.items()} == expected_pins
diagonal, landed, fixture = (json.loads(raw[name]) for name in
                             ("diagonal_box", "landed_receipt", "synthetic_caps"))
k, b = map(F, landed["weak_block_minima"])
w, w_high = map(F, diagonal["w_bounds"])
a, a_high = map(F, diagonal["a_bounds"])
plus, minus = (F(interval[1]) for interval in fixture["wrong_intervals_plus_minus"])
assert (k, b, w, a, a_high, plus, minus) == (
    F(439,6250), F(17,200), F(35739,260000), F(1,25), F(3,50), F(2811,500000), F(3,1600))

# For x=Tr[(I-E)(P_SR tensor K)], y=Tr[E(Q_SR tensor K)],
# e_+/w+e_-/w = a+(1-a)(x+y/3).
assert (plus+minus)/w < 1
C = ((plus+minus)/w-a)/(1-a)
assert C == F(2887,190608)
assert F(47,64)-F(5,2)*C > 0 and F(15,64)-F(3,2)*C > 0
# The separate wrong-weight bounds use |T| <= 4x+1/16.
A = 100*(plus/w-F(47,1600))
B = 100*(minus/w-F(3,320))
assert (A, B) == (F(219673,190608), F(81305,190608))
constraints = [(-1,0,F(0)), (0,-1,F(0)), (3,1,3*C), (93,-1,A), (-5,33,B)]

def vertices(halfplanes):
    result = set()
    for (a,b,c),(d,e,f) in combinations(halfplanes,2):
        det = a*e-d*b
        if det:
            x,y = (c*e-b*f)/det,(a*f-c*d)/det
            if all(u*x+v*y<=rhs for u,v,rhs in halfplanes):
                result.add((x,y))
    return result

corners = vertices(constraints)
assert corners == {
    (F(0),F(0)), (F(0),F(81305,6290064)), (F(219673,17726544),F(0)),
    (F(114167,9149184),F(2219,277248)), (F(51127,4955808),F(23935,1651936)),
}
# Split by x=y so the detector test is affine on every resulting polygon.
test_points = (
    vertices(constraints+[(1,-1,F(0))]) | vertices(constraints+[(-1,1,F(0))])
)
assert test_points == corners | {(3*C/4,3*C/4)}
active = (F(51127,4955808),F(23935,1651936))

scale = 10**12
def sqrt_bracket(value):
    scaled = value*scale**2
    lower = isqrt(scaled.numerator//scaled.denominator)
    return F(lower,scale),F(lower+(lower**2<scaled),scale)

def m_bracket(epsilon):
    s_low,s_high = sqrt_bracket((b-k)**2+4*epsilon**2)
    return (k+b-s_high)/2,(k+b-s_low)/2

def detector_reserve(q, epsilon, pair):
    small,large = sorted(pair)
    d_low,d_high = sqrt_bracket(q)
    m_low,m_high = m_bracket(epsilon)
    return q*m_low-small-d_high*(large-small),q*m_high-small-d_low*(large-small)

# The active vertex gives the exact maximum of this polygon certificate
# throughout the cap interval. Its detector root is > 1/3 even at m=k.
d = F(1,3)
response = lambda pair, s: min(pair)+s*abs(pair[0]-pair[1])
assert d*d*k < response(active,d)
assert all(response(active,s)>=response(pair,s)
           for pair in test_points for s in (d,F(1)))

# Check the exact weak-ray K corner used by the feasible detector.
corner = diagonal["worst_vertex"]
u = F(corner["u"])
v, r = (tuple(map(F,corner[key])) for key in ("v","r"))
norm_a, norm_d = 1+u-4*k, 1-u-4*b
assert norm_a > 0 and norm_d > 0
assert sum((x+y)**2 for x,y in zip(v,r)) == norm_a**2
assert sum((x-y)**2 for x,y in zip(v,r)) == norm_d**2
assert (1+sum((x+y)*(x-y) for x,y in zip(v,r))/(norm_a*norm_d))/2 == F(256,257)

# One physically feasible detector on Phi+ and Psi+ tensored with the
# weakest K eigenvector. The two-ray perturbation has T=0.
p_rhs,r_rhs = plus/w-3*a/4,minus/w-a/4
alpha,beta,eta = 1-3*a/4,F(1,3)-a/12,a/4
det = alpha*beta-eta**2
x = (beta*p_rhs+eta*r_rhs)/det
y = (alpha*r_rhs+eta*p_rhs)/det
witness = x,y
assert witness == (F(216421,19060800),F(72279,6353600))
assert 3*a/4+alpha*x-eta*y==plus/w and a/4-eta*x+beta*y==minus/w

samples = []
for cap, floor, upper_low, upper_high, witness_low, witness_high in [
    (F(1,200),F(687,10000),F(175605,10**6),F(175606,10**6),F(165388,10**6),F(165389,10**6)),
    (F(47,1000),F(3,100),F(434975,10**6),F(434976,10**6),F(378365,10**6),F(378366,10**6)),
]:
    assert 0 < max(max(pair) for pair in test_points) < floor < k
    assert (k-floor)*(b-floor)-cap**2 > 0
    assert all(detector_reserve(upper_high,cap,pair)[0] > 0 for pair in test_points)
    assert detector_reserve(upper_low,cap,active)[1] < 0
    assert all(detector_reserve(upper_low,cap,pair)[0] > 0
               for pair in test_points if pair != active)
    assert detector_reserve(witness_low,cap,witness)[1] < 0
    assert detector_reserve(witness_high,cap,witness)[0] > 0
    samples.append({
        "coherence_cap": str(cap),
        "upper_certificate_strict_bracket": [str(upper_low),str(upper_high)],
        "feasible_witness_strict_bracket": [str(witness_low),str(witness_high)],
    })
assert (k-F(3,100))*(b-F(3,100))-F(47,1000)**2 == F(21,5000000)
assert (F(47,1000)**2 < k*b and F(0)<min(witness)<max(witness)<F(3,100))
q,d = F(7,16),F(2,3)
assert d*d>q and all(q*F(3,100)-min(pair)-d*abs(pair[0]-pair[1])>0
                    for pair in test_points)
assert q*F(3,100)-min(active)-d*abs(active[0]-active[1])==F(19897,743371200)

print(json.dumps({
    "input": {
        "weak_diagonal_minima": [str(k),str(b)], "mass_interval": [str(w),str(w_high)],
        "mixing_interval": [str(a),str(a_high)], "wrong_caps_plus_minus": [str(plus),str(minus)],
        "diagonal_box_intervals": {key: diagonal[key] for key in ("u_bounds","v_bounds","r_bounds")},
        "sha256": {name: hashlib.sha256(blob).hexdigest() for name,blob in raw.items()},
    },
    "vertices_split_at_equal_coordinates": [list(map(str,pair)) for pair in sorted(test_points)],
    "active_vertex_throughout_cap_interval": list(map(str,active)),
    "witness_coordinates": list(map(str,witness)), "samples": samples,
    "simple_endpoint_determinant_reserve": "21/5000000",
    "simple_endpoint_detector_reserve": "19897/743371200",
}, sort_keys=True))
