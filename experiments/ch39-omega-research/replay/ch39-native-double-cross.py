"""Exact rational replay for the native double-cross classification."""
import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Replay requires assertions")

native = run_path(str(Path(__file__).with_name("ch39-native-affine-endpoints.py")))
c, d = F(7, 25), F(24, 25)
rho = F(72, 125)
one, i, j, k = native["ONE"], native["I"], native["J"], native["K"]
signs = (-1, 1)
blocks = tuple(product(range(2), repeat=2))
histories = tuple(product(range(2), signs, signs))
axes = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
reset = (1, 0, 0, 0)


def transpose(matrix):
    return tuple(zip(*matrix))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def mul(left, right):
    return tuple(tuple(dot(row, col) for col in transpose(right)) for row in left)


def outer(left, right):
    return tuple(a * b for a, b in product(left, right))


def det2(matrix):
    (a, b), (c_, d_) = matrix
    return a * d_ - b * c_


def frobenius_sq(matrix):
    return sum(dot(row, row) for row in matrix)


def cross(left, right):
    x, y, z = left
    a, b, c_ = right
    return y*c_ - z*b, z*a - x*c_, x*b - y*a


def xyz(quaternion):
    return quaternion[2], quaternion[3], quaternion[1]


R = ((1/d, -c/d**2), (0, 1/d**2))
B = ((d, c*d), (0, d**2))
assert mul(B, R) == ((1, 0), (0, 1))


def sign_checks():
    ranks = defaultdict(list)
    for a, b, u, v in product(signs, repeat=4):
        sign_matrix = ((a, b), (u, v))
        dual = mul(mul(transpose(R), sign_matrix), R)
        determinant = det2(dual)
        rank = 2 if determinant else 1
        ranks[rank].append((frobenius_sq(dual), determinant))
    assert len(ranks[1]) == len(ranks[2]) == 8
    assert max(norm for norm, _ in ranks[1]) == rho**-4
    assert set(ranks[2]) == {(4/d**8, sign*2/d**6) for sign in signs}
    # For g=sqrt(2-c*c), these are the sum of squared singular
    # values and the product before dividing the singular values by d^4.
    assert 2*(2-c*c+c*c) == 4
    assert 2-c*c-c*c == 2*d*d
    # Each of the two native inequalities can fail with the other strict.
    assert F(1, 3) > rho*rho and F(1, 3)*(F(3, 2)+c) < d**4
    assert F(31, 100) < rho*rho
    assert (2*F(31, 100))**2*(2-c*c) > d**8
    return {str(rank): len(items) for rank, items in ranks.items()}


qmul, bar, hopf, act, loop, rotate, phase = (
    native[name] for name in
    ("multiply", "conjugate", "hopf", "act", "loop", "rotate", "phase")
)
p0, p1 = native["PHASE_BASES"]
pstar = native["SECOND_PHASE"]
v0, v1, v2 = native["TRIANGLE"]
forward, reverse = loop(v0, v1, v2), loop(v0, v2, v1)
rotor = (F(1, 2),) * 4


def native_records(q):
    ray = hopf(q)
    j_axis, k_axis = (xyz(rotate(q, axis)) for axis in (j, k))
    midpoints, endpoints, standalone = {}, {}, {}
    for b, sigma, tau in histories:
        first = phase((p0, p1)[b], sigma)
        second = phase(pstar, tau)
        inherited = act(forward, qmul(q, first))
        assert qmul(act(reverse, inherited), bar(first)) == q
        midpoints[b, sigma] = (1, *xyz(hopf(inherited)))
        standalone[tau] = (1, *xyz(hopf(act(reverse, qmul(q, second)))))
        end = hopf(act(reverse, qmul(inherited, second)))
        assert end == rotate(q, (0, -c*tau, d*sigma*tau*(1, c)[b], d*d*sigma*tau*b))
        endpoints[b, sigma, tau] = (1, *xyz(end))
    plane = tuple(cross(axis, xyz(ray)) for axis in (j_axis, k_axis))
    return plane, midpoints, endpoints, standalone, xyz(ray)


def weighted_mean(weighted):
    return tuple(map(sum, zip(*(tuple(w*x for x in values) for w, values in weighted))))


def target_tensor(coefficients, left_ray, right_ray):
    left = tuple(cross(left_ray, axis) for axis in axes)
    right = tuple(cross(right_ray, axis) for axis in axes)
    return mul(mul(transpose(left), coefficients), right)


def check_history_law(coefficients, left, right):
    l_plane, l_midpoints, l_endpoints, l_standalone, l_ray = left
    r_plane, r_midpoints, r_endpoints, r_standalone, r_ray = right
    tangent = mul(mul(l_plane, coefficients), transpose(r_plane))
    moments = mul(mul(R, tangent), transpose(R))
    slack = 1-sum(abs(moments[b][a]) for b, a in blocks)
    assert slack >= 0
    weights = {(b, a): abs(moments[b][a])+slack/4 for b, a in blocks}
    first, second, conditional = (defaultdict(F) for _ in range(3))
    endpoint_terms = []
    positive = 0
    for left_history, right_history in product(histories, repeat=2):
        b, sigma, tau = left_history
        a, upsilon, v = right_history
        weight = (weights[b, a]+moments[b][a]*sigma*tau*upsilon*v)/16
        assert weight >= 0
        positive += weight > 0
        label = ((b, sigma), (a, upsilon))
        first[label] += weight
        second[tau, v] += weight
        conditional[label, 0, tau] += weight
        conditional[label, 1, v] += weight
        endpoint_terms.append((weight, outer(l_endpoints[left_history], r_endpoints[right_history])))
    assert all(second[pair] == F(1, 4) for pair in product(signs, repeat=2))
    for label, mass in first.items():
        assert mass == weights[label[0][0], label[1][0]]/4
        for site, sign in product(range(2), signs):
            assert conditional[label, site, sign] == mass/2
    assert weighted_mean((p, outer(l_midpoints[a], r_midpoints[b]))
                         for (a, b), p in first.items()) == outer(reset, reset)
    assert weighted_mean((p, outer(l_standalone[a], r_standalone[b]))
                         for (a, b), p in second.items()) == outer(reset, reset)
    target = target_tensor(coefficients, l_ray, r_ray)
    rowwise = ((1, 0, 0, 0), *((0, *row) for row in target))
    assert weighted_mean(endpoint_terms) == tuple(value for row in rowwise for value in row)
    return positive


def diag(*entries):
    return tuple(tuple(value if a == b else 0 for b in range(len(entries)))
                 for a, value in enumerate(entries))


def calibration_checks():
    for basis in (one, i, j, k):
        assert act(forward, basis) == rotate(rotor, basis)
        assert act(reverse, basis) == rotate(bar(rotor), basis)
    gauges = (one, p1, pstar, (F(12, 13), F(5, 13), 0, 0))
    bases = (one, rotor, bar(rotor), (F(2, 7), F(2, 7), F(4, 7), F(5, 7)))
    lifts = [qmul(base, gauge) for base, gauge in product(bases, gauges)]
    assert all(qmul(q, bar(q)) == one for q in lifts)
    inputs = [native_records(q) for q in lifts]
    examples = (diag(F(9, 32), 0, 0), diag(*([F(1, 4)]*3)),
                diag(*([F(-1, 4)]*3)), ((0, F(1, 8), 0), (0, 0, F(1, 8)), (0, 0, 0)))
    cyclic = ((0, F(1, 4), 0), (0, 0, F(1, 4)), (F(1, 4), 0, 0))
    examples += (cyclic,)
    assert F(1, 4) < rho**2
    assert (2-c*c)/4 < d**8
    assert frobenius_sq(cyclic) == F(3, 16) > F(1, 16)
    assert positivity_floor((F(1, 4),) * 3) == F(1, 16)
    for coefficients, left, right in product(examples, inputs, inputs):
        check_history_law(coefficients, left, right)
    boundary_axis = (F(4, 5), F(3, 5), 0)
    boundary = tuple(tuple(rho**2*a*b for b in boundary_axis) for a in boundary_axis)
    assert check_history_law(boundary, inputs[0], inputs[0]) == 32
    # Conditional singleton fairness does not force mixed cancellation.
    counter_law = []
    endpoints = inputs[0][2]
    for sigma, upsilon, tau in product(signs, repeat=3):
        v = upsilon*tau
        counter_law.append((F(1, 8), outer(endpoints[0, sigma, tau], endpoints[0, upsilon, v])))
    expected = [0]*16
    expected[0], expected[13] = 1, -c*d
    assert weighted_mean(counter_law) == tuple(expected)
    return len(examples)*len(inputs)**2


def positivity_floor(diagonal):
    k1, k2, k3 = sorted(map(abs, diagonal), reverse=True)
    if diagonal[0]*diagonal[1]*diagonal[2] <= 0:
        return (1-2*(k1+k2+k3))/4
    p = min(2, (k1+k2)/(2*k3))
    h = max(2*k1+(k2+k3)**2/(4*k1), p*(k1+k2)+(2-p*p)*k3)
    return (1-h)/4


def transfer(matrix, x):
    left_cross = [transpose(tuple(cross(axis, e) for e in axes)) for axis in axes]
    terms = [(matrix[a][b], mul(mul(left_cross[a], x), transpose(left_cross[b])))
             for a, b in product(range(3), repeat=2)]
    return tuple(tuple(sum(w*m[i_][j_] for w, m in terms) for j_ in range(3))
                 for i_ in range(3))


def expectation(coefficients, x, y):
    output = transfer(coefficients, x)
    return (1+sum(dot(a, b) for a, b in zip(output, y)))/4


def positivity_checks():
    singular = diag(-1, -1, -1)
    rank_one = (F(9, 32), 0, 0)
    assert expectation(diag(*rank_one), singular, diag(-1, 1, 1)) == F(7, 64)
    negative = (F(-1, 4),)*3
    assert expectation(diag(*negative), singular, singular) == F(-1, 8)
    positive = (F(1, 4),)*3
    assert positivity_floor(positive) == F(1, 16)
    assert positivity_floor(rank_one) == F(7, 64)
    assert positivity_floor(negative) == F(-1, 8)

    # A rational Bell witness at an interior maximum of the first quadratic.
    largest, small = F(1, 4), F(7, 50)
    v = small/largest
    cos_theta, sin_theta = F(-527, 625), F(336, 625)
    assert cos_theta**2+sin_theta**2 == 1 and 2+2*cos_theta == v*v
    q = ((1, 0, 0), (0, cos_theta, -sin_theta), (0, sin_theta, cos_theta))
    q_trace = 1+2*cos_theta
    dual = tuple(tuple(q_trace*(a == b)-q[a][b] for b in range(3)) for a in range(3))
    coefficient = ((largest, 0, 0), *(
        (0, *(-small*dual[b][a]/v for b in (1, 2))) for a in (1, 2)
    ))
    planar = tuple(row[1:] for row in coefficient[1:])
    assert det2(planar) == small**2 and mul(planar, transpose(planar)) == diag(small**2, small**2)
    y = tuple(tuple(-value for value in row) for row in q)
    anisotropic = (largest, small, small)
    anisotropic_floor = positivity_floor(anisotropic)
    assert expectation(coefficient, singular, y) == anisotropic_floor == F(527, 5000)
    # The second quadratic also has rational interior witnesses.
    planar_scale, axial_scale = F(1, 5), F(1, 8)
    cosine, sine = F(7, 25), F(24, 25)
    v = F(8, 5)
    q = ((cosine, -sine, 0), (sine, cosine, 0), (0, 0, 1))
    dual_planar = (((1+cosine)/v, sine/v), (-sine/v, (1+cosine)/v))
    assert det2(dual_planar) == 1
    assert mul(dual_planar, transpose(dual_planar)) == diag(1, 1)
    coeff = tuple(tuple(-planar_scale*value for value in row)+(0,)
                  for row in transpose(dual_planar)) + ((0, 0, axial_scale),)
    y = tuple(tuple(-value for value in row) for row in q)
    second = (planar_scale, planar_scale, axial_scale)
    assert expectation(coeff, singular, y) == positivity_floor(second) == F(43, 400)
    return {",".join(map(str, coeff)): str(positivity_floor(coeff))
            for coeff in (rank_one, positive, negative, anisotropic, second)}

def choi_checks():
    # Use an independent Bell basis and complex dyadic entries, which are exact here.
    x = ((0, 1), (1, 0))
    y = ((0, -1j), (1j, 0))
    z = ((1, 0), (0, -1))
    paulis = (x, y, z)
    bell = ((1, 0, 0, 1), *((p[0][0], p[1][0], p[0][1], p[1][1]) for p in paulis))
    bra = tuple(tuple(complex(t).conjugate()/2 for t in v) for v in bell)
    local = []
    for p in paulis:
        left = tuple(tuple(p[a % 2][b % 2] if a//2 == b//2 else 0 for b in range(4))
                     for a in range(4))
        omega = tuple(tuple(bell[0][a]*bell[0][b]/2 for b in range(4)) for a in range(4))
        local_choi = tuple(tuple((a-b)/(2j) for a, b in zip(lrow, rrow))
                           for lrow, rrow in zip(mul(left, omega), mul(omega, left)))
        local.append(mul(mul(bra, local_choi), transpose(bell)))
    labels = tuple(product(range(4), repeat=2))
    coeff = ((F(1, 16), F(3, 32), 0), (0, F(1, 8), F(1, 16)), (F(-1, 16), 0, 0))
    for (a, b), (e, f) in product(labels, repeat=2):
        entry = sum(coeff[u][v]*local[u][a][e]*local[v][b][f]
                    for u, v in product(range(3), repeat=2))
        expected = 0
        if (a, b) == (0, 0) and e*f:
            expected = -coeff[e-1][f-1]/4
        if (e, f) == (0, 0) and a*b:
            expected = -coeff[a-1][b-1]/4
        if a and f and b == e == 0:
            expected = coeff[a-1][f-1]/4
        if e and b and a == f == 0:
            expected = coeff[e-1][b-1]/4
        assert entry == expected
    assert F(1, 16)-F(9, 32)/4 == F(-1, 128)
    return len(labels)**2


print(json.dumps({
    "dual_sign_classes": sign_checks(),
    "calibrated_lift_pair_laws": calibration_checks(),
    "boundary_positive_atoms": 32,
    "all_state_floors": positivity_checks(),
    "choi_entries": choi_checks(),
    "rank_one_choi_floor": "-1/128",
}, indent=2, sort_keys=True))
