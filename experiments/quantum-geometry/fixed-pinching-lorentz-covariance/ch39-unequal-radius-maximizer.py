"""Exact Bernstein replay for the aligned quaternion filter on two prescribed spheres."""

from fractions import Fraction as F
import json
from math import comb, lcm
from pathlib import Path
from runpy import run_path


A, B = F(1, 2), F(3, 10)
FILTERS = F(1, 4), F(2, 7)
KAPPA, H = F(4, 5), F(3, 5)
DOMAIN = ((F(0), F(1)), (F(-1), F(1)))
ISOLATING_BOX = ((F("0.2744756"), F("0.2744759")), (F("0.0938034"), F("0.0938038")))
WITNESS = F(274475759, 10**9), F(93803551, 10**9)
LOWER, UPPER = F("0.781737537917523"), F("0.781737537917524")
COVERS = {
    (1, 1): ((104, 0, 50), (98, 1, 46)),
    (1, -1): ((3, 0, 2), (3, 0, 2)),
    (-1, 1): ((4, 0, 2), (4, 0, 2)),
    (-1, -1): ((4, 0, 2), (4, 0, 2)),
}
ONE = {(0, 0): 1}
P, Q = {(1, 0): 1}, {(0, 1): 1}


def plus(*polys):
    out = {}
    for poly in polys:
        for key, value in poly.items():
            out[key] = out.get(key, 0) + value
    return {key: value for key, value in out.items() if value}

def scale(c, poly):
    return {key: c * value for key, value in poly.items() if c * value}

def mul(*polys):
    out = {(0, 0): 1}
    for poly in polys:
        acc = {}
        for (i, j), a in out.items():
            for (k, l), b in poly.items():
                key = (i+k, j+l)
                acc[key] = acc.get(key, 0) + a*b
        out = {key: value for key, value in acc.items() if value}
    return out

def sq(poly):
    return mul(poly, poly)

def diff(poly, axis):
    out = {}
    for (i, j), a in poly.items():
        degree = (i, j)[axis]
        if degree:
            out[(i-1, j) if axis == 0 else (i, j-1)] = a * degree
    return out

def val(poly, p, q):
    return sum(a*p**i*q**j for (i, j), a in poly.items())

def numden(sigma, tau):
    """Build the chart polynomials and check the cleared coordinate identities."""
    s, t = plus(ONE, sq(P)), plus(ONE, sq(Q))
    x = scale(sigma, plus(sq(P), scale(-1, ONE)))
    y = scale(tau, plus(sq(Q), scale(-1, ONE)))
    d = plus(scale(5, s), scale(2, x))
    e = plus(scale(25, t), scale(6, y))
    axial_input = plus(scale(5, mul(x, t)), scale(-3, mul(y, s)))
    transverse_input = plus(scale(10, mul(P, t)), scale(-6, mul(Q, s)))
    transverse_output = plus(mul(P, e), scale(-3, mul(Q, d)))

    # Verify the radii and the output numerator over the common divisor 2*d*e.
    assert plus(sq(x), scale(4, sq(P))) == sq(s)
    assert plus(sq(y), scale(4, sq(Q))) == sq(t)
    axial_output = plus(
        mul(plus(scale(5, x), scale(8, s)), e),
        scale(-1, mul(plus(scale(15, y), scale(40, t)), d)),
    )
    assert axial_output == scale(9, axial_input)
    output_squared = plus(sq(axial_output), sq(scale(6, transverse_output)))
    input_squared = plus(sq(axial_input), sq(transverse_input))
    numerator = scale(25, mul(sq(s), sq(t), output_squared))
    denominator = mul(sq(d), sq(e), input_squared)
    return numerator, denominator


def bernstein(poly, box):
    (a, b), (c, d) = box
    m, n = (max(key[axis] for key in poly) for axis in (0,1))
    # Coefficients after x=a+(b-a)s and y=c+(d-c)t.
    power = plus(*({
        (k, l): coeff * comb(i, k)*a**(i-k)*(b-a)**k * comb(j, l)*c**(j-l)*(d-c)**l
        for k in range(i+1) for l in range(j+1)
    } for (i, j), coeff in poly.items()))
    mat = [[sum(F(v*comb(i, k)*comb(j, l), comb(m, k)*comb(n, l))
                for (k, l), v in power.items() if k <= i and l <= j)
            for j in range(n+1)] for i in range(m+1)]
    common = lcm(*(v.denominator for row in mat for v in row))
    return [tuple(int(v*common) for v in row) for row in mat]

def split_cols(mat):
    # Midpoint de Casteljau subdivision with a common positive scale 2^degree.
    degree = len(mat[0])-1
    first, second = [], []
    for row in mat:
        low, high = [], []
        for level in range(degree+1):
            low.append(row[0] << (degree-level))
            high.append(row[-1] << (degree-level))
            row = tuple(a + b for a, b in zip(row, row[1:]))
        first.append(tuple(low))
        second.append(tuple(reversed(high)))
    return first, second

def split(mat, axis):
    if axis == 1:
        return split_cols(mat)
    return tuple(list(zip(*side)) for side in split_cols(list(zip(*mat))))

def certify_positive(poly, original_box, excluded_box=None):
    stack = [(bernstein(poly, original_box), original_box, 0)]
    proof_leaves = excluded_leaves = max_depth = 0
    while stack:
        mat, box, depth = stack.pop()
        max_depth = max(max_depth, depth)
        if excluded_box and all(a < x and y < b for (x, y), (a, b) in zip(box, excluded_box)):
            excluded_leaves += 1
            continue
        if all(min(row) > 0 for row in mat):
            proof_leaves += 1
            continue
        assert depth < 64, (box, depth)
        axis = depth % 2
        left_mat, right_mat = split(mat, axis)
        lo, hi = box[axis]
        mid = (lo + hi)/2
        for new_mat, new_interval in ((left_mat, (lo, mid)), (right_mat, (mid, hi))):
            new_box = tuple(new_interval if i == axis else pair for i, pair in enumerate(box))
            stack.append((new_mat, new_box, depth+1))
    return proof_leaves, excluded_leaves, max_depth


def chart(p, q, sigma=1, tau=1):
    """Return the two meridian vectors in the Pauli chart with axis +Z."""
    s, t = 1 + p*p, 1 + q*q
    x = (p/s, F(0), sigma*(p*p - 1)/(2*s))
    y = (3*q/(5*t), F(0), 3*tau*(q*q - 1)/(10*t))
    return x, y


def physical_secant(physical, filters, radii, x, y):
    """Use #3155's matrix product, actual trace normalization and Bloch readout."""
    a, b = filters
    outer, inner = radii
    assert 0 <= a < 1 and 0 <= b < 1 and 0 <= inner < outer <= 1
    t = (a + b)/(1 + a*b)
    kappa, h = 2*t/(1 + t*t), (1 - t*t)/(1 + t*t)
    assert 0 <= kappa < 1 and h > 0 and h*h == 1 - kappa*kappa
    dot = physical["dot"]
    w1, w2 = (physical["vscale"](s, physical["QK"]) for s in filters)
    outputs, traces, denoms = [], [], []
    for state, radius in zip((x, y), radii):
        assert dot(state, state) == radius**2
        row, _ = physical["ordered_case"](w1, w2, state)
        px, py, z = state
        d = 1 + kappa*z
        assert d >= 1 - kappa*radius > 0
        assert row["T"] == (1 + a*b)**2 * (1 + t*t) * d
        assert row["output"] == (h*px/d, h*py/d, (z + kappa)/d)
        outputs.append(row["output"])
        traces.append(row["T"])
        denoms.append(d)

    chord = tuple(u - v for u, v in zip(x, y))
    image_chord = tuple(u - v for u, v in zip(*outputs))
    delta = dot(chord, chord)
    assert delta >= (outer - inner)**2 > 0

    d, e = denoms
    correction = h*h*(e - d)*((1 - inner**2)*d - (1 - outer**2)*e)/(d*e)**2
    axial = h*h*(x[2] - y[2])/(d*e)
    transverse = tuple(h*(e*u - d*v)/(d*e) for u, v in zip(x[:2], y[:2]))
    squared = dot(image_chord, image_chord)/delta
    assert image_chord == (*transverse, axial)
    assert squared == h*h/(d*e) + correction/delta
    return squared, correction, delta, tuple(traces)


def maximum_azimuth_cosine(correction, transverse_product):
    """Return a maximizing cosine, or None when every cosine maximizes."""
    if transverse_product == 0 or correction == 0:
        return None
    return 1 if correction > 0 else -1


def check_azimuth(physical):
    # Vary only the azimuth of y. These four rational unit directions are
    # ordered by cosine relative to the +X direction of x.
    directions = ((-1, 0), (0, 1), (F(3, 5), F(4, 5)), (1, 0))
    cases = (
        ("positive_K", 1, FILTERS, (A, B), chart(F(1, 4), F(1, 12))),
        ("negative_K", -1, FILTERS, (A, B), chart(F(1), F(1, 2))),
        ("zero_K", None, FILTERS, (A, B), chart(F(1), F(1))),
        ("zero_transverse_product", None, FILTERS, (A, B), chart(F(0), F(1, 2))),
        ("identity_filter", None, (F(0), F(0)), (A, B), chart(F(1, 4), F(1, 12))),
        ("unit_and_zero_radii", None, FILTERS, (F(1), F(0)), ((F(1), F(0), F(0)), (F(0),)*3)),
    )
    result = {}
    for branch, expected, filters, radii, (x, y) in cases:
        r, s = x[0], y[0]
        values, chords = [], []
        for cosine, sine in directions:
            rotated_y = (s*cosine, s*sine, y[2])
            squared, correction, delta, traces = physical_secant(physical, filters, radii, x, rotated_y)
            assert delta == (x[2] - y[2])**2 + r*r + s*s - 2*r*s*cosine
            values.append(squared)
            chords.append(delta)

        selected = maximum_azimuth_cosine(correction, r*s)
        assert selected == expected
        assert all(left >= right for left, right in zip(chords, chords[1:]))
        if branch == "positive_K":
            assert r*s > 0 and correction > 0
            assert all(left < right for left, right in zip(values, values[1:]))
        elif branch == "negative_K":
            assert r*s > 0 and correction < 0
            assert all(left > right for left, right in zip(values, values[1:]))
        else:
            assert r*s*correction == 0 and len(set(values)) == 1
            if branch == "zero_K":
                assert r*s > 0 and correction == 0
            elif branch == "zero_transverse_product":
                assert r*s == 0 and correction != 0
            elif branch == "identity_filter":
                assert values[0] == 1
        result[branch] = dict(K=correction, transverse_product=r*s, selected_cosine=selected,
                              squared=values, traces=traces)
    return result


def check_bernstein():
    # Strict upper bound on all charts. Lower-bound comparisons leave out
    # only rectangles strictly contained in the open isolating box.
    covers = []
    for (sigma, tau), expected in COVERS.items():
        n, m = numden(sigma, tau)
        upper = certify_positive(plus(scale(UPPER, m), scale(-1, n)), DOMAIN)
        exclude = ISOLATING_BOX if (sigma, tau) == (1, 1) else None
        outside = certify_positive(plus(scale(LOWER, m), scale(-1, n)), DOMAIN, exclude)
        assert (upper, outside) == expected, (sigma, tau, upper, outside)
        covers.append(dict(hemispheres=(sigma, tau), upper=upper, outside=outside))

    n, m = numden(1, 1)
    # Negative definiteness of the Hessian of N - ell*M on the whole box.
    # Its entries are affine in ell, so the two endpoint tests suffice.
    for ell in (LOWER, UPPER):
        polynomial = plus(n, scale(-ell, m))
        pp = diff(diff(polynomial, 0), 0)
        pq = diff(diff(polynomial, 0), 1)
        qq = diff(diff(polynomial, 1), 1)
        signs = (
            plus(scale(-300000, ONE), scale(-1, pp)),
            plus(scale(-90000, ONE), scale(-1, qq)),
            plus(scale(140000, ONE), pq),
            plus(scale(140000, ONE), scale(-1, pq)),
        )
        assert all(min(map(min, bernstein(sign, ISOLATING_BOX))) > 0 for sign in signs)
    assert 300000*90000 > 140000**2

    (pmin, pmax), (qmin, qmax) = ISOLATING_BOX
    assert 0 < pmin < WITNESS[0] < pmax < 1 and 0 < qmin < WITNESS[1] < qmax < 1
    # Both southern chart heights increase on [0,1].
    x_min, y_min = chart(pmin, qmin)
    x_max, y_max = chart(pmax, qmax)
    assert x_max[2] < y_min[2]
    assert (1 - A*A)*(1 + KAPPA*y_max[2]) < (1 - B*B)*(1 + KAPPA*x_min[2])
    return covers


def main():
    if not __debug__:
        raise RuntimeError("the exact replay requires Python assertions")
    physical = run_path(str(Path(__file__).with_name("ch39-quaternion-bloch-noncentral.py")))
    a, b = FILTERS
    plus_eigenvalue, minus_eigenvalue = (1 + a)*(1 + b), (1 - a)*(1 - b)
    trace_scale = (plus_eigenvalue**2 + minus_eigenvalue**2)/2
    assert trace_scale == F(1125, 784)
    assert (a + b)/(1 + a*b) == F(1, 2)
    assert KAPPA == (plus_eigenvalue**2 - minus_eigenvalue**2)/(2*trace_scale)
    assert H == plus_eigenvalue*minus_eigenvalue/trace_scale

    axial, _, _, _ = physical_secant(physical, FILTERS, (A, B), (0, 0, -A), (0, 0, -B))
    old_pair = chart(F(1, 4), F(1, 12))
    assert old_pair == ((F(4, 17), 0, F(-15, 34)), (F(36, 725), 0, F(-429, 1450)))
    tilted, _, _, _ = physical_secant(physical, FILTERS, (A, B), *old_pair)
    equal_small, equal_large = ((H/(1 - KAPPA*r))**2 for r in (B, A))
    assert axial == F(225, 361) == equal_small and equal_large == 1
    assert tilted == F(494551893501, 634591513765)

    witness_pair = chart(*WITNESS)
    witness, correction, _, traces = physical_secant(physical, FILTERS, (A, B), *witness_pair)
    n, m = numden(1, 1)
    witness_denominator = val(m, *WITNESS)
    assert witness_denominator > 0 and witness == val(n, *WITNESS)/witness_denominator
    assert correction > 0
    m_floor, n_floor = 1 - KAPPA*A, 1 - KAPPA*B
    r148_bound = H**2/(m_floor*n_floor) + H**2*KAPPA*(A + B)/(m_floor*n_floor**2)
    assert equal_small < tilted < LOWER < witness < UPPER < equal_large < r148_bound == F(525, 361)

    # Exercise the polynomial/physical bridge in both signed halves of q
    # and at the chart seams, in addition to the all-coordinate identities.
    for sigma, tau in COVERS:
        n, m = numden(sigma, tau)
        for p, q in ((F(0), F(0)), (F(1), F(-1)), (F(2, 7), F(-3, 5)), (F(5, 7), F(3, 8))):
            squared, _, _, _ = physical_secant(physical, FILTERS, (A, B), *chart(p, q, sigma, tau))
            denominator = val(m, p, q)
            assert denominator > 0 and squared == val(n, p, q)/denominator

    covers = check_bernstein()
    azimuth = check_azimuth(physical)
    print(json.dumps(dict(
        filters=FILTERS,
        radii=(A, B),
        upper_and_lower_are_strict=True,
        squared_optimum_interval=(LOWER, UPPER),
        isolating_box=ISOLATING_BOX,
        covers=covers,
        hessian_bounds=dict(pp_strict_upper=-300000, qq_strict_upper=-90000, pq_abs_strict_upper=140000),
        isolating_box_azimuth_cosine=1,
        azimuth_cosines=(-1, 0, F(3, 5), 1),
        azimuth=azimuth,
        witness=dict(chart_point=WITNESS, pair=witness_pair, squared=witness, traces=traces),
        comparison=dict(axial=axial, tilted=tilted, equal_small=equal_small, equal_large=equal_large,
                        r148_upper=r148_bound),
    ), default=str, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
