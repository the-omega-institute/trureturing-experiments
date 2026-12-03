"""Finite rational identities and Arb certificates for local Wilson bandwidth inversion."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

from flint import arb, ctx

PIN = "8b3f0ebe09d665fafe6e0cea43c0bf418d35c50b"
PARENT = "ch39-two-wilson-prime-bandwidth.py"
PARENT_SHA256 = "097c5ceab5272244ffc6361e90e819904fe8ea2256e068a984ec219490dbbbae"
CENTER = Q(127578, 10**9)
GAP_LO, GAP_HI = Q(127578090, 10**12), Q(127578091, 10**12)
STEPS = (Q(1, 100000), Q(1, 1000000), Q(1, 10000000))
SCALE = 10**18


def truncated(x):
    return max(x, 0)**3


def cubic(b, r):
    return 2*truncated(b-r)-truncated(b-2*r)


def window(b, r):
    r = abs(r)/b
    if r >= 1:
        return Q(0)
    if r >= Q(1, 2):
        return 2*(1-r)**3
    return 1-6*r*r+6*r**3


def difference(values):
    while len(values) > 1:
        values = [right-left for left, right in zip(values, values[1:])]
    return values[0]


def rational_checks():
    # Exercise both spline knots, the atom at zero, and signed/mirror offsets.
    for b in (Q(1, 5), Q(1), Q(9, 7)):
        for t in range(-12, 13):
            r = b*Q(t, 10)
            assert cubic(b, abs(r)) == b**3*window(b, r)
    # Verify the finite-difference inversion over all four knot subintervals
    # and beyond the support, including coincident outer/inner knots.
    b, h = Q(5), Q(1)
    atoms = [(Q(0), Q(7)), (Q(5, 2), Q(-2)), (Q(5), Q(3))]
    for k in range(0, 65):
        r = Q(k, 8)
        lhs = difference([cubic(b+i*h, r) for i in range(-2, 3)])/(8*h**3)
        rhs = window(2*h, r-b)-window(2*h, 2*r-b)/2
        assert lhs == rhs
    values = [sum(w*cubic(b+i*h, r) for r, w in atoms) for i in range(-2, 3)]
    assert difference(values)/(8*h**3) == 4
    # For a uniform signed distance density on [0,R], R>B, the moment is
    # 2*B^4/4 - B^4/8 = 3*B^4/8. Its fourth derivative is 9.
    uniform = [Q(3, 8)*(b+i*h)**4 for i in range(-2, 3)]
    assert difference(uniform)/(8*h**3) == Q(9, 8)*h
    # Four samples of a cubic interpolant enforce no fourth-derivative bound.
    for e in (Q(0), Q(1, 7), Q(9, 10)):
        nodes = [b+i*h for i in (-1, 0, 1, 2)]
        y = [2*truncated(node-b-e*h) for node in nodes]
        gamma = 2*(5-3*e-3*e*e+2*e**3)
        assert difference(y) == gamma*h**3
        y5 = [2*truncated(b+i*h-b-e*h) for i in range(-2, 3)]
        assert difference(y5)/(8*h**3) == 1-Q(3, 2)*e**2+Q(3, 4)*e**3


def read_sources():
    folder = Path(__file__).resolve().parent
    parent = folder/PARENT
    assert sha256(parent.read_bytes()).hexdigest() == PARENT_SHA256
    original = run_path(str(parent))
    for name, digest in original["DIGESTS"].items():
        assert sha256((folder/name).read_bytes()).hexdigest() == digest
    rank, published, frequency = [run_path(str(folder/name)) for name in original["DIGESTS"]]
    return original, rank, published, frequency


def main():
    assert __debug__
    ctx.prec = 192
    ctx.threads = 1
    rational_checks()
    original, rank, published, frequency = read_sources()
    ball, grid = published["ball"], published["grid_bounds"]
    s = published["SHAPE"]
    assert s == Q(3822025, 12563572)
    coefficients = rank["harmonics"](frequency["harmonics"], s)
    channels = rank["CHANNELS"]
    exact, powers, _ = original["rational_hits"](frequency, coefficients, channels)
    gaps, arb_powers, centers, a, b = original["arb_hits"](coefficients, channels, ball)
    assert len(powers) == 198 and powers == arb_powers and gaps.keys() == exact.keys()
    first = (17, -1, 1, 19)
    gap = gaps[first]
    assert ball(GAP_LO) < gap < ball(GAP_HI)
    assert all(gap < value for key, value in gaps.items() if key != first)
    c, v = coefficients[0, 0], coefficients[-1, 1]
    det = original["determinant"]
    det_cv = det(c, v)
    assert det_cv == s*s*(4-7*s)/64 > 0
    alpha = arb(17).sqrt()*arb(2).log()*ball(det_cv)
    weight = arb(19).log()/arb(19).sqrt()
    beta = alpha*weight

    def minor(band):
        columns = {m: [ball(value)*arb(powers[m]).log() if m in powers else arb(0)
                       for value in c] for m in channels}
        for (m, u, v, n), distance in gaps.items():
            strength = (arb(m)/n).sqrt()*arb(powers[n]).log()*original["spline"](distance, band)
            for row in range(2):
                columns[m][row] += strength*ball(coefficients[u, v][row])
        return det(columns[16], columns[17])

    def bounds(x):
        return grid(x, SCALE)

    samples = {}
    for h in STEPS:
        assert ball(CENTER-2*h) > gap/2
        assert ball(CENTER+2*h) < 2*gap
        assert all(ball(CENTER+2*h) < value for key, value in gaps.items() if key != first)
        nodes = [CENTER+i*h for i in range(-2, 3)]
        scaled = [ball(node)**3*minor(ball(node)) for node in nodes]
        expected = [2*beta*(ball(node)-gap)**3 if i > 0 else arb(0)
                    for i, node in zip(range(-2, 3), nodes)]
        assert all(x.overlaps(y) for x, y in zip(scaled, expected))
        t = (gap-ball(CENTER))/ball(h)
        gamma3 = 2*(5-3*t-3*t*t+2*t**3)
        gamma4 = 1-arb(3)/2*t*t+arb(3)/4*t**3
        three = difference(scaled[1:])/ball(h)**3
        five = difference(scaled)/(8*ball(h)**3)
        assert three.overlaps(beta*gamma3)
        assert five.overlaps(beta*gamma4)
        assert (three/(gamma3*alpha)).overlaps(weight)
        assert (five/(gamma4*alpha)).overlaps(weight)
        # Exact rational bounds for the threshold-registration error.
        tmax = (GAP_HI-CENTER)/h
        assert 0 < (GAP_LO-CENTER)/h < tmax < 1
        bias3 = Q(3, 5)*(tmax+tmax*tmax)
        bias5 = Q(3, 2)*tmax*tmax
        assert 0 < 1-three/(10*beta) < ball(bias3)
        assert 0 < 1-five/beta < ball(bias5)

        samples[str(h)] = {
            "nodes": list(map(str, nodes)),
            "minor_samples_1e18": [bounds(minor(ball(node))) for node in nodes],
            "scaled_samples_1e36": [grid(x, 10**36) for x in scaled],
            "four_sample_C3_lower_bound_1e18": bounds(three),
            "five_sample_C4_lower_bound_1e18": bounds(8*five/ball(h)),
            "five_sample_mass_1e18": bounds(five),
            "weight_inverted_four_1e18": bounds(three/(gamma3*alpha)),
            "weight_inverted_five_1e18": bounds(five/(gamma4*alpha)),
            "relative_bias_four_without_gap_correction_upper": str(bias3),
            "relative_bias_five_without_gap_correction_upper": str(bias5),
        }

    # Positive C^5 polynomial bumps bracketing the contact. C-infinity bumps
    # with the same supports satisfy the strict ratio ordering by integration.
    h = STEPS[0]
    r1, r2 = CENTER+Q(45, 10**12), CENTER+Q(180, 10**12)
    width = Q(10, 10**12)
    assert ball(CENTER) < ball(r1-width) < ball(r1+width) < gap
    assert gap < ball(r2-width) < ball(r2+width) < ball(CENTER+h)
    center = centers[17, -1, 1]
    assert center > arb(19).log()
    assert (center-arb(19).log()).overlaps(gap)
    # Both supports on the same original carrier packet, with every other
    # signed packet in column 17 excluded for all sample bandwidths.
    for (m, u, v), other in centers.items():
        if m != 17:
            continue
        for mirror in (-1, 1):
            if (u, v, mirror) == (-1, 1, 1):
                continue
            assert abs(arb(19).log()-mirror*other) > ball(CENTER+2*h+Q(300, 10**12))
    # Normalized density proportional to (1-((r-r_i)/width)^2)^6 has
    # zero centered odd moments and variance width^2/15.
    def bump_readout(node, r):
        d = node-r
        return 2*(d**3+3*d*width**2/15)

    matrix = [[ball(bump_readout(CENTER+i*h, r)) for r in (r1, r2)] for i in (1, 2)]
    targets = [2*weight*(ball(CENTER+i*h)-gap)**3 for i in (1, 2)]
    determinant = matrix[0][0]*matrix[1][1]-matrix[0][1]*matrix[1][0]
    assert determinant > 0
    weights = [(targets[0]*matrix[1][1]-targets[1]*matrix[0][1])/determinant,
               (matrix[0][0]*targets[1]-matrix[1][0]*targets[0])/determinant]
    assert all(w > 0 for w in weights)
    assert all(sum(x*w for x, w in zip(row, weights)).overlaps(y)
               for row, y in zip(matrix, targets))
    print(json.dumps({
        "source_commit": PIN,
        "source_sha256": PARENT_SHA256,
        "shape": str(s),
        "carrier": 17,
        "projection": "det(c*log(2), M17), equal to original 16,17 minor on the first band",
        "gap_1e18": bounds(gap),
        "alpha_1e18": bounds(alpha),
        "prime_weight_1e18": bounds(weight),
        "projected_atom_1e18": bounds(beta),
        "third_derivative_jump_1e18": bounds(12*beta),
        "finite_witnesses": samples,
        "positive_mimic_at_step": str(h),
        "positive_mimic_distance_centers": [str(r1), str(r2)],
        "positive_mimic_halfwidth": str(width),
        "positive_C5_bump_weights_1e18": [bounds(w) for w in weights],
        "rational_checks_passed": True,
        "prime_power_count": len(powers),
    }, indent=2))


if __name__ == "__main__":
    main()
