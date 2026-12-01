"""Replay rational curvature jets and the rotating-cone loop examples."""

import json
from itertools import product
from pathlib import Path
from runpy import run_path


curvature = run_path(str(Path(__file__).with_name("ch39-lorentz-fiber-cone-rigidity.py")))
Q = curvature["Q"]
Jet = curvature["Jet"]
FLAT = curvature["FLAT"]
ZERO = curvature["ZERO"]
ONE = curvature["ONE"]
block_metric = curvature["block_metric"]
coordinate_geometry = curvature["coordinate_geometry"]
contract = curvature["contract"]
laplacian = curvature["laplacian"]


def compose_angle(value, first, second, angle):
    return Jet(
        value, first * angle.dx, first * angle.dy,
        first * angle.dxx + second * angle.dx**2,
        first * angle.dxy + second * angle.dx * angle.dy,
        first * angle.dyy + second * angle.dy**2,
    )


def trigonometric_jets(cosine, sine, angle):
    return (compose_angle(cosine, -sine, -cosine, angle),
            compose_angle(sine, cosine, -sine, angle))


def rotating_fiber(double_cosine, double_sine, angle):
    cosine, sine = trigonometric_jets(double_cosine, double_sine, angle.scale(2))
    return ((cosine.scale(-1), sine.scale(-1)), (sine.scale(-1), cosine))


def values(matrix):
    return tuple(tuple(entry.value for entry in row) for row in matrix)


def check_angle(base, fiber, n, angle):
    m = (-n[1], n[0])
    assert sum(component**2 for component in n) == 1
    form = values(fiber)
    assert contract(form, n, n) == 0
    q = contract(form, n, m)
    r = contract(form, m, m)
    assert q != 0 and q**2 == form[0][1]**2 - form[0][0] * form[1][1]
    inverse, gamma, _ = coordinate_geometry(base)
    dq = tuple(
        contract(tuple(tuple(entry.gradient()[i] for entry in row) for row in fiber), n, m)
        + r * angle.gradient()[i]
        for i in range(2)
    )
    terms = (q * laplacian(angle, inverse, gamma),
             contract(inverse, dq, angle.gradient()),
             -r * contract(inverse, angle.gradient(), angle.gradient()))
    _, _, ricci = coordinate_geometry(block_metric(base, fiber))
    null = (0, 0, *n)
    measured = contract(ricci, null, null)
    assert measured == sum(terms)
    return measured, terms


def check_generic_angle():
    # At the check point theta=0, with a nonconstant companion null ray and nonnormal h.
    cross = Jet(Q(1, 3), Q(2, 5), Q(-1, 7))
    base = ((Jet(Q(2), Q(1, 4), Q(2, 3)), cross),
            (cross, Jet(Q(3, 2), Q(-2, 3), Q(1, 5))))
    angle = Jet(Q(0), Q(1, 2), Q(-2, 3), Q(4, 5), Q(3, 7), Q(-1, 3))
    cosine, sine = trigonometric_jets(Q(1), Q(0), angle)
    signed_cross = Jet(Q(-3, 2), Q(1, 5), Q(4, 7))
    second = Jet(Q(2), Q(-1, 3), Q(1, 6))
    sine_squared = sine * sine
    cosine_squared = cosine * cosine
    sine_cosine = sine * cosine
    diagonal_cross = (sine_cosine * signed_cross).scale(2)
    off_diagonal = (cosine_squared + sine_squared.scale(-1)) * signed_cross
    mixed = off_diagonal + (sine_cosine * second).scale(-1)
    fiber = ((sine_squared * second + diagonal_cross.scale(-1), mixed),
             (mixed, cosine_squared * second + diagonal_cross))
    measured, terms = check_angle(base, fiber, (1, 0), angle)
    assert all(terms)
    return measured, terms


def check_semicircle_endpoints():
    output = []
    for sign in (1, -1):
        # theta = arctan(cos x) has theta'=0, theta''=-cos(x)/2 at x=0,pi.
        angle = Jet(Q(0), dxx=Q(-sign, 2))
        fiber = rotating_fiber(Q(0), Q(sign), angle)
        axis = (1, sign)
        rays = ((1, 0), (0, 1)) if sign == 1 else ((0, -1), (1, 0))
        for ray in rays:
            assert contract(values(fiber), axis, ray) < 0
        _, _, ricci = coordinate_geometry(block_metric(FLAT, fiber))
        contractions = tuple(contract(ricci, (0, 0, *n), (0, 0, *n)) for n in rays)
        assert contractions == (Q(sign, 2), Q(-sign, 2))
        assert contractions == tuple(check_angle(FLAT, fiber, ray, angle)[0] for ray in rays)
        output.append(contractions)
    return output


def check_rotating_tori():
    output = {}
    for rate in (Q(-1, 2), Q(-1)):
        for cosine, sine in ((Q(1), Q(0)), (Q(-1), Q(0)), (Q(4, 5), Q(3, 5))):
            fiber = rotating_fiber(cosine**2 - sine**2, 2 * cosine * sine, Jet(Q(0), rate))
            metric = block_metric(FLAT, fiber)
            _, _, ricci = coordinate_geometry(metric)
            assert all(ricci[i][j] == 0 for i, j in product(range(2, 4), repeat=2))
            # Position is (2 sin(theta), 2(1-cos(theta)))/rate, with theta=rate*x.
            tangent = (1, 0, 2 * cosine, 2 * sine)
            norm = contract(values(metric), tangent, tangent)
            assert norm == -3
        # A full circle of the lifted angle takes this many base laps.
        laps = -1 / rate
        assert laps in (1, 2)
        cosine, sine = Q(1), Q(0)
        displacement = (2 * sine / rate, 2 * (1 - cosine) / rate)
        assert displacement == (0, 0)
        output[str(rate)] = {
            "base_laps": str(laps),
            "tangent_squared": str(norm),
            "return_displacement": list(map(str, displacement)),
        }
    return output


def check_single_branch():
    fiber = curvature["fiber_metric"](ONE, Jet(Q(2)), Jet(Q(-1), dxx=Q(1)))
    inverse, _, ricci = coordinate_geometry(block_metric(FLAT, fiber))
    contractions = curvature["vertical_null_values"](ricci, 2, -1)
    assert inverse[2][2] < 0 and contractions == (0, Q(-3, 2))
    return contractions


def check_vertical_displacement():
    vectors = ((1, 0), (0, 1), (-1, -1))
    forms = (((-1, 0), (0, 1)), ((1, 0), (0, -1)), ((0, -1), (-1, 0)))
    assert all(contract(form, v, v) < 0 for form, v in zip(forms, vectors))
    first, second, _ = vectors
    assert first[0] * second[1] - first[1] * second[0] != 0
    assert all(sum(coordinates) == 0 for coordinates in zip(*vectors))
    transition = (2, -3)
    durations = (1, 6, 3)
    total = tuple(distance + sum(t * v[i] for t, v in zip(durations, vectors))
                  for i, distance in enumerate(transition))
    assert total == (0, 0) and min(durations) > 0
    return {"transition": transition, "positive_durations": durations, "total": total}


def verify():
    measured, terms = check_generic_angle()
    return {
        "general_angle_ricci": str(measured),
        "general_angle_terms": list(map(str, terms)),
        "semicircle_endpoints_lower_upper": [list(map(str, pair)) for pair in check_semicircle_endpoints()],
        "rotating_tori": check_rotating_tori(),
        "single_branch_ricci": list(map(str, check_single_branch())),
        "vertical_displacement": check_vertical_displacement(),
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, sort_keys=True))
