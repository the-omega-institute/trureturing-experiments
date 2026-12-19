# SPDX-License-Identifier: Apache-2.0
"""Replay the sharp exponent supplement using the landed positive stability model."""
import json
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace


base = SimpleNamespace(**run_path(str(Path(__file__).with_name("positive-stability.py"))))
D, X, N = base.D, base.X, base.N
I, SQRT3, ZERO, ONE = base.I, base.SQRT3, base.ZERO, base.ONE
ETA, OMEGA = base.PHASE, (5 + 12 * I) / 13
Q0 = (SQRT3 / 2, -I / 2, ZERO, ZERO)
V0 = (ONE / 2, I * SQRT3 / 2, ZERO, ZERO)
P0 = (-ONE / 2, I * SQRT3 / 2, ZERO, ZERO)
M0 = base.orbit(base.AXIS)
SEAM = Q(1, 224)
GLOBAL = 448
PHYSICAL = 4 * GLOBAL


def raw_matrix(a, b):
    covector = tuple(a * v.conjugate() + ETA * b * q.conjugate() for v, q in zip(V0, Q0))
    return base.matrix(4, lambda j, k: 4 * P0[j] * covector[k] + D * (j == k and j >= 2))


def rotated_kernel(c, s):
    return tuple(c * q - ETA * s * v for q, v in zip(Q0, V0))


def check_polynomials():
    for n in base.quadratic_directions():
        mu = n[0]
        kernel = (SQRT3 / 2, *(-I * component / 2 for component in n))
        assert base.inner(kernel, Q0) == ONE * (3 + mu) / 4
        assert base.inner(kernel, V0) == SQRT3 * (1 - mu) / 4
        for a, b in ((0, 0), (1, 0), (0, 1)):
            m = 16 * a + 2 * D.square()
            real_term = 6 * a + (D - 3) * (D - 3 * a) * (1 + mu)
            phase_term = SQRT3 * b * (2 + (D - 3) * (1 + mu))
            correction = D * (3 - D) * (sum(component**2 for component in n) - 1)
            overlap = base.inner(base.flatten(base.orbit(n)), base.flatten(raw_matrix(a, b)))
            assert overlap == m - (1 - mu) * (real_term + ETA * phase_term) + correction

    # Six nodes determine quadratics in the two real entries a and b.
    for a, b in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, 1)):
        value = raw_matrix(a, b)
        norm = base.frob_sq(value)
        score = base.positive_score(value)
        assert norm == 16 * (a*a + b*b) + 2 * D.square()
        assert score == 12 * a*a + 8 * D*a + 2 * D.square() - 4 * b*b
        assert X * norm - score == 4 * D * (1 - a)**2 + (4 * D + 16) * b*b

    # The singular values in the proof reduce the joint objective on the sphere
    # to a quadratic in mu. Three mu values and three homogeneous (c,s) nodes
    # determine its coefficients.
    for c, s in ((1, 0), (0, 1), (1, 1)):
        kernel = rotated_kernel(c, s)
        linear = (D.square()*c*c/2 + (3*D.square()/2 - 24)*s*s
                  + D * SQRT3 * c*s * (ETA + ETA.conjugate())/2)
        quadratic = (3 - D.square()/4) * base.abs_sq(c + SQRT3 * ETA * s)
        for n in (base.AXIS, (-1, 0, 0), (0, 1, 0)):
            y = 1 - n[0]
            image = tuple(sum(a*b for a, b in zip(row, kernel)) for row in base.orbit(n))
            assert base.inner(image, image) == 16*s*s + y * (linear + y*quadratic)


def check_constants():
    assert (X - Q(19, 12)).sign() == 1
    coefficient = 192 * Q(7, 12) / Q(27, 5)**3
    assert coefficient > Q(1, 2) and coefficient * Q(7, 24) > Q(1, 5)
    assert Q(7, 12) / (2 * Q(8, 5)) > SEAM
    assert 5 * SEAM < Q(3, 20)**2
    assert Q(19, 12) - 1 + 3 * Q(1, 10) > Q(7, 8)
    assert Q(19, 12) - Q(2, 5) > Q(9, 8)
    assert Q(3, 5) / (Q(19, 12) * Q(9, 8)) < Q(1, 2)
    assert Q(3, 4)**2 < Q(3, 5) and Q(2, 3)**2 > Q(2, 5)
    assert Q(1, 10) > Q(1, 6)**2
    assert 2 * Q(3, 4)**2 * Q(4, 3)**2 > 1
    assert Q(8, 7)**2 + Q(8, 9)**2 + Q(7, 12)**2 < 4
    assert base.LOCAL < GLOBAL
    assert GLOBAL * SEAM == 2 and PHYSICAL == 1792

    assert base.abs_sq(ETA) == base.abs_sq(OMEGA) == ONE
    assert Q(9, 10)**2 > 3 * Q(2, 5)**2
    assert 2 * Q(2, 5) * 3 < 3
    a_min = Q(81, 100)
    assert 6*a_min - 3 > 1 and 6 + Q(7, 2) - 3*a_min + 3 < 11
    assert 16*a_min + 2*Q(10, 3)**2 > 35 > max(22, 2*3**2)
    assert (3 - D.square()/4).sign() == 1
    assert Q(9, 2) - Q(88, 75) - Q(14, 5) == Q(79, 150) > 0
    return coefficient


def check_families():
    model = base.transport()
    assert M0 == raw_matrix(1, 0)
    _, orbit_support = base.support(M0)
    fixtures = []
    for t in (Q(0), Q(-1, 65536), Q(1, 65536), Q(-1, 5), Q(1, 5)):
        c, s = base.angle(t)
        assert c >= Q(12, 13) and abs(s) <= Q(5, 13) and c*c + s*s == 1
        kernel = rotated_kernel(c, s)
        assert base.inner(kernel, kernel) == ONE and base.inner(Q0, kernel) == ONE * c
        projector = base.matrix(4, lambda j, k: int(j == k) - kernel[j] * kernel[k].conjugate())
        phase_product = kernel[1] * kernel[0].conjugate()
        witness = (phase_product + phase_product.conjugate()) / 2
        assert witness == ONE * Q(4, 5) * c*s and witness.nonzero() == bool(t)
        assert projector[0][0] == Q(1, 4) + s*s/2 + Q(3, 10)*SQRT3*c*s
        assert base.frob_sq(base.add(projector, base.scale(-1, orbit_support))) == 2 * ONE * s*s

        rotation = raw_matrix(c, s)
        projection = raw_matrix(c*c, c*s)
        assert base.multiply(rotation, base.adjoint(rotation)) == base.multiply(M0, base.adjoint(M0))
        assert base.multiply(M0, projector) == projection
        results = {}
        for name, raw in (("right_unitary", rotation), ("normalized_projection", projection)):
            value = base.scale(OMEGA, raw)
            rank, actual_projector, norm, delta, _ = base.check_fixture(model, value)
            assert (rank, actual_projector) == (3, projector)
            overlap = base.inner(base.flatten(M0), base.flatten(value))
            if name == "right_unitary":
                assert norm == N and overlap == OMEGA * (16*c + 2*D.square())
                assert delta == (1-c) * (16*(1+c) + 8*D) / N
                distance = 32*(1-c) / N
                assert (GLOBAL*delta - distance).sign() == int(bool(t))
                if t:
                    assert 4 * distance / delta == 16 / (2*(1+c) + D)
                distance_record = distance.real_coordinates()
            else:
                assert norm == N - 16*ONE*s*s and overlap == OMEGA*norm
                assert delta == 4*ONE*s*s*(D + 4*c*c) / norm
                # Compare 2(1-sqrt(norm/N)) to GLOBAL*delta using exact signs.
                threshold = 1 - GLOBAL*delta/2
                assert threshold.sign() < 0 or (norm/N - threshold.square()).sign() == int(bool(t))
                distance_record = {"twice_one_minus_sqrt": (norm/N).real_coordinates()}
            assert delta.sign() == int(bool(t))
            results[name] = {"deficit": delta.real_coordinates(), "distance_squared": distance_record,
                             "excess_at_cutoff": (base.CUTOFF*delta/4).real_coordinates()}
        fixtures.append({"t": str(t), "kernel_phase_witness": str(witness.coefficients[0]),
                         **results})
    return fixtures


def run():
    if not __debug__:
        raise SystemExit("Run without Python optimization so exact checks are enabled.")
    base.check_scalars()
    coefficient = check_constants()
    check_polynomials()
    leading_delta, leading_distance = 16*(D + 4)/N, 64/N
    ratio = 4 * leading_distance / leading_delta
    assert ratio == 16/(D + 4)
    print(json.dumps({
        "status": "pass",
        "real_coordinate_basis": ["1", "sqrt(33)"],
        "transport_entries": 256,
        "polynomial_nodes": {"matrix_overlap": 30, "kernel_overlap": 10,
                             "norm_and_score": 6, "prescribed_kernel": 9},
        "deficit_seam": str(SEAM),
        "latitude_coefficient_strict_lower_bound": str(coefficient),
        "constants": {"local_sector": base.LOCAL, "uniform_sector": GLOBAL, "physical": PHYSICAL},
        "limits": {"delta_over_t_squared": leading_delta.real_coordinates(),
                   "distance_squared_over_t_squared": leading_distance.real_coordinates(),
                   "u_distance_squared_over_excess": ratio.real_coordinates()},
        "rank_three_fixtures": check_families(),
    }, indent=2))


if __name__ == "__main__":
    run()
