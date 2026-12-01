"""Exact seven-weight index image and local anomaly tests on smooth T^4.

The only lattice inputs are the two frozen interval-inertia records at
05efcc1ac314b775c3d8934820d139cfbca8266a. No Wilson solver or dependencies
beyond the Python standard library are needed for this replay.
"""

import json
from fractions import Fraction
from itertools import product


PIN = "05efcc1ac314b775c3d8934820d139cfbca8266a"
WEIGHTS = ("Q+", "Q-", "L+", "L-", "u^c", "d^c", "e^c")
MULT = (3, 3, 1, 1, 3, 3, 1)
Q = (1, 1, -3, -3, -4, 2, 6)
W = (1, -1, 1, -1, 0, 0, 0)
EM = (2, -1, 0, -3, -2, 1, 3)
PARAMS = ("n", "m", "t", "h", "k", "l")


# Coordinates in the three hyperbolic planes (p1,q1,p2,q2,p3,q3),
# with p=(e12,e13,e14), q=(e34,-e24,e23).
def pairing(left, right):
    return sum(left[i] * right[i + 1] + left[i + 1] * right[i]
               for i in (0, 2, 4))


def construct(params):
    n, m, t, h, k, l = params
    return ((1, n, 0, 0, 0, 0),
            (0, h, 1, m, 0, 0),
            (0, k, 0, l, 1, t))


def gram(classes):
    a, r, z = classes
    return (pairing(a, a) // 2, pairing(r, r) // 2,
            pairing(z, z) // 2, pairing(a, r), pairing(a, z),
            pairing(r, z))


def line_weights(epsilon):
    # V=A^-1 I3, W=(A R) + (A^2 R^-1).
    # The L+ line is dual to W- and the L- line dual to W+.
    return ((0, 1, 1), (1, -1, 1), (-2, 1, 1), (-1, -1, 1),
            (-2, 0, epsilon), (1, 0, epsilon), (3, 0, epsilon))


def geometric_indices(classes, epsilon):
    values = []
    for coeffs in line_weights(epsilon):
        line = tuple(sum(c * x for c, x in zip(coeffs, column))
                     for column in zip(*classes))
        values.append(pairing(line, line) // 2)
    return tuple(values)


def indices(params, epsilon):
    n, m, t, h, k, l = params
    return (m + t + l, n + m + t - h + k - l,
            4*n + m + t - 2*h - 2*k + l,
            n + m + t + h - k - l,
            4*n + t - 2*epsilon*k, n + t + epsilon*k,
            9*n + t + 3*epsilon*k)


def recover(values, epsilon):
    a, b, p, d, u, v, e = map(Fraction, values)
    n = (3*e + 2*u - 5*v) / 30
    signed_k = (3*e - 8*u + 5*v) / 30
    k = epsilon * signed_k
    t = v - n - signed_k
    h = (d - b) / 2 + k
    m = (2*a + b + d - 2*n - 4*t) / 4
    l = a - t - m
    residual = p - a - b + d - 4*(n - k)
    return (n, m, t, h, k, l), residual


def anomaly(values):
    a, b, p, d, u, v, e = values
    return (
        a + b - u - v,  # SU3^3, fundamental normalized to 1
        2*a - b - 2*u + v,  # SU3^2 EM, fundamental quadratic trace normalized to 1
        sum(mult * charge * value for mult, charge, value in zip(MULT, EM, values)),
        sum(mult * charge**3 * value for mult, charge, value in zip(MULT, EM, values)),
    )


def em_only_params(n, t, k, j, epsilon):
    return (n, 4*n + 4*j, t, 4*n + (epsilon + 1)*k - j, k, -2*epsilon*k)


def paired_values(n, t, k, j, epsilon):
    u = 4*n + t - 2*epsilon*k
    v = n + t + epsilon*k
    e = 9*n + t + 3*epsilon*k
    return (u + 4*j, v + 5*j, t - 4*(epsilon + 1)*k + 6*j,
            e + 3*j, u, v, e)


def basis(size):
    return tuple(tuple(int(i == j) for i in range(size)) for j in range(size))


def verify_algebra():
    # The q,w weights verify the standard chosen EM direction. The two
    # independent quotient lines have untwisted coefficients whose
    # restriction R=A^2 gives precisely the EM charges.
    assert tuple((q + 3*w)//2 for q, w in zip(Q, W)) == EM
    assert tuple(a + 2*r for a, r, _ in line_weights(1)) == EM

    for epsilon in (1, -1):
        # All six Gram basis vectors establish the forward and inverse
        # identities, including the pairing construction.
        for params in basis(6):
            classes = construct(params)
            assert gram(classes) == params
            values = indices(params, epsilon)
            assert geometric_indices(classes, epsilon) == values
            assert recover(values, epsilon) == (params, 0)
            n, m, t, h, k, l = params
            weights = line_weights(epsilon)
            direct = tuple(a*a*n + r*r*m + z*z*t + a*r*h + a*z*k + r*z*l
                           for a, r, z in weights)
            assert direct == values
            assert anomaly(values)[2] == 12*(l + 2*epsilon*k)
            full = (3*(values[0] + values[1]), values[2] + values[3],
                    3*values[4], 3*values[5], values[6])
            d_hyper = sum(c*v for c, v in zip((1, -3, -4, 2, 6), full))
            assert d_hyper == (4 + 16*epsilon)*3*k

        # Reverse identity holds on the basis of the seven-dimensional
        # rational record space. The missing component is exactly L+.
        for values in basis(7):
            params, residual = recover(values, epsilon)
            reconstructed = list(indices(params, epsilon))
            reconstructed[2] += residual
            assert tuple(reconstructed) == values

        # The EM-only, and hence the SU3 x EM, parameterization is linear.
        # Check its four basis columns and the full anomaly identities.
        for n, t, k, j in basis(4):
            params = em_only_params(n, t, k, j, epsilon)
            values = paired_values(n, t, k, j, epsilon)
            assert indices(params, epsilon) == values
            assert recover(values, epsilon) == (params, 0)
            assert anomaly(values) == (9*j, 3*j, 0, 0)
        for x, y, w in basis(3):
            # Independent differences (Q+-u, Q--d, e-L-).
            assert anomaly((x, y, 0, 0, 0, 0, w)) == (
                x+y, 2*x-y, 3*(2*x-y+w), 3*(8*x-y+9*w))

        # Explicit constant-size exact tests including negative,
        # indefinite and degenerate Gram matrices.
        for params in product((-2, 0, 3), repeat=6):
            classes = construct(params)
            values = indices(params, epsilon)
            assert gram(classes) == params
            assert geometric_indices(classes, epsilon) == values
            assert recover(values, epsilon) == (params, 0)
            assert (anomaly(values) == (0, 0, 0, 0)) == (
                values[0] == values[4] and values[1] == values[5] and
                values[3] == values[6])

        # The full parent cover requires the first class to be even.
        # Scaling the first vector of the quotient witness gives precisely
        # n divisible by four and h,k divisible by two.
        for n, m, t, h, k, l in basis(6):
            a0, r, z = construct((n, m, t, h, k, l))
            a = tuple(2*x for x in a0)
            assert gram((a, r, z)) == (4*n, m, t, 2*h, 2*k, l)

        # A parallel nonzero neutral Higgs requires R=A^2 as a line
        # with connection. Then all gauge charges are multiples of A.
        for n, t, k in basis(3):
            params = (n, 4*n, t, 4*n, k, 2*k)
            signs = (1, 1, 1, 1, epsilon, epsilon, epsilon)
            values = indices(params, epsilon)
            assert values == tuple(q*q*n + t + q*s*k for q, s in zip(EM, signs))
            assert (anomaly(values) == (0, 0, 0, 0)) == ((epsilon + 1)*k == 0)

        # Mixed microscopic anomaly coefficients for the original Weyl
        # fields, before interpreting any index as a multiplicity.
        signs = (1, 1, 1, 1, epsilon, epsilon, epsilon)
        assert sum(m*q*q*s for m, q, s in zip(MULT, EM, signs)) == 24*(1 + epsilon)
        assert sum(m*q*s*s for m, q, s in zip(MULT, EM, signs)) == 0
        assert sum(m*s for m, s in zip(MULT, signs)) == 8 + 7*epsilon
        assert sum(signs[i] for i in (0, 1, 4, 5)) == 2*(1 + epsilon)


def record_result(f123):
    phase_exponents = (1, 0, -1, -2, -2, 1, 3)
    f = (0, *f123)
    values = tuple(f[abs(k)] for k in phase_exponents)
    full = (3*(values[0] + values[1]), values[2] + values[3],
            3*values[4], 3*values[5], values[6])
    weighted = sum(c*v for c, v in zip((1, -3, -4, 2, 6), full))
    delta = full[4] - full[2] + full[3]
    orientations = {}
    for epsilon in (1, -1):
        params, residual = recover(values, epsilon)
        assert residual != 0 and params[0].denominator != 1
        h5 = Fraction(weighted, 4 + 16*epsilon)
        t5 = delta - 4*epsilon*h5
        a5 = full[4] - t5 - epsilon*h5
        b5 = a5 + 3*t5 + epsilon*h5 - full[3]
        c5 = a5 + 2*t5 - h5 - full[1]
        orientations[str(epsilon)] = {
            "recovered_gram": list(map(str, params)),
            "L+_residual": str(residual),
            "five_index_parameters_a_t_h_b_c": list(map(str, (a5, t5, h5, b5, c5))),
            "in_seven_weight_image": False,
        }
    return {"signed_line_powers": phase_exponents, "indices": values,
            "full_indices": full, "D": weighted, "Delta": delta,
            "anomaly_SU3cube_SU3sqEM_EM_EMcube": anomaly(values),
            "orientations": orientations}


def verify_target():
    target = (3,) * 7
    expected = (0, 0, 3, 0, 0, 0)
    classes = construct(expected)
    higgs_parallel_classes = ((1, 0, 0, 0, 0, 0),
                              (2, 0, 0, 0, 0, 0),
                              (0, 0, 1, 3, 0, 0))
    assert gram(classes) == gram(higgs_parallel_classes) == expected
    for epsilon in (1, -1):
        assert recover(target, epsilon) == (expected, 0)
        assert geometric_indices(classes, epsilon) == target
        assert geometric_indices(higgs_parallel_classes, epsilon) == target
        assert anomaly(target) == (0, 0, 0, 0)
    return {"indices": target, "parameters": expected, "witness": classes,
            "parallel_Higgs_witness": higgs_parallel_classes}


def main():
    verify_algebra()
    # Schur negative inertias, subtract the common free 518.
    records = {}
    for zero, negative in ((38, (521, 520, 518)),
                           (99596, (521, 518, 520)),
                           (4194321, (521, 518, 521))):
        records[str(zero)] = record_result(tuple(v - 518 for v in negative))
    assert records["38"]["indices"] == (3, 0, 3, 2, 2, 3, 0)
    assert records["4194321"]["indices"] == (3, 0, 3, 0, 0, 3, 3)
    assert records["38"]["D"] == -12
    assert records["99596"]["D"] == 30
    assert records["99596"]["Delta"] == 11
    assert records["4194321"]["D"] == 36
    print(json.dumps({
        "input_commit": PIN,
        "weights": WEIGHTS,
        "multiplicities": MULT,
        "EM_charges_3Qem": EM,
        "gram_parameter_order": PARAMS,
        "fixed_records": records,
        "all_three": verify_target(),
        "basis_checks": "forward, inverse, Gram, anomaly, five-index D",
        "finite_crosschecks_per_orientation": 3**6,
    }, ensure_ascii=True, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
