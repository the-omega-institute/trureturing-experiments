#!/usr/bin/env python3
"""Exact Pfaffians and Arb bounds for two fixed rank-five connections."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

SOURCES = {
    "ch39-five-step-orientation-loop.py": (
        "bfc3b5d0f9a99511f3d22607331223d3b1291ea7",
        "7dd54272e12009159946affc774989eca4bb9e764a7c04b2a430eadfc6e7a4c1",
    ),
    "ch39-prime-basepoint-chiral.py": (
        "bd4072f14f6fd51117275c4dbe25102885d89871",
        "369071027df1f1b03d5321e9d3236a200e52f129727166518bdc2e1a1967e3e4",
    ),
}
PLANES = tuple(combinations(range(4), 2))
COMPLEMENTARY = (
    ((0, 1), (2, 3), 1),
    ((0, 2), (1, 3), -1),
    ((0, 3), (1, 2), 1),
)


def require(condition, detail):
    if not condition:
        raise RuntimeError(detail)


def adj(matrix):
    return matrix.conjugate().transpose()


def identity(rank):
    return acb_mat([[int(i == j) for j in range(rank)] for i in range(rank)])


def encloses_zero(matrix):
    return all(value.contains(0) for value in matrix.entries())


def assemble(short_block, long, third, last):
    # Original line order, with the two identical short lines at indices 0 and 3.
    result = acb_mat(5, 5)
    for i, row in enumerate((0, 3)):
        for j, col in enumerate((0, 3)):
            result[row, col] = short_block[i, j]
    result[1, 1], result[2, 2], result[4, 4] = long, third, last
    return result


def comm(first, second):
    return first * second - second * first


def pfaffian(form):
    return sum(sign * form[PLANES.index(first)] * form[PLANES.index(second)]
               for first, second, sign in COMPLEMENTARY)


def density(curvature):
    return -sum(sign * (curvature[first] * curvature[second]).trace().real
                for first, second, sign in COMPLEMENTARY) / (4 * arb.pi()**2)


def observable(loops, h):
    words, differences = [], []
    for first, second, sign in COMPLEMENTARY:
        u, v = loops[first], loops[second]
        forward = (u * v).trace().real
        reverse_second = (u * adj(v)).trace().real
        product = ((u - adj(u)) * (v - adj(v))).trace()
        require(product.imag.contains(0), "mixed product trace is real")
        require((product.real - 2 * (forward - reverse_second)).contains(0),
                "two real Wilson words give the mixed trace")
        words.append((forward, reverse_second))
        differences.append(sign * (forward - reverse_second))
    return -sum(differences) / (8 * arb.pi()**2 * h**4), words


def test_field(frame, angles, h, a, amplitude):
    # A on the two identical short lines has the added constant su(2) matrices
    # a*(i sigma_x, i sigma_y, i sigma_x, i sigma_z).
    ii = acb(0, 1)
    x = acb_mat([[0, ii], [ii, 0]])
    y = acb_mat([[0, 1], [-1, 0]])
    z = acb_mat([[ii, 0], [0, -ii]])
    generators = (x, y, x, z)
    eye = identity(2)
    tau = 2 * arb.pi()
    sine, cosine = (a*h).sin_cos()
    steps = [eye * cosine - g * sine for g in generators]
    curvature, loops = {}, {}
    for index, plane in enumerate(PLANES):
        i, j = plane
        modulation = arb(0)
        flux_shift = arb(0)
        if plane in ((0, 1), (2, 3)):
            modulation = tau * amplitude * (angles[i].cos() + angles[j].cos())
            flux_shift = amplitude * h * sum(
                (angles[k] + tau*h).sin() - angles[k].sin() for k in plane
            )
        f_short, f_long, f_third, f_short2, f_last = (form[index] for form in frame)
        require(f_short == f_short2, "identical short lines")
        block_f = eye * (-ii * tau * f_short) + comm(generators[i], generators[j]) * a**2
        curvature[plane] = assemble(block_f, -ii * tau * (f_long + modulation),
                                    -ii * tau * f_third, -ii * tau * (f_last - modulation))
        # Column action, in traversal order +i,+j,-i,-j from right to left.
        block_u = adj(steps[j]) * adj(steps[i]) * steps[j] * steps[i]
        short_phase = (ii * tau * h**2 * f_short).exp()
        loops[plane] = assemble(
            block_u * short_phase, (ii * tau * (h**2*f_long + flux_shift)).exp(),
            (ii * tau * h**2 * f_third).exp(), (ii * tau * (h**2*f_last - flux_shift)).exp(),
        )
        require(encloses_zero(adj(curvature[plane]) + curvature[plane]), "anti-Hermitian F")
        require(curvature[plane].trace().contains(0), "trace-free F")
        require(encloses_zero(adj(loops[plane]) * loops[plane] - identity(5)), "unitary loops")
    return curvature, loops


def replay(name, frame, basepoints, h, a, amplitude, expected_index, helpers):
    center, upper = helpers["center"], helpers["upper"]
    # Elementwise bounds use the central curvature and the scalar and su(2) corrections.
    tau = 2 * arb.pi()
    k = 3 * tau + 2 * tau**2 * amplitude + 2 * a**2
    d = tau**3 * amplitude + 4 * a**3
    c = 15 / (4 * arb.pi()**2)
    bias = c * (2*k*d*h + k**3*h**2)
    matrix_error = arb(1) / 10**8
    scaled_error = matrix_error / h**2
    measured_error = c * (2*k*scaled_error + scaled_error**2)
    require(expected_index == sum(map(pfaffian, frame)), "integer Chern-character check")
    require(all(sum(plane) == 0 for plane in zip(*frame)), "reference c1 cancels")

    samples, values, densities, commutators = [], [], [], []
    gauge = identity(5)
    gauge[1, 1] = gauge[3, 3] = acb(3) / 5
    gauge[1, 3], gauge[3, 1] = acb(4) / 5, -acb(4) / 5
    require(encloses_zero(gauge * adj(gauge) - identity(5)), "test gauge is unitary")

    for angles in basepoints:
        f, loops = test_field(frame, angles, h, a, amplitude)
        value, words = observable(loops, h)
        rotated, rotated_words = observable({p: gauge * u * adj(gauge) for p, u in loops.items()}, h)
        require((rotated - value).contains(0), "conjugated observable")
        require(all((u - v).contains(0) for lhs, rhs in zip(words, rotated_words)
                    for u, v in zip(lhs, rhs)), "each mixed word conjugates at its common base")
        q = density(f)
        b = tau * amplitude * (angles[0].cos() + angles[1].cos())
        e = tau * amplitude * (angles[2].cos() + angles[3].cos())
        q_polynomial = expected_index + 3*b - e + 2*b*e
        require((q - q_polynomial).contains(0), "density matches explicit finite Fourier polynomial")
        require(abs(value - q) < bias,
                "pointwise bias bound")
        hf, hg = f[(0, 1)], f[(2, 3)]
        u, v = loops[(0, 1)], loops[(2, 3)]
        bracket = comm(u, v)
        if not a.is_zero():
            require(abs(comm(hf, hg)[0, 3]) > arb(1) / 10, "noncommuting curvature")
            require(abs(bracket[0, 3]) > arb(1) / 10**11, "noncommuting based plaquettes")
        commutators.append(abs(bracket[0, 3]))
        values.append(value)
        # The polynomial's constant mode is exactly the integer Pfaffian sum.
        densities.append(q_polynomial)
        samples.append({
            "six_unnormalized_real_word_traces": [[center(w) for w in pair] for pair in words],
            "observable": center(value),
            "curvature_density": center(q_polynomial),
        })

    mean = sum(values) / len(values)
    quadrature = abs(sum(densities) / len(densities) - expected_index)
    total = bias + quadrature + measured_error
    require(total < arb(1) / 2, "rounding certificate")
    require(abs(mean - expected_index) < total, "direct finite-sample cross-check")
    return {
        "test": name,
        "integer_flux_frame": frame,
        "integer_pfaffians": list(map(pfaffian, frame)),
        "covariant_curvature_sup_upper": upper(k),
        "covariant_first_derivative_sup_upper": upper(d),
        "max_observed_local_bias_upper": max(upper(abs(v - q)) for v, q in zip(values, densities)),
        "uniform_local_bias_upper": upper(bias),
        "finite_quadrature_error_upper": upper(quadrature),
        "matrix_observation_error_upper_after_scaling": upper(measured_error),
        "total_error_upper": upper(total),
        "estimate": center(mean),
        "certified_index": expected_index,
        "abs_plaquette_commutator_entry_at_first_zero": center(commutators[0]),
        "samples": samples,
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    modules = {}
    for name, (_, digest) in SOURCES.items():
        source = Path(__file__).resolve().with_name(name)
        require(sha256(source.read_bytes()).hexdigest() == digest, f"pinned source {name}")
        modules[name] = run_path(str(source))
    flux, helpers = modules.values()
    original = flux["split_frame"](flux["SHORT"], flux["LONG"])
    require(original == helpers["FRAME"], "two independent source pins agree on original frame")
    reversed_short = flux["split_frame"](tuple(-x for x in flux["SHORT"]), flux["LONG"])
    rows, angles = zip(*(helpers["actual_basepoint"](n) for n in range(1, 9)))
    h = arb(1) / 256
    print(json.dumps({
        "source_commit_sha256": SOURCES,
        "arb_bits": ctx.prec,
        "rank": 5,
        "side_length": "1/256",
        "per_holonomy_operator_error_allowed": "1/100000000",
        "upper_bound_integer_denominator": 10**24,
        "display_center_error_strictly_less_than": "1e-24",
        "basepoints": rows,
        "tests": [
            replay("original_constant", original, angles, h, arb(0), arb(0), 3, helpers),
            replay("negative_index_noncommuting_four_phase", reversed_short, angles, h,
                   arb(1)/2, arb(1)/100, -3, helpers),
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
