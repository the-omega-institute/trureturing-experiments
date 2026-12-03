"""Certify constant-flux probe splittings for the seven published weights.

Python 3 and python-flint 0.9.0. Algebraic checks use exact Fraction arithmetic.
The spectral reduction is proved in ch39-prime-holonomy-vortex-zero-mode-splitting.md.
"""
from fractions import Fraction as Q
import json

from flint import acb, arb, ctx

ctx.prec = 192
ctx.threads = 1

# Fixed model choices, before evaluating any splitting.
ZERO_INDEX = 11431
PRIME = 19
MOMENTUM = (0, 0, 1, 0)
WEIGHTS = ((1, 2), (1, -1), (1, 0), (1, -3), (-1, -2), (-1, 1), (-1, 3))
PINS = {
    "weight_lines": "614d6afe9dfdbe86257eed725260e72f272b1b36",
    "vortex": "90853d2451c5f793e86caa5e1c6a4fb9a60715cf",
    "seven_kernel_and_gap": "9714a9fd9f7e02b054158d6628d1c7b4eb93e60e",
    "flux_sector_obstruction": "ffa4a2aab81d71d17d355e5d2d655f93fe3d2a86",
    "fixed_shell_clock_and_zero": "ab5289292c169c77acd7c35600f5f4bb14ddee41",
    "matched_neutral_yukawa": "506bb234ef97b38d7e58aefc3809ac65da8b72d5",
}


def matvec(matrix, vector):
    return tuple(sum(a*b for a, b in zip(row, vector)) for row in matrix)


def matmul(left, right):
    return tuple(tuple(sum(a*b for a, b in zip(row, col))
                       for col in zip(*right)) for row in left)


def flux_matrix(q, k):
    return ((0, q, k, 0), (-q, 0, 0, 0), (-k, 0, 0, 3*q), (0, 0, -3*q, 0))


def enclosure(value, lower, upper):
    assert arb(lower) < value < arb(upper), (value, lower, upper)
    return [lower, upper]


def weight_result(q, k, phase):
    K = flux_matrix(q, k)
    pfaffian = K[0][1]*K[2][3] - K[0][2]*K[1][3] + K[0][3]*K[1][2]
    assert pfaffian == 3
    delta = (0, 0, 0, Q(q, 3))
    delta_other = (0, Q(k, 3), -Q(q, 3), 0)
    assert matvec(K, delta) == MOMENTUM
    assert matvec(K, delta_other) == (0, 0, 0, 1)
    assert matvec(K, (0, q, 0, 0)) == (1, 0, 0, 0)  # Central harmonic

    K_squared = matmul(K, K)
    gram = tuple(tuple(-K_squared[i][j] for j in range(4)) for i in range(4))
    shifted = tuple(tuple(value + 3*(i == j) for j, value in enumerate(row))
                    for i, row in enumerate(gram))
    assert matmul(shifted, shifted) == tuple(
        tuple((16+k*k)*value for value in row) for row in gram
    )
    # (|K|^{-1})_{33} = 4/(3 sqrt(16+k*k)).
    assert (gram[1][1], gram[1][2], gram[2][2]) == (1, q*k, 9+k*k)
    determinant = (gram[1][1]+3)*(gram[2][2]+3)-gram[1][2]**2
    assert determinant == 3*(16+k*k)
    assert Q(gram[1][1]+3, determinant) == Q(4, 3*(16+k*k))

    factor = (-2*arb.pi()/(3*arb(16+k*k).sqrt())).exp()
    spectrum = [factor*(phase+2*arb.pi()*r/3).cos() for r in range(3)]
    # Eigenvalues are ordered +large, -middle, -small for these fixed inputs.
    assert spectrum[0] > 0 and spectrum[1] < 0 and spectrum[2] < 0
    singular = [-spectrum[2], -spectrum[1], spectrum[0]]
    assert singular[0] > arb("0.0615")
    assert singular[1]-singular[0] > arb("0.4")
    assert singular[2]-singular[1] > arb("0.0615")
    assert singular[2] < arb("8.8")*singular[0]
    # Independent trace, squared trace and determinant identities.
    assert sum(spectrum).contains(0)
    assert (sum(v*v for v in spectrum)-3*factor*factor/2).contains(0)
    assert (spectrum[0]*spectrum[1]*spectrum[2]
            -factor**3*(3*phase).cos()/4).contains(0)
    bounds = {
        0: (("0.06155904", "0.06155906"), ("0.47946327", "0.47946329"),
            ("0.54102232", "0.54102234")),
        1: (("0.06252897", "0.06252900"), ("0.48701778", "0.48701781"),
            ("0.54954676", "0.54954680")),
        2: (("0.06505769", "0.06505772"), ("0.50671315", "0.50671319"),
            ("0.57177086", "0.57177089")),
        3: (("0.06835511", "0.06835515"), ("0.53239571", "0.53239575"),
            ("0.60075084", "0.60075088")),
    }
    return {
        "q": q, "k": k, "pfaffian": pfaffian,
        "translation_delta": list(map(str, delta)),
        "commutator_turns": str(delta[3]),
        "gaussian_factor": str(factor),
        "ascending_singular_value_intervals": [
            enclosure(value, *bound) for value, bound in zip(singular, bounds[abs(k)])
        ],
    }


def main():
    rho = acb.zeta_zero(ZERO_INDEX)
    assert rho.real == arb(1)/2
    gamma = rho.imag
    gamma_box = enclosure(gamma, "11089.73646463452975", "11089.73646463452977")
    endpoint_counts = [int(arb(endpoint).zeta_nzeros().unique_fmpz()) for endpoint in gamma_box]
    assert endpoint_counts == [ZERO_INDEX - 1, ZERO_INDEX]
    origin = (1-arb(244)/1734).acos()
    p = ((1-arb(724)/1734).acos()-origin)*gamma
    twist = gamma*arb(PRIME).log()
    phase = p-twist/3
    p_box = enclosure(p.cos(), "-0.661275", "-0.661274")
    # A large gauge shift of the twist by one turn permutes the three roots.
    assert ((phase+2*arb.pi()/3).cos()
            -(phase-4*arb.pi()/3).cos()).contains(0)
    rows = [weight_result(q, k, phase) for q,k in WEIGHTS]

    # Product-torus check at k=0: LLL harmonic on the flux-three factor gives
    # exp(-(2*pi)^2/(4*6*pi)) = exp(-pi/6).
    assert (arb(rows[2]["gaussian_factor"])-(-arb.pi()/6).exp()).contains(0)

    # Uniform sufficient near-threshold extension using the published gap
    # and connection perturbation. This is a sufficient bound, not a fit.
    C_max = Q(1, 50000)
    assert C_max < Q(1, 10240)
    error = 2*6*320*C_max/Q(29, 10)
    assert 2*error < Q(615, 10000)
    assert error < Q(615, 10000)
    return {
        "pins": PINS, "zero_index": ZERO_INDEX, "ordinate_interval": gamma_box,
        "full_critical_strip_counts_at_ordinate_interval_endpoints": endpoint_counts,
        "shell_clock_cosine_interval": p_box,
        "prime": PRIME, "prime_phase_radians": str(twist),
        "probe_phase_radians": str(p), "effective_phase_radians": str(phase),
        "momentum": MOMENTUM, "probe_amplitude": 1, "spin": "periodic",
        "weights": rows,
        "strict_minimum_singular_value_and_gap_lower": "0.0615",
        "strict_reference_largest_to_smallest_singular_value_upper": "8.8",
        "vortex_sufficient_C_inclusive_upper": str(C_max),
        "vortex_compression_norm_difference_upper": str(error),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable checks.")
    print(json.dumps(main(), indent=2))
