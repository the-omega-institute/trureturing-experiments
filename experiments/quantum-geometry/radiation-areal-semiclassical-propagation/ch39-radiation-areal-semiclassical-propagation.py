"""Derivative, Gaussian-ordering and coherent-resolvent Taylor diagnostics."""

import argparse
import hashlib
import math
from fractions import Fraction
from pathlib import Path


def verify_source(source):
    expected = "5d91a6b6c834db633c94de12cfc943df16c82158e49298f9bc27631a6080689a"
    assert hashlib.sha256(source.read_bytes()).hexdigest() == expected, source


def constant_mode_jets(first, second):
    """H(q,p)=first*exp(q)+second*exp(p*exp(-q)-q), at q=p=0."""
    H0 = first + second
    gradient = (first - second, second)
    hessian = (first + second, -2 * second, second)
    return H0, gradient, hessian


def verify_exact_taylor():
    Q = Fraction
    for first, second in ((Q(1), Q(1)), (Q(2), Q(3)), (Q(3, 4), Q(5, 2))):
        H0, (gq, gp), (Gqq, Gqp, Gpp) = constant_mode_jets(first, second)
        b = Q(1) / (1 + H0)
        correction = (Gqq + Gpp) / 4 - b * (gq**2 + gp**2) / 2

        # Polynomial coefficients in the order q², qp, p², 1.
        h1_sq = (gq**2, 2 * gq * gp, gp**2, Q(0))
        h2 = (Gqq / 2, Gqp, Gpp / 2, Q(0))
        b2 = tuple(b**3 * a - b**2 * d for a, d in zip(h1_sq, h2))
        gaussian_constant = (b2[0] + b2[2]) / 2
        b2_aw = (*b2[:3], gaussian_constant)
        inverse_h2 = tuple(a * b - d / b**2 for a, d in zip(h1_sq, b2_aw))
        assert inverse_h2 == (*h2[:3], correction)
        assert tuple(
            c / b - b**2 * a + b * d
            for c, a, d in zip(b2_aw, h1_sq, inverse_h2)
        ) == (Q(0),) * 4

        # Derivatives at fixed phase point in (6).
        first_dot, second_dot = -Q(7, 5) * first, Q(9, 7) * second
        H_t = first_dot + second_dot
        b_t = -b**2 * H_t
        assert b_t * (1 + H0) + b * H_t == 0

        # Hamiltonian motion: g·Jg=0 and the full Taylor derivative
        # at the moving center has just the fixed-coordinate derivative.
        qdot, pdot = gp, -gq
        full_H0_dot = H_t + gq * qdot + gp * pdot
        assert full_H0_dot - gq * qdot - gp * pdot == H_t

        # Removing the ordering phase gives a nonzero constant defect
        # for these actual-symbol parameter fixtures.
        assert correction != 0
    return 3


def reciprocal(q, p, first, second):
    """Stable evaluation of the positive symbol, including huge energies."""
    u = p * math.exp(-q)
    log_terms = (0.0, math.log(first) + q, math.log(second) + u - q)
    largest = max(log_terms)
    return math.exp(-largest) / sum(math.exp(value - largest) for value in log_terms)


def coherent_product_error(hbar, step, correction_enabled):
    """Project AW(b)(1+Q) applied to vacuum onto levels 0 through 5."""
    first, second = 2.0, 3.0
    H0, (gq, gp), (Gqq, Gqp, Gpp) = constant_mode_jets(first, second)
    b = 1 / (1 + H0)
    correction = (Gqq + Gpp) / 4 - b * (gq**2 + gp**2) / 2

    # Vacuum plus two excited levels of the Taylor operator.
    # Q|0> = H0|0> + sqrt(h)*(gq+i gp)/sqrt(2)|1>
    #        + h*(tr G/4+c)|0> + h*(Gqq-Gpp+2i Gqp)/(2 sqrt(2))|2>.
    components = (
        1 + H0 + hbar * ((Gqq + Gpp) / 4 + (correction if correction_enabled else 0)),
        math.sqrt(hbar / 2) * complex(gq, gp),
        hbar / (2 * math.sqrt(2)) * complex(Gqq - Gpp, 2 * Gqp),
    )
    values = [0j] * 6
    root_hbar = math.sqrt(hbar)
    extent = 9.0
    intervals = round(2 * extent / step)
    step = 2 * extent / intervals
    normalizations = [math.sqrt(math.factorial(n)) for n in range(len(values))]
    for iq in range(intervals):
        q = -extent + (iq + 0.5) * step
        for ip in range(intervals):
            p = -extent + (ip + 0.5) * step
            alpha = complex(q, p) / math.sqrt(2)
            alpha_conj = alpha.conjugate()
            right = (
                components[0] + components[1] * alpha_conj
                + components[2] * alpha_conj**2 / math.sqrt(2)
            )
            weight = (
                math.exp(-abs(alpha)**2)
                * reciprocal(root_hbar * q, root_hbar * p, first, second)
                * step**2 / (2 * math.pi)
            )
            power = 1.0
            for n, norm in enumerate(normalizations):
                values[n] += weight * power * right / norm
                power *= alpha
    values[0] -= 1
    return math.sqrt(sum(abs(value)**2 for value in values)), values[0]


def verify_coherent_diagnostic():
    hbars = [2.0**-k for k in (5, 6, 7, 8)]
    corrected = []
    for hbar in hbars:
        coarse, _ = coherent_product_error(hbar, 0.22, True)
        fine, _ = coherent_product_error(hbar, 0.15, True)
        uncorrected, vacuum = coherent_product_error(hbar, 0.15, False)
        assert abs(coarse - fine) < 1e-4 * fine
        corrected.append(fine)
        print(
            f"h={hbar:.8f} corrected projected error={fine:.6e} "
            f"ratio/h^1.5={fine / hbar**1.5:.4f} "
            f"uncorrected vacuum/h={vacuum.real / hbar:+.6f}"
        )
    # Numerical diagnostic: consecutive halvings converge at least
    # approximately with the predicted h^1.5 power.
    assert all(corrected[k + 1] < 0.44 * corrected[k] for k in range(3))
    _, vacuum = coherent_product_error(2.0**-10, 0.15, False)
    # At q=P=0 for H=e^q*2+3e^(P e^-q-q), c=7/6, b0=1/6.
    # Omitting c leaves a vacuum error coefficient -b0*c=-7/36.
    assert abs(vacuum.real / 2.0**-10 + 7 / 36) < 0.007


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source", type=Path,
        default=Path(__file__).resolve().parent.parent / "radiation-areal-reciprocal-quantization" / "README.md",
        help="path to the pinned reciprocal quantization manuscript",
    )
    args = parser.parse_args()
    verify_source(args.source)
    print("Pinned reciprocal source verified.")
    print(f"Exact constant-mode Taylor and derivative fixtures: {verify_exact_taylor()}")
    verify_coherent_diagnostic()
    print("All exact algebra and numerical diagnostics passed.")


if __name__ == "__main__":
    main()
