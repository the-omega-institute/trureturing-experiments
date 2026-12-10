"""Check the actual quartic's affine chart and analytically damped outgoing tail."""
from argparse import ArgumentParser
from hashlib import sha256
from math import comb, prod
from pathlib import Path
from runpy import run_path

import numpy as np
from numpy.polynomial.polynomial import polyder, polymul, polypow, polyval, polyroots

FROZEN_SHA = "7194a13957a226e4b41d3a3f33c48151f44142a964dca51f6fa0d298060c5975"
C = 600.0
TC = np.sqrt(0.109821497)


def padded(coefficients, length):
    result = np.zeros(length, complex)
    result[:len(coefficients)] = coefficients
    return result


def principal(t, rows, omega):
    """Real q,xi Weyl leading coefficients before time reparameterization."""
    b = 1 / (omega * t)
    db = -b / t
    a = np.array([-2*b, 1])
    w = np.array([3*b, -3])
    da, dw = np.array([-2*db]), np.array([3*db])
    x = t*t
    raw = rows @ np.array([1, x, x*x, x*x*x])
    raw_d = 2*t * rows @ np.array([0, 1, 2*x, 3*x*x])
    result = np.zeros(5, complex)
    derivative = np.zeros(5, complex)
    for m in range(5):
        ap, wp = polypow(a, 4-m), polypow(w, m)
        basis = polymul(ap, wp)
        result += raw[m] * basis
        derivative += raw_d[m] * basis
        if m < 4:
            term = polymul(polymul(polypow(a, 3-m), da), wp)
            derivative += raw[m] * (4-m) * padded(term, 5)
        if m > 0:
            term = polymul(ap, polymul(polypow(w, m-1), dw))
            derivative += raw[m] * m * padded(term, 5)
    return result, derivative


def quadratic_from_wick(principal_coefficients, omega):
    # Normal ordering gives the Weyl symbol exp(-Laplace/4) P4.
    result = np.array([omega/2, 0, omega/2], complex)
    for m, entry in enumerate(principal_coefficients):
        if m <= 2:
            result[m] -= (4-m)*(3-m)*entry/4
        if m >= 2:
            result[m-2] -= m*(m-1)*entry/4
    return result


def coefficients(z, rows, omega):
    physical_t = TC + np.log1p(C*z)/C
    scale = 1/(1+C*z)
    quartic, quartic_d = principal(physical_t, rows, omega)
    quadratic = quadratic_from_wick(quartic, omega)
    return scale*quartic, scale*quadratic, scale**2*(quartic_d-C*quartic)


def derivative_of_root(root, quartic, derivative):
    return -polyval(root, derivative)/polyval(root, polyder(quartic))


def roots_and_slopes(z, rows, omega):
    quartic, quadratic, derivative = coefficients(z, rows, omega)
    roots = polyroots(quartic)
    real_roots = sorted([r.real for r in roots if abs(r.imag) < 1e-8])
    assert len(real_roots) == 2
    slopes = [derivative_of_root(r, quartic, derivative).real for r in real_roots]
    velocities = [polyval(r, polyder(quartic)).real for r in real_roots]
    assert velocities[0]*velocities[1] < 0
    return real_roots, slopes, velocities


def laurent_add(target, power, value):
    target[power] = target.get(power, 0j) + value


def differential_powers(slope, gamma):
    """D^m(q^gamma exp(i slope q^2/2)) divided by the same scalar."""
    powers = [{0: 1+0j}]
    for m in range(4):
        result = {}
        for exponent, value in powers[-1].items():
            laurent_add(result, exponent+1, slope*value)
            laurent_add(result, exponent-1, -1j*(gamma+exponent)*value)
        powers.append(result)
    return powers


def action_symbol(quartic, quadratic, slope, mu):
    """Independent finite Weyl expansion of H applied to the chirped scalar."""
    powers = differential_powers(slope, -1.5+1j*mu)
    result = {}
    for degree, coefficients_ in ((4, quartic), (2, quadratic)):
        for m, coefficient in enumerate(coefficients_):
            j = degree-m
            for d in range(min(j, m)+1):
                # Weyl q^j xi^m, expanded into q-left differential powers.
                factor = (coefficient * comb(m, d)
                          * (-0.5j)**d * prod(range(j-d+1, j+1)))
                for exponent, value in powers[m-d].items():
                    laurent_add(result, exponent+j-d, factor*value)
    return result


def check_sample(physical_t, rows, omega):
    z = np.expm1(C*(physical_t-TC))/C
    roots, root_d, velocities = roots_and_slopes(z, rows, omega)
    lo, hi = roots
    lo_d, hi_d = root_d
    scale = np.sqrt((hi-lo)/2)
    center = (hi+lo)/2
    scale_d = (hi_d-lo_d)/(4*scale)
    center_d = (hi_d+lo_d)/2
    quartic, quadratic, _ = coefficients(z, rows, omega)
    transformed_q4 = np.zeros(5, complex)
    transformed_q2 = np.zeros(3, complex)
    for m, coefficient in enumerate(quartic):
        transformed_q4 += coefficient * padded(
            polypow([center/scale, scale], m), 5)/scale**(4-m)
    for m, coefficient in enumerate(quadratic):
        transformed_q2 += coefficient * padded(
            polypow([center/scale, scale], m), 3)/scale**(2-m)
    transformed_q2[0] += center_d/(2*scale**2)
    transformed_q2[1] += scale_d/scale

    for index, fixed in enumerate((-1, 1)):
        physical_root = roots[index]
        assert abs(polyval(fixed, transformed_q4)) < 1e-9 * np.linalg.norm(transformed_q4)
        p_y = velocities[index]
        expected_derivative = p_y/scale**2
        assert np.isclose(polyval(fixed, polyder(transformed_q4)), expected_derivative)
        expected_q2 = (polyval(physical_root, quadratic)+root_d[index]/2)/scale**2
        assert np.isclose(polyval(fixed, transformed_q2), expected_q2)
        mu_fixed = -polyval(fixed, transformed_q2)/expected_derivative
        mu_dynamic = -(polyval(physical_root, quadratic)+root_d[index]/2)/p_y
        assert np.isclose(mu_fixed, mu_dynamic)
        formal = action_symbol(transformed_q4, transformed_q2, fixed, mu_fixed)
        assert abs(formal[4]) < 1e-8 * np.linalg.norm(transformed_q4)
        assert abs(formal[2]) < 1e-7 * (
            np.linalg.norm(transformed_q2)+abs(mu_fixed)*np.linalg.norm(transformed_q4))
        print(f"t={physical_t:.5f}, fixed root {fixed:+d}: slope={physical_root:.7f}, "
              f"slope velocity={root_d[index]:.7g}, log exponent={mu_fixed.real:.7g}")

    outgoing_index = 0 if velocities[0] > 0 else 1
    real_out = roots[outgoing_index]
    real_out_d = root_d[outgoing_index]
    assert real_out_d < 0
    delta_base = min(1e-7, (z.real)/100)
    for delta in (delta_base, delta_base/10, delta_base/100):
        shifted_q4, shifted_q2, shifted_d = coefficients(z-1j*delta, rows, omega)
        shifted_out = min(polyroots(shifted_q4), key=lambda r: abs(r-real_out))
        shifted_out_d = derivative_of_root(shifted_out, shifted_q4, shifted_d)
        shifted_mu = -(polyval(shifted_out, shifted_q2)+shifted_out_d/2)/polyval(
            shifted_out, polyder(shifted_q4))
        damping = shifted_out.imag/delta
        assert damping > 0
        assert np.isclose(damping, -real_out_d, rtol=2e-3)
        formal = action_symbol(shifted_q4, shifted_q2, shifted_out, shifted_mu)
        # The extra q^2 factor is -i partial_t of the quadratic phase.
        formal[2] += shifted_out_d/2
        assert abs(formal[4]) < 1e-8 * np.linalg.norm(shifted_q4) * (1+abs(shifted_out))**4
        assert abs(formal[2]) < 1e-7 * max(
            1, abs(shifted_out_d), np.linalg.norm(shifted_q2)*(1+abs(shifted_out))**2)
        # Omitting the time connection leaves a nonzero q^2 residual.
        frozen_mu = -polyval(shifted_out, shifted_q2)/polyval(
            shifted_out, polyder(shifted_q4))
        wrong = action_symbol(shifted_q4, shifted_q2, shifted_out, frozen_mu)
        assert np.isclose(wrong[2]+shifted_out_d/2, shifted_out_d/2)
        print(f"  lower shift {delta:.2g}: Im(y)/delta={damping:.7g}, "
              f"quartic residual={abs(formal[4]):.3g}, quadratic residual={abs(formal[2]):.3g}")


def main():
    parser = ArgumentParser(description=__doc__)
    default = (Path(__file__).resolve().parent.parent /
               "radiation-frozen-resolvent-average/ch39-radiation-frozen-resolvent-average.py")
    parser.add_argument("--frozen", type=Path, default=default)
    args = parser.parse_args()
    assert sha256(args.frozen.read_bytes()).hexdigest() == FROZEN_SHA
    source = run_path(str(args.frozen))
    rows, omega = source["ROWS"], source["OMEGA"]
    for physical_t in (0.3317, 0.3320):
        check_sample(physical_t, rows, omega)
    print("actual affine chart, Weyl cancellation, and outgoing analytic damping checks passed")


if __name__ == "__main__":
    main()
