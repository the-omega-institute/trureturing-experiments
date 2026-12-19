#!/usr/bin/env python3
"""Smooth-radius checks for the affine null Einstein density counterterms."""

import argparse
import hashlib
from pathlib import Path

import mpmath as mp


def verify_sources(source_directory):
    pins = {
        "radiation-positive-area-null-extension/README.md":
            "a64e5efef961f80eac3d6a97e393045985652d279e78af84d15252c0e979ecdd",
        "radiation-null-horizon-scalar-matching/README.md":
            "5aa2bd82f0465a7849246d0ed75aa71d9dd71852e693172918c833188e5f5617",
    }
    for name, expected in pins.items():
        source = source_directory / name
        assert hashlib.sha256(source.read_bytes()).hexdigest() == expected, source


def check_smooth_component():
    from fractions import Fraction as Q
    for nu in (Q(1, 2), Q(1), Q(3, 2)):
        for a in (Q(1, 2), Q(2), Q(4)):
            for ap, app in ((Q(2), Q(-3)), (Q(-1, 2), Q(5, 2))):
                for Fp in (Q(0), Q(2)):
                    # Trace and squared trace of the sparse connection matrix.
                    Z = [[0]*4 for _ in range(4)]
                    Z[1][0] = -nu*Fp
                    Z[2][2] = Z[3][3] = ap/a
                    trace = sum(Z[i][i] for i in range(4))
                    square_trace = sum(Z[i][j]*Z[j][i]
                                       for i in range(4) for j in range(4))
                    assert trace == 2*ap/a
                    assert square_trace == 2*(ap/a)**2
                    ricci = -2*(app/a-(ap/a)**2)-square_trace
                    assert ricci == -2*app/a
                    density = a*a/(2*nu)*ricci
                    assert density == -(2*ap*ap+2*a*app)/(2*nu)+ap*ap/nu


def smooth_step(z):
    if z <= 0:
        return mp.mpf(0)
    if z >= 1:
        return mp.mpf(1)
    u = mp.exp(-1/z)
    v = mp.exp(-1/(1-z))
    return u/(u+v)


def profile(z):
    if z <= mp.mpf("0.25"):
        return mp.mpf(0)
    if z >= mp.mpf("0.75"):
        return z**(mp.mpf(1)/3)
    return z**(mp.mpf(1)/3)*smooth_step(2*z-mp.mpf("0.5"))


def bump(z):
    if z <= 1 or z >= 2:
        return mp.mpf(0)
    return mp.exp(-1/((z-1)*(2-z)))


def check_counterterms():
    mp.mp.dps = 35
    d, nu = mp.mpf("0.7"), mp.mpf("1.3")
    exponent = mp.mpf(1)/3
    hp = lambda z: mp.diff(profile, z)
    rp = lambda z: mp.diff(bump, z)
    core = mp.quad(lambda z: hp(z)**2, [0, .25, .5, .75, 1])
    M = core + mp.mpf(1)/3
    cross = mp.quad(lambda z: hp(z)*rp(z), [1, 1.5, 2])
    expected_cross = mp.mpf(2)/9 * mp.quad(
        lambda z: z**(-mp.mpf(5)/3)*bump(z), [1,1.5,2])
    assert abs(cross-expected_cross) < mp.mpf("1e-27")
    assert cross > 0
    rp_square = mp.quad(lambda z: rp(z)**2, [1,1.5,2])
    test = lambda x: mp.exp(-x)
    # Test is exponentially decaying on the positive support. On the negative
    # side the radius profile derivative is identically zero.
    fp = -3*mp.gamma(mp.mpf(2)/3) # integral x^-4/3 (exp(-x)-1) dx
    target = d*d/(9*nu)*fp
    prev_error = None
    for eps in (mp.mpf("0.01"), mp.mpf("0.0001"), mp.mpf("0.000001")):
        correction = d*d/nu*eps**(-exponent)*mp.quad(
            lambda z: hp(z)**2*mp.expm1(-eps*z), [0,.25,.5,.75,1])
        singular_tail = d*d/(9*nu)*(
            mp.gammainc(-exponent,eps,mp.inf)-3*eps**(-exponent))
        renormalized = correction + singular_tail
        raw = renormalized+d*d*M/(nu*eps**exponent)
        error = abs(renormalized-target)
        if prev_error is not None:
            assert error < prev_error/10
        prev_error = error
        print(f"epsilon={float(eps):.0e}, raw square density={float(raw):.8f}, "
              f"counterterm-subtracted={float(renormalized):.8f}, "
              f"finite-part error={float(error):.3e}")
        for lam in (-4, 1, 3):
            difference = (
                2*d*lam/nu*mp.quad(lambda z: hp(z)*rp(z)*test(eps*z), [1,1.5,2])
                +lam*lam/nu*eps**exponent*
                    mp.quad(lambda z: rp(z)**2*test(eps*z), [1,1.5,2])
            )
            limit = 2*d*lam/nu*cross
            # Uniform explicit error using 1-exp(-eps z)<=2eps on [1,2].
            bound = (
                4*d*abs(lam)/nu*eps*
                    mp.quad(lambda z: abs(hp(z)*rp(z)), [1,1.5,2])
                +lam*lam/nu*eps**exponent*rp_square
            )
            assert abs(difference-limit) <= bound+mp.mpf("1e-25")
            if eps == mp.mpf("0.000001"):
                print(f"  lambda={lam:+d}: delta shift={float(difference):+.8f}, "
                      f"limit={float(limit):+.8f}")
    assert prev_error < mp.mpf("1e-3")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent.parent)
    args = parser.parse_args()
    verify_sources(args.sources)
    check_smooth_component()
    print("Pinned geometry and matching sources, exact smooth Ricci rows passed.")
    check_counterterms()
    print("All finite-part and surface-counterterm diagnostics passed.")


if __name__ == "__main__":
    main()
