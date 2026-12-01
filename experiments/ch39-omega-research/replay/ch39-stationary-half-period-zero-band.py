#!/usr/bin/env python3
"""Exact strip geometry and Arb bounds for the half-period flavor branch."""

from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-global-finite-energy-dirac-threshold-window.py":
        "23bbb9bdc22623f13fa1294c5fbbb7e5c264b9588818d83220ee864b13443ff5",
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md":
        "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    "ch39-native-plaquette-finite-wilson-flavor-kinetic.md":
        "4b36faf1819f3062e8b7aeafd340b926ab29ef10ebe75c08a9661181cc36de03",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
}
HALF = F(1, 2)
D0 = F(1, 6)
DELTA = (F(199, 10**15), F(201, 10**15))
Y = (F(1, 12), F(1, 4))
HEAVY_SQ = F(1, 100)


def distance_to_integer(value):
    reduced = value % 1
    return min(reduced, 1-reduced)


def check_strip(fields, old_box_width):
    delta_lo, delta_hi = DELTA
    y_lo, y_hi = Y
    d_lo, d_hi = D0 + delta_lo, D0 + delta_hi
    assert 0 < delta_lo < delta_hi < F(1, 60)
    assert 0 < y_lo < y_hi < 1 and 0 < y_lo+d_lo < y_hi+d_hi < 1
    density = (d_hi-d_lo) * (y_hi-y_lo)
    improvement = density / old_box_width**2
    assert density == F(1, 3*10**15)
    assert improvement == F(250_000_000_000_000, 3)

    # Native short-line angle sums are ±(x+y), independently of charge.
    assert F(1, 3) <= 2*y_lo+d_lo <= 2*y_hi+d_hi <= F(3, 4)
    assert F(1, 8)**2 > HEAVY_SQ  # distance of one coordinate is at least 1/8

    # On the long kernel the hypercharge character vanishes.
    assert F(1, 4) <= y_lo+d_lo <= y_hi+d_hi <= F(3, 4)
    assert F(1, 4) <= HALF+y_lo <= HALF+y_hi <= F(3, 4)
    assert 2 * F(1, 4)**2 / (2+6) > HEAVY_SQ

    # ±h differ by an integral character, even after multiplying by eps.
    for name, charge, eps in fields:
        assert (2*eps*HALF).denominator == 1
        reduced = tuple(distance_to_integer(HALF+sign*charge*D0) for sign in (1, -1))
        if name == "L":
            assert charge == -3 and reduced == (0, 0)
        else:
            assert min(reduced) >= D0
            assert min(reduced) - abs(charge)*delta_hi > F(1, 10)
    assert (1-3*delta_hi)**2 > HEAVY_SQ  # other momenta in either light tower
    assert 18*delta_lo**2 > 0 and 18*delta_hi**2 < HEAVY_SQ
    # The normalized short inverse Gram fixes the antisymmetric direction.
    assert F(4, 3)-F(1, 3) == 1

    # Non-square radicands give distinct quadratic characters of the shell.
    numerators = (745, 505, 465)
    radicands = tuple(867**2-a**2 for a in numerators)
    assert radicands == (196664, 496664, 535464)
    assert all((2*a) % 867 for a in numerators)
    products = (radicands[0]*radicands[1], radicands[0]*radicands[2],
                radicands[1]*radicands[2])
    assert all(isqrt(n)**2 != n for n in (*radicands, *products))
    return density, improvement


def main():
    ctx.threads, ctx.prec = 1, 192
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name

    old = run_path(str(HERE / "ch39-three-chiral-vectorlike-resonance-extension.py"))
    source = run_path(str(HERE / "ch39-global-finite-energy-dirac-threshold-window.py"))
    required_j, _, _ = source["check_spectrum_and_boundary"]()
    old["check_flux_and_phases"]()  # Its flux and plaquette reads ignore any flat twist.
    rational = old["arb_fraction"]
    exposure = old["exposure"]
    between = old["between"]
    density, gain = check_strip(old["FIELDS"], old["DX_HIGH"]-old["DX_LOW"])
    print("strip density, gain over source box:", density, gain)

    pi = arb.pi()
    mu0 = old["MU0"]
    ai = tuple(4*pi/rational(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    b23 = rational(F(23, 6))
    j_per_exposure = 44/(15*pi)
    required_w = required_j/j_per_exposure
    t_star = (2*pi*(ai[1]-ai[2])-2*required_w/3)/b23
    mu_star = mu0*t_star.exp()
    a_star = ai[2]+7*t_star/(2*pi)
    between(required_w, "43.46311401", "43.46311402")
    between(t_star, "24.63564604", "24.63564605")
    between(a_star, "38.66617", "38.66619")

    # Bound each absolute inverse coupling, including universal heavy towers.
    t_lo, t_hi = t_star-rational("0.001"), t_star+rational("0.001")
    heavy_kk_floor = 10**16
    assert (arb(heavy_kk_floor)/(mu0*t_hi.exp()))**2 > 10**4
    assert arb(3).sqrt()/pi > rational("0.5")
    assert arb(15).sqrt()/pi > arb(3).sqrt()/pi
    assert 1+(32*pi).sqrt() < 12
    assert 1+2/(rational("0.5").exp()-1) < 5
    assert 12/(1-rational("-0.5").exp())**2 < 80
    assert 4*144*5+80 < 3000
    heavy = (20/pi)*rational("-99.99").exp()
    assert heavy < rational("2.40e-43")
    j_error = rational(F(111, 5))*heavy
    f_error = 2*heavy+rational(F(5, 44))*j_error
    t_error = 2*pi*f_error/b23
    assert t_error < rational("1e-40")
    assert f_error < b23*rational("0.001")/(2*pi)
    assert mu0*(t_star-t_error).exp() > rational("5.00178e13")
    assert mu0*(t_star+t_error).exp() < rational("5.00179e13")
    assert ai[2]+7*(t_star-t_error)/(2*pi)-heavy > rational("38.66617")
    assert ai[2]+7*(t_star+t_error)/(2*pi)+heavy < rational("38.66619")
    print("crossing energy, inverse coupling, heavy bound per coupling:",
          mu_star, a_star, heavy)

    sqrt18 = arb(18).sqrt()
    mass_lo, mass_hi = (sqrt18*rational(delta) for delta in DELTA)
    # Each row holds a uniform exact-crossing KK bracket, one fixed approximate
    # scale, a crossing mass bracket and the reported sign bounds.
    cases = (
        ("sharp", False, 213*10**14, 217*10**14, 21506*10**12, 18248, 18249, "0.0068", "-0.0055"),
        ("proper-time", True, 160*10**14, 163*10**14, 16115*10**12, 13673, 13675, "0.0021", "-0.0101"),
    )
    for name, proper, kk_lo, kk_hi, fixed, m_lo, m_hi, low_face, high_face in cases:
        assert heavy_kk_floor <= kk_lo < fixed < kk_hi <= 3*10**16
        assert mu0 < kk_lo*mass_lo < kk_hi*mass_hi < 20_000
        low_j = j_per_exposure*(2*exposure(kk_lo*mass_hi, t_lo, proper)-required_w)
        high_j = j_per_exposure*(2*exposure(kk_hi*mass_lo, t_hi, proper)-required_w)
        assert low_j-j_error > rational(low_face), (name, low_j-j_error)
        assert high_j+j_error < rational(high_face), (name, high_j+j_error)

        assert 2*exposure(arb(m_lo), t_star-t_error, proper) > required_w+j_error/j_per_exposure
        assert 2*exposure(arb(m_hi), t_star+t_error, proper) < required_w-j_error/j_per_exposure
        exposure_low = 2*exposure(fixed*mass_hi, t_star, proper)-required_w
        exposure_high = 2*exposure(fixed*mass_lo, t_star, proper)-required_w
        exposure_error = rational("0.011")
        assert -exposure_error < exposure_low <= exposure_high < exposure_error
        spread = exposure_error/(3*pi)+2*heavy
        assert spread < rational("0.0012")
        print(name, "KK bracket and fixed scale (GeV):", (kk_lo, kk_hi), fixed)
        print(name, "certified face bounds for J:", low_j-j_error, high_j+j_error)
        print(name, "crossing masses (GeV), fixed-scale spread bound:", (m_lo, m_hi), spread)


if __name__ == "__main__":
    main()
