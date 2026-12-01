#!/usr/bin/env python3
"""Replay the first-zero rank-five spectrum and one-loop crossing certificates."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpz_mat


HERE = Path(__file__).resolve().parent
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension"
BOUNDARY = "ch39-global-finite-energy-dirac-threshold-window.py"
HARDY = "ch39-four-high-magnetic-targets.py"
SOURCE_HASHES = {
    EXTENSION + ".md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    EXTENSION + ".py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    BOUNDARY: "23bbb9bdc22623f13fa1294c5fbbb7e5c264b9588818d83220ee864b13443ff5",
    HARDY: "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md":
        "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    "ch39-native-three-flavor-flux-orbits-kinetic-gap.md":
        "1d2b0f6714736cecfcf13d2033e0a7d112d16e0c95bdfe4b669190597c712302",
    "ch39-native-plaquette-finite-wilson-flavor-kinetic.md":
        "4b36faf1819f3062e8b7aeafd340b926ab29ef10ebe75c08a9661181cc36de03",
}
HEIGHT_TICK = 315214903837090054196991144341761833617343424
HEIGHT_DENOMINATOR = 2**144
WORD = (-905759, 726773)
WORD_TURNS = -801679
MU0 = 1000
GAP = Fraction(3, 100)


def nearest_integer(value):
    return int((value + arb(1)/2).floor().unique_fmpz())


def centered(value):
    return value - nearest_integer(value)


def strictly_between(value, lower, upper):
    assert arb(lower) < value < arb(upper), (value, lower, upper)


def first_zero_phases(hardy_z):
    left, right = (arb(k)/HEIGHT_DENOMINATOR for k in (HEIGHT_TICK, HEIGHT_TICK + 1))
    assert left.is_exact() and right.is_exact()
    counts = tuple(int(h.zeta_nzeros().unique_fmpz()) for h in (left, right))
    assert counts == (0, 1)
    hardy_left, hardy_right = hardy_z(left), hardy_z(right)
    strictly_between(hardy_left, "-3.397e-45", "-3.395e-45")
    strictly_between(hardy_right, "3.216e-44", "3.218e-44")
    zero = acb.zeta_zero(1)
    assert zero.real == arb(1)/2 and left < zero.imag < right

    theta_244 = (1 - arb(244)/1734).acos()
    height_box = left.union(right)
    lifted = tuple(height_box*((1 - arb(d)/1734).acos() - theta_244)/(2*arb.pi())
                   for d in (724, 804))
    turns = tuple(int(phase.floor().unique_fmpz()) for phase in lifted)
    assert turns == (0, 1)
    x, y = (phase - winding for phase, winding in zip(lifted, turns, strict=True))
    print("N(left), N(right), Hardy Z:", counts, hardy_left.str(15), hardy_right.str(15))
    print("x, y:", x.str(28), y.str(28))
    return x, y


def integer_word(x, y):
    # LLL gives a finite candidate list. Arb certifies the exact word separately.
    scale = 10**18
    rounded_x, rounded_y = (nearest_integer(scale*phase) for phase in (x, y))
    basis = fmpz_mat([[1, 0, rounded_x], [0, 1, rounded_y], [0, 0, scale]])
    reduced = basis.lll().tolist()
    candidates = {(sign*int(row[0]), sign*int(row[1]))
                  for row in reduced for sign in (-1, 1)}
    assert WORD in candidates and max(map(abs, WORD)) < 10**6
    a, b = WORD
    lift = a*x + b*y
    assert nearest_integer(lift) == WORD_TURNS
    eta = lift - WORD_TURNS
    strictly_between(eta, "5.16251166498e-13", "5.16251166500e-13")
    rho = (arb(10)/3).sqrt()*eta
    strictly_between(rho, "9.42541364098e-13", "9.42541364100e-13")
    print("integer word, removed winding, eta, m/M_KK:", WORD, WORD_TURNS,
          eta.str(25), rho.str(25))
    return eta, rho


def check_magnetic_lattice():
    e1, e2, e3, e4 = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
    u = (1, 0, 0, 0, 0, 0)
    v = (0, 1, -1, 1, -1, 3)
    minus_u = tuple(-x for x in u)
    long_periods = ((1, -1, 0, 0), (3, 0, 1, 1))
    pairs = tuple(combinations(range(4), 2))
    for flux, periods, complement, degree, magnetic_turns in (
        (u, (e3, e4), (e1, e2), 1, (0, 0)),
        (minus_u, (e3, e4), (e1, e2), -1, (0, 0)),
        (v, long_periods, (e1, e3), 1, (0, Fraction(3, 2))),
    ):
        assert abs(fmpz_mat([*periods, *complement]).det()) == 1
        for n in periods:
            assert all(sum(k*(n[i]*m[j] - n[j]*m[i]) for k, (i, j) in zip(flux, pairs)) == 0
                       for m in (e1, e2, e3, e4))
        p, q = complement
        assert sum(k*(p[i]*q[j] - p[j]*q[i]) for k, (i, j) in zip(flux, pairs)) == degree
        assert tuple(Fraction(sum(k*n[i]*n[j] for k, (i, j) in zip(flux, pairs)), 2)
                     for n in periods) == magnetic_turns

    # P(E3)=3(E3-E4)+aE3+bE4 and P(E4)=-3(E3-E4)+aE3+bE4.
    a, b = WORD
    pullback = fmpz_mat([[a+3, a-3], [b-3, b+3]])
    assert pullback.det() == 6*(a+b) != 0


def certified_ground(name, phase, long_line, excluded=()):
    # Both inverse Gram matrices dominate I/8, so the exterior costs > 81/32.
    left, right = map(centered, phase)
    for angle in (left, right):
        assert -arb(1)/2 < angle < arb(1)/2
    energies = []
    for i, j in product(range(-4, 5), repeat=2):
        if (i, j) in excluded:
            continue
        p, q = left+i, right+j
        # Ball multiplication also encloses the square when a difference contains zero.
        if long_line:
            difference = p-q/2
            energy = 2*difference*difference + q*q/6
        else:
            total, difference = p+q, p-q
            energy = 5*total*total/6 + difference*difference/2
        energies.append(energy)
    lowest = min(energy.lower() for energy in energies).union(
        min(energy.upper() for energy in energies))
    assert lowest < arb(81)/32, name
    return lowest


def spectrum(x, y, eta, rho, fields, rational):
    delta = x-y
    charge_gap = rational(GAP)
    records = []
    for name, charge, flavor_sign in fields:
        original = (flavor_sign*x + charge*delta, flavor_sign*y - charge*delta)
        long = (flavor_sign*x, flavor_sign*(y + arb(1)/2))
        mixed = (3*flavor_sign + charge)*delta
        added = (mixed + flavor_sign*eta, -mixed + flavor_sign*eta)

        # On both new lines the magnetic term on E3,E4 is zero. Their flavor
        # character has the same sign, regardless of the curvature sign.
        for pair in (original, long, added):
            # A character canceled by a spin shift would have both phases half-integral.
            assert any(not centered(2*phase).contains(0) for phase in pair), (name, pair)

        lower = rational(Fraction(8, 1000)) if name == "N" else charge_gap
        # All periodic-spin positive energies for charged fields, except the
        # two light modes, exceed the common lower bound.
        for label, pair, long_line in (("u", original, False), ("v", long, True),
                                       ("+u,-u", added, False)):
            light = label == "+u,-u" and name == "L"
            if light:
                assert 3*flavor_sign + charge == 0 and flavor_sign == 1
                assert 0 < rho**2 < charge_gap
            lowest = certified_ground((name, label), pair, long_line, ((0, 0),) if light else ())
            assert lowest > lower, (name, label, lowest)
            records.append((name, label, lowest.str(12)))
    assert arb(81)/32 > charge_gap and arb(3).sqrt()/arb.pi() > arb(1)/2
    print("periodic-spin Landau ground-branch minima, omitting the two light modes:")
    for record in records:
        print(*record)


def running(rho, exposure, required_j, rational):
    pi = arb.pi()
    ai = tuple(4*pi/rational(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    b1, b2, b3 = map(Fraction, ("41/10", "-19/6", "-7"))
    b12, b23 = b1-b2, b2-b3
    light_b12 = Fraction(-4, 15)
    light_b23 = Fraction(2, 3)
    assert -(b23*light_b12 - b12*light_b23)/2 == Fraction(44, 15)
    assert (Fraction(5, 44)*Fraction(44, 15) - light_b23/2) == 0

    j_per_exposure = 44/(15*pi)
    j0 = rational(b23)*(ai[0]-ai[1]) - rational(b12)*(ai[1]-ai[2])
    assert (j0 + required_j).contains(0)
    w_star = -j0/j_per_exposure
    t_star = (2*pi*(ai[1]-ai[2]) - 2*w_star/3)/rational(b23)
    mu_star = MU0*t_star.exp()
    a_star = ai[2] + 7*t_star/(2*pi)
    for d0, beta, light in ((ai[0]-ai[1], b12, light_b12), (ai[1]-ai[2], b23, light_b23)):
        assert (d0 - rational(beta)*t_star/(2*pi) - rational(light)*w_star/(2*pi)).contains(0)
    strictly_between(mu_star, "5.00178632e13", "5.00178633e13")
    strictly_between(a_star, "38.66617879", "38.66617880")

    t_radius = arb("1e-8")
    t_lo, t_hi = t_star-t_radius, t_star+t_radius
    a_min = arb(10**4)
    gap = rational(GAP)
    assert (arb(10**16)/(MU0*t_hi.exp()))**2 > a_min
    assert 1+(32*pi).sqrt() < 12
    assert 1+2/((arb(1)/2).exp()-1) < 5
    assert 12/(1-(-arb(1)/2).exp())**2 < 80
    assert 4*144*5 + 80 < 3000
    heavy = 2*3000/(3*pi*gap*a_min)*(-gap*(a_min-1)).exp()
    assert heavy < arb("1.13e-130")
    j_error = 2*rational(b12+b23)*heavy
    f_error = 2*heavy + 5*j_error/44
    assert f_error < rational(b23)*t_radius/(2*pi)
    assert 2*pi*f_error/rational(b23) < arb("1e-127")
    strictly_between(ai[2] + 7*t_lo/(2*pi) - heavy, "38.66617877", "38.66617881")
    strictly_between(ai[2] + 7*t_hi/(2*pi) + heavy, "38.66617877", "38.66617881")

    sharp_mass = mu_star*(-w_star/2).exp()
    strictly_between(sharp_mass, "18248.61", "18248.62")
    strictly_between(sharp_mass/rho, "1.936e16", "1.937e16")
    assert 2*exposure(arb(13673), t_lo, True) - w_star > j_error/j_per_exposure
    assert w_star - 2*exposure(arb(13675), t_hi, True) > j_error/j_per_exposure
    for label, proper_time, kk_lo, kk_hi, lo_margin, hi_margin in (
        ("sharp", False, "1.936e16", "1.937e16", "1e-4", "8e-4"),
        ("proper-time", True, "1.450e16", "1.451e16", "9e-4", "3e-4"),
    ):
        assert rho*arb(kk_lo) > MU0
        assert rho*arb(kk_hi) < MU0*t_lo.exp()
        assert gap.sqrt()*arb(kk_lo) > MU0*t_hi.exp()
        error = j_error if proper_time else arb(0)
        j_left = j0 + 2*j_per_exposure*exposure(rho*arb(kk_lo), t_lo, proper_time) - error
        j_right = j0 + 2*j_per_exposure*exposure(rho*arb(kk_hi), t_hi, proper_time) + error
        assert j_left > arb(lo_margin) and j_right < -arb(hi_margin)
        print(label, "M_KK faces (GeV)", (kk_lo, kk_hi), "J bounds:",
              j_left.str(16), j_right.str(16))
    print("t*, mu*, A*, W*:", *(v.str(23) for v in (t_star, mu_star, a_star, w_star)))
    print("heavy per-coupling bound:", heavy.str(9))
    print("each L mass (GeV): sharp (18248.61, 18248.62), proper-time (13673, 13675)")


def main():
    ctx.threads, ctx.prec = 1, 256
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    extension = run_path(str(HERE / (EXTENSION + ".py")))
    boundary = run_path(str(HERE / BOUNDARY))
    hardy_z = run_path(str(HERE / HARDY))["hardy_z"]
    ctx.prec = 256
    required_j, _, _ = boundary["check_spectrum_and_boundary"]()
    extension["check_flux_and_phases"]()
    check_magnetic_lattice()
    x, y = first_zero_phases(hardy_z)
    eta, rho = integer_word(x, y)
    spectrum(x, y, eta, rho, extension["FIELDS"], extension["arb_fraction"])
    running(rho, extension["exposure"], required_j, extension["arb_fraction"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    main()
