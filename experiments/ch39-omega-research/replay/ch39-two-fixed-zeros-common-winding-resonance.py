#!/usr/bin/env python3
"""Replay the rank-five common-winding witness with directed Arb bounds."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq_mat, fmpz_mat

HERE = Path(__file__).resolve().parent
INPUTS = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-two-actual-native-dirac-determinant-thresholds.py":
        "a7dae40fa10537d3638f2ea82fa7b7f32dfb435d61d4c00eddf78fe7c239abb2",
    "ch39-two-actual-native-dirac-determinant-thresholds.md":
        "31279a47ac2eb0bc22839e2074cd83d1394f6094bd82f2909450080e7dc40a2c",
    "ch39-global-finite-energy-dirac-threshold-window.py":
        "23bbb9bdc22623f13fa1294c5fbbb7e5c264b9588818d83220ee864b13443ff5",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md":
        "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    "ch39-native-plaquette-finite-wilson-flavor-kinetic.md":
        "4b36faf1819f3062e8b7aeafd340b926ab29ef10ebe75c08a9661181cc36de03",
}
REFINED_TICKS = {
    99596: 141622255599193152318460231068998758426491780564879611286734830667898016088498877420915,
    4194321: 4243248933995899976867008232551024897089991855466818755764306355039356597108433789055563,
}
WINDING = (1751397839138741116886544, -9905628774344808562037071)
COMMON_KK = "25405019168588749.2776621404372884177"
FIELDS = (("Q", 1, 1), ("U", -4, -1), ("D", 2, -1),
          ("L", -3, 1), ("E", 6, -1), ("N", 0, -1))
MU0 = 1000


def between(value, lower, upper):
    assert arb(lower) < value < arb(upper), (str(value), lower, upper)


def nearest(value):
    word = (value + arb(1)/2).floor().unique_fmpz()
    assert word is not None, value
    return int(word)


def clock_certificates(source, pi):
    clocks = {}
    for index, tick in REFINED_TICKS.items():
        bits, ticks, signs = source["CUTS"][index]
        lo, hi = (arb(k) / 2**bits for k in ticks)
        assert tuple(int(t.zeta_nzeros().unique_fmpz()) for t in (lo, hi)) == (index-1, index)
        left, right = (arb(k) / 2**270 for k in (tick, tick+1))
        assert lo < left < right < hi
        hardy_sign = source["hardy_sign"]
        assert tuple(hardy_sign(t, pi) for t in (lo, hi)) == signs
        assert tuple(hardy_sign(t, pi) for t in (left, right)) == signs
        clocks[index] = source["raw_clocks"](left.union(right), pi)
        print(index, "fixed counts, Hardy signs, 270-bit left tick:", (index-1, index), signs, tick)
        print(index, "clock:", *clocks[index])
    return clocks


def phase_lift(clock, winding):
    lifted = sum(a*z for a, z in zip(winding, clock))
    word = nearest(lifted)
    return lifted-word, word


def search_winding(clocks):
    # Last coordinates approximate P*eta_1 and Q*(eta_2-eta_1).
    (x1, y1), (x2, y2) = clocks.values()
    p, q = 10**38, 10**61
    basis = fmpz_mat([[1, 0, nearest(p*x1), nearest(q*(x2-x1))],
                     [0, 1, nearest(p*y1), nearest(q*(y2-y1))],
                     [0, 0, p, -q], [0, 0, 0, q]])
    reduced, transform = basis.lll(gram="exact", transform=True)
    assert transform * basis == reduced and abs(transform.det()) == 1
    rows = [tuple(map(int, row)) for row in reduced.tolist()]

    def dot(left, right):
        return sum(a*b for a, b in zip(left, right))

    orthogonal = []
    for row in rows:
        orthogonal.append(tuple(
            v-sum(dot(row, prior)*prior[j]/dot(prior, prior) for prior in orthogonal)
            for j, v in enumerate(map(Fraction, row))
        ))

    target = (0, 0, 315*p//10**15, 0)
    remainder = target
    for row, orth in reversed(list(zip(rows, orthogonal))):
        multiple = round(dot(remainder, orth)/dot(orth, orth))
        remainder = tuple(a-multiple*b for a, b in zip(remainder, row))
    center = tuple(a-b for a, b in zip(target, remainder))

    best = None
    for coefficients in product(range(-3, 4), repeat=4):
        winding = tuple(center[j]+sum(k*row[j] for k, row in zip(coefficients, rows))
                        for j in (0, 1))
        if sum(map(abs, winding)) >= 10**26:
            continue
        eta1, eta2 = (phase_lift(clock, winding)[0] for clock in clocks.values())
        if not all(arb("2.6e-13") < eta < arb("3.35e-13") for eta in (eta1, eta2)):
            continue
        difference = abs(eta2-eta1)
        if best is None or difference < best[0]:
            best = (difference, winding, coefficients)
    assert best is not None and best[1] == WINDING, best
    print("LLL/Babai search winding and coefficients:", best[1:])


def check_winding_and_flux():
    a, b = WINDING
    assert a+b != 0
    length = abs(a)+abs(b)
    assert length == 11657026613483549678923615
    columns = ((a+3, b-3), (a-3, b+3))
    assert all(sum(map(abs, col)) <= length+6 for col in columns)
    assert 2*(length+6) < 3*10**25
    assert tuple(q+3*eps for _, q, eps in FIELDS) == (4, -7, -1, 0, 3, -3)

    u, v = (1, 0, 0, 0, 0, 0), (0, 1, -1, 1, -1, 3)
    w = tuple(-a-b for a, b in zip(u, v))
    fluxes = (u, v, w, u, tuple(-a for a in u))
    assert tuple(map(sum, zip(*fluxes))) == (0,)*6
    gram = fmpq_mat([[int(i == j) for j in range(4)] for i in range(4)]) - fmpq_mat([[1]*4]*4)/5
    inverse = gram.inv()
    stresses, weights, indices = [], [], []
    for flux in fluxes:
        a, b, c, d, e, f = flux
        indices.append(a*f-b*e+c*d)
        curvature = fmpq_mat([[0, a, b, c], [-a, 0, d, e], [-b, -d, 0, f], [-c, -e, -f, 0]])
        product_matrix = curvature * inverse * curvature.transpose()
        contraction = product_matrix * inverse
        stresses.append(product_matrix - gram * sum(contraction[i, i] for i in range(4))/4)
        faces = (*flux, -a-b-c, a-d-e, b+d-f, c+e+f)
        assert all(abs(face) < 169 for face in faces)
        weights.append(17+faces.count(0)**2)
    assert indices == [0, 0, 3, 0, 0]
    assert stresses[0] != fmpq_mat(4, 4)
    assert stresses[1:] == [-5*stresses[0], -4*stresses[0], stresses[0], stresses[0]]
    assert weights == [66, 26, 17, 66, 66]
    assert sum((weight*stress for weight, stress in zip(weights, stresses)), fmpq_mat(4, 4)) == fmpq_mat(4, 4)


def phase_norm_bound(phases, spin):
    centered = tuple(phase+shift-nearest(phase+shift) for phase, shift in zip(phases, spin))
    return sum(phase**2 for phase in centered)


def check_spectral_gaps(clocks, etas):
    for index, (x, y) in clocks.items():
        eta, delta = etas[index], x-y
        for spin in product((arb(0), arb(1)/2), repeat=2):
            periodic = spin == (0, 0)
            short_gap = arb(1)/1000 if periodic else arb(1)/40000
            for field, q, sign in FIELDS:
                native = (sign*x+q*delta, sign*y-q*delta)
                slope = q+3*sign
                added = (slope*delta+sign*eta, -slope*delta+sign*eta)
                assert phase_norm_bound(native, spin) > short_gap, (index, spin, field)
                if not (periodic and field == "L"):
                    assert phase_norm_bound(added, spin) > short_gap, (index, spin, field)
                else:
                    assert 0 < eta < arb("1e-12")
                    assert (1-eta)**2 > short_gap  # all nonzero L KK momenta
                # Full rank is independent of spin, and v's inverse period Gram is >= I/8.
                long = (sign*x, sign*(arb(1)/2+y))
                assert phase_norm_bound(long, spin)/8 > short_gap, (index, spin, field)

        # q=0 yields our reference gaps. Its absolute traces are universal across the gauge groups.
        print(index, "certified unwanted squared-mass gap: periodic >1/1000, all spins >1/40000")


def exposure(mass, scale):
    return (((mass/scale)**2).expint(1) - ((mass/MU0)**2).expint(1))/2


def equal_mass(required, scale):
    lower, upper = arb(13673), arb(13675)
    assert 2*exposure(lower, scale) > required > 2*exposure(upper, scale)
    for _ in range(285):
        mid = (lower+upper)/2
        if 2*exposure(mid, scale) > required:
            lower = mid
        else:
            assert 2*exposure(mid, scale) < required
            upper = mid
    return lower.union(upper)


def check_thresholds(pi, required_j, etas):
    couplings = tuple(4*pi/arb(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    b12, b23 = arb(109)/15, arb(23)/6
    j_per_exposure = 44/(15*pi)
    required_w = required_j/j_per_exposure
    t_star = (2*pi*(couplings[1]-couplings[2])-2*required_w/3)/b23
    energy = MU0*t_star.exp()
    mass = equal_mass(required_w, energy)
    between(mass, "13673.79466389", "13673.79466390")
    between(energy, "50017863218931.56", "50017863218931.57")
    assert exposure(arb(MU0), energy) < required_w < 2*exposure(arb(MU0), energy)
    print("W*, t*, energy, inverse coupling, equal light mass:",
          required_w, t_star, energy, couplings[2]+7*t_star/(2*pi), mass)

    # Positive heavy spectrum for actual and reference backgrounds on the full regular rectangle.
    assert (arb("2.2e16")/(energy*arb("0.01").exp()))**2 > 180000
    assert 1+(32*pi).sqrt() < 12
    assert arb(3).sqrt()/pi > arb("0.5")
    assert 1+2/(arb("0.5").exp()-1) < 5
    assert 12/(1-arb("-0.5").exp())**2 < 80
    assert 4*144*5+80 < 3000
    gap = arb(1)/1000
    heavy = 2*3000/(3*pi*180000*gap)*(-(180000-1)*gap).exp()
    assert heavy < arb("2.38e-78")
    j_error = 2*(b12+b23)*heavy
    f_error = 2*heavy + 5*j_error/44
    assert 2*pi*f_error/b23 < arb("1e-74")
    print("heavy bound per inverse coupling:", heavy)
    print("heavy bounds for J and F:", j_error, f_error)

    # Derivative bounds in the regular rectangle. 10--20 TeV contains both masses throughout.
    rho = {index: (arb(10)/3).sqrt()*eta for index, eta in etas.items()}
    assert all(10000 < arb("2.2e16")*r and arb("3e16")*r < 20000 for r in rho.values())
    assert (-(arb(20000)/(energy*arb("-0.01").exp()))**2).exp()-arb(-100).exp() > arb("0.99")
    dt, dlogm = arb("1e-65"), arb("1e-63")
    assert b23*dt/(2*pi) > f_error
    assert j_per_exposure*(arb("1.98")*dlogm-2*dt) > j_error
    assert (j_error/j_per_exposure+2*arb("1e-74"))/arb("1.98") < arb("1e-73")

    kk = {index: mass/r for index, r in rho.items()}
    for index, scale in kk.items():
        assert arb("2.2e16") < scale*(-dlogm).exp()
        assert scale*dlogm.exp() < arb("3e16")
        print(index, "light-only M_KK:", scale)
    # The exponent form above gives the full crossing within this absolute error.
    scale_error = 2*arb("3e16")*arb("1e-73")
    delta = kk[99596]-kk[4194321]+arb(0, 2*scale_error)
    between(delta, "6.27952976635e-11", "6.27952976637e-11")
    between(delta/(kk[4194321]+arb(0, scale_error)), "2.47176737977e-27", "2.47176737979e-27")
    print("full M_KK separation 99596 minus 4194321:", delta)

    fixed_kk = arb(COMMON_KK)
    assert arb("2.2e16") < fixed_kk < arb("3e16")
    fixed_mass_difference = fixed_kk*(rho[4194321]-rho[99596])
    between(fixed_mass_difference, "3.37984395e-23", "3.37984398e-23")
    print("common-scale light mass difference 4194321 minus 99596:", fixed_mass_difference)
    for index, r in rho.items():
        fixed_mass = fixed_kk*r
        delta_w = 2*exposure(fixed_mass, energy)-required_w
        j = j_per_exposure*delta_w+arb(0, j_error)
        d12 = 2*delta_w/(15*pi)+arb(0, 2*heavy)
        d23 = -delta_w/(3*pi)+arb(0, 2*heavy)
        d13 = -delta_w/(5*pi)+arb(0, 2*heavy)
        sign = 1 if index == 99596 else -1
        between(sign*j, "2.30e-27", "2.32e-27")
        between(sign*d12, "1.04e-28", "1.06e-28")
        between(-sign*d23, "2.62e-28", "2.63e-28")
        between(-sign*d13, "1.57e-28", "1.58e-28")
        print(index, "common-scale light mass, full J, D12, D23, D13:",
              fixed_mass, j, d12, d23, d13)


def main():
    if not __debug__:
        raise SystemExit("interval certificates require Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--search", action="store_true", help="also rerun the finite LLL/Babai search")
    args = parser.parse_args()
    for name, digest in INPUTS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(HERE/"ch39-two-actual-native-dirac-determinant-thresholds.py"))
    boundary = run_path(str(HERE/"ch39-global-finite-energy-dirac-threshold-window.py"))
    ctx.threads, ctx.prec = 1, 384
    pi = arb.pi()
    check_boundary = boundary["check_spectrum_and_boundary"]
    check_boundary.__globals__["PI"] = pi
    required_j, _, _ = check_boundary()
    check_winding_and_flux()
    clocks = clock_certificates(source, pi)
    if args.search:
        search_winding(clocks)
    etas = {}
    for index, clock in clocks.items():
        eta, word = phase_lift(clock, WINDING)
        between(eta, "2.94801815909e-13", "2.94801815910e-13")
        assert eta.rad() < arb("4e-58")
        etas[index] = eta
        print(index, "removed winding integer and centered eta:", word, eta)
    eta_difference = etas[4194321]-etas[99596]
    between(eta_difference, "7.28681512063e-40", "7.28681512065e-40")
    check_spectral_gaps(clocks, etas)
    check_thresholds(pi, required_j, etas)


if __name__ == "__main__":
    main()
