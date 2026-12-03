"""Directed separator for the shared-ordinate ensemble at central inputs."""
import argparse
from fractions import Fraction
from pathlib import Path
from replay import fetch, module
from struct import iter_unpack
import json

from flint import acb, acb_mat, arb, ctx

ABSOLUTE = ("dddd962e13793d2321c3d68979c9350863ba709d",
            "standalone/ch39-cubic-absolute-gauge-masses/replay.py",
            "034428295026b7db4238e39c7e45c41502af930bc3b766c1bc2e0478b3ff4579")
REGGE = ("4c266e926d0d54246296dd8eaa7aae0e52ff6aff",
         "standalone/ch39-regge-all-actual-zeros/replay.py",
         "7a22fcadc55283652aba8c761efd4dc18d53a8ad26e7287a3818eeba1ffdfabf")
HEIGHTS = ("9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb",
           "standalone/ch39-grounded-return-smooth-hypercharge/heights.u64be",
           "0fd7547e4476c8091581f315f4b3b96a5a68fc2b92048ffeea060e8ecab243b0")
CUTOFF = 19_000
MP = 12_208_900_000_000_000_000


def physical_matrices(shell, q):
    basis = shell.basis
    adjoint = basis.conjugate().transpose()
    size = basis.nrows()
    coeffs = {}
    static = acb_mat(size, size)
    for row, degree in shell.degrees.items():
        static[row, row] = degree
    for i, j, u, v, berry in shell.edges:
        if (u, v) == (0, 0):
            static[j, i] = -berry**q
        else:
            if (u, v) not in coeffs:
                coeffs[u, v] = acb_mat(size, size)
            coeffs[u, v][j, i] = -berry**q
    return adjoint * static * basis, [(u, v, adjoint * mat * basis)
                                      for (u, v), mat in coeffs.items()]


def log_products(shell, kernels, a, b):
    result = []
    for q, (static, coeffs) in kernels.items():
        shifted = static - 15*shell.identity
        d = acb_mat(6, 1)
        for u, v, coeff in coeffs:
            phase = acb(0, q*(u*a+v*b)).exp()
            shifted += coeff * phase
            d += (coeff * shell.e) * acb(0, 2*phase.imag)
        ae, ad = shifted*shell.e, shifted*d
        cols = [d, ae, ad, shifted*ae, shifted*ad]
        reduced = acb_mat([[column[i, 0] for column in cols] for i in (0, 1, 3, 4, 5)])
        value = (reduced.det() * shell.phase)
        assert value.imag.contains(0) and not value.real.contains(0)
        result.append(abs(value.real).log()/3)
    return result


def ordinate_boxes(last, repo):
    data = fetch(HEIGHTS, repo)
    raw = [a for a, _ in iter_unpack(">QQ", data)]
    assert len(raw) == 8049
    assert all(a+1 < b for a, b in zip(raw, raw[1:]))
    heights = [(arb(a)/2**48).union(arb(a+1)/2**48) for a in raw]
    if last == 8049:
        return heights
    rest = acb.zeta_zeros(8050, last-8049+1)
    assert len(rest) == last-8049+1
    assert all(z.real == arb(1)/2 and z.imag.is_finite() for z in rest)
    assert heights[-1] < rest[0].imag
    assert all(a.imag < b.imag for a, b in zip(rest, rest[1:]))
    assert rest[-2].imag < CUTOFF < rest[-1].imag
    return heights + [z.imag for z in rest[:-1]]


def verify(repo):
    absolute = module(ABSOLUTE, repo)
    regge = module(REGGE, repo)
    joint = module(absolute["JOINT"], repo)
    sources = {name: module(pin, repo) for name, pin in joint["PINS"].items()}
    gauge = joint["Gauge"](sources)
    cubic = joint["Cubic"](sources)
    epsilon, _ = regge["verify_response"](sources["chords"])
    clocks = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
    omega_a, omega_b = clocks[1]-clocks[0], clocks[2]-clocks[0]
    # Use an enclosable endpoint at gamma=14 and the limit, with the pinned monotonicity.
    eps_range = gauge.epsilon_at(1-Fraction(2,4*14**2+1)).union(gauge.epsilon[1])
    max_v, low_gauge, _, _, _, r, w = absolute["matching_inputs"](
        gauge, eps_range, joint["L"], joint["W"])
    target = r+3*w/4
    assert arb("7.238") < target < arb("7.25")
    mass_log_ratio = ((4*arb.pi()).sqrt()*max_v/1000).log()
    assert mass_log_ratio < 29
    assert max_v < arb("7.63e14") and low_gauge < arb(".621")

    def bare(gamma):
        eps = epsilon(1-2/(4*gamma**2+1))
        g, _, time = gauge.high_side(eps)
        v = 1000*time.exp()
        return 2*arb.pi()/(3*arb(5).sqrt()/2)*(v/(MP*g))**2*(gamma**2+arb(1823)/60)

    low, high = regge["adjacent_ordinates"]()
    assert arb("0.99993773764") < bare(low) < arb("0.99993773765")
    assert arb("1.00016577718") < bare(high) < arb("1.00016577720")
    tail_bare = bare(arb(CUTOFF))
    assert tail_bare > arb("6.8")
    # Monotonicity here uses the same source identity v/g_low ∝ epsilon^(260/7).
    assert 29 - 4*(tail_bare-1) < arb("5.8")

    kernels = {q: physical_matrices(cubic.shell, q) for q in absolute["CHARGES"]}
    last = int(arb(CUTOFF).zeta_nzeros().unique_fmpz())
    assert last == 21_211
    maxima = {}
    for n, gamma in enumerate(ordinate_boxes(last, repo), 1):
        angles = (omega_a*gamma, omega_b*gamma)
        x, e, c = log_products(cubic.shell, kernels, *angles)
        if n in (1, 4847, 7003, 7004, last):
            assert all(u.overlaps(abs(v).log()/3)
                       for u, v in zip((x, e, c), cubic.values(*angles), strict=True))
        f = x-(109*e+159*c)/268
        b = bare(gamma)
        margin = f-4*(b-1)
        log_r = x+(23*e-90*c)/67
        for key, value in (("separator", margin), ("gauge_pair", f),
                           ("pre_7004_log_R" if n <= 7003 else "high_log_R", log_r)):
            if key not in maxima or value.upper() > maxima[key][1].upper():
                maxima[key] = (n, value)
    assert maxima["separator"][1] < arb("6.25")
    assert maxima["pre_7004_log_R"][0] == 4847
    assert maxima["gauge_pair"][1] < arb("4.143")
    # The pinned heat census fixes 656 positive and 210 negative volume weights.
    # The positive-mass boson trace gives the uniform first-moment deficit.
    trace_cap = (1506 + 3*(72+99)*arb("1.242")**2) * (arb("7.63e14")/MP)**2
    a_plus = arb(404)/6
    alpha = arb(23)/6
    k_ind_cap = a_plus*trace_cap/(223*2*arb.pi())
    assert trace_cap < arb("8.973e-6") and k_ind_cap < arb("4.4e-7")
    assert arb("6.25")+4*k_ind_cap < arb("7.238")

    # The pinned massless light Weyl census and physical Dirac window give a
    # uniform mass cap for all positive Einstein weights. This yields a
    # lower bound even for a cutoff with positive B.
    mass_squared_cap = 48*(arb("7.63e14")/MP)**2
    assert mass_squared_cap < arb("2e-7") and 4*arb.pi() < 48
    k_ind_drop_cap = a_plus**2*arb("2e-7")/(alpha*2*arb.pi())
    assert k_ind_drop_cap < arb("3.77e-5")
    # Exact ensemble gauge matching could only have E b > 1+(7.238-6.25)/4.
    assert 1+(arb("7.238")-arb("6.25"))/4 > arb("1.23")
    tick = 10**12
    enc = lambda val: sources["shell"]["describe"](val, tick)
    return {
        "precision_bits": ctx.prec,
        "cutoff_height": CUTOFF,
        "checked_ordinals": last,
        "interval_units": "1e-12",
        "target_pair": enc(target),
        "mass_log_ceiling": enc(mass_log_ratio),
        "bare_at_tail_boundary": enc(tail_bare),
        "prefix_maxima": {key: {"ordinal": n, "interval": enc(value)}
                          for key, (n,value) in maxima.items()},
        "affine_multiplier_on_b_minus_one": 4,
        "uniform_affine_upper_bound": "6.25",
        "uniform_target_lower_bound": "7.238",
        "necessary_bare_mean_lower_bound": "1.247",
        "positive_volume_mass_trace_upper_bound": "8.973e-6",
        "maximum_absolute_cutoff_correction_for_nonnegative_vacuum": "4.4e-7",
        "maximum_downward_cutoff_correction_for_pinned_light_census": "3.77e-5",
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Pinned verifiers require assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, help="Git repository containing the pinned commits")
    args = parser.parse_args()
    ctx.prec = 192
    ctx.threads = 1
    print(json.dumps(verify(args.repo), indent=2))
