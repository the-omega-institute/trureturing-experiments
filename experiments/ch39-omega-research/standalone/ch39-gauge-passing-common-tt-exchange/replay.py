"""Certify the true-height gauge gate and the uniform Newton exchange bound."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct
from urllib.request import urlopen

from flint import acb, arb, ctx

BASE = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
RESEARCH = "experiments/ch39-omega-research"
PINS = {
    "joint": ("8a755b4f6286576ebefb19c9dafa68983c4b4001",
              "standalone/ch39-cubic-joint-gauge-root/replay.py",
              "b88aa3ef7e3655cf38c30b57a9a93a7a9a3456886eb7ac6d32bdf320b7a71cac"),
    "heights": ("9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb",
                "standalone/ch39-grounded-return-smooth-hypercharge/heights.u64be",
                "0fd7547e4476c8091581f315f4b3b96a5a68fc2b92048ffeea060e8ecab243b0"),
    "regge": ("4c266e926d0d54246296dd8eaa7aae0e52ff6aff",
              "standalone/ch39-regge-all-actual-zeros/replay.py",
              "7a22fcadc55283652aba8c761efd4dc18d53a8ad26e7287a3818eeba1ffdfabf"),
    "heat": ("8a5804de60e7dc26277c3913c9654073b1be9847",
             "standalone/ch39-locking-gravity-supertrace/replay.py",
             "524f415fde236f9973337ce1032ff84154dcc0fd79b9deb2489d1bce1dca26ff"),
}
CUTOFF = 8192
COUNT = 8049
HEIGHT_UNIT = 2**48
MP = arb(122089 * 10**14)


def require(check, message):
    if not check:
        raise ArithmeticError(message)


def read(pin, directory):
    commit, name, digest = pin
    if directory is None:
        with urlopen(f"{BASE}/{commit}/{RESEARCH}/{name}", timeout=25) as source:
            raw = source.read()
    else:
        raw = (directory / commit / name).read_bytes()
    require(sha256(raw).hexdigest() == digest, f"SHA-256 mismatch for {commit}/{name}")
    return raw


def load(pin, directory):
    namespace = {"__name__": "_pinned_source", "__file__": pin[1]}
    exec(compile(read(pin, directory), pin[1], "exec"), namespace)
    return namespace


def ticks(value, places):
    scaled = value * 10**places
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def height_boxes(data):
    rows = list(Struct(">QQ").iter_unpack(data))
    require(len(rows) == COUNT, "true-height archive length")
    zeros = acb.zeta_zeros(1, COUNT + 1)
    require(len(zeros) == COUNT + 1, "isolated zero count")
    require(all(z.real == arb(1)/2 and z.imag.is_finite() for z in zeros),
            "critical-line isolation")
    require(arb(CUTOFF).zeta_nzeros() == COUNT, "total strip count")
    require(zeros[-2].imag < CUTOFF < zeros[-1].imag, "cutoff bracket")
    ends = [(arb(k)/HEIGHT_UNIT, arb(k+1)/HEIGHT_UNIT) for k, _ in rows]
    require(14 < ends[0][0] and ends[-1][1] < CUTOFF, "archive height range")
    require(all(left[1] < right[0] for left, right in zip(ends, ends[1:])),
            "disjoint ordered true-height boxes")
    for n, ((lo, hi), zero) in enumerate(zip(ends, zeros[:-1], strict=True), 1):
        require(lo < zero.imag < hi, f"true-height archive row {n}")
    return [lo.union(hi) for lo, hi in ends]


def gauge_prefix(shell, heights):
    theta244, theta724, theta804 = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
    clock_a, clock_b = theta724-theta244, theta804-theta244
    ratios = []
    for n, height in enumerate(heights, 1):
        a, b = clock_a*height, clock_b*height
        products = [abs(shell.determinant(q, a, b)[0]) for q in (-4, 6, 1)]
        require(all(p > 0 for p in products), f"full-rank determinant at ordinal {n}")
        log_x, log_e, log_c = (p.log() for p in products)
        ratios.append((67*log_x + 23*log_e - 90*log_c)/201)
    n_max = max(range(COUNT), key=lambda n: ratios[n].lower())
    maximum = ratios[n_max]
    require(all(maximum > value for n, value in enumerate(ratios) if n != n_max),
            "strict maximizing ordinal")
    require(arb("8.16389") < maximum < arb("8.16391"), "maximum log R")
    return n_max+1, maximum


def epsilon_bounds(gauge, minimum_height):
    u_min = 1-Fraction(2, 4*minimum_height**2+1)
    return gauge.epsilon_at(u_min).union(gauge.epsilon[1])


def matching_bounds(gauge, joint):
    # Gauge certifies the response denominator and derivative on the full phase interval.
    prefix_eps = epsilon_bounds(gauge, 14)
    _, _, time = gauge.high_side(prefix_eps)
    displacement = gauge.light_displacement(time)
    target = -prefix_eps.log()-joint["dot"](joint["L"], displacement)/804
    require(target > arb("8.94731"), "uniform light-corrected prefix target")
    require(arb("8.94731")-arb("8.16391") > arb(".783"), "gauge gate margin")

    tail_eps = epsilon_bounds(gauge, CUTOFF)
    g_low, _, time = gauge.high_side(tail_eps)
    v = 1000*time.exp()
    require(0 < v < arb("7.63e14"), "locking scale upper bound")
    require(arb(".618") < g_low < arb(".621"), "low coupling bounds")
    # Replacing the height factor by its value at the cutoff gives a lower bound.
    clock_floor = arb(CUTOFF)**2 + arb(1823)/60
    bare_floor_expression = (2*arb.pi()/(3*arb(5).sqrt()/2))*(v/(MP*g_low))**2*clock_floor
    require(bare_floor_expression > arb("1.27"), "bare tail floor")
    return target, v, g_low, bare_floor_expression


def curvature_bound(regge, heat, scalar_source, v, g_low):
    scalar_rows = regge["scalar_masses"](scalar_source["spectrum"]()[0])
    dirac_mass_over_v_cap = (4*arb.pi()).sqrt()
    # The two unsplit arguments of heat_rows are used as upper bounds for
    # every split Dirac component. Three copies of (X,E,C) carry (3,1,6)
    # components per copy, hence 30 components use the same uniform cap.
    rows = heat["heat_rows"](v, 2*g_low, 2*g_low, dirac_mass_over_v_cap,
                             dirac_mass_over_v_cap, MP, scalar_rows, True)
    six_positive = sum(n*a for (_, a), n, _ in rows if a > 0)
    six_negative = -sum(n*a for (_, a), n, _ in rows if a < 0)
    require((six_positive, six_negative) == (404, 381), "curvature census")
    require(sum(n for kind, n, _ in rows if kind == heat["DIRAC"]) == 3*(3+1+6),
            "Dirac components after splitting")
    require(sum(n for kind, n, z in rows if kind == heat["SCALAR"] and z.is_zero()) == 5,
            "massless scalars")
    require(sum(n for kind, n, z in rows if kind == heat["WEYL"] and z.is_zero()) == 45,
            "massless Weyl components")
    require(all(z.is_finite() and (z.is_zero() or z > 0) for _, _, z in rows),
            "nonnegative spectrum")
    positive_mass_cap = arb("2e-7")
    require(all(z < positive_mass_cap for (_, a), _, z in rows if a > 0),
            "positive curvature mass cap")
    require(all(z < arb("2.5e-8") for (_, a), _, z in rows if a < 0),
            "vector mass cap")
    alpha_pos = arb(six_positive)/6
    alpha_net = arb(six_positive-six_negative)/6
    loss = alpha_pos**2*positive_mass_cap/(2*arb.pi()*alpha_net)
    require(loss < arb("0.0001"), "maximum induced stiffness loss")
    require(1/arb("1.2699") < arb(".7875"), "exchange bound")
    return loss


def certify(directory):
    require(__debug__, "run Python with assertions enabled for the pinned checks")
    ctx.prec = 256
    ctx.threads = 1
    joint = load(PINS["joint"], directory)
    sources = {key: load(pin, directory) for key, pin in joint["PINS"].items()}
    gauge = joint["Gauge"](sources)
    target, v, g_low, bare_floor = matching_bounds(gauge, joint)
    regge = load(PINS["regge"], directory)
    heat = load(PINS["heat"], directory)
    loss = curvature_bound(regge, heat, sources["scalars"], v, g_low)
    heights = height_boxes(read(PINS["heights"], directory))
    ordinal, maximum = gauge_prefix(joint["Cubic"](sources).shell, heights)
    return {
        "true_ordinate_cutoff": CUTOFF,
        "positive_zero_count_with_multiplicity": COUNT,
        "maximizing_ordinal": ordinal,
        "maximum_log_R_ticks_1e-10": ticks(maximum, 10),
        "uniform_prefix_target_log_R_ticks_1e-10": ticks(target, 10),
        "tail_locking_scale_GeV_ticks_1e-2": ticks(v, 2),
        "tail_g_low_ticks_1e-12": ticks(g_low, 12),
        "tail_b_at_cutoff_clock_factor_ticks_1e-10": ticks(bare_floor, 10),
        "positive_mass_squared_over_M_P_squared_cap": "0.0000002",
        "induced_loss_at_mass_cap_ticks_1e-12": ticks(loss, 12),
        "strict_uniform_total_K_lower_bound": "1.2699",
        "strict_common_source_exchange_over_G_meas_upper_bound": "0.7875",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="offline immutable inputs by commit and path")
    args = parser.parse_args()
    print(json.dumps(certify(args.pins), indent=2))
