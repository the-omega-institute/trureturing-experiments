"""Certify a pointwise lower bound for the positive gauge residual on actual zeta heights."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from struct import iter_unpack
import subprocess
from urllib.request import urlopen

from flint import acb, acb_mat, arb, ctx
from sympy import Rational

ROOT = "experiments/ch39-omega-research"
GAUGE = ("dddd962e13793d2321c3d68979c9350863ba709d",
         "standalone/ch39-cubic-absolute-gauge-masses/replay.py",
         "034428295026b7db4238e39c7e45c41502af930bc3b766c1bc2e0478b3ff4579")
HEIGHTS = ("9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb",
           "standalone/ch39-grounded-return-smooth-hypercharge/heights.u64be",
           "0fd7547e4476c8091581f315f4b3b96a5a68fc2b92048ffeea060e8ecab243b0")
CHARGES = (-4, 6, 1)
BOUNDARY = Fraction("1.27")
SLOPE = Fraction("1.06")
INDUCED_CAP = Fraction("0.00000044")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rational(value):
    return arb(value.numerator) / value.denominator


def fetch(pin, repo):
    revision, path, digest = pin
    if repo is None:
        url = f"https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/{revision}/{ROOT}/{path}"
        with urlopen(url, timeout=40) as source:
            raw = source.read()
    else:
        raw = subprocess.check_output(["git", "-C", str(repo), "show", f"{revision}:{ROOT}/{path}"])
    require(sha256(raw).hexdigest() == digest, f"digest of {revision}:{path}")
    return raw


def module(pin, repo):
    namespace = {"__name__": "_verified_input", "__file__": pin[1]}
    exec(compile(fetch(pin, repo), pin[1], "exec"), namespace)
    return namespace


def signed_product_log(terms, q, a, b, matrices, shift, e):
    forward, reverse = matrices(terms, acb(0, q*a).exp(), acb(0, q*b).exp())
    centered = forward - shift
    columns = [e, (forward-reverse)*e]
    for j in range(4):
        columns.append(centered*columns[j])
    krylov = acb_mat([[column[i, 0] for column in columns] for i in range(6)])
    magnitude = abs(krylov.det())
    require(magnitude > 0, "nonzero charged Krylov determinant")
    return magnitude.log()


def certify(repo):
    anchor = module(GAUGE, repo)
    joint = module(anchor["JOINT"], repo)
    selector = module(anchor["SELECTOR"], repo)
    inputs = {name: module(pin, repo) for name, pin in joint["PINS"].items()}
    gauge = joint["Gauge"](inputs)
    # The first ordinate exceeds 14. The pinned response has positive derivative.
    eps_lo = gauge.epsilon_at(1 - Rational(2, 4*14**2+1))
    eps_hi = gauge.epsilon[1]
    eps = eps_lo.union(eps_hi)
    g_interval, _, t_interval = gauge.high_side(eps)
    # The scale time is affine in log(epsilon). Use endpoints for a tighter tube.
    time = gauge.high_side(eps_lo)[2].union(gauge.high_side(eps_hi)[2])
    delta = gauge.light_displacement(time)
    target = -eps.log() - joint["dot"](joint["L"], delta)/804
    require(target > arb("8.94731"), "uniform light-flow projection")
    planck = arb(122089) * 10**14
    bare_factor = (1000*t_interval.exp()/(g_interval*planck))**2 * 4*arb.pi()/(3*arb(5).sqrt())
    offset = arb(1823)/60
    boundary, slope = rational(BOUNDARY), rational(SLOPE)
    require(bare_factor*(8192**2+offset) > boundary, "entire high-ordinate tail")

    raw = fetch(HEIGHTS, repo)
    ticks = [actual for actual, smooth in iter_unpack(">QQ", raw)]
    require(len(ticks) == 8049 and arb(8192).zeta_nzeros() == 8049, "full-strip zero count")
    require(ticks[0] > 14*2**48 and ticks[-1]+1 < 8192*2**48
            and all(a+1 < b for a, b in zip(ticks, ticks[1:])), "ordered dyadic catalog")

    geometry = selector["shell"]()
    operators = [selector["orbit_terms"](geometry, q) for q in CHARGES]
    theta = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
    shift = acb_mat(6, 6)
    for i in range(6):
        shift[i, i] = 15
    e = acb_mat(6, 1)
    e[2, 0] = 1

    ratios = []
    slacks = []
    for tick in ticks:
        gamma = arb(tick).union(arb(tick+1)) / 2**48
        a, b = [(angle-theta[0])*gamma for angle in theta[1:]]
        x, lepton, color = [signed_product_log(terms, q, a, b, selector["matrices"], shift, e)
                            for q, terms in zip(CHARGES, operators, strict=True)]
        log_ratio = (x+(23*lepton-90*color)/67)/3
        bare = bare_factor*(gamma**2+offset)
        gap = target-log_ratio
        slack = gap - slope*(boundary-bare)
        require(gap > arb("0.7834") and slack > 0, "finite gauge bound and supporting line")
        ratios.append(log_ratio)
        slacks.append(slack)

    i = max(range(len(ratios)), key=lambda j: float(ratios[j].mid()))
    require(all(y < ratios[i] for j, y in enumerate(ratios) if j != i), "unique maximizer")
    require(i+1 == 4847 and arb("8.16389") < ratios[i] < arb("8.16391"), "maximum enclosure")
    require(min(x.lower() for x in slacks) > arb("0.002"), "uniform supporting-line margin")
    gauge_floor = SLOPE*(BOUNDARY - 1 - INDUCED_CAP)
    prefix_mass = 1 - (1 + INDUCED_CAP)/BOUNDARY
    return {
        "catalog_sha256": HEIGHTS[2], "count_through_height_8192": len(ratios),
        "max_log_ratio_ordinal": i+1, "max_log_ratio_interval": ["8.16389", "8.16391"],
        "uniform_target_strict_lower": "8.94731", "prefix_gap_strict_lower": "0.7834",
        "bare_above_height_8192_strict_lower": str(BOUNDARY),
        "supporting_line_slope": str(SLOPE), "min_prefix_line_slack_strict_lower": "0.002",
        "absolute_induced_correction_strict_upper_if_mean_volume_nonpositive": str(INDUCED_CAP),
        "mean_positive_normalized_gauge_residual_strict_lower": str(gauge_floor),
        "mean_max_abs_component_in_2pi_inverse_alpha_strict_lower": str(Fraction(804, 666)*gauge_floor),
        "probability_of_height_at_most_8192_strict_lower": str(prefix_mass),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, help="Git repository containing the pinned experiment commits")
    parser.add_argument("--bits", type=int, choices=(192, 256), default=192)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Pinned verifiers use assertions; run without -O")
    ctx.prec = args.bits
    print(json.dumps(certify(args.repo), indent=2))
