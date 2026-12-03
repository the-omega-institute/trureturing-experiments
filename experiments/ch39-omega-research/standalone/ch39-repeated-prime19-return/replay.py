"""Replay the finite cuts, full-law bounds, and an isolated high zeta zero."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from struct import iter_unpack, pack
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import acb, arb, ctx

REPO = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
PACKAGE = "experiments/ch39-omega-research"
REGGE_PIN = "4c266e926d0d54246296dd8eaa7aae0e52ff6aff"
HEIGHT_PIN = "9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb"
INPUTS = {
    "regge.py": (REGGE_PIN, "standalone/ch39-regge-all-actual-zeros/replay.py",
                 "7a22fcadc55283652aba8c761efd4dc18d53a8ad26e7287a3818eeba1ffdfabf"),
    "heights.u64be": (HEIGHT_PIN, "standalone/ch39-grounded-return-smooth-hypercharge/heights.u64be",
                      "0fd7547e4476c8091581f315f4b3b96a5a68fc2b92048ffeea060e8ecab243b0"),
}
SHELL_INPUTS = (
    "ch39-weighted-arc-zero-phase.py",
    "ch39-locking-coupling-match.py",
    "ch39-locking-scalar-spectrum.py",
    "ch39-shell-zero-mass-hierarchy.py",
)
CUTOFF = 8192
COUNT = 8049
P_STAR = 1 - Fraction(1, 2**33)
P_STARSTAR = 1 - Fraction(1, 2**34)
HIGH_ORDINAL = 41439
SUFFICIENT_N = 112_000_000_000


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def rational(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def source(directory, filename, pin, path, digest, offline):
    file = directory / filename
    if offline:
        data = file.read_bytes()
    else:
        with urlopen(f"{REPO}/{pin}/{PACKAGE}/{path}", timeout=20) as response:
            data = response.read()
    require(sha256(data).hexdigest() == digest, f"source digest: {filename}")
    if not offline:
        file.write_bytes(data)
    return file


def read_sources(directory, offline):
    files = {name: source(directory, name, *record, offline)
             for name, record in INPUTS.items()}
    regge = run_path(str(files["regge.py"]))
    for name in SHELL_INPUTS:
        source(directory, name, regge["PIN"], f"replay/{name}", regge["SOURCES"][name], offline)
    return regge, files["heights.u64be"].read_bytes()


def pinned_bare_coefficient(regge, directory):
    graph = run_path(str(directory / SHELL_INPUTS[0]))
    _, inputs, fit = run_path(str(directory / SHELL_INPUTS[-1]))["parameters"]()
    epsilon, _ = regge["verify_response"](graph)
    require(all((i - 4 * arb.pi() / arb(g)**2).contains(0)
                for i, g in zip(inputs, (".467453", ".63811", "1.0583"), strict=True)),
            "pinned central gauge inputs")
    require(regge["MP"] == "1.22089e19", "pinned Planck mass")
    planck = arb(regge["MP"])

    def coefficient(t):
        phase = 1 - 1 / (2 * (t**2 + rational("1/4")))
        return (regge["bare_scale"](fit, t, epsilon(phase), inputs) / planck)**2

    # The matching gives v/g_low proportional to epsilon^(260/7).
    # The pinned exact sign check proves that epsilon is increasing on [0, 1].
    limit_scale = (regge["bare_scale"](fit, arb(0), epsilon(arb(1)), inputs) / planck)**2
    constant = rational("30") + rational("1/4") + rational("2/15")
    growth_cap = rational("2e-8")
    require(limit_scale / constant * (1 + constant / CUTOFF**2) < growth_cap,
            "b(t) < 2e-8 t^2 on the tail")
    return coefficient, growth_cap


def window(t):
    left, right = (t - 1024) / 128, (t + 1024) / 128
    return (left.sin() / left)**4 + (right.sin() / right)**4


def likelihood(t, carrier):
    return (145 + 17 * (t * carrier).cos()) / 162


def enclosed(value, digits=18):
    """Return outward integer endpoints in units of 10^-digits."""
    scaled = value * 10**digits
    lower = int(scaled.lower().floor().unique_fmpz())
    upper = int(scaled.upper().ceil().unique_fmpz())
    return {"lower": lower, "upper": upper, "decimal_places": digits}


def finite_cuts(data, coefficient, carrier):
    require(len(data) == 16 * COUNT, "dyadic table size")
    rows = []
    for ordinal, (left, _) in enumerate(iter_unpack(">QQ", data), 1):
        lo, hi = arb(left) / 2**48, arb(left + 1) / 2**48
        require(0 < lo < hi < CUTOFF, f"height range: {ordinal}")
        t = lo.union(hi)
        w = window(t)
        b = coefficient(t)
        require(w > 0 and b > 0, f"positive weights and b: {ordinal}")
        rows.append((likelihood(t, carrier), ordinal, w, w * b))

    rows.sort(key=lambda row: row[0].mid(), reverse=True)
    for upper, lower in zip(rows, rows[1:]):
        require(upper[0] > lower[0], f"disjoint likelihoods: {upper[1]}, {lower[1]}")
    p_max = rows[0][0]
    require(p_max < rational(P_STAR), "finite likelihood ceiling")

    weight, moment = arb(0), arb(0)
    prefixes = []
    for rank, (_, ordinal, w, wb) in enumerate(rows, 1):
        weight += w
        moment += wb
        require(moment < rational("0.45") * weight, f"upper bound at prefix {rank}")
        prefixes.append((moment / weight, rank, ordinal))

    best = max(prefixes, key=lambda prefix: prefix[0].mid())
    require(all(best[0] > mean for mean, rank, _ in prefixes if rank != best[1]),
            "unique maximum prefix")
    result = {
        "prefixes_checked": len(prefixes),
        "descending_ordinals_sha256_u32be": sha256(
            b"".join(pack(">I", ordinal) for _, ordinal, _, _ in rows)
        ).hexdigest(),
        "maximum_prefix_length": best[1],
        "retained_ordinals_at_maximum": [row[1] for row in rows[:best[1]]],
        "maximum_mean": enclosed(best[0]),
        "one_minus_maximum_likelihood": enclosed(1 - p_max, 27),
        "finite_window_mass": enclosed(weight, 15),
        "finite_baseline_mean": enclosed(moment / weight),
    }
    return result, weight, moment, p_max


def baseline(weight, moment, growth_cap):
    t = Fraction(CUTOFF)
    log_upper = Fraction(91, 10)
    count_error = Fraction(2, 5) * log_upper + 10
    # Stieltjes integration of the explicit zero count against height^-2.
    z2 = (log_upper + 1) / (6 * t) + (2 * count_error + Fraction(1, 5)) / t**2
    window_cap = 128**4 * (Fraction(8, 7)**4 + 1)
    tail_weight = rational(window_cap * z2 / t**2)
    tail_moment = rational(window_cap * z2) * growth_cap
    lower = moment / (weight + tail_weight)
    upper = (moment + tail_moment) / weight
    require(0 < lower < upper < rational(".03"), "full baseline")
    return {
        "tail_window_mass_upper": enclosed(tail_weight, 15)["upper"],
        "tail_b_moment_upper": enclosed(tail_moment, 15)["upper"],
        "tail_decimal_places": 15,
        "full_baseline_mean": enclosed(lower.union(upper)),
    }


def high_witness(coefficient, carrier, weight, p_max):
    bracket_lo, bracket_hi = map(rational, ("34242.949270", "34242.949292"))
    zero = acb.zeta_zero(HIGH_ORDINAL)
    t = zero.imag
    require(zero.real == arb(1) / 2 and CUTOFF < bracket_lo < t < bracket_hi,
            "isolated critical-line high zero")
    require(bracket_lo.zeta_nzeros() == HIGH_ORDINAL - 1
            and bracket_hi.zeta_nzeros() == HIGH_ORDINAL,
            "total counts bracketing the high zero")
    p = likelihood(t, carrier)
    w = window(t)
    b = coefficient(t)
    require(rational(P_STARSTAR) < p < 1 and w > 0 and b > 1,
            "high witness likelihood, weight and bare coefficient")
    # A conservative bound on the negative contribution divided by the
    # favorable contribution of this one zero. The ratio decreases with n.
    log_ratio = (weight / ((b - 1) * w)).log() + SUFFICIENT_N * (p_max / p).log()
    require(log_ratio < 0, "strict crossing at the sufficient integer n")
    return {
        "ordinal": HIGH_ORDINAL,
        "bracketing_total_counts": [HIGH_ORDINAL - 1, HIGH_ORDINAL],
        "height": enclosed(t),
        "one_minus_likelihood": enclosed(1 - p, 30),
        "window_weight": enclosed(w, 27),
        "bare_coefficient": enclosed(b),
        "sufficient_integer_n": SUFFICIENT_N,
        "log_bound_on_negative_to_favorable_ratio": enclosed(log_ratio),
    }


def replay(directory, offline):
    ctx.prec = 192
    ctx.threads = 1
    regge, table = read_sources(directory, offline)
    coefficient, growth_cap = pinned_bare_coefficient(regge, directory)
    carrier = arb(19).log()
    result, weight, moment, p_max = finite_cuts(table, coefficient, carrier)
    edge = coefficient(arb(CUTOFF))
    require(edge > rational("1.26"), "high-region lower bound")
    return {
        "finite": result,
        "baseline": baseline(weight, moment, growth_cap),
        "bare_at_8192": enclosed(edge),
        "high_witness": high_witness(coefficient, carrier, weight, p_max),
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="read the six hash-checked inputs from this directory")
    args = parser.parse_args()
    if args.pins is None:
        with TemporaryDirectory() as temporary:
            result = replay(Path(temporary), offline=False)
    else:
        result = replay(args.pins.resolve(), offline=True)
    print(json.dumps(result, indent=2))
