"""Arb replay for coefficient-averaged gravity on individually gauge-passing zeros."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from struct import iter_unpack
from subprocess import check_output
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import acb, acb_mat, arb, ctx

RESEARCH = "experiments/ch39-omega-research"
RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
GAUGE = (
    "dddd962e13793d2321c3d68979c9350863ba709d",
    "standalone/ch39-cubic-absolute-gauge-masses/replay.py",
    "034428295026b7db4238e39c7e45c41502af930bc3b766c1bc2e0478b3ff4579",
)
HEAT = (
    "48eca43c1ecb0f793d7bcca4fc68da3d6d388a71",
    "standalone/ch39-prime-window-regge/replay.py",
    "a6be4ed9f839cc4e29260eaf5b6ab4bb739b856d60d99649394c8f26aba32747",
)
PREFIX = 7003
CENTRAL_COUPLINGS = (".467453", ".63811", "1.0583")
BARE_MIN = "1.0001657"
INDUCED_CAP = "4.4e-7"


def read_pin(pin, download):
    oid, path, expected = pin
    location = f"{RESEARCH}/{path}"
    if download:
        with urlopen(f"{RAW}/{oid}/{location}", timeout=30) as response:
            data = response.read()
    else:
        data = check_output(
            ["git", "--no-lazy-fetch", "show", f"{oid}:{location}"],
            cwd=Path(__file__).resolve().parent,
        )
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {oid}:{location}")
    return data


def load(pin, download):
    path = pin[1]
    namespace = {"__name__": "_pinned_source", "__file__": path}
    exec(compile(read_pin(pin, download), path, "exec"), namespace)
    return namespace


def named_pin(heat, filename):
    oid, path, _, digest = next(pin for pin in heat["PINS"] if pin[2] == filename)
    return oid, f"standalone/{path}", digest


def enclose(value, places):
    scaled = value * 10**places
    return [int(scaled.lower().floor().unique_fmpz()), int(scaled.upper().ceil().unique_fmpz())]


def zero_cells(data):
    assert len(data) == 8049 * 16
    ticks = [actual for actual, _ in iter_unpack(">QQ", data)]
    assert all(left + 1 < right for left, right in zip(ticks, ticks[1:]))
    endpoints = [(arb(k) / 2**48, arb(k + 1) / 2**48) for k in ticks[:PREFIX + 1]]
    zeros = acb.zeta_zeros(1, PREFIX + 1)
    assert len(zeros) == len(endpoints)
    for ordinal, ((left, right), zero) in enumerate(zip(endpoints, zeros, strict=True), 1):
        assert zero.real == arb(1) / 2 and left < zero.imag < right, ordinal
    cuts = ("7267.02", "7267.5", "7267.86")
    counts = (PREFIX - 1, PREFIX, PREFIX + 1)
    for cut, count in zip(cuts, counts, strict=True):
        t = arb(cut)
        assert endpoints[count - 1][1] < t
        if count < len(endpoints):
            assert t < endpoints[count][0]
        assert t.zeta_nzeros() == count
    return [zero.imag for zero in zeros], dict(zip(cuts, counts, strict=True))


def signed_krylov(selector, shell, terms, a, b):
    matrix_a, matrix_b = selector["matrices"](terms, acb(0, a).exp(), acb(0, b).exp())
    e = acb_mat([[int(i == shell["CENTRAL"])] for i in range(6)])
    d = (matrix_a - matrix_b) * e
    # A scalar shift acts by unit-triangular operations on the Krylov columns.
    centered = matrix_a - 15 * acb_mat([[int(i == j) for j in range(6)] for i in range(6)])
    ae, ad = centered * e, centered * d
    columns = [e, d, ae, ad, centered * ae, centered * ad]
    rows = [i for i in range(6) if i != shell["CENTRAL"]]
    minor = acb_mat([[column[i, 0] for column in columns[1:]] for i in rows])
    determinant = (-1)**shell["CENTRAL"] * minor.det()
    value = acb(arb(3).sqrt(), -1) / 2 * determinant
    assert value.imag.contains(0)
    return value.real


def gauge_census(heights, absolute, joint, selector, sources):
    gauge = joint["Gauge"](sources)
    cubic = joint["Cubic"](sources)
    operators, quadratic, linear = absolute["fixed_cubic"](selector, sources["graph"], cubic.shell)
    assert tuple(operators) == tuple(absolute["CHARGES"]) == (-4, 6, 1)
    theta_244, theta_724, theta_804 = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    clock_a, clock_b = theta_724 - theta_244, theta_804 - theta_244
    log_ratios = []
    for ordinal, gamma in enumerate(heights, 1):
        a, b = clock_a * gamma, clock_b * gamma
        values = [signed_krylov(selector, sources["shell"], terms, q * a, q * b)
                  for q, terms in operators.items()]
        assert all(value.is_finite() and abs(value) > 0 for value in values), ordinal
        log_x, log_e, log_c = [abs(value).log() for value in values]
        log_ratios.append((67 * log_x + 23 * log_e - 90 * log_c) / 201)
        if ordinal == 1:
            assert all((direct - pinned).contains(0)
                       for direct, pinned in zip(values, cubic.values(a, b), strict=True))
            assert arb("42.7231737") < log_ratios[0].exp() < arb("42.7231738")

    # Only use the midpoint to choose which interval to test for the maximum.
    peak = max(range(PREFIX), key=lambda index: log_ratios[index].mid())
    largest = log_ratios[peak]
    other_upper = max(value.upper() for index, value in enumerate(log_ratios) if index != peak)
    assert peak + 1 == 4847 and other_upper < largest < arb("8.163898"), (
        peak + 1, largest.str(20), other_upper.str(20), log_ratios[4846].str(20),
    )

    # The rational response is strictly increasing on [0,1] by the Gauge
    # constructor's polynomial sign checks. Use exact dyadic height endpoints.
    def phase(t):
        return 1 - Fraction(2, 4*t*t + 1)

    lo, hi = (bound.fmpq() for bound in (heights[0].lower(), heights[-1].upper()))
    epsilon = gauge.epsilon_at(phase(Fraction(str(lo)))).union(
        gauge.epsilon_at(phase(Fraction(str(hi)))))
    _, _, time = gauge.high_side(epsilon)
    delta = gauge.light_displacement(time)
    assert joint["L"] == (115, -333, 218) and joint["W"] == (5, 3, -8)
    target = -epsilon.log() - joint["dot"](joint["L"], delta) / 804
    assert target > arb("8.2")
    tolerance = arb(absolute["TOLERANCE"])
    assert Fraction(absolute["TOLERANCE"]) == Fraction(1, 10**6)
    gap = 804 * (target.lower() - largest.upper())
    assert gap > tolerance
    return gauge, {
        "prefix_total": len(heights),
        "full_rank_all_three_sectors": len(heights),
        "rejected_by_L": len(heights),
        "passing_both_projections": 0,
        "undecided": 0,
        "maximizing_ordinal": peak + 1,
        "max_log_R_eff_ticks_1e-12": enclose(largest, 12),
        "upper_bound_other_log_R_eff_ticks_1e-12": enclose(other_upper, 12)[1],
        "prefix_target_r_ticks_1e-12": enclose(target, 12),
        "uniform_lower_bound_L_residual_ticks_1e-9": enclose(gap, 9)[0],
        "projection_tolerance": absolute["TOLERANCE"],
        "light_Taylor_steps": 2048,
        "selector_quadratic_linear_ticks_1e-25": [enclose(c, 25) for c in (quadratic, linear)],
    }


def gravity(heat, download, gauge, sources, first_tail_height):
    regge = load(named_pin(heat, "regge.py"), download)
    census = load(named_pin(heat, "census.py"), download)
    assert heat["MP"] == regge["MP"] == "1.22089e19"
    assert heat["CLOCK_SHIFT"] == Fraction(1823, 60)
    assert sources["light"]["GAUGE_INPUTS"] == tuple(map(Fraction, CENTRAL_COUPLINGS))

    # Check the change of variables between the two pinned one-loop fits.
    L, W = (115, -333, 218), (5, 3, -8)
    h = (0, 2, 3)
    for i, unit in enumerate((1, -1, 0)):
        t0_coefficient = Fraction(W[i], 67)
        z_coefficient = Fraction(134, 7) * (
            Fraction(5, 16) * unit - Fraction(109, 48) * t0_coefficient)
        assert z_coefficient == Fraction(L[i], 42)
    shift = [Fraction(35 - entry, 6) for entry in h]
    assert sum(x*y for x, y in zip(L, shift)) == 2
    assert sum(x*y for x, y in zip(W, shift)) == 3
    assert Fraction(134, 7) * (1 + Fraction(63, 67)) == Fraction(260, 7)

    with TemporaryDirectory() as temporary:
        directory = Path(temporary)
        for name, digest in regge["SOURCES"].items():
            path = "standalone/ch39-locking-gravity-supertrace/replay.py" if name == "supertrace.py" else f"replay/{name}"
            (directory / name).write_bytes(read_pin((regge["PIN"], path, digest), download))
        assert regge["SOURCES"]["ch39-locking-scalar-spectrum.py"] == sources["scalar_digest"]
        assert regge["SOURCES"]["ch39-weighted-arc-zero-phase.py"] == sources["response_digest"]
        bare, model = heat["verify_model"](directory, regge, census)
        ratio, b_first = bare(first_tail_height)

    u = 1 - 2 / (4 * first_tail_height**2 + 1)
    epsilon = gauge.epsilon_at(Fraction(str(u.lower().fmpq()))).union(
        gauge.epsilon_at(Fraction(str(u.upper().fmpq()))))
    low, _, time = gauge.high_side(epsilon)
    assert (1000 * time.exp() / low - ratio).contains(0)
    assert b_first > arb(BARE_MIN)
    _, cap = model["absolute_induced_Newton_cap_enclosure"]
    assert arb(cap) / 10**15 < arb(INDUCED_CAP)
    k_floor = Fraction(BARE_MIN) - Fraction(INDUCED_CAP)
    assert k_floor == Fraction("1.00016526")
    return {
        "first_possible_ordinal": PREFIX + 1,
        "b_at_first_possible_ordinal_ticks_1e-15": enclose(b_first, 15),
        "strict_b_lower_bound_all_tail": BARE_MIN,
        "strict_abs_induced_bound_if_mean_B_le_zero": INDUCED_CAP,
        "strict_K_lower_bound_if_mean_B_le_zero": "1.00016526",
        "heat_model": model,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true",
                        help="retrieve hash-checked immutable inputs from GitHub")
    download = parser.parse_args().download
    ctx.prec, ctx.threads = 256, 1
    absolute, heat = (load(pin, download) for pin in (GAUGE, HEAT))
    joint, selector = (load(absolute[key], download) for key in ("JOINT", "SELECTOR"))
    sources = {key: load(pin, download) for key, pin in joint["PINS"].items()}
    sources["scalar_digest"] = joint["PINS"]["scalars"][2]
    sources["response_digest"] = joint["PINS"]["chords"][2]
    archive = named_pin(heat, "heights.u64be")
    data = read_pin(archive, download)
    heights, counts = zero_cells(data)
    gauge, gauge_result = gauge_census(heights[:PREFIX], absolute, joint, selector, sources)
    gravity_result = gravity(heat, download, gauge, sources, heights[PREFIX])
    print(json.dumps({
        "evidence": "conditional written proof and directed interval certificate",
        "precision_bits": ctx.prec,
        "archive": {
            "commit": archive[0],
            "path": f"{RESEARCH}/{archive[1]}",
            "sha256": archive[2],
            "rows": len(data) // 16,
            "dyadic_denominator_power_of_two": 48,
            "first_cells_reisolated": len(heights),
            "full_strip_counts": counts,
        },
        "gauge": gauge_result,
        "gravity": gravity_result,
        "joint_law_exists": False,
        "original_unification_questions_solved": 0,
    }, indent=2))


if __name__ == "__main__":
    main()
