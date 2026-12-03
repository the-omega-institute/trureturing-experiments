"""Enclose actual-ordinate moments, the prime-19 packets and the tail constants."""

import argparse
import hashlib
import json
import os
from pathlib import Path
from runpy import run_path
from struct import Struct
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import arb, ctx

ROOT = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
PROJECT = "experiments/ch39-omega-research"
WINDOW = "31a3360bbac4e72767b4f10b344f66482c8b2904"
HEIGHTS = "9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb"
REGGE = "4c266e926d0d54246296dd8eaa7aae0e52ff6aff"
MATCHING = "8a5804de60e7dc26277c3913c9654073b1be9847"
TABLE = "heights.u64be"
BARE = "bare.py"
GRAPH = "ch39-weighted-arc-zero-phase.py"
FIT = "ch39-shell-zero-mass-hierarchy.py"
SOURCES = {
    TABLE: (HEIGHTS, "standalone/ch39-grounded-return-smooth-hypercharge/" + TABLE,
            "0fd7547e4476c8091581f315f4b3b96a5a68fc2b92048ffeea060e8ecab243b0"),
    BARE: (REGGE, "standalone/ch39-regge-all-actual-zeros/replay.py",
           "7a22fcadc55283652aba8c761efd4dc18d53a8ad26e7287a3818eeba1ffdfabf"),
    GRAPH: (MATCHING, "replay/" + GRAPH,
            "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b"),
    FIT: (MATCHING, "replay/" + FIT,
          "cadfaa0a49e8d6004e059c90a49295494532941b0f7a2d39847783ecda1c2ed4"),
    "ch39-locking-coupling-match.py": (
        MATCHING, "replay/ch39-locking-coupling-match.py",
        "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1"),
    "ch39-locking-scalar-spectrum.py": (
        MATCHING, "replay/ch39-locking-scalar-spectrum.py",
        "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1"),
}
CUTS = {2048: 1561, 8192: 8049}
POWERS = (4, 6)
CENTER = 1024
SCALE = 128
HEIGHT_UNIT = 2**48
RECORD = Struct(">QQ")
OUT = 10**12


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def check_inputs(directory, download):
    for name, (commit, path, digest) in SOURCES.items():
        target = directory / name
        if download:
            with urlopen(f"{ROOT}/{commit}/{PROJECT}/{path}", timeout=30) as stream:
                data = stream.read(200_000)
        else:
            data = target.read_bytes()
        require(hashlib.sha256(data).hexdigest() == digest, f"source digest for {name}")
        if download:
            target.write_bytes(data)


def interval(value, scale=OUT):
    box = value * scale
    return [int(box.lower().floor().unique_fmpz()), int(box.upper().ceil().unique_fmpz())]


def model(directory):
    graph = run_path(str(directory / GRAPH))
    source = run_path(str(directory / BARE))
    _, inputs, fit = run_path(str(directory / FIT))["parameters"]()
    response, _ = source["verify_response"](graph)
    response_at_one = response(arb(1))
    low, v, *_ = fit(response_at_one, arb(1), inputs)
    mp = arb(source["MP"])
    k = (v / (low * mp))**2 * 4 * arb.pi() / (3 * arb(5).sqrt())
    offset = 30 + arb(1) / 4 + arb(2) / 15

    def coupling(t):
        clock = t**2 + arb(1) / 4
        phase = 1 - 1 / (2 * clock)
        epsilon = response(phase)
        scale = ((epsilon / response_at_one).log() * 520 / 7).exp()
        return k * scale * (t**2 + offset)

    witness = arb("7267.0225728109232")
    epsilon = response(1 - 1 / (2 * (witness**2 + arb(1) / 4)))
    reference = (source["bare_scale"](fit, witness, epsilon, inputs) / mp)**2
    require(coupling(witness).overlaps(reference), "pinned bare-scale convention")
    require(arb(".99993773764263") < reference < arb(".99993773764264"), "ordinal 7003 readback")
    return coupling, k, offset


def ordinates(directory):
    data = (directory / TABLE).read_bytes()
    require(len(data) == max(CUTS.values()) * RECORD.size, "ordinate table size")
    actual = [actual for actual, _ in RECORD.iter_unpack(data)]
    require(14 * HEIGHT_UNIT < actual[0], "first ordinate")
    require(all(a + 1 < b for a, b in zip(actual, actual[1:])), "ordered distinct boxes")
    for t, n in CUTS.items():
        require(actual[n - 1] + 1 < t * HEIGHT_UNIT, f"included cutoff {t}")
        if n < len(actual):
            require(t * HEIGHT_UNIT < actual[n], f"excluded cutoff {t}")
    return [arb(2 * lower + 1, 1) / (2 * HEIGHT_UNIT) for lower in actual]


def finite(heights, coupling, carrier):
    masses = {(r, tilt): [arb(0) for _ in range(4)] for r in POWERS for tilt in (False, True)}
    prefixes = {}
    cut_by_count = {count: cut for cut, count in CUTS.items()}
    for n, t in enumerate(heights, 1):
        b = coupling(t)
        sinc = [((t + sign * CENTER) / SCALE).sinc() for sign in (-1, 1)]
        fourth = sum(s**4 for s in sinc)
        sixth = sum(s**6 for s in sinc)
        returned = (145 + 17 * (t * carrier).cos()) / 162
        b_powers = (arb(1), b, b**2, b * b.sqrt())
        for r, w in zip(POWERS, (fourth, sixth), strict=True):
            for tilt in (False, True):
                weight = w * returned if tilt else w
                sums = masses[r, tilt]
                for j, power in enumerate(b_powers):
                    sums[j] += weight * power
        if n in cut_by_count:
            prefixes[cut_by_count[n]] = {key: value.copy() for key, value in masses.items()}
    return prefixes


def cut_readout(sums):
    z, m1, m2, endpoint = sums
    mean = m1 / z
    return {
        "normalizer": interval(z),
        "mean_b": interval(mean),
        "raw_second_b": interval(m2 / z),
        "variance_b": interval(m2 / z - mean**2),
        "raw_three_halves_b": interval(endpoint / z),
    }


def zero_tail_upper(t, q):
    r0 = 2 * t.log() / 5 + 10
    main = t**(1 - q) * ((t / (2 * arb.pi())).log() + arb(1) / (q - 1))
    return main / (2 * arb.pi() * (q - 1)) + t**(-q) * (2 * r0 + arb(2) / (5 * q))


def full_readout(r, sums, k, offset, carrier, tilt):
    t = arb(max(CUTS))
    envelope = SCALE**r * ((1 - CENTER / t)**(-r) + 1)
    orders = (0, 1) if r == 4 else (0, 1, 2)
    totals = []
    for j in orders:
        omitted = envelope * (k * (1 + offset / t**2))**j * zero_tail_upper(t, r - 2*j)
        totals.append(sums[j].union(sums[j] + omitted))
    z, m1, *second = totals
    mean = m1 / z
    p0, p1 = (arb(145) / 162, arb(17) / 162) if tilt else (arb(1), arb(0))
    m = arb(3) / 4 if r == 4 else arb(5) / 8
    alpha = arb(r - 1) / 2
    tail = SCALE**r * m * p0 * k**alpha / (4 * arb.pi() * (r - 1) * z)
    shift = -k.log() - 2 * (2 * arb.pi()).log() + arb(2) / (r - 1)
    shift -= 2 * p1 / p0 * carrier / arb(19).sqrt()
    laplace = -(1 - alpha).gamma() * tail
    output = {
        "normalizer": interval(z),
        "mean_b": interval(mean),
        "tail_log_coefficient_in_units_1e-18": interval(tail, 10**18),
        "tail_log_shift": interval(shift),
        "laplace_log_coefficient_in_units_1e-18": interval(laplace, 10**18),
    }
    if second:
        moment = second[0] / z
        output.update(raw_second_b=interval(moment), variance_b=interval(moment - mean**2))
    return output


def packets(carrier):
    left = (arb(19) / 18).log()
    right = (arb(20) / 19).log()
    result = {}
    for r, center_density in ((4, arb(1) / 3), (6, arb(11) / 40)):
        radius = arb(r) / SCALE
        require(radius < min(left, right) and radius < arb(2).log(), f"isolated packet, r={r}")
        result[r] = {
            "angular_half_width": interval(radius),
            "positive_band_lower": interval(carrier - radius),
            "positive_band_upper": interval(carrier + radius),
            "margin_above_log18": interval(left - radius),
            "margin_below_log20": interval(right - radius),
            "C_W_zero": interval(2 * SCALE * center_density),
            "C_H_at_log19": interval(SCALE * center_density),
            "paired_prime_term_for_W_times_P19": interval(
                -2 * arb(17) / 162 * SCALE * center_density * carrier / arb(19).sqrt()
            ),
        }
    return result


def replay(directory):
    ctx.prec = 192
    carrier = arb(19).log()
    coupling, k, offset = model(directory)
    prefixes = finite(ordinates(directory), coupling, carrier)
    report = {
        "units": "1e-12 unless stated, closed integer endpoint pairs",
        "source_commits": {"window": WINDOW, "heights": HEIGHTS, "bare_regge": REGGE, "matching": MATCHING},
        "replay_input_sha256": {name: record[2] for name, record in SOURCES.items()},
        "positive_ordinate_counts": CUTS,
        "k_in_units_1e-24": interval(k, 10**24),
        "sin4_numerator_uniform_lower": interval((1 - abs(arb(16).cos()))**2 / 2),
        "packets": packets(carrier),
        "laws": {},
    }
    for r in POWERS:
        for tilt in (False, True):
            key = r, tilt
            report["laws"][f"W{r}" + ("*P19" if tilt else "")] = {
                "finite": {cut: cut_readout(sums[key]) for cut, sums in prefixes.items()},
                "all_heights": full_readout(r, prefixes[max(CUTS)][key], k, offset, carrier, tilt),
            }
    report["return_probability"] = {}
    for r in POWERS:
        def bounded_normalizer(tilt):
            lo, hi = report["laws"][f"W{r}" + ("*P19" if tilt else "")]["all_heights"]["normalizer"]
            return (arb(lo) / OUT).union(arb(hi) / OUT)

        all_height_return = bounded_normalizer(True) / bounded_normalizer(False)
        require(all_height_return < arb(145) / 162, f"negative return bias, r={r}")
        report["return_probability"][r] = {
            "finite": {cut: interval(sums[r, True][0] / sums[r, False][0])
                       for cut, sums in prefixes.items()},
            "all_heights": interval(all_height_return),
        }
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="use the named, hash-checked local input files")
    options = parser.parse_args()
    if options.pins:
        check_inputs(options.pins, download=False)
        result = replay(options.pins)
    else:
        with TemporaryDirectory(dir=os.environ.get("TMPDIR")) as directory:
            pins = Path(directory)
            check_inputs(pins, download=True)
            result = replay(pins)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
