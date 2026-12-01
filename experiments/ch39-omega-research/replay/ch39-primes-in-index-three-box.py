"""Certify one selected double-clock crossing and a published positive control."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
GRID = 32768
GUARD_SCALE = 2**64
SLOPE_SCALE = 2**96
CHORDS = (244, 724, 804)
SLOPE_FLOORS = (5196497859748491246312295324, 5898555020299856066413017401)
BOX = ((23709, 23715), (7901, 7907))
TURNS = (4459, 5062)
GUARD_NAMES = ("entry_outer", "entry_inner", "exit_inner", "exit_outer")
CONTROL = {
    "control_left": Fraction(31595677211645, 2**29),
    "control_right": Fraction(63191588501641, 2**30),
}
ANALYTIC_COMMIT = "bcb02c32ad89c65447a3ac42673f1b6b0cd25c34"
MAGNETIC_COMMIT = "549d9b148f532584de6b129b8e38fb6e28789451"
SOURCES = {
    "ch39-integer-only-joint-box-clock.py": "042d619bc24cc07727756518cf29100a706548261320c33f3bdaf49f6e0fc42e",
    "ch39-integer-hardy-readout.py": "93b676c02650442a3376ed739320a6ced80797ca079845c8a96b8252144e0f92",
    "ch39-integer-window-theta.py": "ca788129789ade1b3d1f2badcbd9cce36e4d3a97511ae578701f28b8982be2b2",
    "ch39-integer-prime-window-argument.py": "2e8318c464a95708b720fcd89304fa96316aebb4b5b6fc78bf34cc57578113ad",
    "ch39-integer-prime-window-count.py": "87c466a56741fe5b4b6ffe6681a30ad4f324c1620daf862eb21170d25ed90d1e",
}
MAGNETIC_REPORT = "538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be"

# Fixed for the height bound 68000. Both cutoffs exceed 68000/(2*pi),
# with Euler–Maclaurin and horizontal Taylor tails budgeted below 10^-12.
# Columns: cutoff, half EM order, Taylor degree, initial mesh, Gamma shift, terms.
PROFILES = ((16384, 48, 48, 8, 0, 3), (20480, 36, 52, 16, 16, 4))


def checked_bytes(path, expected):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {path}")
    return raw


def verify_slopes(ring):
    zero, one = ring["ZERO"], ring["ONE"]
    mul, conj, power = ring["mul"], ring["conjugate"], ring["power"]
    primitive = zero, one
    for _ in range(94):  # i starts at 1/4 turn.
        primitive = ring["positive_half_angle"](primitive)
    origin = conj(ring["source_phase"](CHORDS[0]))
    for chord, code in zip(CHORDS[1:], SLOPE_FLOORS, strict=True):
        clock = mul(ring["source_phase"](chord), origin)
        assert clock[0].lo > 0 and clock[1].lo > 0
        assert 0 < code < code + 1 < SLOPE_SCALE // 4
        assert mul(clock, conj(power(primitive, code)))[1].lo > 0
        assert mul(clock, conj(power(primitive, code + 1)))[1].hi < 0


def crossing(ring):
    verify_slopes(ring)
    slopes = [(Fraction(code, SLOPE_SCALE), Fraction(code + 1, SLOPE_SCALE))
              for code in SLOPE_FLOORS]
    faces = []
    for edges, turn, (slope_lo, slope_hi) in zip(BOX, TURNS, slopes, strict=True):
        lower, upper = (Fraction(turn * GRID + edge, GRID) for edge in edges)
        faces.append(((lower / slope_hi, lower / slope_lo),
                      (upper / slope_hi, upper / slope_lo)))

    # Strict ranking of the face times determines which clock binds at each end.
    (first_entry, first_exit), (second_entry, second_exit) = faces
    assert first_entry[1] < second_entry[0] < second_entry[1]
    assert first_exit[1] < second_exit[0]
    entry, exit_ = second_entry, first_exit
    codes = (floor(entry[0] * GUARD_SCALE) - 1, ceil(entry[1] * GUARD_SCALE) + 1,
             floor(exit_[0] * GUARD_SCALE) - 1, ceil(exit_[1] * GUARD_SCALE) + 1)
    levels = tuple(Fraction(code, GUARD_SCALE) for code in codes)
    assert 0 < levels[0] < entry[0] <= entry[1] < levels[1]
    assert levels[1] < levels[2] < exit_[0] <= exit_[1] < levels[3] < 68000
    for edges, turn, (slope_lo, slope_hi) in zip(BOX, TURNS, slopes, strict=True):
        lower, upper = (Fraction(turn * GRID + edge, GRID) for edge in edges)
        assert lower < levels[1] * slope_lo <= levels[2] * slope_hi < upper

    return dict(zip(GUARD_NAMES, levels, strict=True)), {
        "box_codes": BOX,
        "box_scale": GRID,
        "turns": TURNS,
        "clock_chords": CHORDS,
        "slope_intervals": [list(map(str, interval)) for interval in slopes],
        "face_height_intervals": [[list(map(str, edge)) for edge in axis] for axis in faces],
        "entry_clock": CHORDS[2],
        "exit_clock": CHORDS[1],
        "guard_codes": dict(zip(GUARD_NAMES, codes, strict=True)),
        "guard_scale": GUARD_SCALE,
    }


def magnetic_certificate(path):
    records = [json.loads(line) for line in checked_bytes(path, MAGNETIC_REPORT).splitlines()]
    report = records[-1]
    cover = report["cover"]
    assert cover["fine_size"] == GRID
    assert all(index != 3 for _, _, index in cover["whole"])
    positive = {(i, j) for i, lower, upper, index in cover["fine_rows"] if index == 3
                for j in range(lower, upper)}
    assert len(positive) == report["fine_counts"]["3"] == 272
    (u0, u1), (v0, v1) = BOX
    assert all((u, v) in positive for u in range(u0, u1) for v in range(v0, v1))
    representative, = (record for record in records[:-1] if record["center"] == [9056, 24864])
    cu, cv = representative["center"]
    r = representative["radius"]
    assert ((GRID - cu - r, GRID - cu + r), (GRID - cv - r, GRID - cv + r)) == BOX
    negative, positive = representative["inertia"]
    assert [negative, positive] == [521, 515] and representative["I"] == negative - 518
    schur_gap = (Fraction(representative["center_gap"])
                 - Fraction(36 * 355 * r, 113 * GRID) - Fraction(1, 10**9))
    assert schur_gap == Fraction(representative["schur_gap_lower"]) > 0
    wilson_gap = 1 / (10 + 100 * (20 + 400 / schur_gap))
    assert wilson_gap == Fraction(representative["wilson_gap_lower"]) > 0
    return {
        "commit": MAGNETIC_COMMIT,
        "report_sha256": MAGNETIC_REPORT,
        "union_sha256": report["union_sha256"],
        "positive_fine_cells_in_box": (u1 - u0) * (v1 - v0),
        "representative": representative,
        "full_unit_charge_index": negative - 518,
        "full_wilson_gap_lower": str(wilson_gap),
    }


def enclose_counts(heights, phase, arch):
    profiles = []
    for cutoff, order, degree, mesh, shift, terms in PROFILES:
        model = phase["HorizontalModel"](cutoff, order, degree)
        rows = {}
        for label, height in heights.items():
            row = phase["certify"](model, label, height.numerator, height.denominator, mesh)
            value = arch["archimedean_factor"](height, shift, terms)
            row["M_interval"] = [str(Fraction(bound, arch["UNIT"]))
                                 for bound in (value.lo, value.hi)]
            rows[label] = row
        profiles.append({
            "cutoff": cutoff,
            "prime_count": len(model.primes),
            "em_order": 2 * order,
            "horizontal_degree": degree,
            "initial_segments": mesh,
            "gamma_shift": shift,
            "stirling_terms": terms,
            "sum_taylor_remainder_upper": str(Fraction(model.sum_error, phase["UNIT"])),
            "amplitude_taylor_remainder_upper": str(Fraction(model.last_error, phase["UNIT"])),
            "endpoints": rows,
        })
    return profiles


def join_counts(heights, profiles, unique_integer):
    counts, pairings = {}, []
    for label in heights:
        rows = [profile["endpoints"][label] for profile in profiles]
        m_bounds = [tuple(map(Fraction, row["M_interval"])) for row in rows]
        s_bounds = [tuple(map(Fraction, row["S_interval"])) for row in rows]
        for bounds in (m_bounds, s_bounds):
            assert max(pair[0] for pair in bounds) <= min(pair[1] for pair in bounds)

        for i, (m_lo, m_hi) in enumerate(m_bounds):
            for j, (s_lo, s_hi) in enumerate(s_bounds):
                lo, hi = m_lo + s_lo, m_hi + s_hi
                count = unique_integer(lo, hi)
                if label in counts and counts[label] != count:
                    raise ArithmeticError(f"{label}: counts differ across profiles")
                counts[label] = count
                pairings.append({
                    "label": label,
                    "arch_profile": i + 1,
                    "argument_profile": j + 1,
                    "count_interval": [str(lo), str(hi)],
                    "N": count,
                })
    return counts, pairings


def one_zero(counts, left, right):
    before, through = counts[left], counts[right]
    if through - before != 1:
        raise ArithmeticError(f"{left} to {right}: expected one zero, counted {through - before}")
    return {"index": through, "multiplicity": 1, "critical_line": True}


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("magnetic_report", type=Path, help="the published cover replay JSONL")
    args = parser.parse_args()

    for filename, digest in SOURCES.items():
        checked_bytes(ROOT / filename, digest)
    ring = run_path(str(ROOT / "ch39-integer-only-joint-box-clock.py"))
    phase = run_path(str(ROOT / "ch39-integer-prime-window-argument.py"))
    arch = run_path(str(ROOT / "ch39-integer-window-theta.py"))
    merge = run_path(str(ROOT / "ch39-integer-prime-window-count.py"))

    guards, geometry = crossing(ring)
    heights = guards | CONTROL
    profiles = enclose_counts(heights, phase, arch)
    counts, pairings = join_counts(heights, profiles, merge["unique_integer"])
    if (counts["entry_outer"] != counts["entry_inner"]
            or counts["exit_inner"] != counts["exit_outer"]):
        raise ArithmeticError("a face bracket contains a zero")
    witness = one_zero(counts, "entry_inner", "exit_inner")
    control = one_zero(counts, "control_left", "control_right")
    magnetic = magnetic_certificate(args.magnetic_report)
    print(json.dumps({
        "analytic_source_commit": ANALYTIC_COMMIT,
        "analytic_sources_sha256": SOURCES,
        "fixed_point_bits": phase["UNIT"].bit_length() - 1,
        "crossing": geometry,
        "profiles": profiles,
        "pairings": pairings,
        "counts": counts,
        "face_brackets_zero_free": True,
        "crossing_zero": witness | {
            "full_unit_charge_index": magnetic["full_unit_charge_index"],
        },
        "positive_control_zero": control,
        "magnetic": magnetic,
    }, indent=2))


if __name__ == "__main__":
    main()
