"""Rebuild the native, phase-bank, and physical-loss certificate exactly."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import pairwise, product
import json
from math import comb, factorial
import sys

from select_c58 import (
    ATTACHMENT, AUDIT, CAP, DURATION, I2, Interval, JET, PHASE_JET,
    POSITIVE, SUFFIX, native_model, phase_enclosure, select,
)
from verify_c57_positive import (
    A, F, MEDIUM, RANKING, SLOTS, SLOTS7, axes, count_certificate, cross,
    leading_mass_maps, trace,
)

sys.path.insert(0, str(AUDIT))
from jets import Series as PlusSeries, matched, stationary
from unit_trace import Series, critical, matched_loss
from phase52 import next_polynomial, polynomial_value


ORDER = 24
WIDTH = 2**ORDER
MIN_RADIUS = 32 * WIDTH
ANCHOR = Q(-948, 10000), Q(-947, 10000)
CUT = 16
GUARD = 33
SLOTS8 = A * 28 + F * 32 + A * 8, A * 8 + F * 32 + A * 28


def native_certificate(native, prior):
    frame, rows = native.trace(ATTACHMENT)
    assert len(rows) == 61 and rows == prior["rows"]
    assert frame in native.positive
    assert trace.r623_audit.congruence(frame, native.reader) == tuple(4*x for x in native.reader)
    assert rows[-57:] == SUFFIX and rows[-58:] == "0" + SUFFIX and rows[-59] == "0"
    assert trace.r623_audit.lag(rows) == -49
    assert list(ATTACHMENT) == prior["addresses"]
    attachment_cut, attachment_cut_rows = native.trace(ATTACHMENT[:4])
    assert attachment_cut_rows == "0000"

    old_slots = (*sum(SLOTS.values(), ()), *SLOTS7)
    all_slots = (*old_slots, *SLOTS8)
    new_rows = []
    for slot in SLOTS8:
        end, slot_rows = native.trace(slot)
        assert end == I2 and len(slot) == 136
        assert Counter(slot_rows) == {"0": 104, "1": 32}
        assert trace.r623_audit.lag(slot_rows) == 8
        end, seam = native.trace(slot + ATTACHMENT[:4])
        assert end == attachment_cut and seam.endswith("0" * 9)
        new_rows.append(slot_rows)
    added_seams = (*product(old_slots, SLOTS8), *product(SLOTS8, all_slots))
    for left, right in added_seams:
        end, seam = native.trace(left + right[:4])
        assert end == I2 and seam.endswith("0" * 9)
    for left, right in product(MEDIUM, SLOTS8):
        end, seam = native.trace(left + right[:2])
        assert end == I2 and seam.endswith("01000")

    guards = []
    for left, right in product(SLOTS8, repeat=2):
        end, seam = native.trace(left + right[:CUT])
        assert end == I2
        guards.append(len(seam) - len(seam.rstrip("0")))
    assert min(guards) == GUARD
    ordinary_rows = native.trace(SLOTS[2][0])[1]
    ordinary = axes("0" * 9 + ordinary_rows[4:] + "0" * 4)
    mixed = [cross(ordinary, axes("0" * 9 + row[4:] + "0" * 4)) for row in new_rows]
    assert all(mix and all(degree == 5 for degree, _ in mix) for mix in mixed)
    guarded = [axes("0" * GUARD + row[CUT:] + "0" * CUT) for row in new_rows]
    assert cross(*guarded) == {(5, 1): Q(160), (5, 2): Q(-160)}

    eta = Q(1, 2)
    phase = phase_enclosure(rows, Interval(eta), 256)
    enclosure_width_bound = Q(1, 2**100)
    assert phase.upper - phase.lower < enclosure_width_bound < eta**30 / 2
    assert DURATION // eta == len(ATTACHMENT)
    grid = 2**128
    smoke_target = Q((grid * (phase.lower + phase.upper) / 2) // 1, grid)
    output = select(lambda _: (eta, eta), native, (smoke_target,))
    assert output == ATTACHMENT and len(output) * eta < CAP

    return dict(attachment=prior, matched_suffix=SUFFIX, matched_suffix_plus_predecessor=rows[-58:],
                slot_addresses_U0_V0=[list(slot) for slot in SLOTS8], slot_rows_U0_V0=new_rows,
                size8_guards_UU_UV_VU_VV=guards, added_ordinary_seams=len(added_seams),
                added_attachment_seams=len(SLOTS8), added_medium_seams=len(MEDIUM)*len(SLOTS8),
                mixed_crosses=[[[*key, c] for key, c in sorted(mix.items())] for mix in mixed],
                guarded_cross=[[5, 1, 160], [5, 2, -160]],
                selector_smoke_test=dict(eta=eta, synthetic_target=smoke_target, duration=len(output)*eta,
                                         address_count=len(output), phase_interval_width_upper_bound=enclosure_width_bound))


def bank_certificate(prior, count_probe):
    lo, hi = ANCHOR
    earlier = [tuple(map(Q, pair)) for pair in prior["earlier_tanh_anchor_intervals"]]
    earlier.append(tuple(map(Q, prior["tanh_anchor_interval"])))
    assert -Q(3, 4) < lo < hi < 0 and all(b < lo or hi < a for a, b in earlier)
    poly = (1,)
    for _ in range(ORDER):
        poly = next_polynomial(poly)
    next_poly = next_polynomial(poly)
    endpoints = [polynomial_value(poly, t) for t in ANCHOR]
    derivative_lower = sum(min(c * lo**i, c * hi**i) for i, c in enumerate(next_poly))
    assert endpoints[0] < 0 < endpoints[1] and derivative_lower > 0

    # Derivatives at Z=1 of the signed tile polynomial give its first moment.
    translated = [1] + [0] * ORDER
    u, v = b"\x00", b"\x01"
    for level in range(ORDER):
        factor = [0] + [-comb(2**level, j) for j in range(1, ORDER + 1)]
        translated = [sum(translated[j] * factor[i-j] for j in range(i+1)) for i in range(ORDER+1)]
        u, v = u + v, v + u
    assert translated == [0] * ORDER + [2**276]
    assert len(u) == len(v) == WIDTH and u.count(0) == v.count(0) == WIDTH // 2
    assert WIDTH * 136 == 2281701376
    assert MIN_RADIUS**2 > 12 * WIDTH * (2 * MIN_RADIUS + 1)
    assert MIN_RADIUS >= 2 * WIDTH + 4
    assert Q(30) - Q(4, 3) == Q(86, 3) < 29 < 30 < GUARD + 3

    # Locate the start index at one exact input without expanding the word.
    K, initial_radius = count_probe["K"], count_probe["B0"]
    for _ in range(64):
        mid = (lo + hi) / 2
        if polynomial_value(poly, mid) < 0:
            lo = mid
        else:
            hi = mid
    x_lo = -trace.log_bracket((1 - lo) / (1 + lo))[1] / 2
    x_hi = -trace.log_bracket((1 - hi) / (1 + hi))[0] / 2
    start_index = K * (1 + x_lo) // 1
    assert start_index == K * (1 + x_hi) // 1
    windows = []
    radius = initial_radius
    while radius >= MIN_RADIUS:
        tiles = (radius - 2) // WIDTH
        first, stop = start_index + radius, start_index + 2 * radius
        assert 0 < first < stop < K and 2 + tiles * WIDTH <= radius
        assert 2 * WIDTH * tiles >= radius
        windows.append(dict(first=first, stop=stop, radius=radius, tile_count=tiles))
        radius //= 2
    assert windows and all(b["stop"] <= a["first"] for a, b in pairwise(windows))
    assert windows[-1]["radius"] < 2 * MIN_RADIUS

    return dict(tanh_anchor_interval=ANCHOR, earlier_tanh_anchor_intervals=earlier,
                L24_low_to_high=poly, L25_low_to_high=next_poly, L24_endpoint_values=endpoints,
                L25_interval_lower_bound=derivative_lower, base_gain="40*sech(x)^2",
                upward_switch="U24 to V24", tile_slots=WIDTH, tile_addresses=136*WIDTH,
                tile_bit_sha256_U_V=[sha256(bits).hexdigest() for bits in (u, v)],
                moments_zero_through=23, first_nonzero_signed_moment=2**276 * factorial(ORDER),
                guard_rows=GUARD, phase_tracking_order=GUARD+3, initial_span_order=Q(86, 3),
                step_order_at_fixed_radius=30, minimum_radius_lower_bound=MIN_RADIUS,
                necessary_defect_square_upper_bound=Q(1, 2**87),
                reservation_probe=dict(eta=Q(1, 2**60), K=K, initial_radius=initial_radius,
                                       start_index=start_index, windows=windows))


def loss_certificate(prior):
    p58 = tuple(map(Q, JET["P58_low_to_high"]))
    y30 = tuple(map(Q, JET["Y30_low_to_high"]))
    pure, phase, target = critical(SUFFIX, 60)
    plus, plus_target = stationary(SUFFIX, 60, return_target=True)
    assert pure == plus and target.values() == plus_target.values()
    assert pure[:59] == p58 and pure[:60] == tuple(map(Q, JET["loss_jets_through59"][SUFFIX]))
    assert phase == y30 and phase[:30] == PHASE_JET and not any(phase[:3])

    maps = leading_mass_maps()
    side_mass = maps["0"]["source"]
    assert side_mass == (Q(1, 64), Q(3, 16), Q(1, 4))
    assert SUFFIX.count("2") == 1 and SUFFIX[-2:] == "21"
    side_count = len(SUFFIX) - 1
    correction59 = 2 * side_mass[0] * Q(1, 4)**side_count * Q(1, 2)
    assert correction59 == Q(1, 2**118) == Q(JET["physical"]["depth57_side_correction"])
    mixed = matched_loss(SUFFIX, target, 59, side_mass)
    assert mixed == matched(SUFFIX, plus_target, 59, side_mass)
    assert mixed[:59] == p58 and mixed[59] - pure[59] == correction59
    assert p58[58] - Q(prior["pure_C58"]) == Q(1, 2**116)

    longer, longer_phase, longer_target = critical("0" + SUFFIX, 60)
    other_longer, other_target = stationary("0" + SUFFIX, 60, return_target=True)
    assert longer == other_longer and longer_target.values() == other_target.values()
    assert longer[:60] == mixed and longer_phase == phase

    controls = []
    for degree, offset in product((29, 30), (-1, 1)):
        shift = tuple(offset * int(i == degree) for i in range(31))
        probe = matched_loss(SUFFIX, target + Series(shift, 1), 60)
        assert probe == matched(SUFFIX, plus_target + PlusSeries(shift, 1), 60)
        assert probe[:2*degree] == pure[:2*degree] and probe[2*degree] - pure[2*degree] == Q(1, 8)
        controls.append(dict(y_offset_degree=degree, y_offset_coefficient=offset,
                             first_loss_gap_degree=2*degree, first_loss_gap=Q(1, 8)))

    R, eps, box = Q(1, 2**16), Q(1, 2**12), Q(1, 2**19)
    for depth in (57, 58):
        assert 2*depth*R < Q(1, 32) and Q(3, 32) + 2*depth*R < Q(1, 8)
        assert eps/2 + depth*box < eps and 3*box < eps
        assert 2*depth*box < Q(1, 2) and 2 + 2*depth*box < 3
    assert Q(prior["curvature_bound"]) < 1
    return dict(P58_low_to_high=p58, C58=p58[58], Y29_low_to_high=PHASE_JET, c29=phase[29],
                stationary_c30=phase[30], pure_C59=pure[59], native_C59=mixed[59],
                depth56_equal_phase_mass_C58=Q(1, 2**116), depth57_equal_phase_mass_C59=correction59,
                physical_mass_maps=maps, phase_controls=controls, curvature_at_zero=Q(1, 4),
                curvature_upper_bound=prior["curvature_bound"], complex_radius=R,
                stationary_phase_tail_constant=R**-30/4, stationary_loss_tail_constant=6*R**-59,
                mass_error_bound_depth57=9*3**57, mass_error_bound_depth58=9*3**58,
                stationary_loss_tail_constant_depth58=6*R**-60,
                independent_charts=["unit trace", "plus-block trace"])


def main():
    prior = json.loads((POSITIVE / "certificate.json").read_bytes())
    earlier = json.loads((RANKING / "inputs/c56-positive/certificate.json").read_bytes())
    assert JET["model_revision"] == prior["model_revision"]
    native = native_model()
    counts = count_certificate(native)
    certificate = dict(model_revision=JET["model_revision"], native=native_certificate(native, prior["native"]),
                       counts=counts, bank24=bank_certificate(earlier["bank23"], counts["probes"][-1]),
                       loss=loss_certificate(prior["loss"]))
    print(json.dumps(certificate, default=str, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
