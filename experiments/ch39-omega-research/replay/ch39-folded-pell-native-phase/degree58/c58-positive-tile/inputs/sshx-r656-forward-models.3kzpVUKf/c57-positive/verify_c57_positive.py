"""Rebuild the strict degree-57 witness certificate with exact arithmetic."""

from collections import Counter
from fractions import Fraction as Q
from itertools import pairwise, product
import json
import sys

from select_c57 import (
    ATTACHMENT, I2, Interval, PHASE_JET, PINNED_HASH, RANKING, SUFFIX,
    native_model, phase_enclosure, select,
)
from verify_c56_positive import A, F, J, MEDIUM, SPLIT, SLOTS, SLOTS7, axes, cross, trace

sys.path.insert(0, str(RANKING))
from replay_c57 import BOX, EPS, RADIUS, REVISION, analytic_constants, check_jets, physical_constants
from unit_trace import Series, critical, matched_loss, row_step


def native_certificate(native, archived):
    assert sum(map(len, native.edges.values())) == 36864
    terminal, rows = native.trace(ATTACHMENT)
    assert list(ATTACHMENT) == archived["addresses"]
    assert rows == archived["rows"] == "0" * 5 + SUFFIX and len(rows) == 61
    assert rows[-57] == "0" and rows[-56:] == SUFFIX and rows[-55:] == "0" + "10" * 26 + "21"
    assert terminal in native.positive
    assert trace.r623_audit.lag(rows) == -49

    chronology = []
    frame = I2
    for address in ATTACHMENT:
        frame, row = native.trace([address], frame)
        chronology.append(dict(address=address, row=row, doubled_frame=list(frame)))
    assert chronology == archived["chronology"]
    attachment_cut, cut_rows = native.trace(ATTACHMENT[:4])
    assert cut_rows == "0000"

    primitives = (A, F, J, SPLIT, *MEDIUM)
    for word, expected in zip(primitives, ("00", "10", "2200", "2020", "00100010", "00001010"), strict=True):
        assert native.trace(word) == (I2, expected)
    cluster, head = native.trace([11])
    assert head == "2" and native.trace(A, cluster) == (cluster, "22")
    assert native.trace([16], cluster) == (I2, "0")

    slots = (*sum(SLOTS.values(), ()), *SLOTS7)
    slot_rows = {}
    for slot in slots:
        end, row_trace = native.trace(slot)
        assert end == I2 and Counter(row_trace) == {"0": 104, "1": 32}
        assert trace.r623_audit.lag(row_trace) == 8
        assert native.trace(slot + ATTACHMENT[:4]) == (attachment_cut, row_trace + "0000")
        assert (row_trace + "0000").endswith("0" * 9)
        slot_rows[slot] = row_trace
    for left, right in product(slots, repeat=2):
        end, seam = native.trace(left + right[:4])
        assert end == I2 and seam.endswith("0" * 9)
    for left, right in product(MEDIUM, (*MEDIUM, *slots)):
        end, seam = native.trace(left + right[:2])
        assert end == I2 and seam.endswith("01000")
    guards = []
    for left, right in product(SLOTS7, repeat=2):
        end, seam = native.trace(left + right[:14])
        assert end == I2
        guards.append(len(seam) - len(seam.rstrip("0")))
    assert min(guards) == 29
    mixed = [axes("0" * 9 + rows[4:] + "0" * 4) for rows in slot_rows.values()]
    assert all(all(degree >= 5 for degree, _ in cross(mixed[0], value)) for value in mixed)
    bank_axes = [axes("0" * 29 + slot_rows[w][14:] + "0" * 14) for w in SLOTS7]
    assert cross(*bank_axes) == {(5, 1): Q(176), (5, 2): Q(-176)}

    phase160 = phase_enclosure(rows, Interval(Q(1, 137)), 160)
    phase192 = phase_enclosure(rows, Interval(Q(1, 137)), 192)
    assert phase160.lower <= phase192.lower <= phase192.upper <= phase160.upper
    assert phase192.upper - phase192.lower < Q(1, 2**58)
    smoke_eta = Q(1, 2)
    smoke_phase = phase_enclosure(rows, Interval(smoke_eta), 256)
    assert smoke_phase.upper - smoke_phase.lower < smoke_eta**29 / 2
    smoke_target = (smoke_phase.lower + smoke_phase.upper) / 2 + smoke_eta**29
    assert Q(153, 5) // smoke_eta == len(ATTACHMENT)
    assert select(lambda _: (smoke_eta, smoke_eta), native, (smoke_target,)) == ATTACHMENT

    return dict(archived, length=len(rows), sides=60, centers=1, pinned_sha256=PINNED_HASH,
                frame_states=len(native.edges), addressed_transitions=36864,
                attachment_four_row_doubled_frame=attachment_cut,
                size7_guards_UU_UV_VU_VV=guards,
                ordinary_seams=len(slots)**2, attachment_seams=len(slots),
                medium_seams=len(MEDIUM)*(len(MEDIUM)+len(slots)),
                bank23_base_gain="44*sech(x)^2",
                interval_check_at_1_over_137="nested 160/192-bit enclosures, width < 2^-58",
                selector_smoke_test="eta=1/2 with synthetic target and cap 61")


def count_certificate(native):
    count_at = trace.r623_audit.counts_at
    Hlo, Hhi = trace.log_bracket(Q(4, 3))
    assert Hhi < Q(3, 10)
    assert Q(15, 2) * Q(1, 15) == Q(1, 2)
    assert 0 < 2*Hlo + 7 - Q(2, 17)
    assert Q(5, 32) - Q(1, 8) == Q(1, 32)
    assert Q(16, 51) - Q(17, 64) == Q(157, 3264)
    assert 68 - Q(14, 2) + 30 - 1 == 90

    threshold = Q(1, 136**6)
    probes = []
    for eta in (Q(1, 137), Q(1, 509), threshold-threshold**2, threshold,
                threshold+threshold**2, Q(1, 2**60)):
        record = count_at(eta, 60, 1)
        old = count_at(eta, 58, 1)
        n, m, N, K = (record[key] for key in ("n", "m", "N", "K"))
        odd = record["odd_clusters"]
        p = len(odd)
        free = record["free_side_rows"]
        assert n % 2 == 1 and free % 2 == 0 and free > 0
        assert (n, m, N, K) == tuple(old[key] for key in ("n", "m", "N", "K"))
        assert free == old["free_side_rows"] - 2 == n-m-74-p-8*N-136*K
        assert sum(odd) + 6 + 1 == m
        assert sum(b+1 for b in odd) + 20+free + 8*N + 136*K + 61 == n
        assert n*eta < 30+2*Hlo-eta/2 < Q(153, 5) < Q(92, 3)
        probes.append(dict(record, n_times_eta=n*eta))
    for key in ("N", "K", "B0"):
        assert probes[2][key] == probes[3][key] == probes[4][key]+1

    sample = probes[0]
    h = sample["free_side_rows"] // 2
    clusters = b"".join(bytes([11])+A*((b-1)//2)+bytes([16]) for b in sample["odd_clusters"])
    continuation = MEDIUM[0]*sample["N"] + SLOTS[2][0]*sample["K"] + ATTACHMENT
    for g, j in ((0, h), (3, 0), (0, 0), (3, 1)):
        word = clusters + A + (J+A)*g + (SPLIT+A)*(3-g) + A*(h-j) + F*j + continuation
        frame, rows = native.trace(word)
        assert len(word) == sample["n"] and rows.count("2") == sample["m"]
        assert frame in native.positive and rows.endswith("0" + SUFFIX)
        assert trace.r623_audit.lag(rows) == 2*h - 4*j + 8 + g + 8*sample["K"] - 49
    smallest_coarse = [2*h-4*j+8+g for j, g in product(range(2), range(3, -1, -1))]
    assert all(a-b == 1 for a, b in pairwise(smallest_coarse))
    return dict(probes=probes, H_enclosure=(Hlo, Hhi), assembled_count_probes_at_1_over_137=4,
                free_side_rows="n-m-74-p-8*N-136*K", coarse_lag="2*h-4*j+8+g+8*K-49",
                right_edge_coefficient="68*(K-i)-beta/2+29", right_edge_minimum=90,
                duration_bound="n*eta <= 30+2*log(4/3)-eta/2 < 153/5 < 92/3",
                ordinary_span_margin=Q(157, 3264))


def leading_mass_maps():
    size = 4
    eta = Series((0, 1, 0, 0))
    one = Series.constant(1, size)
    half = one.scale(1, 1)

    def output(row, scaled_mass):
        b, q, t = (eta*eta*Series.constant(value, size) for value in scaled_mass)
        p = one - q
        axis = p - b.scale(2)
        p, q, u, v, t = row_step(row, (p, q, axis, axis, t), eta, one, half)
        radius = ((u*u+v*v)*half).sqrt_unit()
        b = (p-radius)*half
        return tuple(value.values() for value in (b, q, t))

    report = {}
    for row in "012":
        pure = output(row, (0, 0, 0))
        source = tuple(value[2] for value in pure)
        sign = 1 if row == "0" else -1
        expected_source = (Q(1, 16), 0, 0) if row == "2" else (Q(1, 64), Q(3, 16), Q(sign, 4))
        assert source == expected_source
        columns = []
        for index in range(3):
            changed = output(row, tuple(int(axis == index) for axis in range(3)))
            assert all(a[:3] == b[:3] for a, b in zip(changed, pure, strict=True))
            columns.append(tuple(a[3]-b[3] for a, b in zip(changed, pure, strict=True)))
        expected = ([(Q(1, 2), 0, 0), (0, 0, 0), (0, 0, 0)] if row == "2" else
                    [(Q(1, 4), 0, 0), (0, Q(1, 2), Q(sign, 2)), (0, Q(sign, 4), Q(1, 2))])
        assert columns == expected
        report[row] = dict(source=source, jacobian_columns=columns)
    return report


def loss_certificate(archived, bank):
    pure, phase = check_jets(SUFFIX)
    assert SUFFIX == archived["strict_reference"] and len(SUFFIX) == 56
    assert pure[:58] == tuple(map(Q, archived["P57_low_to_high"]))
    assert phase == tuple(map(Q, archived["Y29_low_to_high"]))
    assert phase[:29] == PHASE_JET and not any(phase[:3])
    parent, parent_phase, parent_target = critical(SUFFIX[1:], 58)
    assert parent_phase == phase
    parent_mixed = matched_loss(SUFFIX[1:], parent_target, 58, (Q(1, 64), Q(3, 16), -Q(1, 4)))
    assert parent_mixed[:58] == pure[:58]
    assert parent_mixed[57]-parent[57] == Q(1, 2**114)
    _, _, target = critical(SUFFIX, 58)
    depth56_mixed = matched_loss(SUFFIX, target, 58, (Q(1, 64), Q(3, 16), Q(1, 4)))
    prepended, prepend_phase = check_jets("0" + SUFFIX)
    assert prepend_phase == phase
    assert depth56_mixed == prepended and prepended[:58] == pure[:58]
    assert prepended[58]-pure[58] == Q(1, 2**116)

    phase_probes = []
    for degree, offset in product((28, 29), (-1, 1)):
        shifted = target + Series(tuple(offset * int(i == degree) for i in range(30)), 1)
        offset_loss = matched_loss(SUFFIX, shifted, 58)
        assert offset_loss[:2*degree] == pure[:2*degree]
        assert offset_loss[2*degree]-pure[2*degree] == Q(1, 8)
        phase_probes.append(dict(y_offset_degree=degree, y_offset_coefficient=offset,
                                 first_loss_gap_degree=2*degree, first_loss_gap=Q(1, 8)))

    analytic_constants()
    assert Q(3, 32)+112*RADIUS < Q(1, 8) and 112*RADIUS < Q(1, 32)
    assert Q(2, 32)/(1-Q(1, 32)**2) < Q(1, 8)
    curvature = (1+32768*RADIUS**2)/4 + (Q(1, 32)+512*RADIUS**2)/2
    assert curvature < 1
    caps = physical_constants(pure[:58])
    assert EPS/2+56*BOX < EPS and 3*BOX < EPS
    assert 112*BOX < Q(1, 2) and 2+112*BOX < 3

    assert bank["guard_rows"] == 29 and bank["tile_slots"] == 2**23
    assert bank["phase_tracking_order"] == 32 and bank["step_order_at_fixed_radius"] == 29
    assert Q(bank["span_order"]) == Q(83, 3) < 28
    assert bank["minimum_radius_lower_bound"] == 2**28
    radius, width = bank["minimum_radius_lower_bound"], bank["tile_slots"]
    assert radius*radius > 12*width*(2*radius+1)
    assert Q(bank["necessary_defect_upper_bound"]) == Q(1, 2**42)

    return dict(C57=pure[57], P57_low_to_high=pure[:58], Y28_low_to_high=phase[:29],
                Y29_low_to_high=phase, pure_C58=pure[58], equal_phase_physical_C58=prepended[58],
                phase_probes=phase_probes, phase_target="Y28 - eta^29",
                physical_mass_maps=leading_mass_maps(),
                depth55_physical_correction_degree57=Q(1, 2**114),
                depth56_physical_correction_degree58=Q(1, 2**116),
                critical_phase_tail_coefficient=RADIUS**-29/4, curvature_bound=curvature,
                critical_loss_tail_coefficient=6*RADIUS**-58,
                physical_transfer_bound_coefficient=9*3**56,
                physical_transfer_derivative_caps=caps["row_derivative_caps"])


def main():
    archived = json.loads((RANKING / "certificate.json").read_bytes())
    prior_positive = json.loads((RANKING / "inputs/c56-positive/certificate.json").read_bytes())
    bank = prior_positive["bank23"]
    native = native_model()
    report = dict(model_revision=REVISION,
                  native=native_certificate(native, archived["native_attachments"]["strict_degree57_attachment"]),
                  counts=count_certificate(native),
                  bank23={key: bank[key] for key in ("tanh_anchor_interval", "tile_slots",
                                                     "tile_bit_sha256_U_V", "guard_rows",
                                                     "phase_tracking_order", "span_order",
                                                     "step_order_at_fixed_radius",
                                                     "minimum_radius_lower_bound",
                                                     "necessary_defect_upper_bound")},
                  loss=loss_certificate(archived["suffix_ranking"], bank))
    print(json.dumps(report, default=str, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
