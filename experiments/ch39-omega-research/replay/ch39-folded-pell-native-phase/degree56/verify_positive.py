"""Exact arithmetic for the native attachment, bank 23, and degree-56 transfer."""

from collections import Counter
from contextlib import chdir
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import comb, factorial

from select_c56 import ATTACHMENT, HERE, I2, Interval, Native, PHASE_JET, phase_enclosure, select
from inputs.model import bounds
from inputs.model.r623_audit import counts_at, lag, log_interval
from trace_chart import Series, differentiate, walk
from phase52 import A, F, J, MODEL, MEDIUM, SPLIT, SLOTS, axes, cross, next_polynomial, polynomial_value

ORDER = 23
WIDTH = 2**ORDER
MIN_RADIUS = 32 * WIDTH
ANCHOR = Q(-1959, 10000), Q(-1958, 10000)
SUFFIX = "0" + "10" * 26 + "21"
SLOTS7 = (A * 29 + F * 32 + A * 7, A * 7 + F * 32 + A * 29)


def native_certificate():
    pinned = (MODEL / "pinned.lean").read_bytes()
    assert sha256(pinned).hexdigest() == "5f36daf71d2d4159c4a7863e8293ce9ccf014599f52e733def01335cb22fc2f7"
    native = Native(pinned.decode())
    frame, rows = native.trace(ATTACHMENT)
    assert len(rows) == 59 and rows == "00000" + "10" * 26 + "21"
    assert rows[-55:] == SUFFIX and rows[-56] == "0"
    assert frame in native.positive and lag(rows) == -47
    assert native.trace(ATTACHMENT[:4])[1] == "0000"

    primitives = (A, F, J, SPLIT, *MEDIUM)
    for word, expected in zip(primitives, ("00", "10", "2200", "2020", "00100010", "00001010"), strict=True):
        assert native.trace(word) == (I2, expected)
    cluster, head = native.trace([11])
    assert head == "2" and native.trace(A, cluster) == (cluster, "22")
    assert native.trace([16], cluster) == (I2, "0")

    pool = (*sum(SLOTS.values(), ()), *SLOTS7)
    slot_traces = {}
    for slot in pool:
        slot_end, slot_rows = native.trace(slot)
        assert slot_end == I2 and Counter(slot_rows) == {"0": 104, "1": 32}
        assert lag(slot_rows) == 8
        assert native.trace(slot + ATTACHMENT[:4])[1].endswith("0" * 9)
        slot_traces[slot] = slot_rows
    for left, right in product(pool, repeat=2):
        seam_frame, seam_rows = native.trace(left + right[:4])
        assert seam_frame == I2 and seam_rows.endswith("0" * 9)
    for left, right in product(MEDIUM, pool):
        seam_frame, seam_rows = native.trace(left + right[:2])
        assert seam_frame == I2 and seam_rows.endswith("01000")

    guard_lengths = []
    for left, right in product(SLOTS7, repeat=2):
        seam_frame, seam_rows = native.trace(left + right[:14])
        assert seam_frame == I2
        guard_lengths.append(len(seam_rows) - len(seam_rows.rstrip("0")))
    assert min(guard_lengths) == 29
    old_axes = axes("0" * 9 + slot_traces[SLOTS[2][0]][4:] + "0" * 4)
    for slot in SLOTS7:
        mixed_axes = axes("0" * 9 + slot_traces[slot][4:] + "0" * 4)
        assert all(degree == 5 for degree, _ in cross(old_axes, mixed_axes))
    slot_axes = [axes("0" * 29 + slot_traces[w][14:] + "0" * 14) for w in SLOTS7]
    assert cross(*slot_axes) == {(5, 1): Q(176), (5, 2): Q(-176)}

    chronology = []
    state = I2
    for address in ATTACHMENT:
        state, label = native.trace([address], state)
        chronology.append(dict(address=address, row=label, doubled_frame=state))
    phase160 = phase_enclosure(rows, Interval(Q(1, 137)), 160)
    phase192 = phase_enclosure(rows, Interval(Q(1, 137)), 192)
    assert phase160.lower <= phase192.lower <= phase192.upper <= phase160.upper
    assert phase192.upper - phase192.lower < Q(1, 2**58)
    # Exercise the finite search with a synthetic target and a cap of 59.
    # The small-defect asymptotic guarantee uses the actual PHASE_JET.
    smoke_eta = Q(103, 200)
    smoke_phase = phase_enclosure(rows, Interval(smoke_eta), 192)
    assert smoke_phase.upper - smoke_phase.lower < smoke_eta**29 / 2
    smoke_target = (smoke_phase.lower + smoke_phase.upper) / 2 + smoke_eta**29
    assert Q(153, 5) // smoke_eta == 59
    assert select(lambda _: (smoke_eta, smoke_eta), native, (smoke_target,)) == ATTACHMENT
    return dict(addresses=list(ATTACHMENT), length=len(rows), rows=rows, suffix=SUFFIX,
                preceding_row=rows[-56], pullback="+B", doubled_frame=frame, lag=-47,
                chronology=chronology, guard_lengths_UU_UV_VU_VV=guard_lengths,
                U0_addresses=list(SLOTS7[0]), V0_addresses=list(SLOTS7[1]),
                U0_rows=slot_traces[SLOTS7[0]], V0_rows=slot_traces[SLOTS7[1]],
                cross_axis_eta5="176*r*(1-r)", base_gain="44*sech(x)^2",
                interval_smoke_test_at_1_over_137="nested 160/192-bit enclosures, width < 2^-58",
                selector_smoke_test="eta=103/200, synthetic target, attachment selected at cap 59")


def bank_certificate():
    bank19 = json.loads((MODEL.parent / "prior/bank19.json").read_bytes())
    earlier = [tuple(map(Q, interval)) for interval in bank19["other_interior_anchor_intervals"]]
    earlier += [tuple(map(Q, bank19["anchor_tanh_interval"])),
                (Q(-1119, 10000), Q(-1118, 10000)),
                (Q(-2127, 10000), Q(-2126, 10000)),
                (Q(-1026, 10000), Q(-1025, 10000))]
    lo, hi = ANCHOR
    assert -Q(3, 4) < lo < hi < 0 and all(end < lo or hi < start for start, end in earlier)
    poly = (1,)
    for _ in range(ORDER):
        poly = next_polynomial(poly)
    next_poly = next_polynomial(poly)
    left, right = (polynomial_value(poly, endpoint) for endpoint in ANCHOR)
    upper = sum(max(c * lo**i, c * hi**i) for i, c in enumerate(next_poly))
    assert left > 0 > right and upper < 0
    # Coefficients in a formal variable Z-1.
    translated = [1] + [0] * ORDER
    u, v = b"\x00", b"\x01"
    for level in range(ORDER):
        factor = [0] + [-comb(2**level, j) for j in range(1, ORDER + 1)]
        translated = [sum(translated[j] * factor[i-j] for j in range(i+1)) for i in range(ORDER+1)]
        u, v = u + v, v + u
    assert translated == [0] * ORDER + [-2**253]
    assert len(u) == len(v) == WIDTH and u.count(0) == v.count(0) == WIDTH // 2
    assert MIN_RADIUS * (MIN_RADIUS - 24 * WIDTH) > 12 * WIDTH
    assert MIN_RADIUS >= 2 * WIDTH + 4
    assert Q(29) - Q(4, 3) == Q(83, 3) < 28 < 29 < 32
    return dict(tanh_anchor_interval=ANCHOR, earlier_tanh_anchor_intervals=earlier,
                L23_low_to_high=poly, L24_low_to_high=next_poly,
                L23_endpoint_values=(left, right), L24_interval_upper_bound=upper,
                upward_switch="U23 to V23", tile_slots=WIDTH, tile_addresses=136*WIDTH,
                tile_bit_sha256_U_V=[sha256(bits).hexdigest() for bits in (u, v)],
                first_nonzero_signed_moment=-2**253 * factorial(ORDER),
                guard_rows=29, phase_tracking_order=32, span_order=Q(83, 3), step_order_at_fixed_radius=29,
                minimum_radius_lower_bound=MIN_RADIUS, necessary_defect_upper_bound=Q(1, 2**42))


def count_certificate():
    count = counts_at
    Hlo, Hhi = log_interval(Q(4, 3), 40)
    assert Hhi < Q(3, 10)
    assert Q(15, 2) * Q(1, 15) == Q(1, 2)
    threshold = Q(1, 136**6)
    probes = []
    for eta in (Q(1, 137), Q(1, 509), threshold-threshold**2, threshold,
                threshold+threshold**2, Q(1, 2**60)):
        record = count(eta, 58, 1)
        old = count(eta, 56, 1)
        n, m, p = record["n"], record["m"], len(record["odd_clusters"])
        assert (n, m) == (old["n"], old["m"])
        assert n % 2 == 1 and record["free_side_rows"] == old["free_side_rows"] - 2
        assert record["free_side_rows"] == n-m-72-p-8*record["N"]-136*record["K"]
        assert sum(record["odd_clusters"]) + 6 + 1 == m
        assert (sum(b+1 for b in record["odd_clusters"]) + 20 + record["free_side_rows"]
                + 8*record["N"] + 136*record["K"] + 59) == n
        assert n * eta < 30 + 2 * Hlo - eta/2 < Q(153, 5) < Q(92, 3)
        probes.append(dict(record, n_times_eta=n*eta))
    for key in ("N", "K", "B0"):
        assert probes[2][key] == probes[3][key] == probes[4][key] + 1
    assert probes[-1]["B0"] > MIN_RADIUS
    assert Q(16, 51) - Q(17, 64) == Q(157, 3264)
    return dict(probes=probes, H_enclosure=(Hlo, Hhi), free_side_rows="n-m-72-p-8*N-136*K",
                duration_bound="n*eta <= 30+2*log(4/3)-eta/2 < 153/5 < 92/3",
                coarse_lag="2*h-4*j+8+g+8*K-47", fine_margin=Q(157, 3264))


def loss_certificate():
    archived = json.loads((HERE / "inputs/split.json").read_bytes())
    size = 29
    inlet = Series.constant(0, 1)
    while len(inlet.coefficients) < size:
        inlet = inlet.resize(min(size, 2 * len(inlet.coefficients)))
        _, loss = differentiate(SUFFIX, inlet)
        assert loss.curvature.values()[0] == 4
        inlet -= loss.slope / loss.curvature
    terminal, loss = differentiate(SUFFIX, inlet)
    assert not any(loss.slope.values()) and terminal.slope.values()[0] == 2
    one = Series.constant(1, size)
    phase = ((one + terminal.value) / (one - terminal.value)).log_unit()
    poly = walk(SUFFIX, inlet.resize(57))[1].values()
    assert phase == PHASE_JET and all(c == 0 for c in phase[:3])
    assert phase[27] == Q(9883341900212854715607706715, 3 * 2**75)
    assert phase[28] == Q(164976090449987497312577313701, 7 * 2**77)
    prior = json.loads((HERE.parent / "degree55/expected.json").read_bytes())
    assert poly[:56] == tuple(map(Q, prior["P55_low_to_high"]))
    assert archived["frontier"]["winner"] == SUFFIX
    assert poly == tuple(map(Q, archived["frontier"]["P56_low_to_high"]))
    assert poly[56] == Q(1009562959110155735772433223231972141748200098035491811826114410835, 2**164)

    R, eps, eta = Q(1, 2**16), Q(1, 2**12), Q(1, 2**19)
    with chdir(MODEL):
        caps = bounds.derivative_enclosures(eta, eps)
    depth = len(SUFFIX)
    assert Q(3, 32) + 2*depth*R < Q(1, 8) and 2*depth*R < Q(1, 32)
    assert 5*R < Q(1, 2) and 512*R**2 < Q(1, 64)
    assert eps/2 + depth*eta < eps and 3*eta < eps
    assert 2*depth*eta < Q(1, 2) and 2 + 2*depth*eta < 3
    z = Q(1, 32)
    assert 2*z / (1-z*z) < Q(1, 8)
    curvature = (1 + 32768*R**2)/4 + (z + 512*R**2)/2
    assert curvature < 1
    return dict(P56_low_to_high=poly, C56=poly[56], Y28_low_to_high=phase, a28=phase[28],
                complex_radius=R, real_row_box_limit=eta, derivative_caps=caps,
                curvature_upper_bound=curvature, physical_error_constant=9*3**depth,
                taylor_error_constant=6*R**-57, phase_tail_constant=R**-29/4)


def main():
    certificate = dict(native=native_certificate(), bank23=bank_certificate(),
                       counts=count_certificate(), loss=loss_certificate())
    print(json.dumps(certificate, default=str, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
