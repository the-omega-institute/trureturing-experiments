"""Derive and check the physical degree-55 witness in the unit-trace chart."""

from collections import defaultdict
from contextlib import chdir
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import factorial
from pathlib import Path
import sys

from replay_evidence import SOURCES, R650, R651

R649 = SOURCES / "sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive"
sys.path.insert(0, str(R649))

from inputs.model import bounds, r623_audit
from inputs.model.u1_chart import Jet, Series

MODEL = R649 / "inputs/model"
PARENT = "0" + "10" * 25 + "21"
SUFFIX = "0" + PARENT
REFLECT = str.maketrans("01", "10")
RationalSeries = r623_audit.Series


def row_step(row, state, eta, one, half):
    p, q, u, v, t = state
    keep = one - eta
    if row == "2":
        v, t = keep * v, keep * t
    else:
        sign = 1 if row == "0" else -1
        sheet = half * eta * (p - q)
        axis = half * eta * (v - t.scale(sign))
        p, q = p - sheet, q + sheet
        u, v, t = keep * u, v - axis, t + axis.scale(sign)
    plus = p * p + half * (u * u + v * v)
    minus = q * q + half * t * t
    inv = one / (plus + minus)
    return plus * inv, minus * inv, p * u * inv.scale(2), p * v * inv.scale(2), q * t * inv.scale(2)


def walk(rows, inlet, masses=None):
    base = inlet.value if isinstance(inlet, Jet) else inlet
    if isinstance(base, RationalSeries):
        size = len(base)
        zero, one, half, eta = (RationalSeries.from_q(values, size)
                                for values in ((), (1,), (Q(1, 2),), (0, 1)))
    else:
        size = len(base.coefficients)
        zero, one = (Series.constant(i, size) for i in (0, 1))
        half = one.scale(1, 1)
        eta = Series(tuple(int(i == 1) for i in range(size)))
    if isinstance(inlet, Jet):
        one, half, eta = (Jet(value, zero, zero) for value in (one, half, eta))
        zero = Jet(zero, zero, zero)
    square = inlet * inlet
    p, q, t = one, zero, zero
    a = (one - square) / (one + square)
    d = inlet.scale(2) / (one + square)
    if masses is not None:
        b, q, t = ((eta * eta).scale(value) for value in masses)
        p = one - q
        radius = p - b.scale(2)
        a, d = radius * a, radius * d
    state = p, q, a - d, a + d, t
    for row in rows:
        state = row_step(row, state, eta, one, half)
    _, _, u, v, _ = state
    return (v - u) / (v + u), one - half * (u + v)


def differentiate(rows, inlet, masses=None):
    size = len(inlet.coefficients)
    varied = Jet(inlet, Series.constant(1, size), Series.constant(0, size))
    return walk(rows, varied, masses)


def stationary(rows):
    inlet = Series.constant(0, 1)
    while len(inlet.coefficients) < 28:
        inlet = inlet.resize(min(28, 2 * len(inlet.coefficients)))
        _, loss = differentiate(rows, inlet)
        assert loss.curvature.values()[0] == 4
        inlet -= loss.slope / loss.curvature
    terminal, jet = differentiate(rows, inlet)
    assert all(v == 0 for v in jet.slope.values())
    assert terminal.slope.values()[0] == 2
    one = Series.constant(1, 28)
    phase = ((one + terminal.value) / (one - terminal.value)).log_unit()
    return inlet, terminal.value, walk(rows, inlet.resize(56))[1].values(), phase


def phase_controls(rows, inlet, loss, phase):
    a = phase[27]
    old = Q(9883341900212854715607706715, 2**76)
    result = {}
    for label, coefficient in (("corrected", a), ("old_denominator", old), ("omitted", Q(0))):
        shift = coefficient - a
        # At eta=0, y=4u+O(u^3). A shift at order 27 needs only this slope.
        changed = list(inlet.resize(55).values())
        changed[27] += shift / 4
        end_z, actual = walk(rows, RationalSeries.from_q(changed, 55))
        expected_z = list(r623_audit.tanh_half(phase, 28).values())
        expected_z[27] += shift / 2
        assert end_z.values()[:28] == tuple(expected_z)
        gap = shift**2 / 8
        exact = actual.values()
        assert exact[:54] == loss[:54] and exact[54] - loss[54] == gap
        result[label] = {"y27": coefficient, "degree54_excess": gap, "degree54_loss": exact[54]}
    return result


def prefix_control(rows, target, reference):
    # A physical inlet with b=eta², q=eta², T=eta² in the invariant box.
    # Its terminal z agrees with the stationary reference modulo eta^28.
    masses = (1, 1, 1)
    inlet = Series.constant(0, 1)
    while len(inlet.coefficients) < 28:
        size = min(28, 2 * len(inlet.coefficients))
        inlet = inlet.resize(size)
        z, _ = differentiate(rows, inlet, masses)
        inlet += (target.resize(size) - z.value) / z.slope
    phase, loss = walk(rows, inlet, masses)
    assert phase.values() == target.values()
    physical_loss = walk(rows, inlet.resize(56), masses)[1].values()
    differences = tuple(a - b for a, b in zip(physical_loss, reference, strict=True))
    return {"incoming_mass_divided_by_eta_squared": masses,
            "loss_difference_low_to_high": differences}


def exact_coefficients():
    p54 = json.loads((SOURCES / R650 / "c54-positive/coefficients.json").read_bytes())
    u54 = json.loads((SOURCES / R650 / "c54-uniform/coefficients.json").read_bytes())
    old = json.loads((SOURCES / R651 / "c55-positive/replay/c55-positive/stdout").read_bytes())
    alternate = "1" + PARENT[1:]
    branches = {rows: stationary(rows)
                for rows in (PARENT, alternate,
                             *(label + parent for parent in (PARENT, alternate) for label in "012"),
                             SUFFIX.translate(REFLECT))}
    inlet, terminal, loss, phase = branches[SUFFIX]
    assert phase[27] == Q(9883341900212854715607706715, 3 * 2**75)
    assert loss[:55] == tuple(map(Q, p54["exact"]["P54_low_to_high"]))
    assert loss[:55] == tuple(map(Q, u54["P54_low_to_high"]))
    assert phase == tuple(map(Q, p54["exact"]["Y27_low_to_high"]))
    assert phase == tuple(map(Q, u54["exact_rank"]["critical_Y27_low_to_high"]))
    assert loss == tuple(map(Q, old["exact"]["P55_low_to_high"]))
    assert phase == tuple(map(Q, old["exact"]["Y27_low_to_high"]))
    assert all(branch[-1] == phase and branch[-2][:55] == loss[:55] for branch in branches.values())
    assert branches[SUFFIX.translate(REFLECT)][-2] == loss
    parent_gap = branches[alternate][-2][55] - branches[PARENT][-2][55]
    assert parent_gap == Q(83886077, 2**106)
    classes = defaultdict(list)
    for rows, (_, _, jet, _) in branches.items():
        if len(rows) == 54 and rows.endswith("1"):
            gap = jet[55] - branches[rows[1:]][-2][55]
            assert gap == Q(4 if rows[0] == "2" else 1, 2**110)
            classes[jet[55] - loss[55]].extend((rows, rows.translate(REFLECT)))
    groups = [{"gap": str(gap), "rows": sorted(classes[gap])} for gap in sorted(classes)]
    assert groups == old["exact"]["degree55_classes"]
    for rows, (_, _, jet, y) in branches.items():
        if len(rows) == 53:
            assert jet == tuple(map(Q, u54["exact_rank"]["ending1_jets_degree55"][rows]))
        elif rows.endswith("1"):
            assert jet == tuple(map(Q, old["exact"]["ending1_branches"][rows]["loss"]))
            assert y == tuple(map(Q, old["exact"]["ending1_branches"][rows]["phase"]))
    controls = phase_controls(SUFFIX, inlet, loss, phase)
    physical = prefix_control(SUFFIX, terminal, loss)
    assert not any(physical["loss_difference_low_to_high"])
    parent_physical = prefix_control(PARENT, branches[PARENT][1], branches[PARENT][2])
    assert not any(parent_physical["loss_difference_low_to_high"][:55])
    assert parent_physical["loss_difference_low_to_high"][55] > 0
    return {"P55_low_to_high": loss, "Y27_low_to_high": phase, "C54": loss[54], "C55": loss[55],
            "parent_gap_degree55": parent_gap, "degree55_classes": groups,
            "terminal_phase_controls": controls,
            "depth54_physical_mass_control": physical, "depth53_physical_mass_control": parent_physical}


def log_bracket(value, terms=40):
    t = (value - 1) / (value + 1)
    assert 0 < t < 1
    lo = 2 * sum(t**i / i for i in range(1, 2 * terms, 2))
    return lo, lo + 2 * t**(2 * terms + 1) / ((2 * terms + 1) * (1 - t * t))


def exact_counts(eta):
    Hlo, Hhi = log_bracket(Q(4, 3))
    lo, hi = log_bracket((1 - eta / 2) / (1 - eta))
    dlo, dhi = log_bracket(1 + eta**2 / (4 * (1 - eta)))
    cell = Hlo // hi
    assert cell == Hhi // lo and cell > 4
    Xlo, Xhi = (Hlo + (4 - cell) * hi) / dhi, (Hhi + (4 - cell) * lo) / dlo
    k = Xlo // 1
    assert k == Xhi // 1
    m = k + (57 - cell - k) % 2
    n = cell - 4 + 3 * m
    N, K = Q(5, 8) // eta, Q(1, 68) // eta
    clusters = [m - 7] if (m - 7) % 2 else [1, m - 8]
    two_h = n - m - 70 - len(clusters) - 8 * N - 136 * K
    B = 0
    upper = 1
    while upper**3 * eta**2 <= 1:
        upper *= 2
    while upper - B > 1:
        center = (upper + B) // 2
        if center**3 * eta**2 <= 1:
            B = center
        else:
            upper = center
    assert all(b > 0 and b % 2 for b in clusters) and two_h >= 0 and two_h % 2 == 0
    block_length = sum(b + 1 for b in clusters) + 20 + two_h + 8 * N + 136 * K + 57
    assert block_length == n and sum(clusters) + 6 + 1 == m
    assert n * eta <= 30 + 2 * Hlo - eta / 2 < Q(153, 5) < Q(92, 3)
    assert max(abs(m - Xlo), abs(m - Xhi)) <= 1
    return {"eta": eta, "Q": cell, "k": k, "m": m, "n": n, "N": N, "K": K, "B0": B,
            "free_side_rows": two_h, "odd_clusters": clusters, "n_times_eta": n * eta}


def native_and_counts():
    data = (MODEL / "pinned.lean").read_bytes()
    native = r623_audit.Native(data.decode())
    A, F = bytes([0, 10]), bytes([1, 26])
    attachment = A + bytes([0] * 3 + [8] * 50 + [1, 37])
    ident = r623_audit.I2
    terminal, rows = native.trace(attachment, ident)
    assert rows == "00000" + "10" * 25 + "21" and rows[-54:] == SUFFIX
    assert r623_audit.congruence(terminal, native.reader) == tuple(4 * x for x in native.reader)
    blocks = (A, F, bytes([8, 0, 1, 58]), bytes([11, 16, 11, 16]), A + F + A + F, A * 2 + F * 2)
    for block, trace in zip(blocks, ("00", "10", "2200", "2020", "00100010", "00001010"), strict=True):
        assert native.trace(block) == (ident, trace)
    cluster, lead = native.trace(bytes([11]))
    assert lead == "2" and native.trace(A, cluster) == (cluster, "22")
    assert native.trace(bytes([16]), cluster) == (ident, "0")
    slots = [(A * (36 - a) + F * 32 + A * a, A * a + F * 32 + A * (36 - a))
             for a in range(2, 7)]
    for slot in sum(slots, ()):
        end, trace = native.trace(slot)
        assert end == ident and len(trace) == 136 and trace.count("1") == 32
        assert native.trace(slot + attachment[:4])[1].endswith("0" * 9)
    for left, right in product(slots[-1], repeat=2):
        end, trace = native.trace(left + right[:12])
        assert end == ident and trace.endswith("0" * 25)
    threshold = Q(1, 136**6)
    probes = [exact_counts(eta) for eta in
              (Q(1, 137), Q(1, 509), threshold - threshold**2, threshold, threshold + threshold**2)]
    for field in ("N", "K", "B0"):
        assert probes[2][field] == probes[3][field] == probes[4][field] + 1
    p54 = json.loads((SOURCES / R650 / "c54-positive/coefficients.json").read_bytes())
    for probe, prior in zip(probes, p54["native"]["count_probes"], strict=True):
        assert {key: str(probe[key]) for key in prior} == {key: str(x) for key, x in prior.items()}
    Hlo, Hhi = log_bracket(Q(4, 3))
    assert Hhi < Q(3, 10) and Q(15, 2) * Q(1, 15) == Q(1, 2)
    chronology = []
    frame = ident
    for address in attachment:
        frame, label = native.trace([address], frame)
        chronology.append({"address": address, "row": label, "doubled_product": list(frame)})
    assert chronology == p54["native"]["attachment_chronology"]
    return {"pinned_sha256": sha256(data).hexdigest(), "addresses": list(attachment),
            "rows": rows, "matched_suffix": SUFFIX, "doubled_product": terminal,
            "pullback": "+B", "chronology": chronology, "lag": r623_audit.lag(rows),
            "duration_bound": "n*eta <= 30+2*log(4/3)-eta/2 < 153/5 < 92/3 for 0<eta<=1/16",
            "log_4_over_3_enclosure": (Hlo, Hhi), "count_probes": probes}


def bank_and_transfer():
    poly = [1]
    for _ in range(23):
        next_poly = [0] * (len(poly) + 1)
        for i, a in enumerate(poly):
            if i:
                next_poly[i - 1] += i * a
            next_poly[i + 1] -= (i + 2) * a
        prior_poly, poly = poly, next_poly
    lo, hi = Q(-1026, 10000), Q(-1025, 10000)
    at = lambda value: sum(a * value**i for i, a in enumerate(prior_poly))
    upper = sum(max(a * lo**i, a * hi**i) for i, a in enumerate(poly))
    assert at(lo) > 0 > at(hi) and upper < 0
    M = 2**22
    cutoff = 32 * M
    assert cutoff * (cutoff - 24 * M) > 12 * M
    assert Q(28) - Q(4, 3) < 27 < 28
    R, eta, eps = Q(1, 2**16), Q(1, 2**19), Q(1, 2**12)
    with chdir(MODEL):
        caps = bounds.derivative_enclosures(eta, eps)
    L = 54
    assert Q(3, 32) + 2 * L * R < Q(1, 8) and 2 * L * R < Q(1, 32)
    assert 5 * R < Q(1, 2) and 512 * R**2 < Q(1, 64)
    assert eps / 2 + L * eta < eps and 3 * eta < eps
    assert 2 * L * eta < Q(1, 2) and 2 + 2 * L * eta < 3
    critical_z = Q(1, 32)
    assert 2 * critical_z / (1 - critical_z**2) < Q(1, 8)
    curvature = (1 + 32768 * R**2) / 4 + (critical_z + 512 * R**2) / 2
    assert curvature < 1
    return {"bank22": {"anchor_tanh_interval": (lo, hi), "L22_at_endpoints": (at(lo), at(hi)),
                       "L23_interval_upper_bound": upper, "switch": "V22 to U22",
                       "first_nonzero_signed_moment": 2**231 * factorial(22),
                       "guard_rows": 25, "phase_tracking_error_order": 28,
                       "initial_span_order": Q(80, 3), "minimum_radius_lower_bound": cutoff,
                       "necessary_eta_squared_upper_bound": Q(1, cutoff**3)},
            "transfer": {"R": R, "real_row_box_limit": eta, "derivative_caps": caps,
                         "curvature_upper_bound": curvature, "depth": L,
                         "physical_loss_error_coefficient": 9 * 3**L,
                         "taylor_loss_error_coefficient": 6 * R**-56,
                         "phase_tail_coefficient": Q(1, 4) * R**-28}}


def main():
    result = {"native": native_and_counts(), **bank_and_transfer(), "exact": exact_coefficients()}
    print(json.dumps(result, default=str, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
