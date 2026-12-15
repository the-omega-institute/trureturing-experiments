"""Exact coefficient, native attachment, and phase-bank certificate for C54."""

from contextlib import chdir
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import comb, factorial
from pathlib import Path
import sys


TARGET = Path(__file__).resolve().parent
POSITIVE = TARGET / 'inputs/positive'
UNIFORM = TARGET / 'inputs/uniform'
sys.path.insert(0, str(POSITIVE))

from exact52 import REFLECT, stationary, trajectory
from inputs.model import bounds, u1_chart
from phase52 import (
    A, ANCHOR20, ANCHOR21, I2, MODEL, SLOTS, Native, check_gates, chronological,
    congruence, counts_at, lag, next_polynomial, phase_jets, polynomial_value,
)


STRICT = '10' * 25 + '21'
TIED = '0' + STRICT[1:]
ATTACHMENT = A + bytes([0] * 3 + [8] * 50 + [1, 37])
SUFFIX = '0' + STRICT


def coefficients():
    positive = json.loads((POSITIVE / 'coefficients.json').read_bytes())
    uniform = json.loads((UNIFORM / 'coefficients.json').read_bytes())
    p53 = tuple(map(Q, positive['P53_low_to_high']))
    assert p53 == tuple(map(Q, uniform['P53_low_to_high']))
    assert p53[-1] == Q(-28084286621780397499035815512965555072156035835819386004971721, 2**155)
    assert set(positive['C53_classes'][0]['rows']) == {
        STRICT, TIED, STRICT.translate(REFLECT), TIED.translate(REFLECT),
    }

    branches = {}
    for rows in (STRICT, TIED, *(side + parent for parent in (STRICT, TIED) for side in '012')):
        inlet, phase = stationary(rows, 28)
        loss = trajectory(rows, inlet.resize(55))[1].values()
        ratio, projective_phase = u1_chart.stationary(rows, 28)
        projective_loss = u1_chart.propagate(rows, ratio.resize(55))[1].values()
        assert (loss, phase) == (projective_loss, projective_phase)
        assert loss[:54] == p53
        branches[rows] = {'critical_loss': loss, 'critical_phase': phase}

    losses = {rows: branch['critical_loss'][-1] for rows, branch in branches.items()}
    assert losses[STRICT] == Q(uniform['exact_rank']['strict_degree54_coefficient'])
    tie_gap = Q(67108861, 2**104)
    assert losses[TIED] - losses[STRICT] == tie_gap
    side_increment = Q(1, 2**108)
    for parent in (STRICT, TIED):
        for side in '012':
            assert losses[side + parent] - losses[parent] == (4 if side == '2' else 1) * side_increment
    c54 = losses[SUFFIX]
    assert [rows for rows in sorted(losses) if len(rows) == 53 and losses[rows] == c54] == [
        '0' + STRICT, '1' + STRICT,
    ]
    phase = branches[SUFFIX]['critical_phase']
    assert phase[:27] == tuple(map(Q, positive['Y26_low_to_high']))
    assert phase == tuple(map(Q, positive['Y27_strict_low_to_high']))
    assert phase[27] == Q(9883341900212854715607706715, 3*2**75)
    return {
        'C53': p53[-1], 'C54': c54, 'C54_numerator': c54.numerator,
        'C54_denominator_power_of_two': c54.denominator.bit_length() - 1,
        'P54_low_to_high': p53 + (c54,), 'Y27_low_to_high': phase,
        'strict_depth52_C54': losses[STRICT], 'physical_prepend_increment': side_increment,
        'depth52_tie_gap_degree54': tie_gap, 'ending1_branches': branches,
    }


def gate_and_counts():
    pinned = (MODEL / 'pinned.lean').read_bytes()
    assert sha256(pinned).hexdigest() == '5f36daf71d2d4159c4a7863e8293ce9ccf014599f52e733def01335cb22fc2f7'
    model = Native(pinned.decode())
    traces, inherited = check_gates(model)
    end, rows = model.trace(ATTACHMENT)
    assert len(rows) == 57 and rows == '00000' + STRICT
    assert rows[-53:] == SUFFIX and rows.count('2') == 1 and lag(rows) == -45
    assert congruence(end, model.reader) == tuple(4 * b for b in model.reader)
    assert end == inherited['terminal_product']
    head_end, head = model.trace(ATTACHMENT[:4])
    assert head == '0000'
    for slot in traces:
        seam_end, seam = model.trace(slot + ATTACHMENT[:4])
        assert seam_end == head_end and seam.endswith('0' * 9)
    for left, right in product(SLOTS[6], repeat=2):
        seam_end, seam = model.trace(left + right[:12])
        assert seam_end == I2 and seam.endswith('0' * 25)
    jets = phase_jets(traces)
    assert jets['deep_eta5_sech2'] == 48

    eta0 = Q(1, 136**6)
    probes = [counts_at(eta, 56, 1) for eta in (Q(1, 137), Q(1, 509), eta0-eta0**2, eta0, eta0+eta0**2)]
    for key in ('N', 'K', 'B0'):
        assert probes[2][key] == probes[3][key] == probes[4][key] + 1
    for probe in probes:
        assert probe['n'] * Q(probe['eta']) < Q(92, 3) and probe['n'] % 2 == 1
        assert probe['free_side_rows'] == counts_at(Q(probe['eta']), 54, 1)['free_side_rows'] - 2
    return {
        'pinned_source_sha256': sha256(pinned).hexdigest(), 'states': len(model.edges),
        'addressed_transitions': sum(map(len, model.edges.values())),
        'attachment_addresses': list(ATTACHMENT), 'attachment_rows': rows,
        'attachment_lag': lag(rows), 'matched_suffix': SUFFIX,
        'doubled_product': end, 'normalized_pullback': model.reader,
        'attachment_chronology': chronological(model, ATTACHMENT), 'count_probes': probes,
    }


def bank22():
    order = 22
    lo, hi = Q(-1026, 10000), Q(-1025, 10000)
    prior = json.loads((MODEL.parent / 'prior/bank19.json').read_bytes())
    earlier = [tuple(map(Q, interval)) for interval in prior['other_interior_anchor_intervals']]
    earlier.extend((tuple(map(Q, prior['anchor_tanh_interval'])), ANCHOR20, ANCHOR21))
    assert -Q(3, 4) < lo < hi < 0 and all(end < lo or hi < start for start, end in earlier)
    polynomial = (1,)
    for _ in range(order):
        polynomial = next_polynomial(polynomial)
    derivative_polynomial = next_polynomial(polynomial)
    endpoints = [polynomial_value(polynomial, t) for t in (lo, hi)]
    derivative_upper = sum(max(c*lo**i, c*hi**i) for i, c in enumerate(derivative_polynomial))
    assert endpoints[0] > 0 > endpoints[1] and derivative_upper < 0

    moments = [1] + [0] * order
    u, v = b'\x00', b'\x01'
    for level in range(order):
        size = 1 << level
        factor = [0] + [-comb(size, i) for i in range(1, order + 1)]
        moments = [sum(moments[j] * factor[i-j] for j in range(i+1)) for i in range(order+1)]
        u, v = u + v, v + u
    assert moments == [0] * order + [2**231]
    width = 1 << order
    assert len(u) == len(v) == width and u.count(0) == v.count(0) == width // 2
    base_cutoff = 32 * width
    assert base_cutoff * (base_cutoff - 24 * width) > 12 * width
    assert Q(28) - Q(4, 3) < 27 < 28 == 25 + 3
    return {
        'anchor_tanh_interval': (lo, hi), 'earlier_tanh_intervals': earlier,
        'L22_low_to_high': polynomial, 'L23_low_to_high': derivative_polynomial,
        'L22_at_endpoints': endpoints, 'L23_interval_upper_bound': derivative_upper,
        'slots_per_tile': width, 'physical_rows_per_tile': 136 * width,
        'slot_bit_sha256_U_V': [sha256(bits).hexdigest() for bits in (u, v)],
        'signed_V_minus_U_moments': [c * factorial(i) for i, c in enumerate(moments)],
        'increasing_switch': 'V22 to U22', 'guard_rows': 25,
        'guard_phase_error_order': 28, 'cutoff_base': base_cutoff,
        'initial_span_exponent': Q(80, 3), 'outgoing_deficit_exponent': 28,
    }


def transfer():
    radius, limit, epsilon = Q(1, 2**16), Q(1, 2**19), Q(1, 2**12)
    with chdir(MODEL):
        caps = bounds.derivative_enclosures(limit, epsilon)
    assert Q(3, 32) + 106*radius < Q(1, 8) and 106*radius < Q(1, 32)
    assert 5*radius < Q(1, 2) and 512*radius**2 < Q(1, 64)
    assert epsilon/2 + 53*limit < epsilon and 3*limit < epsilon
    assert 106*limit < Q(1, 2) and 2 + 106*limit < 3
    assert 2*Q(1, 32) / (1-Q(1, 32)**2) < Q(1, 8)
    assert Q(1, 32) + 512*radius**2 < Q(1, 16) and 1+32768*radius**2 < 2
    return {
        'complex_defect_radius': radius, 'real_row_cutoff': limit, 'derivative_caps': caps,
        'depth53_physical_loss_error_coefficient': 9 * 3**53,
        'degree54_critical_tail_coefficient': 6 * radius**-55,
        'degree27_phase_tail_coefficient': Q(1, 4) * radius**-28,
    }


if __name__ == '__main__':
    certificate = {
        'exact': coefficients(), 'native': gate_and_counts(), 'bank22': bank22(),
        'transfer': transfer(),
    }
    print(json.dumps(certificate, default=str, indent=2, sort_keys=True, allow_nan=False))
