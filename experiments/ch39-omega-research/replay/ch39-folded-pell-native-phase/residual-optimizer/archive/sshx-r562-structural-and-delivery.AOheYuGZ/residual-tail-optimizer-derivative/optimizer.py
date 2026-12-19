"""Exact matched-terminal slope and curvature bounds for the Pell frontier."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace

ROOT = Path('/tmp/ch39-8453-evidence/sshx-r560-real-gap.Mix1LIfX')
SEAT = ROOT / 'all-depth-frontier-invariant'
ATTEMPT = ROOT / 'native-run-root/6b1fd3e3cd8818f8724c8da7/attempt-1'
SCALE = 10**105
ZERO = (0,) * 10
MU = Q(3, 10)
PREPEND = '31132231'
NEW_PREPEND = '132231132231'
PURE_PERIODS = 300
R561 = ROOT.with_name('sshx-r561-freeze-and-structure.9wk3sANQ')
PRIOR = R561 / 'two-residual-suffix-pairs'
PRIOR_ATTEMPT = R561 / 'native-run-root/6b1fd73ab48fba3e1149d5f7/attempt-1'
PINS = {
    'frontier.py': '3250249f8b3c5f0b9bb126f24eee57d8bae84c11f48ea45c17e41bd3b63abf8f',
    'frontier-receipt.json': '2a119a614d5285acf983523bf11609a038928f58ef13a5e15e470dc0ce77939d',
    'proof.md': 'e740a5ef04b28a7ee1adf446cacdbcf9119729c4f4efbaf27543b89fb8bc0cae',
}
PRIOR_PINS = {
    'proof.md': '849d9e7b7dcf1f0de533e2a44bb38c4aacc8c1d4ad538a69558ea9cbd9942554',
    'replay_residual.py': '9711bb3c1bdd824533b471629d719342b9c710b74aebaa8b0eef81ab11b1f87d',
    'residual-receipt.json': '0c223fc951ad942e1de3adb7df5086fd560e0446299f3332e088de48ab80b81e',
}


class Secant:
    """Value at each end and coefficients of the exact two-point difference."""

    def __init__(self, left, right, coefficients=ZERO):
        self.left, self.right, self.coefficients = left, right, coefficients

    @classmethod
    def coerce(cls, value):
        return value if isinstance(value, cls) else cls(value, value)

    def __add__(self, other):
        other = self.coerce(other)
        return Secant(self.left + other.left, self.right + other.right,
                      tuple(x + y for x, y in zip(self.coefficients, other.coefficients)))

    __radd__ = __add__

    def __neg__(self):
        return Secant(-self.left, -self.right, tuple(-x for x in self.coefficients))

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        left_mean = (self.left + self.right) * Q(1, 2)
        right_mean = (other.left + other.right) * Q(1, 2)
        return Secant(self.left * other.left, self.right * other.right,
                      tuple(right_mean * a + left_mean * b
                            for a, b in zip(self.coefficients, other.coefficients)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        left, right = self.left / other.left, self.right / other.right
        mean = (left + right) * Q(1, 2)
        denominator = (other.left + other.right) * Q(1, 2)
        return Secant(left, right, tuple((a - mean * b) / denominator
                                        for a, b in zip(self.coefficients, other.coefficients)))

    def __rtruediv__(self, other):
        return self.coerce(other) / self


class Jet:
    """Raw derivatives with respect to inlet log ratio, optionally through order three."""

    def __init__(self, value, first=0, second=0, third=None):
        self.value, self.first, self.second, self.third = value, first, second, third

    @classmethod
    def coerce(cls, value):
        return value if isinstance(value, cls) else cls(value)

    def __add__(self, other):
        other = self.coerce(other)
        third = None
        if self.third is not None or other.third is not None:
            third = (self.third or 0) + (other.third or 0)
        return Jet(self.value + other.value, self.first + other.first, self.second + other.second, third)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.value, -self.first, -self.second, None if self.third is None else -self.third)

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        third = None
        if self.third is not None or other.third is not None:
            third = ((self.third or 0) * other.value + 3 * self.second * other.first
                     + 3 * self.first * other.second + self.value * (other.third or 0))
        return Jet(self.value * other.value,
                   self.first * other.value + self.value * other.first,
                   self.second * other.value + 2 * self.first * other.first + self.value * other.second,
                   third)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        value = self.value / other.value
        first = (self.first - value * other.first) / other.value
        second = (self.second - 2 * first * other.first - value * other.second) / other.value
        third = None
        if self.third is not None or other.third is not None:
            third = ((self.third or 0) - 3 * second * other.first
                     - 3 * first * other.second - value * (other.third or 0)) / other.value
        return Jet(value, first, second, third)

    def __rtruediv__(self, other):
        return self.coerce(other) / self


def derivative_step(a, row, state, c, e, third=None):
    ratio, ss, t, h, ds, dt, dh, dds, ddt, ddh = state
    u = tuple(Jet(*v) for v in zip((ss, t, h), (ds, dt, dh), (dds, ddt, ddh),
                                    (None,) * 3 if third is None else third))
    r_jet = Jet(ratio, ratio, ratio, None if third is None else ratio)
    _, *image = a.step((r_jet, *u), row, Jet(c), Jet(e))
    speed, acceleration, jerk = 1, 0, 0
    if row != '3':
        signed_e = e if row == '1' else -e
        quotient = signed_e / (1 + signed_e * h)
        shift = quotient * dh
        speed += shift
        acceleration = quotient * ddh - shift * shift
        if third is not None:
            jerk = quotient * third[2] - 3 * shift * quotient * ddh + 2 * shift * shift * shift
    first = tuple(v.first / speed for v in image)
    second = tuple((v.second - acceleration * dv) / (speed * speed)
                   for v, dv in zip(image, first))
    if third is None:
        return first + second
    third_out = tuple((v.third - 3 * ddv * speed * acceleration - dv * jerk) / (speed * speed * speed)
                      for v, dv, ddv in zip(image, first, second))
    return first + second, third_out


def derivative_boxes(a, enc, word, path, pure, third_order):
    caps = tuple(a.Interval(-Q(n), Q(n)) for n in
                 ('0.073', '0.006', '0.001', '0.152632', '0.010', '0.0019'))
    current = (a.Interval(0),) * 6 if pure else caps
    result = [(*path[0], *current)]
    third = (a.Interval(0),) * 3 if third_order else None
    for i, row in enumerate(word):
        image = derivative_step(a, row, result[-1], enc.c, enc.e, third)
        if third_order:
            image, third = image
        current = tuple(a.intersect(x, cap) for x, cap in zip(image, caps))
        result.append((*path[i + 1], *current))
    if third_order:
        return result, third
    return result


def path_for(a, enc, word, pure, third_order=False):
    cut = enc.window
    for row in reversed(word):
        cut /= enc.c if row == '3' else enc.side_gain
    state = (cut, *((a.Interval(0),) * 3 if pure else enc.box))
    path = [state]
    for row in word:
        path.append(enc.step(path[-1], row))
    for _ in range(a.PASSES):
        path[-1] = (a.intersect(path[-1][0], enc.window), *path[-1][1:])
        for i, row in reversed(list(enumerate(word))):
            r, ss, t, h = path[i]
            gain = enc.c if row == '3' else (1 + (1 if row == '1' else -1) * enc.e * h) / (1 - enc.e)
            path[i] = (a.intersect(r, path[i+1][0] / gain), ss, t, h)
        for i, row in enumerate(word):
            image = enc.step(path[i], row)
            path[i+1] = tuple(a.intersect(u, v) for u, v in zip(path[i+1], image))
    return derivative_boxes(a, enc, word, path, pure, third_order)


def secants(left, right):
    return tuple(Secant(x, y, tuple(int(i == j) for j in range(10)))
                 for i, (x, y) in enumerate(zip(left, right)))


def score_slopes(state):
    _, ss, t, _, ds, dt, _, dds, ddt, _ = state
    scaled_slope = ds / (1 - ss)
    scaled_t_slope = dt / (1 + t)
    slope = -scaled_slope - 2 * scaled_t_slope
    curvature = -dds / (1 - ss) - scaled_slope * scaled_slope
    curvature += -2 * ddt / (1 + t) + 2 * scaled_t_slope * scaled_t_slope
    return slope, curvature


def pullback(a, enc, word, left, right):
    """Eliminate the ratio difference with its homogeneous terminal condition."""
    at_end = secants(left[-1], right[-1])
    forms = [v.coefficients[1:] for v in (a.score(at_end[:4]), *score_slopes(at_end))]
    ratio = (enc.I(0),) * 9
    min_denominator = a.GRID
    c, e = Secant.coerce(enc.c), Secant.coerce(enc.e)
    for row, u, v in reversed(list(zip(word, left[:-1], right[:-1], strict=True))):
        inlet = secants(u, v)
        image = (*a.step(inlet[:4], row, c, e), *derivative_step(a, row, inlet, c, e))
        m, *first = image[0].coefficients
        b, *columns = zip(*(v.coefficients for v in image[1:]), strict=True)
        divisor = m - a.dot(ratio, b)
        assert divisor.lo > 0
        min_denominator = min(min_denominator, divisor.lo)
        ratio = tuple((a.dot(ratio, col) - q) / divisor for col, q in zip(columns, first))
        forms = [tuple(a.dot(form, col) + a.dot(form, b) * d for col, d in zip(columns, ratio))
                 for form in forms]
    delta = tuple(v - u for u, v in zip(left[0][1:], right[0][1:]))
    return tuple(a.dot(form, delta) for form in forms), Q(min_denominator, a.GRID)


def compare(a, enc, left_word, left, right_word, right):
    shared = a.trailing_word(left_word, right_word)
    size = len(shared) + 1
    contrast, divisor = pullback(a, enc, shared, left[-size:], right[-size:])
    return contrast, {'common_rows': len(shared), 'divisor_lower': str(divisor),
                      'right_minus_left_e105': dict(zip(('score', 'log_slope', 'log_curvature'),
                                                        [x.grid_pair(SCALE) for x in contrast]))}


def abs_bound(a, interval):
    return Q(max(-interval.lo, interval.hi), a.GRID)


def follow(edges, word, tag=0):
    for row in word:
        tag = edges[tag][int(row) - 1]
    return tag


def load():
    report = json.loads((ROOT / 'batch-report.json').read_bytes())
    worker = report['workers'][3]
    manifest = report['resolved_manifest']['workers'][3]
    assert report['all_workers_waited'] and not report['interrupted']
    assert worker['receipt_error'] is None and worker['runner_exit_code'] == 0
    assert Path(worker['run_dir']) == ATTEMPT and Path(worker['status_ref']) == ATTEMPT / 'status.json'
    assert Path(manifest['work_target']) == SEAT and manifest['flight_id'] == worker['flight_id']
    status = json.loads((ATTEMPT / 'status.json').read_bytes())
    assert status['status'] == 'COMPLETE' and status['stage'] == 'thinking' and status['carrier_exit'] == 0
    assert Path(status['result_ref']) == ATTEMPT / 'result.json'
    assert Path(status['completion_sentinel_ref']) == ATTEMPT / 'completion.sentinel'
    assert (ATTEMPT / 'carrier.exit').read_text().strip() == '0'
    assert (ATTEMPT / 'completion.sentinel').read_text().strip() == 'complete'
    envelope = json.loads((ATTEMPT / 'result.json').read_bytes())
    result = envelope['conclusion']
    assert envelope.keys() == {'conclusion', 'log_ref'} and result['verdict'] == 'propose'
    for name, expected in PINS.items():
        assert result['artifacts'][name] == {'path': str(SEAT / name), 'sha256': expected}
        assert hashlib.sha256((SEAT / name).read_bytes()).hexdigest() == expected
    frontier = SimpleNamespace(**run_path(str(SEAT / 'frontier.py')))
    inputs = frontier.source_bytes()
    a = SimpleNamespace(**run_path(str(frontier.PHASE / 'tie-124/matched.py')))
    archived = json.loads((SEAT / 'frontier-receipt.json').read_bytes())
    eta = tuple(map(Q, archived['strength_bracket']))
    window = tuple(Q(n, archived['original_terminal_window_denominator'])
                   for n in archived['original_terminal_window_numerators'])
    residual = [row['even_suffix'] for row in result['survivors']]
    assert residual == sorted(word for word, row in archived['physical_even_suffixes'].items()
                              if row['score_minus_tail_e100'][1] >= 0)
    assert [word[:4] for word in residual] == ['1322', '2322']
    edges = frontier.quotient(inputs[frontier.REPLAY / 'ch39-folded-pell-native-language.py'])['TRANSITIONS']
    return a, frontier, eta, window, residual, edges, archived, inputs


def preceding_contexts(first, second):
    status = json.loads((PRIOR_ATTEMPT / 'status.json').read_bytes())
    assert status['status'] == 'COMPLETE' and status['stage'] == 'thinking' and status['carrier_exit'] == 0
    assert Path(status['work_target']) == PRIOR and Path(status['result_ref']) == PRIOR_ATTEMPT / 'result.json'
    assert Path(status['completion_sentinel_ref']) == PRIOR_ATTEMPT / 'completion.sentinel'
    assert (PRIOR_ATTEMPT / 'carrier.exit').read_text().strip() == '0'
    assert (PRIOR_ATTEMPT / 'completion.sentinel').read_text().strip() == 'complete'
    envelope = json.loads((PRIOR_ATTEMPT / 'result.json').read_bytes())
    result = envelope['conclusion']
    assert envelope.keys() == {'conclusion', 'log_ref'} and result['verdict'] == 'propose'
    for name, digest in PRIOR_PINS.items():
        path = PRIOR / name
        assert result['verification']['artifacts'][str(path)] == hashlib.sha256(path.read_bytes()).hexdigest() == digest
    data = json.loads((PRIOR / 'residual-receipt.json').read_bytes())
    for path, digest in data['source_sha256'].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest
    assert data['witness']['ending'] == PREPEND + first
    assert set(data['layers']) == {first, second}
    contexts = data['layers'][first][-1]['survivors_at_this_or_greater_depth']
    assert contexts == result['residual_pairs'][1]['necessary_contexts_at_greater_depth']
    assert len(contexts) == 18 and data['remaining_ratio_condition']['minimum_depth'] == 84
    return contexts, data['optimizer']['tail_optimizer_ratio_e100']


def balance_derivatives(ratio):
    u = ratio / (1 + ratio)
    p = ratio * ratio / (1 + ratio * ratio)
    return (2 * (u - p), 2 * u * (1 - u) - 4 * p * (1 - p),
            2 * u * (1 - u) * (1 - 2 * u) - 8 * p * (1 - p) * (1 - 2 * p))


def full_third(state, third):
    ratio, ss, t, _, ds, dt, _, dds, ddt, _ = state
    ddds, dddt, _ = third
    v, w = ds / (1 - ss), dt / (1 + t)
    return (balance_derivatives(ratio)[2]
            - ddds / (1 - ss) - 3 * v * dds / (1 - ss) - 2 * v * v * v
            - 2 * dddt / (1 + t) + 6 * w * ddt / (1 + t) - 4 * w * w * w)


def rooted_exclusion(a, enc, word, threshold):
    state = a.trace(word, a.Interval(Q(3, 4)), enc.c, enc.e)[-1]
    ratio, score = state[0], a.score(state)
    assert ratio.hi < enc.window.lo or enc.window.hi < ratio.lo or Q(score.hi, a.GRID) < threshold
    return {'ratio_e105': ratio.grid_pair(SCALE), 'score_e105': score.grid_pair(SCALE)}


def main():
    a, frontier, eta, window, residual, edges, archived, inputs = load()
    enc = a.Enclosure(eta, window, window)
    first, second = residual
    tie = json.loads(inputs[frontier.PHASE / 'tie-124/receipt.json'])
    ending = tie['guide']['ending']
    old = '31' * PURE_PERIODS + ending
    previous = '31' * PURE_PERIODS + PREPEND + first
    witness_ending = NEW_PREPEND + first
    ref = '31' * PURE_PERIODS + witness_ending
    for tail in (ending, PREPEND + first, witness_ending):
        assert follow(edges, '31') == 0 and follow(edges, tail) == 4
        assert follow(edges, '2') == 2 and follow(edges, '32', 2) == 2
        assert follow(edges, tail.translate(frontier.MIRROR), 2) == 10
    old_path = path_for(a, enc, old, True)
    previous_path = path_for(a, enc, previous, True)
    ref_path, third = path_for(a, enc, ref, True, True)
    E = a.weighted(ref)
    assert max(E, a.weighted(old), a.weighted(previous)) < Q('1e-190')
    upgrade, upgrade_record = compare(a, enc, previous, previous_path, ref, ref_path)
    assert Q(upgrade[0].lo, a.GRID) > E + a.weighted(previous)
    anchor_delta, anchor_record = compare(a, enc, ref, ref_path, old, old_path)
    ref_score = a.score(ref_path[-1][:4])
    assert 7 * a.GRID < ref_score.lo <= ref_score.hi < 8 * a.GRID
    assert a.score(old_path[-1][:4]).lo > 7 * a.GRID
    curvature = balance_derivatives(ref_path[-1][0])[1] + score_slopes(ref_path[-1])[1]
    third_interval = full_third(ref_path[-1], third)
    L = abs_bound(a, third_interval)
    assert L < Q(1, 10)
    threshold = Q(196, 25)

    def evaluate(contrast, record):
        score, slope, hess = contrast
        D, B = abs_bound(a, slope), abs_bound(a, hess)
        k = -Q(curvature.hi, a.GRID) - B
        assert k >= MU
        distance = D / k
        # Error around slope divided by reference curvature at its optimizer.
        shift_error = (B * distance + L * distance**2 / 2) / -Q(curvature.hi, a.GRID)
        upper_score = Q(score.hi, a.GRID)
        base = upper_score / (7 if upper_score >= 0 else 8) + E / threshold
        gain = D**2 / (2 * k)
        record.update({'D': str(D), 'B': str(B), 'strong_curvature_lower': str(k),
                       'optimizer_log_displacement_upper': str(distance),
                       'linearized_log_displacement_error_upper': str(shift_error),
                       'optimized_log_gain_upper': str(gain),
                       'optimized_log_excess_upper_at_crossing': str(base + gain)})
        return base, D, k, base + gain < 0

    evaluate(anchor_delta, anchor_record)
    assert anchor_delta[1].lo > 0
    assert Q(anchor_record['optimizer_log_displacement_upper']) < Q('7e-88')
    assert Q(anchor_record['linearized_log_displacement_error_upper']) < Q('8e-172')
    largest_slope = abs_bound(a, anchor_delta[1])

    def check(word):
        nonlocal largest_slope
        candidate = path_for(a, enc, word, False)
        contrast, record = compare(a, enc, ref, ref_path, word, candidate)
        largest_slope = max(largest_slope, abs_bound(a, contrast[1]))
        return evaluate(contrast, record), record

    second_records = {}
    second_bare = rooted_exclusion(a, enc, second, threshold)
    _, bare_comparison = check(second)
    for row in '123':
        (_, _, _, excluded), record = check(row + second)
        assert excluded
        second_records[row] = record
    _, first_comparison = check(first)

    contexts, old_tail_optimizer = preceding_contexts(first, second)
    layers = []
    last_conditions = []
    for size in range(9, 14):
        layer = {}
        last_conditions = []
        survivors = []
        for context in contexts:
            assert len(context) == size
            (base, D, k, excluded), record = check(context + first)
            if not excluded:
                survivors.append(context)
                last_conditions.append((base, D, k))
                record['rooted_test'] = rooted_exclusion(a, enc, context + first, threshold)
            layer[context] = record
        layers.append({'depth': len(first) + size, 'contexts': layer, 'survivors': survivors})
        if not survivors or len(survivors) > 6:
            break
        contexts = sorted(row + context for context in survivors for row in '123')

    # The terminal endpoints keep all optimizers in J+ and justify local Taylor bounds.
    edge_slopes = []
    for endpoint, sign in zip(window, (1, -1)):
        point = a.Enclosure(eta, (endpoint, endpoint), (endpoint, endpoint))
        state = path_for(a, point, ref, True)[-1]
        slope = balance_derivatives(state[0])[0] + score_slopes(state)[0]
        assert Q((sign * slope).lo, a.GRID) > largest_slope
        edge_slopes.append(slope.grid_pair(SCALE))
    radius = next(Q(r) for r in ('1e-50', '2e-50', '5e-50', '1e-49', '2e-49', '5e-49',
                                 '1e-48', '2e-48', '5e-48', '1e-47')
                  if all(D < k * Q(r) and base + D * Q(r) - k * Q(r)**2 / 2 < 0
                         for base, D, k in last_conditions))
    assert all(layer['survivors'] for layer in layers)
    # Global guide curvature gives squared optimizer transfer error < 30 E.
    tail_transfer_radius = Q('1e-96')
    assert 30 * max(E, a.weighted(old)) < tail_transfer_radius**2
    old_center_distance = Q('7e-88') + tail_transfer_radius
    phase_radius = Q('2.1e-50')
    assert radius + max(tail_transfer_radius, old_center_distance) < phase_radius
    phase_lo, phase_hi = (Q(n, 10**100) for n in old_tail_optimizer)
    phase_window = a.Interval(phase_lo * (1 - phase_radius), phase_hi / (1 - phase_radius))
    print(json.dumps({
        'closure': {'threshold': str(threshold), 'strength': list(map(str, eta)),
                    'terminal_ratio_window': list(map(str, window)), 'root_tag': 0,
                    'even_tag': 4, 'odd_tag': 10},
        'source_sha256': {str(base / name): digest
                          for base, pins in ((SEAT, PINS), (PRIOR, PRIOR_PINS))
                          for name, digest in pins.items()},
        'stage_receipts': [str(path / 'result.json') for path in (ATTEMPT, PRIOR_ATTEMPT)],
        'comparator': {'period': '31', 'ending': witness_ending,
                       'odd_period': '32', 'odd_ending': witness_ending.translate(frontier.MIRROR),
                       'finite_periods': PURE_PERIODS, 'transfer_error': str(E),
                       'admitted_optimizer_log_displacement_from_guide_upper': str(tail_transfer_radius),
                       'curvature_e105': curvature.grid_pair(SCALE), 'third_e105': third_interval.grid_pair(SCALE),
                       'J_edge_log_slopes_e105': edge_slopes,
                       'upgrade_over_previous': upgrade_record, 'old_guide_minus_new': anchor_record},
        '2322': {'even_suffix': second, 'odd_suffix': second.translate(frontier.MIRROR),
                 'bare_seed': second_bare, 'bare_comparison': bare_comparison, 'contexts': second_records},
        '1322': {'even_suffix': first, 'odd_suffix': first.translate(frontier.MIRROR),
                 'bare_comparison': first_comparison, 'layers': layers,
                 'minimum_depth': layers[-1]['depth'] + 1, 'strict_log_radius_about_finite_guide': str(radius),
                 'strict_log_radius_about_either_admitted_optimizer': str(phase_radius),
                 'old_admitted_optimizer_ratio_e100': old_tail_optimizer,
                 'closed_phase_window_e105': phase_window.grid_pair(SCALE)},
    }, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
