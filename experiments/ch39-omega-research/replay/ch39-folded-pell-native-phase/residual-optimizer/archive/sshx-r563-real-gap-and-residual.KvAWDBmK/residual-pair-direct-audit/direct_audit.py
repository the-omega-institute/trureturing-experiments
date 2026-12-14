"""Independent interval audit of the two residual Pell suffix pairs."""

import ast
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

EVIDENCE = Path('/tmp/ch39-8453-evidence')
RESIDUAL = EVIDENCE / 'sshx-r561-freeze-and-structure.9wk3sANQ/two-residual-suffix-pairs'
FRONTIER = EVIDENCE / 'sshx-r560-real-gap.Mix1LIfX/all-depth-frontier-invariant'
REPLAY = (EVIDENCE / '8453-depth124-closure-root.qOFUI7LW'
          / 'relocated delivery/experiments/ch39-omega-research/replay')
PHASE = REPLAY / 'ch39-folded-pell-native-phase'
DFA = REPLAY / 'ch39-folded-pell-native-language.py'
GRID = 2**560
OUTPUT = 10**100
T = Q(196, 25)
B = Q(137, 10000)
EXCHANGE = str.maketrans('12', '21')
PINS = {
    RESIDUAL / 'proof.md': '849d9e7b7dcf1f0de533e2a44bb38c4aacc8c1d4ad538a69558ea9cbd9942554',
    RESIDUAL / 'replay_residual.py': '9711bb3c1bdd824533b471629d719342b9c710b74aebaa8b0eef81ab11b1f87d',
    RESIDUAL / 'residual-receipt.json': '0c223fc951ad942e1de3adb7df5086fd560e0446299f3332e088de48ab80b81e',
    FRONTIER / 'proof.md': 'e740a5ef04b28a7ee1adf446cacdbcf9119729c4f4efbaf27543b89fb8bc0cae',
    FRONTIER / 'frontier-receipt.json': '2a119a614d5285acf983523bf11609a038928f58ef13a5e15e470dc0ce77939d',
    PHASE / 'tie-124/receipt.json': 'c5a9425080f1a49f986c4874da5c7f8f42431ed524b6f86b86e06c84698b2420',
    PHASE / 'tie-124/endpoint-window.json': '846a0e08bc000a1d2d8760453a492cf18a5fc2313fc289f3b98b801fe625f3a0',
    PHASE / 'inputs.json': 'a996853af7e7af1d3f606ac59eb8aac704b81db01d796332ea209f690807e0e4',
    DFA: 'f74f6971d261039df55f2c9f084964942fa3ee4aa513306ef15f9c60631d3f08',
    REPLAY / 'ch39-folded-pell-all-tags-closure.md': '9b6d0ae2c7922ffbcd6d11ad79db09f928051178a274b6e91174905541d00d02',
    REPLAY / 'ch39-folded-pell-profile-curvature.md': '9e1a86bb5768b839af198e513b15b83345f72b58438b25f8e1b4cbbb28999898',
}


def ceil_div(n, d):
    return -(-n // d)


@dataclass(frozen=True)
class Interval:
    lo: int
    hi: int

    @staticmethod
    def box(lo, hi=None):
        lo, hi = Q(lo) * GRID, Q(lo if hi is None else hi) * GRID
        return Interval(lo.numerator // lo.denominator, ceil_div(hi.numerator, hi.denominator))

    @staticmethod
    def coerce(x):
        return x if isinstance(x, Interval) else Interval.box(x)

    def __add__(self, other):
        other = self.coerce(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        corners = [x * y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(corners) // GRID, ceil_div(max(corners), GRID))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        assert other.lo > 0
        corners = [(x * GRID, y) for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(n // d for n, d in corners), max(ceil_div(n, d) for n, d in corners))

    def __rtruediv__(self, other):
        return self.coerce(other) / self

    def square(self):
        product = self * self
        return Interval(max(0, product.lo), product.hi)

    def meet(self, other):
        lo, hi = max(self.lo, other.lo), min(self.hi, other.hi)
        assert lo <= hi
        return Interval(lo, hi)

    def grid_pair(self, scale=OUTPUT):
        return [self.lo * scale // GRID, ceil_div(self.hi * scale, GRID)]


def hull_mix(a, b, weight):
    assert 0 <= weight.lo <= weight.hi <= GRID
    lows = [(GRID - p) * a.lo + p * b.lo for p in (weight.lo, weight.hi)]
    highs = [(GRID - p) * a.hi + p * b.hi for p in (weight.lo, weight.hi)]
    return Interval(min(lows) // GRID, ceil_div(max(highs), GRID))


@dataclass(frozen=True)
class Difference:
    """Two values and coefficients for their exact increment."""

    left: Interval
    right: Interval
    coeff: tuple = (0, 0, 0, 0)

    @staticmethod
    def coerce(x):
        if isinstance(x, Difference):
            return x
        x = Interval.coerce(x)
        return Difference(x, x)

    def __add__(self, other):
        other = self.coerce(other)
        return Difference(self.left + other.left, self.right + other.right,
                          tuple(a + b for a, b in zip(self.coeff, other.coeff)))

    __radd__ = __add__

    def __neg__(self):
        return Difference(-self.left, -self.right, tuple(-v for v in self.coeff))

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        left_sum, right_sum = self.left + self.right, other.left + other.right
        coeff = tuple((a * right_sum + b * left_sum) / 2
                      for a, b in zip(self.coeff, other.coeff))
        return Difference(self.left * other.left, self.right * other.right, coeff)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        left, right = self.left / other.left, self.right / other.right
        coeff = tuple((2 * a - b * (left + right)) / (other.left + other.right)
                      for a, b in zip(self.coeff, other.coeff))
        return Difference(left, right, coeff)

    def __rtruediv__(self, other):
        return self.coerce(other) / self


def dot(xs, ys):
    return sum(x * y for x, y in zip(xs, ys, strict=True))


def balance(r):
    return 4 * (1 + r) * (1 + r) / (1 + r * r)


def score(state):
    r, k, t, _ = state
    return balance(r) * (1 - k) / ((1 + t) * (1 + t))


class Chart:
    def __init__(self, eta, window):
        low, high = eta
        elo, ehi = (x / (2 - x) for x in eta)
        self.c = Interval.box(1 - high, 1 - low)
        self.e = Interval.box(elo, ehi)
        self.side_gain = Interval.box((1 - ehi * B) / (1 - elo), (1 + ehi * B) / (1 - ehi))
        self.window = Interval.box(*window)
        self.transverse = Interval.box(0, Q(1, 16)), Interval.box(0, B), Interval.box(-B, B)
        # Bounds on z imply k' <= 1/16. The last bound controls j and g.
        assert Q(15, 16) * min(1 - high, (1 - ehi) / (1 + ehi * B))**2 > Q(3, 5)
        assert max(1, (1 + ehi * B)**2) < Q(5, 3)
        assert ((ehi + B) / (1 + ehi * B))**2 < B

    def gains(self, row, t, h, difference=False):
        c, e = self.c, self.e
        if difference:
            c, e = Difference.coerce(c), Difference.coerce(e)
        if row == '3':
            return 1, c, t, h, c, t * h
        sign = 1 if row == '1' else -1
        den = 1 + e * t
        side = 1 + sign * e * h
        j, g = (e + t) / den, (e + sign * h) / side
        return (1 - e) / den, side / den, j, g, side / (1 - e), sign * j * g

    def ratio_gain(self, row, h):
        if row == '3':
            return self.c
        return (1 + (self.e if row == '1' else -self.e) * h) / (1 - self.e)

    def raw(self, state, row, difference=False):
        r, k, t, h = state
        a, d, j, g, gain, next_h = self.gains(row, t, h, difference)
        rr = r * r
        scale = (1 - k) / (1 + rr)
        y = scale * rr * d * d
        z = scale * a * a + y
        rad = (1 - z) / (1 + z)
        return r * gain, rad * rad, (j * j + g * g * y) / (1 + z), next_h

    def bounded(self, state, row):
        r, k, t, h = state
        a, d, j, g, gain, next_h = self.gains(row, t, h)
        p = 1 - 1 / (1 + r.square())
        y = (1 - k) * p * d.square()
        z = (1 - k) * hull_mix(Interval.coerce(a).square(), d.square(), p)
        values = (2 / (1 + z) - 1).square(), (j.square() + g.square() * y) / (1 + z), next_h
        return (r * gain, *(x.meet(bound) for x, bound in zip(values, self.transverse)))

    def trace(self, word, start, bounded=False):
        update = self.bounded if bounded else self.raw
        path = [start]
        for row in word:
            path.append(update(path[-1], row))
        return path

    def pure(self, word, lo, hi=None, bounded=False):
        return self.trace(word, (Interval.box(lo, hi), *(Interval.box(0) for _ in range(3))), bounded)

    def matched_box(self, word):
        start = self.window
        for row in reversed(word):
            start /= self.c if row == '3' else self.side_gain
        path = self.trace(word, (start, *self.transverse), bounded=True)
        for _ in range(10):
            path[-1] = (path[-1][0].meet(self.window), *path[-1][1:])
            for i in reversed(range(len(word))):
                r, k, t, h = path[i]
                path[i] = (r.meet(path[i+1][0] / self.ratio_gain(word[i], h)), k, t, h)
            for i, row in enumerate(word):
                path[i+1] = tuple(x.meet(y) for x, y in zip(path[i+1], self.bounded(path[i], row)))
        return path

    def row_matrix(self, row, left, right):
        return tuple(cell.coeff for cell in self.raw(paired(left, right), row, difference=True))

    def contrast(self, word, guide, guide_path, error):
        candidate = self.matched_box(word)
        shared = 0
        for a, b in zip(reversed(word), reversed(guide)):
            if a != b:
                break
            shared += 1
        assert shared
        _, kl, tl, _ = guide_path[-1]
        tr = candidate[-1][2]
        nl, nr = (1 + tl).square(), (1 + tr).square()
        # Candidate minus guide, telescoping k first at the candidate t.
        reward = (-1 / nr, -(1 - kl) * (2 + tl + tr) / (nl * nr), Interval.box(0))
        constraint = (Interval.box(0),) * 3
        divisor_lower = GRID
        for offset in range(1, shared + 1):
            matrix = self.row_matrix(word[-offset], guide_path[-offset-1], candidate[-offset-1])
            # After multiplication, eliminate the inlet ratio from the score row.
            relation = pull((1, *(-x for x in constraint)), matrix)
            divisor_lower = min(divisor_lower, relation[0].lo)
            assert relation[0].lo > 0
            constraint = tuple(-x / relation[0] for x in relation[1:])
            reward_row = pull((0, *reward), matrix)
            reward = tuple(x + reward_row[0] * p for x, p in zip(reward_row[1:], constraint))
        delta = tuple(r - l for l, r in zip(guide_path[-shared-1][1:], candidate[-shared-1][1:]))
        signed = balance(self.window) * dot(reward, delta) + Interval.box(-error, error)
        return signed.grid_pair(), divisor_lower * 10**12 // GRID

    def rooted(self, word, limit):
        terminal = self.pure(word, Q(3, 4), bounded=True)[-1]
        ratio, points = terminal[0], score(terminal)
        if ratio.hi < self.window.lo:
            reason = 'below_closed_ratio_window'
        elif ratio.lo > self.window.hi:
            reason = 'above_closed_ratio_window'
        else:
            assert Q(points.hi, GRID) < limit
            reason = 'strict_score_upper_below_threshold'
        return {'ratio_e100': ratio.grid_pair(), 'score_e100': points.grid_pair(), 'reason': reason}

    def finite_difference(self, word, low, high):
        assert low < high
        left, right = self.pure(word, low), self.pure(word, high)
        # Pull back an exact two-point difference. At the inlet only R varies.
        row = score(paired(left[-1], right[-1])).coeff
        for i in reversed(range(len(word))):
            row = pull(row, self.row_matrix(word[i], left[i], right[i]))
        return row[0] * Interval.box(high - low)


def paired(left, right):
    return tuple(Difference(a, b, tuple(int(i == j) for i in range(4)))
                 for j, (a, b) in enumerate(zip(left, right, strict=True)))


def pull(row, matrix):
    return tuple(dot(row, column) for column in zip(*matrix, strict=True))


def data():
    if not __debug__:
        raise RuntimeError('run with assertions enabled')
    raw = {p: p.read_bytes() for p in PINS}
    for path, digest in PINS.items():
        assert sha256(raw[path]).hexdigest() == digest, path
    archived = json.loads(raw[RESIDUAL / 'residual-receipt.json'])
    upstream = json.loads(raw[FRONTIER / 'frontier-receipt.json'])
    inherited = archived['source_sha256'] | upstream['source_sha256']
    for path in (PHASE / 'tie-124/receipt.json', PHASE / 'tie-124/endpoint-window.json', PHASE / 'inputs.json', DFA):
        assert inherited[str(path)] == PINS[path]
    for path, digest in archived['source_sha256'].items():
        assert sha256(Path(path).read_bytes()).hexdigest() == digest, path
    return raw, archived, upstream


def admission(raw, guide, ending, suffixes):
    nodes = ast.parse(raw[DFA]).body
    values = {n.targets[0].id: ast.literal_eval(n.value) for n in nodes
              if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)
              and n.targets[0].id in ('TRANSITIONS', 'ACCEPTING')}
    edges, accepted = values['TRANSITIONS'], values['ACCEPTING']
    even = {0, 4, 5, 6, 7, 8, 14, 15}
    odd = set(range(16)) - even
    assert accepted == {0, 2, 4, 10}
    assert {j for i in even for j in edges[i]} == odd
    assert {j for i in odd for j in edges[i]} == even

    def follow(tag, word):
        for row in word:
            tag = edges[tag][int(row) - 1]
        return tag

    assert len(suffixes) == 58 and {len(s) for s in suffixes} == {74}
    for word in suffixes:
        assert {follow(tag, word) for tag in even} == {4}
        assert {follow(tag, word.translate(EXCHANGE)) for tag in odd} == {10}
    out = {}
    for name, terminal in (('L', guide['ending']), ('P', ending)):
        orientations = []
        for root_prefix, period, word, target in (
            ('', '31', terminal, 4), ('2', '32', terminal.translate(EXCHANGE), 10)
        ):
            entry = follow(0, root_prefix)
            assert follow(entry, period) == entry and follow(entry, word) == target
            # These checks extend to every finite suffix by taking enough periods.
            finite = period * 2 + word
            tag = entry
            for i, row in enumerate(finite):
                assert follow(tag, finite[i:]) == target
                tag = follow(tag, row)
            orientations.append({'root_prefix': root_prefix, 'loop_entry': entry,
                                 'period': period, 'ending': word, 'terminal': target})
        out[name] = orientations
    return out


def optimizer_enclosure(chart, word, inlets, archive, error, window):
    lo, hi = inlets
    gap = (hi - lo) / 16
    upward = chart.finite_difference(word, lo, lo + gap)
    downward = chart.finite_difference(word, hi - gap, hi)
    assert upward.lo > 0 > downward.hi
    old_left, old_right = (chart.pure(word, inlet, bounded=True)[-1] for inlet in (lo, hi))
    assert min(score(old_left).lo, score(old_right).lo) > 7 * GRID
    rlo, rhi = Q(old_left[0].lo, GRID), Q(old_right[0].hi, GRID)
    sep = Q('1e-29')
    assert window[0] * (1 + sep) < rlo < rhi < window[1] / (1 + sep)
    drop = Q(3, 20) * (sep / (1 + sep))**2
    assert 7 * drop / (1 + drop) > 2 * error
    # The guide maximum is > 7. Transfer plus curvature then bounds its
    # squared log-ratio separation from the profile maximum by 20 E / 3.
    delta = Q('1e-57')
    assert Q(20, 3) * error < delta**2
    bracket = rlo * (1 - delta), rhi / (1 - delta)
    assert Q(archive['tail_optimizer_ratio_e100'][0], OUTPUT) <= bracket[0] < bracket[1]
    assert bracket[1] <= Q(archive['tail_optimizer_ratio_e100'][1], OUTPUT)
    return bracket, {'finite_score_differences_e100': [upward.grid_pair(), downward.grid_pair()],
                     'inlet_test_offset': str(gap), 'ratio_e100': archive['tail_optimizer_ratio_e100']}


def main():
    raw, archive, upstream = data()
    tie = json.loads(raw[PHASE / 'tie-124/receipt.json'])
    endpoint = json.loads(raw[PHASE / 'tie-124/endpoint-window.json'])
    cover = json.loads(raw[PHASE / 'inputs.json'])
    suffixes = sorted(word.translate(EXCHANGE) for word in cover['suffixes'])
    assert suffixes == sorted(upstream['physical_even_suffixes'])
    eta = tuple(map(Q, endpoint['strength_bracket']))
    assert list(eta) == list(map(Q, archive['strength_bracket'])) == list(map(Q, tie['eta_bracket']))
    assert Q(16257, 20000) <= 1 - eta[1] < 1 - eta[0] <= Q(203233, 250000)
    denominator = endpoint['dyadic_denominator']
    assert denominator == 2**128
    window = tuple(Q(value, denominator) for value in endpoint['terminal_window_numerators'])
    assert window == tuple(map(Q, archive['original_ratio_interval']))
    assert Q(3, 4) < window[0] < window[1] < Q(4, 3)
    chart = Chart(eta, window)
    guide = tie['guide']
    word = '31' * guide['periods_in_finite_guide'] + guide['ending']
    assert word == upstream['guide_word'] and len(word) == 424 and word.count('3') == 192
    error = 5 * Q(5, 8)**232 * Q(17, 40)**192
    assert error == Q(upstream['guide_transfer_error']) < Q('5e-116')
    inlets = tuple(map(Q, guide['inlet_bracket']))
    left, right = [chart.pure(word, inlet)[-1][0] for inlet in inlets]
    assert left.hi < chart.window.lo <= chart.window.hi < right.lo
    guide_path = chart.pure(word, *inlets)

    def contrast(suffix):
        result, divisor = chart.contrast(suffix, word, guide_path, error)
        assert divisor >= 812898482373
        return result

    original = {suffix: contrast(suffix) for suffix in suffixes}
    assert original == {s: d['score_minus_tail_e100'] for s, d in upstream['physical_even_suffixes'].items()}
    residual = [s for s, bounds in original.items() if bounds[1] >= 0]
    assert [s[:4] for s in residual] == ['1322', '2322']
    assert max(original[s][1] for s in suffixes if s not in residual) == -11715433558888857
    ending = '31132231' + residual[0]
    assert ending == archive['witness']['ending']
    admitted = admission(raw, guide, ending, suffixes)
    witness = contrast(ending)
    assert witness == archive['witness']['score_minus_tail_e100']
    advantage = witness[0]
    assert advantage == 363922743837628 > 0

    all_layers = {}
    for suffix in residual:
        candidates = ['']
        layers = []
        for archived_layer in archive['layers'][suffix]:
            assert candidates and set(candidates) == set(archived_layer['contexts'])
            records = {}
            survivors = []
            for context in sorted(candidates):
                signed = original[suffix] if not context else contrast(context + suffix)
                old = archived_layer['contexts'][context]
                assert signed == old['score_minus_tail_e100']
                row = {'score_minus_L_e100': signed}
                if signed[1] >= advantage:
                    survivors.append(context)
                    row['rooted'] = chart.rooted(context + suffix, T)
                    for label in ('ratio_e100', 'score_e100'):
                        assert row['rooted'][label] == old['rooted_exact_depth'][label]
                records[context] = row
            assert survivors == archived_layer['survivors_at_this_or_greater_depth']
            layers.append({'depth': len(suffix) + len(candidates[0]),
                           'survivors': survivors, 'contexts': records})
            candidates = [row + context for context in survivors for row in '123']
        all_layers[suffix[:4]] = layers

    first, second = (all_layers[key][-1] for key in ('1322', '2322'))
    assert first['depth'] == 83 and len(first['survivors']) == 18
    assert second['depth'] == 75 and not second['survivors']
    upper_2322 = max(row['score_minus_L_e100'][1] for row in second['contexts'].values())
    assert upper_2322 == 347965344695848 < advantage
    upper = max(row['score_minus_L_e100'][1] for row in first['contexts'].values())
    assert upper == 363922753451173
    squared = Q(20, 3) * Q(upper - advantage, OUTPUT) / (T - Q(upper, OUTPUT))
    radius = Q('2.9e-47')
    assert 0 < squared < radius**2
    assert squared == Q(archive['remaining_ratio_condition']['squared_log_radius_upper'])
    optimizer, optimum = optimizer_enclosure(chart, word, tuple(map(Q, archive['optimizer']['guide_inlets'])),
                                              archive['optimizer'], error, window)
    narrowed = [optimizer[0] * (1 - radius), optimizer[1] / (1 - radius)]
    narrowed_grid = Interval.box(*narrowed).grid_pair()
    assert narrowed_grid == archive['remaining_ratio_condition']['terminal_ratio_e100']
    assert window[0] < Q(narrowed_grid[0], OUTPUT) < Q(narrowed_grid[1], OUTPUT) < window[1]

    return {
        'pinned_source_sha256': (archive['source_sha256'] | upstream['source_sha256']
                                 | {str(p): digest for p, digest in PINS.items()}),
        'strength_bracket': list(map(str, eta)),
        'closed_ratio_window': list(map(str, window)),
        'guide_bracketing_gaps_e100': [(chart.window - left).grid_pair()[0],
                                      (right - chart.window).grid_pair()[0]],
        'weighted_transfer_error': str(error),
        'admission': admitted,
        'witness_minus_L_e100': witness,
        'frontier_signed_bounds_e100': original,
        'layers': all_layers,
        'upper_2322_at_depth_75_and_beyond_e100': upper_2322,
        'upper_1322_at_depth_83_and_beyond_e100': upper,
        'optimizer': optimum,
        'strict_log_radius': str(radius),
        'squared_log_radius_upper': str(squared),
        'narrowed_terminal_ratio_e100': narrowed_grid,
    }


if __name__ == '__main__':
    print(json.dumps(main(), sort_keys=True, indent=2, allow_nan=False))
