"""Independent exact-arithmetic replay of the R567 post-112 reduction."""

from collections import deque
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import hashlib
import json
import re

BASE = Path('/tmp/ch39-8453-evidence')
R567 = BASE / 'sshx-r567-prepare-and-endpoint.SmtgFsMZ'
TARGET = R567 / 'post112-context-dominance'
NATIVE = R567 / 'native-run-root/6b1fe6ab287bbcf8ad0fb3a7/attempt-1'
R566 = BASE / 'sshx-r566-final-context-and-proof.QdsaAD8b'
ENTRY = R566 / 'native-run-root/6b1fe2d7d1b8a48c7de173f3/attempt-1'
REPLAY = BASE / ('8453-depth124-closure-root.qOFUI7LW/relocated delivery/'
                 'experiments/ch39-omega-research/replay')
TIGHT = BASE / ('sshx-r546-physical-closure-and-sharper-bound.yxuCor1a/'
                'strict-119-port-audit/relocated case/pinned/tight-gap.json')
ENDPOINT = BASE / ('sshx-r547-rooted-bound-and-layer-cuts.V3UFkQuh/'
                   'depth119-to-122-endpoint/endpoint-data.json')
DFA = REPLAY / 'ch39-folded-pell-native-language.md'
PINS = {
    TIGHT: '839827be782fb9acca00b8fcda316b52470c9fee778b5cf10eccbbb721eba23c',
    ENDPOINT: '7c8937dc2f3df2acef8ea6678dc950e057eed5ab77b8e56a883899f738d35d27',
    DFA: '2e7570cbeeb6baf0fc1268197e05ecc56346dc9935aedd6031db2d979a8f281b',
    REPLAY / 'ch39-folded-pell-fixed-retention.md':
        '1ebbf135641fb9c3997b987149e751860983aace924f0e9f1414af257ad48682',
    REPLAY / 'ch39-folded-pell-all-tags-closure.md':
        '9b6d0ae2c7922ffbcd6d11ad79db09f928051178a274b6e91174905541d00d02',
    ENTRY / 'result.json': '6225b5ef0920f222ea29a9fb38ef6478c1156f527ccf5a9853f1aeac7c978e78',
    ENTRY / 'status.json': 'b8397acf48489dba104ab804c557e7586fd2bc7d2ecd6c2b16b36dcacd4736b5',
    NATIVE / 'result.json': '3285d8b04bca6cb060af06a3edb7bfb7fb76365783b9d4404194d07de713b036',
    NATIVE / 'status.json': '9fe12ccd9f1135b01d82396a6a63c333909c6f7798a6d36a29645ee72783d87b',
    TARGET / 'proof.md': 'a7080f65474861dddfe97b39424c6c1fa88c1e097e033e2bc08527a672fa4c6e',
    TARGET / 'verify_dominance.py': 'ab2d206436a0d6e19f6adfb67e2d99061f1342c07be769904509c42841aaa4b1',
    TARGET / 'dominance-receipt.json': 'd3e10795d840dd85c9547b39294d46b2c7b5613144586927b0c833da890c1c1a',
}
for receipt in (ENTRY, NATIVE):
    PINS[receipt / 'carrier.exit'] = '9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa'
    PINS[receipt / 'completion.sentinel'] = '37a40f08d8548dba289b9b0bb35bcf63b359f6d37ee86044ebc6b6da080b9ec1'

S = '13223231132231132231132231132232311322311322311322311322311321321321231231'
A = '13223113223113132231132231132231132231' + S
B = '23223113223113132231132231132231132231' + S
U = '132231'
X = '3113132231132231' + A
Y = '322' + X
Z = '2311' + Y
V = '1' + Y
COMMON = U * 3 + V
T = '113' + COMMON
ROWS = '123'
EXCHANGE = str.maketrans('12', '21')
M = Q(137, 10000)
GRID = 10**220
ROOT_R = Q(3, 4)
THRESHOLD = Q(196, 25)


def ceil(n, d):
    return -(-n // d)


class Bound:
    """Closed rational interval stored as two outward-rounded grid integers."""

    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        assert lo <= hi, (lo, hi)
        self.lo, self.hi = lo, hi

    @classmethod
    def of(cls, a, b=None):
        low, high = Q(a) * GRID, Q(a if b is None else b) * GRID
        return cls(low.numerator // low.denominator, ceil(high.numerator, high.denominator))

    def __add__(self, other):
        return Bound(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Bound(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        values = [a * b for a, b in product(self.pair(), other.pair())]
        return Bound(min(values) // GRID, ceil(max(values), GRID))

    def __truediv__(self, other):
        assert other.lo > 0
        lower_divisor = other.hi if self.lo >= 0 else other.lo
        upper_divisor = other.lo if self.hi >= 0 else other.hi
        return Bound(self.lo * GRID // lower_divisor, ceil(self.hi * GRID, upper_divisor))

    def square(self):
        lower = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Bound(lower // GRID, ceil(max(self.lo**2, self.hi**2), GRID))

    def meet(self, other):
        return Bound(max(self.lo, other.lo), min(self.hi, other.hi))

    def pair(self):
        return [self.lo, self.hi]


ZERO, ONE, TWO, FOUR, HALF = map(Bound.of, (0, 1, 2, 4, Q(1, 2)))
BOX = (Bound.of(0, Q(1, 16)), Bound.of(0, M), Bound.of(-M, M))


class Difference:
    """Two values and coefficients of their exact difference."""

    def __init__(self, left, right, slope=(ZERO,) * 4):
        self.left, self.right, self.slope = left, right, slope

    @classmethod
    def constant(cls, value):
        return cls(value, value)

    def mean(self):
        return (self.left + self.right) * HALF

    def __add__(self, other):
        return Difference(self.left + other.left, self.right + other.right,
                          tuple(a + b for a, b in zip(self.slope, other.slope)))

    def __sub__(self, other):
        return Difference(self.left - other.left, self.right - other.right,
                          tuple(a - b for a, b in zip(self.slope, other.slope)))

    def __neg__(self):
        return Difference(-self.left, -self.right, tuple(-value for value in self.slope))

    def __mul__(self, other):
        left, right = self.mean(), other.mean()
        return Difference(self.left * other.left, self.right * other.right,
                          tuple(right * a + left * b for a, b in zip(self.slope, other.slope)))

    def __truediv__(self, other):
        left, right = self.left / other.left, self.right / other.right
        value, divisor = (left + right) * HALF, other.mean()
        return Difference(left, right, tuple((a - value * b) / divisor
                                             for a, b in zip(self.slope, other.slope)))


def factors(row, t, h, c, e, one):
    if row == '3':
        return one, c, t, h
    side_h = h if row == '1' else -h
    num = one + e * side_h
    den = one + e * t
    return (one - e) / den, num / den, (e + t) / den, (e + side_h) / num


def gain(row, h, c, e, one):
    if row == '3':
        return c
    side_h = h if row == '1' else -h
    return (one + e * side_h) / (one - e)


def chart_row(row, state, c, e, one):
    """Exact formula for point or secant evaluation."""
    r, k, t, h = state
    a, d, j, g = factors(row, t, h, c, e, one)
    odds = r * r
    base = (one - k) / (one + odds)
    y = base * odds * d * d
    z = base * a * a + y
    signed_s = (one - z) / (one + z)
    next_h = j * g
    if row == '2':
        next_h = -next_h
    return r * gain(row, h, c, e, one), signed_s * signed_s, (j * j + g * g * y) / (one + z), next_h


def mix(a, b, p):
    # For each value of p use the lower (or upper) endpoints of both inputs.
    low = min((GRID - v) * a.lo + v * b.lo for v in p.pair())
    high = max((GRID - v) * a.hi + v * b.hi for v in p.pair())
    return Bound(low // GRID, ceil(high, GRID))


def box_row(row, state, c, e):
    r, k, t, h = state
    a, d, j, g = factors(row, t, h, c, e, ONE)
    p = ONE - ONE / (ONE + r.square())
    assert 0 <= p.lo <= p.hi <= GRID
    y = (ONE - k) * p * d.square()
    z = (ONE - k) * mix(a.square(), d.square(), p)
    next_k = (TWO / (ONE + z) - ONE).square()
    next_t = (j.square() + g.square() * y) / (ONE + z)
    next_h = j * g
    if row == '2':
        next_h = -next_h
    return (r * gain(row, h, c, e, ONE),
            *(value.meet(limit) for value, limit in zip((next_k, next_t, next_h), BOX)))


def require_invariant(eta):
    elo, ehi = (strength / (2 - strength) for strength in eta)
    cmin, cmax = 1 - eta[1], 1 - eta[0]
    assert Q(16257, 20000) <= cmin < cmax <= Q(203233, 250000)
    amin = min(cmin, (1 - ehi) / (1 + ehi * M))
    amax = 1 + ehi * M
    assert Q(15, 16) * amin**2 > Q(3, 5) and amax**2 < Q(5, 3)
    assert max(M**2, ((ehi + M) / (1 + ehi * M))**2) < M
    return (Bound.of(cmin, cmax), Bound.of(elo, ehi),
            Bound.of((1 - ehi * M) / (1 - elo), (1 + ehi * M) / (1 - ehi)))


def trace(word, state, c, e):
    for row in word:
        state = box_row(row, state, c, e)
    return state


def matched_path(word, terminal, c, e, side, inlet):
    r = terminal
    for row in reversed(word):
        r = r / (c if row == '3' else side)
    path = [(r, *inlet)]
    for row in word:
        path.append(box_row(row, path[-1], c, e))
    for _ in range(10):
        path[-1] = (path[-1][0].meet(terminal), *path[-1][1:])
        for i in range(len(word) - 1, -1, -1):
            r, k, t, h = path[i]
            inverse = path[i + 1][0] / gain(word[i], h, c, e, ONE)
            path[i] = (r.meet(inverse), k, t, h)
        for i, row in enumerate(word):
            image = box_row(row, path[i], c, e)
            path[i + 1] = tuple(a.meet(b) for a, b in zip(path[i + 1], image))
    return path


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), ZERO)


def compare(word, candidate, guide, reference, terminal, c, e):
    common = 0
    for left, right in zip(reversed(guide), reversed(word)):
        if left != right:
            break
        common += 1
    assert common > 0

    # Secant of the transverse factor at the matched terminal.
    ref_k, ref_t = reference[-1][1:3]
    can_t = candidate[-1][2]
    ref_norm, can_norm = (ONE + ref_t).square(), (ONE + can_t).square()
    score = (-ONE / can_norm, -(ONE - ref_k) * (TWO + ref_t + can_t) / (ref_norm * can_norm), ZERO)
    slope = (ZERO,) * 3
    minimum = GRID
    for i in range(1, common + 1):
        left, right = reference[-i - 1], candidate[-i - 1]
        inputs = [Difference(a, b, tuple(ONE if j == k else ZERO for k in range(4)))
                  for j, (a, b) in enumerate(zip(left, right))]
        rows = [value.slope for value in chart_row(word[-i], inputs, *map(Difference.constant, (c, e, ONE)))]
        m, *a = rows[0]
        b = [row[0] for row in rows[1:]]
        transverse = list(zip(*(row[1:] for row in rows[1:])))
        divisor = m - dot(slope, b)
        assert divisor.lo * 10000 > 8128 * GRID
        minimum = min(minimum, divisor.lo)
        slope = tuple((dot(slope, col) - term) / divisor for col, term in zip(transverse, a))
        score = tuple(dot(score, col) + dot(score, b) * term for col, term in zip(transverse, slope))
    delta = [b - a for a, b in zip(reference[-common - 1][1:], candidate[-common - 1][1:])]
    balance = FOUR * (ONE + terminal).square() / (ONE + terminal.square())
    error = 5 * Q(7, 10)**len(guide)
    assert error < Q('1e-180')
    return balance * dot(score, delta) + Bound.of(-error, error), minimum


def pauli_row(row, state, c):
    # Components x, a, b, z in the native-language paper.
    x, a, b, z = state
    if row != '3':
        x, z = c * x, c * z
    if row != '1':
        a *= c
    if row != '2':
        b *= c
    scale = 2 / (1 + 2 * x * x + a * a + b * b + z * z)
    return tuple(scale * value for value in (x * (1 + z), a + b * z, b + a * z, z + x * x + a * b))


def pauli_chart(payload):
    x, a, b, z = payload
    u, v = 2 * x / (1 + z), (a + b) / (1 + z)
    return v / u, 1 - u * u - v * v, (1 - z) / (1 + z), (a - b) / (a + b)


def check_physical_chart(eta):
    seed = (Q(4, 5), Q(3, 5), Q(3, 5), Q(1))
    assert pauli_chart(seed) == (ROOT_R, 0, 0, 0)
    assert (2 * seed[0] + seed[1] + seed[2])**2 == THRESHOLD
    for strength in eta:
        c, e = 1 - strength, strength / (2 - strength)
        for rows in product(ROWS, repeat=4):
            payload, chart = seed, pauli_chart(seed)
            for row in rows:
                payload = pauli_row(row, payload, c)
                chart = chart_row(row, chart, c, e, Q(1))
                assert chart == pauli_chart(payload)
            r, k, t, _ = chart
            balance = 4 * (1 + r)**2 / (1 + r*r)
            assert balance * (1-k) / (1+t)**2 == (2*payload[0] + payload[1] + payload[2])**2
    return 2 * 3**4


def load_json(path):
    return json.loads(path.read_bytes())


def completion(path):
    status = load_json(path / 'status.json')
    envelope = load_json(path / 'result.json')
    assert status['status'] == 'COMPLETE' and status['stage'] == 'thinking'
    assert status['carrier_exit'] == 0 and status['verdict'] == 'propose'
    assert status['result_ref'] == str(path / 'result.json')
    assert status['completion_sentinel_ref'] == str(path / 'completion.sentinel')
    assert (path / 'carrier.exit').read_bytes() == b'0\n'
    assert (path / 'completion.sentinel').read_bytes() == b'complete\n'
    assert set(envelope) == {'conclusion', 'log_ref'}
    assert envelope['conclusion']['verdict'] == 'propose'
    return status, envelope['conclusion']


def read_inputs():
    for path, digest in PINS.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, path
    status, entry = completion(ENTRY)
    assert status['work_target'] == str(R566 / 'remaining-depth91-endpoint')
    assert entry['residual']['minimum_depth'] == 113
    assert entry['scope']['S_even'] == S and len(S) == 74
    assert entry['residual']['necessary_even_contexts_before_S'] == [A[:-len(S)], B[:-len(S)]]

    tight = load_json(TIGHT)
    endpoint = load_json(ENDPOINT)
    eta = tuple(map(Q, tight['closed_eta_bracket']))
    assert eta == tuple(map(Q, endpoint['strength_bracket']))
    exact_lo, exact_hi = (Q(n, 10**105) for n in tight['application_ratio_e105'])
    dyadic = 2**128
    lo, hi = exact_lo * dyadic, exact_hi * dyadic
    numerators = [lo.numerator // lo.denominator, ceil(hi.numerator, hi.denominator)]
    assert dyadic == endpoint['dyadic_denominator']
    assert numerators == endpoint['terminal_window_numerators']
    window = tuple(Q(n, dyadic) for n in numerators)
    assert 1 < window[0] < exact_lo < exact_hi < window[1] < Q(101, 100)
    assert window[1] < window[0]**2  # R and R² would give disjoint windows here.
    rows = re.findall(r'^\| (\d+) \| (\d+) \| (\d+) \| (\d+) \|[^\n]*$', DFA.read_text(), re.M)
    assert [int(row[0]) for row in rows] == list(range(16))
    return eta, window, (exact_lo, exact_hi), [tuple(map(int, row[1:])) for row in rows]


def gap_from_window(ratio, window):
    # Positive only for closed disjoint intervals. Touching is retained.
    lo, hi = ratio
    return max(window[0] - hi, lo - window[1])


def audit():
    eta, window, tight_window, edges = read_inputs()
    c, e, side = require_invariant(eta)
    physical_checks = check_physical_chart(eta)
    terminal = Bound.of(*window)
    assert gap_from_window(window, window) < 0
    assert all(gap_from_window((r, r), window) == 0 for r in window)
    tick = Q(1, 2**128)
    for r in (window[0] - tick, window[1] + tick):
        assert gap_from_window((r, r), window) == tick
    parity_even = {0, 4, 5, 6, 7, 8, 14, 15}
    assert all((i in parity_even) != (j in parity_even) for i, exits in enumerate(edges) for j in exits)

    def follow(word, tag=0):
        for row in word:
            tag = edges[tag][int(row) - 1]
        return tag

    connectors, pending = {0: ''}, deque([0])
    while pending:
        i = pending.popleft()
        for row in ROWS:
            j = follow(row, i)
            if j not in connectors:
                connectors[j] = connectors[i] + row
                pending.append(j)
    assert len(connectors) == 16

    w_ending = '13223113223113223113132231132' + '231132231132231' + S
    profiles = {}
    for name, period, ending, repeats in (
        ('W', '3231', w_ending, 300),
        ('P0', U, A, 180), ('P1', U, X, 180), ('P2', U, Y, 180),
        ('P3', U, Z, 180), ('P4', U, V, 180), ('P5', U, T, 180),
    ):
        routes = {}
        for parity, target in enumerate((4, 10)):
            loop = period.translate(EXCHANGE) if parity else period
            tail = ending.translate(EXCHANGE) if parity else ending
            assert len(loop) % 2 == 0
            assert all(len(loop) % d or loop != loop[:d] * (len(loop) // d)
                       for d in range(1, len(loop)))
            cut = next(i for i in range(16) if follow(loop, i) == i and follow(tail, i) == target)
            connector = connectors[cut]
            assert (len(connector + tail) % 2, follow(connector + loop + tail)) == (parity, target)
            routes[('even', 'odd')[parity]] = dict(
                period=loop, ending=tail, cut_tag=cut, connector=connector, target=target)
        guide = period * repeats + ending
        profiles[name] = (guide, matched_path(guide, terminal, c, e, side, (ZERO,) * 3), routes)

    def contrast(word, reference):
        guide, reference_path, _ = profiles[reference]
        candidate = matched_path(word, terminal, c, e, side, BOX)
        score, divisor = compare(word, candidate, guide, reference_path, terminal, c, e)
        return dict(score_difference=score.pair(), minimum_divisor=divisor)

    chain = []
    for reference, improvement, word, lower in (
        ('W', 'P0', U * 2 + A, '6.9e-141'),
        ('P0', 'P1', X[1:], '3.6e-144'),
        ('P1', 'P2', Y, '1.9e-148'),
        ('P2', 'P3', '311' + Y, '3e-152'),
        ('P3', 'P4', U + V, '2.6e-157'),
        ('P4', 'P5', T, '4.2e-174'),
    ):
        assert profiles[improvement][0].endswith(word)
        record = contrast(word, reference)
        assert Q(record['score_difference'][0], GRID) > Q(lower), (reference, record)
        chain.append(dict(record, reference=reference, improvement=improvement, suffix=word))

    pending = deque([(A, 'A', ''), (B, 'B', '')])
    layers = {}
    exclusions, stops = 0, 0
    closest = None
    while pending:
        stem, name, prepend = pending.popleft()
        word = prepend + stem
        depth = len(word)
        assert 112 <= depth <= 153
        reference = 'P2' if depth <= 133 else 'P3' if depth <= 137 else 'P4'
        record = dict(contrast(word, reference), stem=name, prepend=prepend, reference=reference)
        layers.setdefault(depth, []).append(record)
        if record['score_difference'][1] < 0:
            exclusions += 1
            continue
        physical = word.translate(EXCHANGE) if depth % 2 else word
        start = (Bound.of(ROOT_R), ZERO, ZERO, ZERO)
        root = trace(physical, start, c, e)[0]
        normalized = trace(word, start, c, e)[0]
        assert root.pair() == normalized.pair()
        gap = gap_from_window(tuple(Q(n, GRID) for n in root.pair()), window)
        assert gap > 0, (depth, word, root.pair())
        tag = follow(physical)
        required = 10 if depth % 2 else 4
        record['stop'] = dict(ratio=root.pair(), tag=tag, required=required, gap=str(gap))
        stops += 1
        if closest is None or gap < closest[0]:
            closest = gap, depth, name, prepend
        if depth < 153:
            pending.extend((stem, name, row + prepend) for row in ROWS)

    removed_b = [record for record in layers[113] if record['stem'] == 'B']
    assert {item['prepend'] for item in removed_b} == set(ROWS)
    assert all(item['score_difference'][1] < 0 for item in removed_b)
    live = [A if item['stem'] == 'A' else B for item in layers[153] if 'stop' in item]
    assert live == [A] * 8
    survivors = [item['prepend'] + A for item in layers[153] if 'stop' in item]
    heads = [word[:3] for word in survivors]
    assert all(len(word) == 153 and word[3:] == COMMON for word in survivors)
    assert heads == ['131', '231', '113', '213', '313', '123', '223', '323']
    mirrored = [word.translate(EXCHANGE) for word in survivors]
    cut_tags = {}
    for parity, suffixes, required in (('even', survivors, 4), ('odd', mirrored, 10)):
        expected = {i for i in range(16) if (i in parity_even) == (parity == 'odd')}
        for suffix in suffixes:
            assert {i for i in range(16) if follow(suffix, i) == required} == expected
        cut_tags[parity] = sorted(expected)

    # Compare the derived tree with the original receipt only after all computations.
    prior_status, original = completion(NATIVE)
    assert prior_status['work_target'] == str(TARGET)
    for basename in ('proof.md', 'verify_dominance.py', 'dominance-receipt.json'):
        artifact = original['verification']['artifacts'][basename]
        assert artifact == {'path': str(TARGET / basename), 'sha256': PINS[TARGET / basename]}
    prior = load_json(TARGET / 'dominance-receipt.json')
    assert len(prior['prepend_cover']['layers']) == len(layers) == 42
    for other in prior['prepend_cover']['layers']:
        records = layers[other['depth']]
        assert [(x['stem'], x['prepend'], 'stop' in x) for x in records] == [
            (('A', 'B')[x['context']], x['prepend'], 'stop' in x) for x in other['comparisons']]
        for ours, archived in zip(records, other['comparisons']):
            other_pair = [Q(n, 10**215) for n in archived['candidate_minus_profile_times_grid']]
            low, high = (Q(n, GRID) for n in ours['score_difference'])
            assert max(low, other_pair[0]) <= min(high, other_pair[1])
            if 'stop' in ours:
                assert archived['stop']['ratio_disjoint']
                assert ours['stop']['tag'] == archived['stop']['physical_root_tag']
                root_lo, root_hi = (Q(n, GRID) for n in ours['stop']['ratio'])
                old_lo, old_hi = (Q(n, 10**215) for n in archived['stop']['rooted_ratio_times_grid'])
                assert max(root_lo, old_lo) <= min(root_hi, old_hi)
    assert (sum(map(len, layers.values())), exclusions, stops) == (239, 152, 87)
    assert list(map(str, eta)) == original['scope']['eta']
    assert list(map(str, window)) == original['scope']['terminal_ratio']
    assert survivors == original['residual']['necessary_even_suffixes']
    assert mirrored == original['residual']['necessary_odd_suffixes']
    assert original['residual']['minimum_depth'] == 154
    witness = next(item for item in layers[153] if item['prepend'] + A == T)
    score_lo, score_hi = map(lambda n: Q(n, GRID), witness['score_difference'])
    assert Q('4.2e-174') < score_lo <= score_hi < Q('9.47e-174')
    ratio_lo, ratio_hi = map(lambda n: Q(n, GRID), witness['stop']['ratio'])
    assert Q('0.983798096166') <= ratio_lo <= ratio_hi <= Q('0.983798096167') < window[0]

    return {
        'source_pins': {str(path): digest for path, digest in PINS.items()},
        'native_stage': {'attempt': str(NATIVE), 'stage': 'thinking', 'verdict': 'propose', 'carrier_exit': 0},
        'grid': str(GRID), 'closed_eta': list(map(str, eta)),
        'closed_retention': [str(1-eta[1]), str(1-eta[0])],
        'closed_physical_ratio': list(map(str, window)),
        'tight_inner_ratio_input': list(map(str, tight_window)),
        'physical_chart_endpoint_word_checks': physical_checks,
        'squared_threshold': str(THRESHOLD),
        'permanent_exclusions': exclusions, 'rooted_stops': stops, 'comparisons': exclusions + stops,
        'closest_rooted_ratio_stop': dict(gap=str(closest[0]), depth=closest[1], stem=closest[2], prepend=closest[3]),
        'B_first_prepend_exclusions': removed_b,
        'first_possible_depth': 154, 'even_heads': heads, 'even_common_ending': COMMON,
        'even_suffixes': survivors, 'odd_suffixes': mirrored,
        'surviving_suffixes_required_cut_tags': cut_tags,
        'profile_routes': {name: profile[2] for name, profile in profiles.items()},
        'strict_profile_chain': chain, 'T_witness': witness, 'layers': layers,
    }


if __name__ == '__main__':
    assert __debug__, 'Run with Python assertions enabled'
    print(json.dumps(audit(), indent=2, sort_keys=True, allow_nan=False))
