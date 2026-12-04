"""Certify fixed-start midpoint phase variance, return counts and positive endpoints.

Run with Python 3. The two reported intervals are in units of (log 2)^2.
The root cells, child intersections and return graph use exact cubic arithmetic.
"""

from collections import Counter, defaultdict, deque
from fractions import Fraction
from functools import lru_cache
from itertools import accumulate
from math import isqrt
from typing import NamedTuple

# A triple represents a+b*beta+c*beta^2. Tile lengths and offsets are in
# quarter units, so the initial origin (beta^2-1)/4 has integral coordinates.
ZERO = (0, 0, 0)
WEIGHT = {"A": (4, 0, 0), "B": (-4, 4, 0), "C": (-4, -4, 4)}
IMAGE = {"A": "ABACABABACABA", "B": "ABACABACABA", "C": "ABACABA"}
DEN = 10**19
BETA_LO = 18392867552141611325
BETA_HI = BETA_LO + 1
UNIT = 1 << 70


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def subtract(left, right):
    return tuple(a - b for a, b in zip(left, right))


def twice(value):
    return tuple(2 * x for x in value)


def inflate(value):
    for _ in range(4):
        a, b, c = value
        value = (c, a + c, b + c)
    return value


def prefixes(word, origin=ZERO):
    return list(accumulate((WEIGHT[x] for x in word), add, initial=origin))


@lru_cache(None)
def cubic_bounds(triple):
    """Enclose a field element with common denominator DEN squared."""
    a, b, c = triple
    linear = (b * BETA_LO, b * BETA_HI)
    quadratic = (c * BETA_LO**2, c * BETA_HI**2)
    base = a * DEN**2
    return (base + min(linear) * DEN + min(quadratic),
            base + max(linear) * DEN + max(quadratic))


def positive(triple):
    if triple == ZERO:
        return False
    lower, upper = cubic_bounds(triple)
    assert lower > 0 or upper < 0, "increase beta precision for this comparison"
    return lower > 0


def overlaps(x, y, offset):
    return (positive(add(twice(WEIGHT[x]), offset))
            and positive(subtract(WEIGHT[y], offset)))


def graph():
    # For 20<u<30, kappa >= 1 and w_X > 1/2 give these root-index bounds.
    # Including the entire root cells gives a superset of the required seeds.
    word = "A"
    while len(word) < 121:
        word = "".join({"A": "AB", "B": "AC", "C": "A"}[x] for x in word)
    origins = prefixes(word, (-1, 0, 1))
    seeds = set()
    for i in range(61):
        for j in range(121):
            offset = subtract(twice(origins[i]), origins[j])
            if overlaps(word[i], word[j], offset):
                seeds.add((word[i], word[j], offset))

    starts = {x: prefixes(children) for x, children in IMAGE.items()}
    assert all(starts[x][-1] == inflate(WEIGHT[x]) for x in IMAGE)
    pending = deque(sorted(seeds))
    reached = set(seeds)
    outgoing = {}
    while pending:
        state = pending.popleft()
        x, y, offset = state
        edges = []
        for i, child_x in enumerate(IMAGE[x]):
            base = add(inflate(offset), twice(starts[x][i]))
            for j, child_y in enumerate(IMAGE[y]):
                child_offset = subtract(base, starts[y][j])
                if overlaps(child_x, child_y, child_offset):
                    child = (child_x, child_y, child_offset)
                    edges.append((child, i, j))
                    if child not in reached:
                        reached.add(child)
                        pending.append(child)
        outgoing[state] = edges
    return seeds, outgoing


def visit(start, neighbors):
    found = {start}
    pending = [start]
    while pending:
        for target in neighbors[pending.pop()]:
            if target not in found:
                found.add(target)
                pending.append(target)
    return found


class Interval(NamedTuple):
    """Outward-rounded endpoints, in units of 2^-70."""
    lo: int
    hi: int

    @classmethod
    def integer(cls, n):
        return cls(n * UNIT, n * UNIT)

    @classmethod
    def cubic(cls, triple):
        lo, hi = cubic_bounds(triple)
        return cls(lo * UNIT // DEN**2, -(-hi * UNIT // DEN**2))

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def times_integer(self, n):
        a, b = n * self.lo, n * self.hi
        return Interval(min(a, b), max(a, b))

    def __mul__(self, other):
        products = [x * y for x in self for y in other]
        return Interval(min(products) // UNIT, -(-max(products) // UNIT))

    def divide_positive(self, other):
        assert other.lo > 0
        inverse = Interval(UNIT**2 // other.hi, -(-UNIT**2 // other.lo))
        return self * inverse


def cell_width(state):
    """Eight times the unscaled width; the common factor cancels in ratios."""
    x, y, offset = state
    first = Interval.cubic(twice(WEIGHT[x]))
    second = Interval.cubic(subtract(WEIGHT[y], offset))
    left = Interval.cubic(offset).times_integer(-1)
    return Interval(min(first.lo, second.lo) - max(0, left.hi),
                    min(first.hi, second.hi) - max(0, left.lo))


def transition(states, outgoing):
    index = {state: i for i, state in enumerate(states)}
    widths = [cell_width(state) for state in states]
    growth = Interval.cubic(inflate((1, 0, 0)))
    rows = []
    for i, state in enumerate(states):
        counts = Counter(index[child] for child, _, _ in outgoing[state])
        denominator = growth * widths[i]
        row = [(j, widths[j].times_integer(count).divide_positive(denominator))
               for j, count in sorted(counts.items())]
        assert sum(p.lo for _, p in row) <= UNIT <= sum(p.hi for _, p in row)
        rows.append(row)
    return rows, widths


def step(rows, vector):
    return [sum((prob * vector[j] for j, prob in row), Interval.integer(0))
            for row in rows]


def after(rows, vector, steps):
    for _ in range(steps):
        vector = step(rows, vector)
    return vector


def hull(values):
    return Interval(min(v.lo for v in values), max(v.hi for v in values))


def variance(rows, rewards):
    lags = 32
    f = [Interval.integer(r) for r in rewards]
    future = f
    score = [x * x for x in f]
    for _ in range(1, lags):
        future = step(rows, future)
        score = [s + (x * y).times_integer(2) for s, x, y in zip(score, f, future)]
    residual = hull(step(rows, future))
    tail = 12000 * (max(rewards) - min(rewards)) * (residual.hi - residual.lo)
    mean = hull(after(rows, f, 32))
    history = hull(after(rows, score, 32)) + (mean * mean).times_integer(1 - 2 * lags)
    return Interval(history.lo - tail, history.hi + tail)


def slope_return_counts(outgoing):
    """Count interior joint returns with prescribed total digit reward."""
    scores = {
        "A": {2: 0, 4: 0, 8: 0, 10: 0, 3: 1, 5: 1, 7: 1, 9: 1},
        "B": {2: 0, 4: 0, 6: 0, 8: 0, 3: 1, 5: 1, 7: 1},
        "C": {2: 0, 4: 0, 3: 1},
    }
    weighted = {}
    for state, edges in outgoing.items():
        left, right, _ = state
        weighted[state] = [
            (child, 2 * scores[right][j] - scores[left][i])
            for child, i, j in edges if i in scores[left] and j in scores[right]
        ]

    start = ("A", "B", (-5, 0, 1))
    counts = {start: Counter({0: 1})}
    for _ in range(128):
        following = defaultdict(Counter)
        for state, totals in counts.items():
            for child, reward in weighted[state]:
                target = following[child]
                for score, number in totals.items():
                    target[score + reward] += number
        counts = following
    return counts[start][-16], counts[start][104]


def tight_certificate(outgoing, rounds):
    # Shortest distances from a virtual source with zero-weight edges to every vertex.
    potential = dict.fromkeys(outgoing, 0)
    for _ in range(rounds):
        following = potential.copy()
        for source, edges in outgoing.items():
            for target, i, j, cost in edges:
                following[target] = min(following[target], potential[source] + cost)
        potential = following
    tight = {}
    for source, edges in outgoing.items():
        local = []
        for target, i, j, cost in edges:
            assert cost >= potential[target] - potential[source]
            if cost == potential[target] - potential[source]:
                local.append((target, i, j))
        tight[source] = local
    core = set(outgoing)
    while True:
        sources, targets = set(), set()
        for source in core:
            for target, _, _ in tight[source]:
                if target in core:
                    sources.add(source)
                    targets.add(target)
        remaining = sources & targets
        if remaining == core:
            break
        core = remaining
    recurrent = {(source, target, i, j) for source in core
                 for target, i, j in tight[source] if target in core}
    return (min(potential.values()), max(potential.values()),
            sum(map(len, tight.values())), len(core), len(recurrent)), recurrent

DETACHED = {"A": {2, 4, 8, 10}, "B": {2, 4, 6, 8}, "C": {2, 4}}
DIMER_SPLITS = {"A": {3, 9}, "B": {3, 5, 7}, "C": {3}}
SMALL_CYCLE = [
    (("A", "B", (-9, -4, 5)), 2, 7),
    (("A", "C", (-1, 4, -3)), 8, 5),
    (("A", "B", (-9, 8, -3)), 10, 5),
]
CENTRAL_CYCLE = [
    (("A", "C", (-5, 0, 1)), 4, 3),
    (("A", "C", (-5, -8, 5)), 6, 3),
]

def small_lift(outgoing):
    lifted = {}
    for source, edges in outgoing.items():
        x, y, _ = source
        for detached in (False, True):
            for split in (False, True):
                row = []
                for target, i, j in edges:
                    paid_singleton = split and j in (1, len(IMAGE[y]) - 2)
                    nonideal = target[0] != "A" or target[1] == "A"
                    middle = (x, i) == ("A", 6)
                    extreme = i in (0, len(IMAGE[x]) - 1)
                    counted_a = not nonideal and (middle or (detached and extreme))
                    cost = 3 * paid_singleton + 7 * (nonideal or counted_a) - 1
                    dest = target, i in DETACHED[x], j in DIMER_SPLITS[y]
                    row.append((dest, i, j, cost))
                lifted[source, detached, split] = row
    return lifted

def check_core(recurrent, cycle):
    expected = {(source, cycle[(k + 1) % len(cycle)][0], i, j)
                for k, (source, i, j) in enumerate(cycle)}
    assert len(recurrent) == len(cycle)
    assert {source for source, _, _, _ in recurrent} == {target for _, target, _, _ in recurrent}
    assert {(source[0], target[0], i, j) for source, target, i, j in recurrent} == expected


def rational_interval(value):
    value = Fraction(value) * UNIT
    return Interval(value.numerator // value.denominator,
                    -(-value.numerator // value.denominator))

def square_root_interval(value):
    scaled = value * UNIT**2
    root = isqrt(scaled.numerator // scaled.denominator)
    return Interval(root, root + 1)

def subtract_interval(left, right):
    return left + right.times_integer(-1)

def log_one_to_two(value):
    assert UNIT <= value.lo <= value.hi <= 2 * UNIT
    ratio = subtract_interval(value, ONE).divide_positive(value + ONE)
    factor = ratio * ratio
    term, total = ratio, ZERO_INTERVAL
    for j in range(24):
        total += term.divide_positive(Interval.integer(2 * j + 1))
        term *= factor
    result = total.times_integer(2)
    # The omitted positive tail is below 2^-70 for 0 <= ratio <= 1/3.
    assert 2 * 9 * UNIT < 49 * 8 * 3**49
    return Interval(result.lo, result.hi + 1)

def negative_log_scalar(value):
    assert 0 < value <= UNIT
    exponent = 0
    while 2 * value <= UNIT:
        value *= 2
        exponent += 1
    reciprocal = ONE.divide_positive(Interval(value, value))
    reciprocal = Interval(max(UNIT, reciprocal.lo), min(2 * UNIT, reciprocal.hi))
    return LOG_TWO.times_integer(exponent) + log_one_to_two(reciprocal)

def negative_log(value):
    return Interval(negative_log_scalar(value.hi).lo,
                    negative_log_scalar(value.lo).hi)

@lru_cache(None)
def response_descriptions(parent, digit):
    length = len(IMAGE[parent])
    if digit > length // 2:
        return response_descriptions(parent, length - 1 - digit)[::-1]
    if digit < 3:
        return (("F0", "F4"), ("F1", "F3"), ("F2", "0"))[digit]
    if (parent, digit) == ("A", 5):
        return "1", "k"
    if (parent, digit) == ("A", 6):
        return "tau", "tau"
    if IMAGE[parent][digit] == "A":
        return "0", "0"
    return "1", "1"

def response_value(name, s, seed, q_squared, a_squared, a_zero, k):
    if name == "0":
        return ZERO_INTERVAL
    if name == "1":
        return ONE
    if name == "k":
        return k
    if name == "tau":
        return subtract_interval(ONE, k).divide_positive(subtract_interval(ONE, s * k))
    az = a_zero * seed
    saz = s * az
    combined = subtract_interval(ONE, s * (a_squared + az))
    if name == "F0":
        numerator = a_zero + subtract_interval(q_squared, s * a_squared) * seed
        return numerator.divide_positive(combined)
    if name == "F1":
        return a_squared.divide_positive(subtract_interval(ONE, saz))
    if name == "F2":
        return az
    if name == "F3":
        return subtract_interval(ONE, az).divide_positive(subtract_interval(ONE, saz))
    assert name == "F4"
    return subtract_interval(subtract_interval(ONE, a_squared), saz).divide_positive(combined)

ZERO_INTERVAL = Interval.integer(0)
ONE = Interval.integer(1)
LOG_TWO = log_one_to_two(Interval.integer(2))

def central_lift(outgoing):
    rho_lo, rho_hi = Fraction(99, 200), Fraction(101, 200)
    q = Interval(square_root_interval(1 / (1 + 2 * rho_hi**2)).lo,
                 square_root_interval(1 / (1 + 2 * rho_lo**2)).hi)
    q_squared = q * q
    a = (ONE + q) * rational_interval(Fraction(1, 2))
    a_squared = a * a
    a_zero = subtract_interval(ONE, q_squared) * rational_interval(Fraction(1, 2))
    k = Interval(rational_interval(4 / (4 + rho_hi**2)).lo,
                 rational_interval(4 / (4 + rho_lo**2)).hi)
    panels = 512

    @lru_cache(None)
    def loss(kind, name, seed):
        lower, upper = 0, 0
        for j in range(panels + 1):
            y = rational_interval(Fraction(j, panels))
            s = y * y
            if kind == "middle":
                f = k
            else:
                z = response_value(name, s, Interval.integer(seed),
                                   q_squared, a_squared, a_zero, k)
                z = Interval(max(0, z.lo), min(UNIT, z.hi))
                f = a_zero * z
                if kind == "pair":
                    f += a_squared
            value = negative_log(subtract_interval(ONE, s * f)).divide_positive(s) if j else f
            if j < panels:
                lower += value.lo
            if j > 0:
                upper += value.hi
        return Interval(lower // panels, -(-upper // panels))

    middle = subtract_interval(LOG_TWO.times_integer(2), loss("middle", "0", 0))
    assert middle.lo > 0

    @lru_cache(None)
    def reward(parent, digit, name):
        near = min(digit, len(IMAGE[parent]) - 1 - digit)
        if near < 2:
            kind = "pair" if near == 0 else "single"
            bounds = hull([loss(kind, name, seed) for seed in (0, 1)])
            return subtract_interval(LOG_TWO.times_integer(2 - near), bounds)
        if (parent, digit) == ("A", 6):
            return middle
        return ZERO_INTERVAL if IMAGE[parent][digit] == "A" else LOG_TWO

    lifted = {}
    for source, edges in outgoing.items():
        x, y, _ = source
        for target, i, j in edges:
            lifted[target, x, i, y, j] = []
    for key, row in lifted.items():
        source, px, pi, py, pj = key
        x, y, _ = source
        for target, i, j in outgoing[source]:
            left = reward(x, i, response_descriptions(px, pi)[int(i > len(IMAGE[x]) // 2)])
            right = reward(y, j, response_descriptions(py, pj)[int(j > len(IMAGE[y]) // 2)])
            l_bound = 2 if (x, i) == ("A", 6) else 2 * max(0, left.lo) // middle.hi
            u_bound = 2 * max(0, LOG_TWO.lo - right.hi) // middle.hi
            row.append(((target, x, i, y, j), i, j, l_bound + 2 * u_bound - 1))
    return lifted


def periodic_phase(outgoing, cycle, roots, prefix, phase_bounds):
    tape = "A"
    while len(tape) <= max(roots):
        tape = "".join({"A": "AB", "B": "AC", "C": "A"}[x] for x in tape)
    origins = prefixes(tape, (-1, 0, 1))
    i, j = roots
    initial_state = tape[i], tape[j], subtract(twice(origins[i]), origins[j])
    state = initial_state
    prefix_edges = []
    for left, right in prefix:
        prefix_edges.append((state, left))
        target, = [target for target, i, j in outgoing[state] if (i, j) == (left, right)]
        state = target
    assert state == cycle[0][0]
    starts = {parent: prefixes(children) for parent, children in IMAGE.items()}
    numerator, growth = (0, 0, 0), (1, 0, 0)
    for (source, left, right), (target, _, _) in zip(cycle, cycle[1:] + cycle[:1]):
        assert (target, left, right) in outgoing[source]
        numerator = add(inflate(numerator), starts[source[0]][left])
        growth = inflate(growth)
    coordinate = Interval.cubic(numerator).divide_positive(
        Interval.cubic(subtract(growth, (1, 0, 0))))
    lam = Interval.cubic(inflate((1, 0, 0)))
    tail_coordinate = coordinate
    for (x, y, offset), left, _ in cycle:
        other = coordinate.times_integer(2) + Interval.cubic(offset)
        guard = min(coordinate.lo, other.lo,
                    subtract_interval(Interval.cubic(WEIGHT[x]), coordinate).lo,
                    subtract_interval(Interval.cubic(WEIGHT[y]), other).lo)
        assert 25 * guard > UNIT  # Coordinates are in quarter units.
        coordinate = lam * coordinate + Interval.cubic(starts[x][left]).times_integer(-1)
    coordinate = tail_coordinate
    for (x, y, offset), left in reversed(prefix_edges):
        coordinate = (coordinate + Interval.cubic(starts[x][left])).divide_positive(lam)
        other = coordinate.times_integer(2) + Interval.cubic(offset)
        assert 0 < coordinate.lo <= coordinate.hi < Interval.cubic(WEIGHT[x]).lo
        assert 0 < other.lo <= other.hi < Interval.cubic(WEIGHT[y]).lo
    beta = Interval.cubic((0, 1, 0))
    inverse = ONE.divide_positive(beta)
    kappa = beta.divide_positive(Interval.integer(2) + inverse.times_integer(-1)
                                 + inverse * inverse * inverse)
    tape_coordinate = Interval.cubic(origins[i]) + coordinate
    phase = (kappa * tape_coordinate).divide_positive(Interval.integer(4))
    lo, hi = phase_bounds
    assert lo * UNIT < 10**6 * phase.lo <= 10**6 * phase.hi < hi * UNIT
    return numerator


def positive_endpoint_certificates(outgoing):
    regimes = (
        (small_lift(outgoing), 7, SMALL_CYCLE, (28, 56), [],
         (28719513, 28719514), (360, 3908, -6, 0, 129, 3, 3)),
        (central_lift(outgoing), 5, CENTRAL_CYCLE, (19, 39),
         [(4, 2), (4, 12), (4, 5), (6, 7)],
         (20003836, 20003837), (977, 11229, -5, 0, 1766, 2, 2)),
    )
    for lift, rounds, cycle, roots, prefix, phase_bounds, expected in regimes:
        statistics, recurrent = tight_certificate(lift, rounds)
        observed = (len(lift), sum(map(len, lift.values())), *statistics)
        assert observed == expected
        check_core(recurrent, cycle)
        periodic_phase(outgoing, cycle, roots, prefix, phase_bounds)
        print(f"Positive period {len(cycle)}: {observed}, phase bounds {phase_bounds} / 10^6")


def certify():
    def polynomial(n):
        return n**3 - n**2 * DEN - n * DEN**2 - DEN**3

    assert polynomial(BETA_LO) < 0 < polynomial(BETA_HI) and BETA_LO > DEN
    seeds, outgoing = graph()
    states = sorted(outgoing)
    forward = {s: {child for child, _, _ in edges} for s, edges in outgoing.items()}
    backward = {s: set() for s in states}
    for source, neighbors in forward.items():
        for dest in neighbors:
            backward[dest].add(source)
    assert len(visit(states[0], forward)) == len(visit(states[0], backward)) == len(states)
    edges = [edge for targets in outgoing.values() for edge in targets]
    resets = sum(i == j == 3 and child[:2] == ("C", "C") for child, i, j in edges)
    assert (len(seeds), len(states), len(edges), resets) == (59, 90, 977, 4)
    print(f"{len(seeds)} seed states, {len(states)} reachable states, "
          f"{len(edges)} labelled edges, {resets} simultaneous resets")

    rows, widths = transition(states, outgoing)
    anchor = max(range(len(states)), key=lambda i: widths[i].lo)
    atom = [Interval.integer(int(i == anchor)) for i in range(len(states))]
    assert min(v.lo for v in after(rows, atom, 6)) * 1000 >= UNIT
    fixed = variance(rows, [2 * int(y != "A") - int(x != "A") for x, y, _ in states])
    generic = variance(rows, [int(x != "A") for x, _, _ in states]).times_integer(5)
    for label, result, expected in (("fixed", fixed, (1107283, 1107284)),
                                    ("generic", generic, (1138071, 1138072))):
        bounds = (result.lo * 10**6 // UNIT, -(-result.hi * 10**6 // UNIT))
        assert bounds == expected
        print(f"{label} normalized variance in [{bounds[0]}, {bounds[1]}] / 1000000")


    low, high = slope_return_counts(outgoing)
    assert low > 7 * 10**58 and high > 3 * 10**61
    assert BETA_HI**4 * 100 < 1145 * DEN**4
    assert (7 * 10**58)**500 * 100**(128 * 217) > 1145**(128 * 217)
    print(f"128-step returns with scores -16 and 104: {low}, {high}")

    positive_endpoint_certificates(outgoing)


if __name__ == "__main__":
    certify()
