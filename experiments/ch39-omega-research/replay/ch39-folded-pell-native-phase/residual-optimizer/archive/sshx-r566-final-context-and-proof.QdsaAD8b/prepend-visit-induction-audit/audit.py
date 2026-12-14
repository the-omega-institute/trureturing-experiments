"""Recompute the matched Pell comparisons and all reachable prepend states."""
import ast
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

EVIDENCE = Path("/tmp/ch39-8453-evidence")
REPLAY = EVIDENCE / ("8453-depth124-closure-root.qOFUI7LW/relocated delivery/"
                     "experiments/ch39-omega-research/replay")
TIE = REPLAY / "ch39-folded-pell-native-phase/tie-124"
R562 = (EVIDENCE / "sshx-r562-structural-and-delivery.AOheYuGZ"
        / "residual-tail-optimizer-derivative")
PINS = {
    REPLAY / "ch39-folded-pell-native-language.py":
        "f74f6971d261039df55f2c9f084964942fa3ee4aa513306ef15f9c60631d3f08",
    REPLAY / "ch39-folded-pell-all-tags-closure.md":
        "9b6d0ae2c7922ffbcd6d11ad79db09f928051178a274b6e91174905541d00d02",
    TIE / "matched.py":
        "b4779a22a5ca6df81534a7297a3e8f5cc9fb31cd08bbbb23cfb5fc4af3bb6d95",
    TIE / "endpoint-window.json":
        "846a0e08bc000a1d2d8760453a492cf18a5fc2313fc289f3b98b801fe625f3a0",
    R562 / "optimizer-receipt.json":
        "c7cb600616be8696e89ddf2d7d03b9fe5d6fe226642abee6384e804a7d51c3ac",
    R562 / "proof.md":
        "898ba9b6935c4e46437c5e6545a25f909e6505f08ad4e0e7afbbaff48d3fe229",
}
ROWS = "123"
A, B = "1132231132231", "2132231132231"
U = "132231"
EXCHANGE = str.maketrans("12", "21")
BOX_CAP = F(137, 10000)
SCALE = 10**107
ZERO = (0, 0, 0, 0)


def load_inputs():
    sources = {path: path.read_bytes() for path in PINS}
    for path, data in sources.items():
        assert sha256(data).hexdigest() == PINS[path], path
    native = ast.parse(sources[REPLAY / "ch39-folded-pell-native-language.py"])
    constants = {}
    for node in native.body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
            if name in {"TRANSITIONS", "ACCEPTING", "SEED"}:
                constants[name] = ast.literal_eval(node.value)
    assert constants["ACCEPTING"] == {0, 2, 4, 10}
    assert constants["SEED"] == (2, 1, 1, -2)
    endpoint = json.loads(sources[TIE / "endpoint-window.json"])
    prior = json.loads(sources[R562 / "optimizer-receipt.json"])
    eta = tuple(map(F, endpoint["strength_bracket"]))
    window = tuple(F(n, endpoint["dyadic_denominator"])
                   for n in endpoint["terminal_window_numerators"])
    assert tuple(map(str, eta)) == tuple(prior["closure"]["strength"])
    assert tuple(map(str, window)) == tuple(prior["closure"]["terminal_ratio_window"])
    assert prior["closure"]["threshold"] == "196/25"
    assert prior["1322"]["minimum_depth"] == 88
    assert prior["1322"]["layers"][-1]["survivors"] == [A, B]
    suffix = prior["1322"]["even_suffix"]
    assert len(suffix) == 74 and suffix.startswith("1322")
    assert prior["comparator"]["period"] == "31"
    assert prior["comparator"]["ending"] == U * 2 + suffix
    return constants["TRANSITIONS"], eta, window, suffix, prior


def follow(edges, word, start=0):
    for row in word:
        start = edges[start][int(row) - 1]
    return start


def cylinder(context, word):
    if not word:
        return "", "short"
    if context == B:
        return word[-1:], "excluded_by_P"
    if word.endswith(("1", "2", "33")):
        width = 2 if word.endswith("33") else 1
        return word[-width:], "excluded_by_P"
    if len(word) >= 3 and word.endswith("13"):
        return word[-3:], "excluded_by_Q"
    if len(word) >= 4 and word.endswith("23"):
        return word[-4:], "residual"
    return word, "short"


def closed_graph(edges, context, suffix, odd):
    """Close under prepends and verify each cut set by forward evaluation."""
    orient = (lambda word: word.translate(EXCHANGE)) if odd else str
    target = 10 if odd else 4

    def canonical_state(prepend):
        cut = tuple(q for q in range(len(edges))
                    if follow(edges, orient(prepend + context + suffix), q) == target)
        return cylinder(context, prepend)[0], cut

    initial = canonical_state("")
    witnesses = {initial: ""}
    rows = {}
    pending = [initial]
    while pending:
        state = pending.pop()
        inspected, cut = state
        prepend = witnesses[state]
        assert canonical_state(prepend) == state
        kind = cylinder(context, prepend)[1]
        successors = {}
        for row in ROWS:
            new_word = row + prepend
            next_inspected, next_kind = cylinder(context, new_word)
            if kind != "short":
                assert (next_inspected, next_kind) == (inspected, kind)
            column = int(orient(row)) - 1
            preimage = tuple(q for q, exits in enumerate(edges) if exits[column] in cut)
            child = next_inspected, preimage
            assert child == canonical_state(new_word)
            successors[orient(row)] = child
            if child not in witnesses:
                witnesses[child] = new_word
                pending.append(child)
        rows[state] = {"kind": kind, "rooted": 0 in cut, "edges": successors}

    def key(state):
        inspected, cut = state
        return inspected + ":" + ",".join(map(str, cut))

    return {"initial": key(initial), "states": {
        key(state): {**entry, "edges": {r: key(s) for r, s in entry["edges"].items()}}
        for state, entry in rows.items()
    }}


class Difference:
    """Exact difference data using U'/V' - U/V = (delta U - (U/V) delta V)/V'."""

    def __init__(self, left, right, coefficients=ZERO):
        self.left = left
        self.right = right
        self.coefficients = coefficients

    @classmethod
    def constant(cls, item):
        return item if isinstance(item, cls) else cls(item, item)

    def __add__(self, other):
        other = self.constant(other)
        return Difference(self.left + other.left, self.right + other.right,
                          tuple(x + y for x, y in zip(self.coefficients, other.coefficients)))

    __radd__ = __add__

    def __neg__(self):
        return Difference(-self.left, -self.right, tuple(-x for x in self.coefficients))

    def __sub__(self, other):
        return self + -self.constant(other)

    def __rsub__(self, other):
        return self.constant(other) + -self

    def __mul__(self, other):
        other = self.constant(other)
        return Difference(self.left * other.left, self.right * other.right,
                          tuple(x * other.right + self.left * y
                                for x, y in zip(self.coefficients, other.coefficients)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.constant(other)
        left = self.left / other.left
        right = self.right / other.right
        return Difference(left, right, tuple((x - left * y) / other.right
                                             for x, y in zip(self.coefficients, other.coefficients)))

    def __rtruediv__(self, other):
        return self.constant(other) / self


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def transfer(word):
    centers = word.count("3")
    return 5 * F(5, 8)**(len(word) - centers) * F(17, 40)**centers


def row_factors(row, c, e, t, h):
    if row == "3":
        return 1, c, t, h, c, 1
    sign = 1 if row == "1" else -1
    side = 1 + sign * e * h
    trace = 1 + e * t
    return (1 - e) / trace, side / trace, (e + t) / trace, (e + sign * h) / side, side / (1 - e), sign


def difference_matrix(row, left, right, c, e):
    r, ss, t, h = (Difference(x, y, tuple(int(i == j) for j in range(4)))
                   for i, (x, y) in enumerate(zip(left, right, strict=True)))
    a, d, j, g, gain, sign = row_factors(row, Difference.constant(c),
                                         Difference.constant(e), t, h)
    y_left = (1 - ss) / (1 + r * r)
    y = y_left * r * r * d * d
    z = y_left * a * a + y
    radial = (1 - z) / (1 + z)
    outputs = r * gain, radial * radial, (j * j + g * g * y) / (1 + z), sign * j * g
    return tuple(item.coefficients for item in outputs)


class Calculation:
    def __init__(self, interval, grid, eta, window):
        self.I = interval
        self.grid = grid
        self.window = interval(*window)
        self.c = interval(1 - eta[1], 1 - eta[0])
        e_low, e_high = (x / (2 - x) for x in eta)
        self.e = interval(e_low, e_high)
        m = BOX_CAP
        self.box = interval(0, F(1, 16)), interval(0, m), interval(-m, m)
        self.side_gain = interval((1 - e_high * m) / (1 - e_low),
                                  (1 + e_high * m) / (1 - e_high))
        assert F(16257, 20000) <= 1 - eta[1] <= 1 - eta[0] <= F(203233, 250000)
        assert (1 + e_high * m)**2 < F(5, 3)
        factor = min(1 - eta[1], (1 - e_high) / (1 + e_high * m))
        assert F(15, 16) * factor**2 > F(3, 5)
        assert ((e_high + m) / (1 + e_high * m))**2 < m

    def intersection(self, left, right):
        lo, hi = max(left.lo, right.lo), min(left.hi, right.hi)
        assert lo <= hi
        return self.I.bounds(lo, hi)

    def square(self, interval):
        squared = interval * interval
        return self.I.bounds(max(0, squared.lo), squared.hi)

    def step(self, row, state):
        r, ss, t, h = state
        a, d, j, g, gain, sign = row_factors(row, self.c, self.e, t, h)
        p = 1 - 1 / (1 + self.square(r))
        a2, d2 = self.square(self.I.coerce(a)), self.square(d)
        # Each endpoint of the convex mixture is monotone in a² and d².
        grid = self.grid
        low = min((grid - x) * a2.lo + x * d2.lo for x in (p.lo, p.hi))
        high = max((grid - x) * a2.hi + x * d2.hi for x in (p.lo, p.hi))
        z = (1 - ss) * self.I.bounds(low // grid, -(-high // grid))
        y = (1 - ss) * p * d2
        transverse = (self.square(2 / (1 + z) - 1),
                      (self.square(j) + self.square(g) * y) / (1 + z),
                      sign * j * g)
        return (r * gain, *(self.intersection(x, y) for x, y in
                            zip(transverse, self.box, strict=True)))

    def rooted(self, word, inlet=F(3, 4)):
        state = (self.I(inlet), *((self.I(0),) * 3))
        for row in word:
            state = self.step(row, state)
        return state

    def enclose(self, word, pure):
        inlet = self.window
        for row in reversed(word):
            inlet /= self.c if row == "3" else self.side_gain
        path = [(inlet, *((self.I(0),) * 3 if pure else self.box))]
        for row in word:
            path.append(self.step(row, path[-1]))
        for _ in range(12):
            path[-1] = (self.intersection(path[-1][0], self.window), *path[-1][1:])
            for i in reversed(range(len(word))):
                ratio, ss, t, h = path[i]
                gain = row_factors(word[i], self.c, self.e, t, h)[4]
                path[i] = (self.intersection(ratio, path[i + 1][0] / gain), ss, t, h)
            for i, row in enumerate(word):
                image = self.step(row, path[i])
                path[i + 1] = tuple(self.intersection(x, y)
                                    for x, y in zip(path[i + 1], image, strict=True))
        return path

    def compare(self, left_word, right_word, left_path, right_path, error):
        count = 0
        for left_row, right_row in zip(reversed(left_word), reversed(right_word)):
            if left_row != right_row:
                break
            count += 1
        assert count
        _, ls, lt, _ = left_path[-1]
        _, _, rt, _ = right_path[-1]
        # Common terminal R allows a factored score difference.
        lnorm, rnorm = (1 + lt) * (1 + lt), (1 + rt) * (1 + rt)
        form = (-1 / rnorm, -(1 - ls) * (2 + lt + rt) / (lnorm * rnorm), self.I(0))
        relation = (self.I(0),) * 3
        min_divisor = self.grid
        for offset in range(1, count + 1):
            row = left_word[-offset]
            matrix = difference_matrix(row, left_path[-1 - offset], right_path[-1 - offset],
                                       self.c, self.e)
            first, *rest = matrix
            ratio_column, *columns = zip(*rest, strict=True)
            divisor = first[0] - dot(relation, ratio_column)
            assert divisor.lo > 0
            min_divisor = min(min_divisor, divisor.lo)
            relation = tuple((dot(relation, col) - a) / divisor
                             for col, a in zip(columns, first[1:], strict=True))
            ratio_contribution = dot(form, ratio_column)
            form = tuple(dot(form, col) + ratio_contribution * p
                         for col, p in zip(columns, relation, strict=True))
        transverse_delta = tuple(y - x for x, y in
                                 zip(left_path[-1-count][1:], right_path[-1-count][1:], strict=True))
        r = self.window
        balance = 4 * (1 + r) * (1 + r) / (1 + r * r)
        result = balance * dot(form, transverse_delta) + self.I(-error, error)
        return {"shared_rows": count, "lower_divisor_e12": min_divisor * 10**12 // self.grid,
                "score_gap_e107": result.grid_pair(SCALE)}


def main():
    edges, eta, window, suffix, prior = load_inputs()
    primitives = run_path(str(TIE / "matched.py"))
    calc = Calculation(primitives["Interval"], primitives["GRID"], eta, window)
    graphs = {name: {context: closed_graph(edges, context, suffix, odd) for context in (A, B)}
              for odd, name in enumerate(("even", "odd"))}
    counts = {ori: {c: len(g["states"]) for c, g in pair.items()} for ori, pair in graphs.items()}
    assert sum(sum(pair.values()) for pair in counts.values()) == 88
    all_states = [state for pair in graphs.values() for graph in pair.values()
                  for state in graph["states"].values()]
    assert all(set(state["edges"]) == set(ROWS) for state in all_states)
    edge_count = sum(len(state["edges"]) for state in all_states)
    assert edge_count == 264
    reachable_short = {ori: {c: sorted(k.split(":")[0] for k, s in g["states"].items()
                                       if s["kind"] == "short" and s["rooted"])
                             for c, g in pair.items()} for ori, pair in graphs.items()}
    assert sorted(reachable_short["even"][A] + reachable_short["odd"][A]) == [
        "", "123", "13", "223", "23", "3", "323"]
    assert reachable_short["even"][B] + reachable_short["odd"][B] == [""]
    physical_tags = {}
    parity_classes = ({0, 4, 5, 6, 7, 8, 14, 15}, {1, 2, 3, 9, 10, 11, 12, 13})
    for parity, tags in enumerate(parity_classes):
        assert {q for tag in tags for q in edges[tag]} == parity_classes[1-parity]
    for odd, tag in enumerate((4, 10)):
        transform = (lambda word: word.translate(EXCHANGE)) if odd else str
        orientation = ("even", "odd")[odd]
        for context, prepends in reachable_short[orientation].items():
            for prepend in prepends:
                word = prepend + context + suffix
                assert len(word) % 2 == odd and follow(edges, transform(word)) == tag
        physical_tags[orientation] = tag

    short = {}
    for prepend in sorted(set(reachable_short["even"][A] + reachable_short["odd"][A]) - {""}):
        word = prepend + A + suffix
        odd = len(word) % 2
        physical = word.translate(EXCHANGE) if odd else word
        terminal = calc.rooted(word)[0]
        exchange_state = calc.rooted(word.translate(EXCHANGE))
        assert (terminal.lo, terminal.hi) == (exchange_state[0].lo, exchange_state[0].hi)
        side = "above" if terminal.lo > calc.window.hi else "below"
        assert side == "above" or terminal.hi < calc.window.lo
        short[prepend] = {"depth": len(word), "tag": follow(edges, physical), "side": side,
                          "physical_word": physical, "terminal_ratio_e107": terminal.grid_pair(SCALE)}

    reference_ending = U * 2 + suffix
    upgraded_ending = U * 3 + suffix
    assert upgraded_ending == "13223" + A + suffix
    for ending in (reference_ending, upgraded_ending):
        assert follow(edges, ending) == 4
        assert follow(edges, ending.translate(EXCHANGE), 2) == 10
    assert follow(edges, "2") == 2 and follow(edges, "32", 2) == 2
    assert follow(edges, ("3223" + A + suffix).translate(EXCHANGE)) == 10
    assert all(follow(edges, word) == 0 for word in ("31", "21", "3231", "323131"))
    ref = "31" * 300 + reference_ending
    upgrade = "31" * 300 + upgraded_ending
    error = transfer(ref)
    assert error == F(prior["comparator"]["transfer_error"]) and error < F("1e-190")
    paired_error = error + transfer(upgrade)
    ref_path = calc.enclose(ref, pure=True)
    bands = {}
    for context in (A, B):
        labels = {k.split(":")[0]: s["kind"]
                  for pair in graphs.values() for k, s in pair[context]["states"].items()
                  if s["kind"] != "short"}
        for prepend, kind in sorted(labels.items()):
            word = prepend + context + suffix
            contrast = calc.compare(ref, word, ref_path, calc.enclose(word, pure=False), error)
            lower, upper = (F(n, SCALE) for n in contrast["score_gap_e107"])
            if context == B:
                assert upper < F("-3e-102"), (prepend, contrast)
            elif kind == "excluded_by_P":
                assert upper < 0, (prepend, contrast)
            elif kind == "excluded_by_Q":
                assert upper < F("2e-103"), (prepend, contrast)
            else:
                floor = F("4e-103") if prepend == "3223" else F("2.5e-103")
                assert lower > floor, (prepend, contrast)
            assert contrast["lower_divisor_e12"] > 0
            bands[context + "/" + prepend] = {"classification": kind, **contrast}
    assert len(bands) == 18
    gap = calc.compare(ref, upgrade, ref_path, calc.enclose(upgrade, pure=True), paired_error)
    assert F(gap["score_gap_e107"][0], SCALE) > F("4e-103")

    old_lo, old_hi = [F(n, 10**100) for n in prior["1322"]["old_admitted_optimizer_ratio_e100"]]
    radius = F("7e-88") + 2 * F("1e-96")
    phase = tuple(F(n, 10**105) for n in prior["1322"]["closed_phase_window_e105"])
    assert window[0] < phase[0] < old_lo * (1 - radius) < old_hi / (1 - radius) < phase[1] < window[1]

    print(json.dumps({
        "input_sha256": {str(path): digest for path, digest in PINS.items()},
        "strength_eta": list(map(str, eta)), "terminal_window": list(map(str, window)),
        "square_threshold": "196/25", "suffix": suffix, "terminal_tags": physical_tags,
        "graph_counts": counts, "edge_count": edge_count, "graphs": graphs,
        "rooted_short_stops": short, "cylinder_comparisons": bands,
        "reference_transfer_error": str(error), "paired_transfer_error": str(paired_error),
        "guide_to_guide_gap": gap, "residual_suffix": "23" + A + suffix, "minimum_depth": 91,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
