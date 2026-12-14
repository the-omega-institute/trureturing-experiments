"""Verify the matched tag-4 comparison using archived native operators."""
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GRID = 10**166
SCORE_UNIT = 10**100


@dataclass(frozen=True)
class Pair:
    """Two interval values and a row of exact difference coefficients."""
    first: object
    second: object
    coefficients: tuple = (0, 0, 0, 0)

    @staticmethod
    def wrap(value):
        if isinstance(value, Pair):
            return value
        value = Box.wrap(value)
        return Pair(value, value)

    def __add__(self, other):
        other = self.wrap(other)
        return Pair(self.first + other.first, self.second + other.second,
                    tuple(x + y for x, y in zip(self.coefficients, other.coefficients)))

    __radd__ = __add__

    def __neg__(self):
        return Pair(-self.first, -self.second, tuple(-x for x in self.coefficients))

    def __sub__(self, other):
        return self + -self.wrap(other)

    def __rsub__(self, other):
        return self.wrap(other) + -self

    def __mul__(self, other):
        other = self.wrap(other)
        return Pair(self.first * other.first, self.second * other.second,
                    tuple(other.second * x + self.first * y
                          for x, y in zip(self.coefficients, other.coefficients)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.wrap(other)
        first = self.first / other.first
        return Pair(first, self.second / other.second,
                    tuple((x - first * y) / other.second
                          for x, y in zip(self.coefficients, other.coefficients)))

    def square(self):
        return Pair(self.first.sq(), self.second.sq(),
                    tuple((self.first + self.second) * x for x in self.coefficients))

    def ratio_share(self):
        return Pair(self.first.probability(), self.second.probability(),
                    tuple(x / ((1 + self.first) * (1 + self.second))
                          for x in self.coefficients))


def variables(first, second):
    return tuple(Pair(a, b, tuple(int(i == j) for i in range(4)))
                 for j, (a, b) in enumerate(zip(first, second)))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def itinerary_word(record, follow, accepting):
    entry, period, ending = (record[key] for key in ("root_entry", "period", "ending"))
    tag = record["loop_tag"]
    assert period and all(row in "123" for row in entry + period + ending)
    assert follow(0, entry) == follow(tag, period) == tag
    assert follow(tag, ending) == record["terminal_tag"] == 4
    assert 4 in accepting
    return period * record["guide_periods"] + ending


def audit_admission(v, edges, follow, accepting):
    even = {0, 4, 5, 6, 7, 8, 14, 15}

    assert len(edges) == 16 and accepting == {0, 2, 4, 10}
    assert all((tag in even) != (successor in even)
               for tag, successors in enumerate(edges) for successor in successors)
    reachable = {0}
    for _ in edges:
        reachable |= {successor for tag in reachable for successor in edges[tag]}
    assert len(reachable) == len(edges)
    action = [follow(tag, v) for tag in range(len(edges))]
    assert len(v) % 2 == 0 and action == [4 if tag in even else 9 for tag in sorted(reachable)]
    assert follow(0, "1" + v) == 9 and 9 not in accepting
    return sorted(even), action


def trajectory(word, inlet, retention):
    zero = Box.make(0)
    states = [(inlet, zero, zero, zero)]
    for row in word:
        states.append(step(states[-1], row, retention))
    return states


def matched(word, bracket, target, retention):
    left, right = map(Q, bracket)
    lower = trajectory(word, Box.make(left), retention)[-1][0]
    upper = trajectory(word, Box.make(right), retention)[-1][0]
    assert lower.hi < target.lo <= target.hi < upper.lo
    return trajectory(word, Box.make(left, right), retention), (
        target.lo - lower.hi, upper.lo - target.hi)


def matrix(first, second, row, retention):
    return tuple(entry.coefficients for entry in
                 step(variables(first, second), row, Pair.wrap(retention)))


def shared_suffix(first, second):
    length = 0
    for a, b in zip(reversed(first), reversed(second)):
        if a != b:
            break
        length += 1
    assert length
    return first[-length:]


def contrast(word, first, second, target, retention):
    """Eliminate the ratio difference backwards and contract the score row."""
    terminal = variables(first[-1], second[-1])
    score_row = squared_score((Pair.wrap(target), *terminal[1:])).coefficients[1:]
    ratio_row = (0, 0, 0)
    min_denominator = GRID
    for row, a, b in reversed(list(zip(word, first[:-1], second[:-1], strict=True))):
        ratio, *transverse = matrix(a, b, row, retention)
        mix = tuple(entry[0] for entry in transverse)
        columns = tuple(zip(*(entry[1:] for entry in transverse)))
        denominator = ratio[0] - dot(ratio_row, mix)
        assert denominator.lo > 0
        min_denominator = min(min_denominator, denominator.lo)
        ratio_row = tuple((dot(ratio_row, column) - entry) / denominator
                          for column, entry in zip(columns, ratio[1:]))
        score_mix = dot(score_row, mix)
        score_row = tuple(dot(score_row, column) + score_mix * coefficient
                          for column, coefficient in zip(columns, ratio_row))
    inlet_delta = tuple(b - a for a, b in zip(first[0][1:], second[0][1:]))
    return dot(score_row, inlet_delta), min_denominator


def tangent(word, states, retention):
    derivative = (Box.make(1), 0, 0, 0)
    for row, state in zip(word, states[:-1], strict=True):
        derivative = tuple(dot(entry, derivative)
                           for entry in matrix(state, state, row, retention))
    return derivative


def optimizer(word, window_path, bracket, center, radius, retention, error):
    left, right = map(Q, bracket)
    midpoint = Box.make((left + right) / 2)
    derivative = tangent(word, window_path, retention)[0]
    at_midpoint = trajectory(word, midpoint, retention)[-1][0]
    # For each c, apply the mean value theorem between the midpoint and its root.
    inlet = midpoint + (center - at_midpoint) / derivative
    inlet = Box(max(inlet.lo, window_path[0][0].lo), min(inlet.hi, window_path[0][0].hi))
    assert inlet.lo <= inlet.hi
    path = trajectory(word, inlet, retention)
    derivative = tangent(word, path, retention)
    score = squared_score(variables(path[-1], path[-1]))
    assert derivative[0].lo > 0 and score.first.lo > 7 * GRID
    slope = center * dot(score.coefficients, derivative) / (score.first * derivative[0])
    bound = Q(max(abs(slope.lo), abs(slope.hi)), GRID)
    loss = Q(3, 40) * radius**2
    assert bound < Q(3, 40) * radius and 0 < radius < Q(1, 2)
    assert Q("1e-58") < loss < 1 and 7 * loss / 2 > 2 * error
    return (bound * 10**45).__ceil__()


def error_budget(word):
    centers = word.count("3")
    return 5 * Q(5, 8)**(len(word) - centers) * Q(17, 40)**centers


def grid_pair(box, output_grid):
    return [box.lo * output_grid // GRID, ceil_div(box.hi * output_grid, GRID)]


def main():
    if not __debug__:
        raise RuntimeError("Replay requires assertions.")
    inputs = json.loads((HERE / "inputs.json").read_text())
    for source in inputs["sources"]:
        assert sha256((HERE / source["file"]).read_bytes()).hexdigest() == source["sha256"]

    arithmetic = run_path(str(HERE / "sources/interval_guide.py"))
    native = run_path(str(HERE / "sources/ch39-folded-pell-finite-excess.py"))
    language = run_path(str(HERE / "sources/ch39-folded-pell-native-language.py"))
    global Box, ceil_div, step, squared_score
    Box, ceil_div = arithmetic["Box"], arithmetic["ceil_div"]
    Box.make.__globals__["GRID"] = GRID
    # Match the landed step's arithmetic protocol to the landed grid class.
    Box.square, Box.ratio_share = Box.sq, Box.probability
    step, squared_score = native["step"], native["squared_score"]
    arithmetic["audit_grid"]()

    assert language["SEED"] == (2, 1, 1, -2)
    edges, accepting = language["TRANSITIONS"], language["ACCEPTING"]
    assert edges == native["DFA"] and accepting == native["ACCEPTING_TAGS"]
    e, l = inputs["E"], inputs["L"]
    word_e = itinerary_word(e, native["tag"], accepting)
    word_l = itinerary_word(l, native["tag"], accepting)
    assert e["ending"].endswith("231") and len(e["root_entry"] + word_e) % 2 == 0
    assert (len(word_e), len(word_l)) == (431, 424)
    assert len(l["ending"]) == 124 and l["ending"].count("3") == 42
    even, action = audit_admission(word_l, edges, native["tag"], accepting)
    shared = shared_suffix(word_e, word_l)
    assert len(shared) == 73

    eta_a, eta_b = map(Q, inputs["eta_closed"])
    c_a, c_b = 1 - eta_b, 1 - eta_a
    assert native["C_MIN"] <= c_a < c_b <= native["C_MAX"]
    retention = Box.make(c_a, c_b)
    center = Q(inputs["R0"])
    radius = sum(map(Q, inputs["r_summands"]))
    j_lo, j_hi = center / (1 + 2 * radius), center * (1 + 2 * radius)
    assert Q(3, 4) < j_lo < j_hi < Q(4, 3)
    window = Box.make(j_lo, j_hi)

    path_e, gap_e = matched(word_e, e["inlet_bracket"], window, retention)
    path_l, gap_l = matched(word_l, l["inlet_bracket"], window, retention)
    tail_size = len(shared) + 1
    guide_delta, denominator = contrast(shared, path_e[-tail_size:], path_l[-tail_size:],
                                         window, retention)
    error_e, error_l = error_budget(word_e), error_budget(word_l)
    error = error_e + error_l
    assert error_e < Q("1e-119") and max(error, 2 * error_l) < Q("1e-115")
    gain = guide_delta + Box.make(-error, error)
    gain_grid = grid_pair(gain, SCORE_UNIT)
    assert gain_grid == inputs["approved_gain_e100"]
    assert Q(gain_grid[0], SCORE_UNIT) > Q(inputs["strict_gain_lower"])
    e_score = squared_score((window, *path_e[-1][1:])) - error_e
    assert e_score.lo > 7 * GRID

    slope_bound = optimizer(word_e, path_e, e["inlet_bracket"], Box.make(center),
                            radius, retention, error_e)
    assert slope_bound <= 5006011
    print(json.dumps({
        "eta_closed": inputs["eta_closed"],
        "J_outward_e60": grid_pair(window, 10**60),
        "guide_words": {
            name: {"rows": len(word), "centers": word.count("3"), "sides": len(word) - word.count("3")}
            for name, word in (("E", word_e), ("L", word_l))
        },
        "even_cut_tags": even,
        "V_terminal_tags_from_cut_tags_0_through_15": action,
        "rooted_1V_terminal_tag": 9,
        "common_suffix": shared,
        "common_suffix_rows": len(shared),
        "inlet_endpoint_separations_lower_e40": {
            name: [gap * 10**40 // GRID for gap in gaps]
            for name, gaps in (("E", gap_e), ("L", gap_l))
        },
        "matching_denominator_lower_e12": denominator * 10**12 // GRID,
        "weighted_score_error_upper_e140": {
            name: (bound * 10**140).__ceil__()
            for name, bound in (("E", error_e), ("L_or_W", error_l), ("sum", error),
                                ("L_vs_W", 2 * error_l))
        },
        "guide_gain_outward_e100": grid_pair(guide_delta, SCORE_UNIT),
        "certified_gain_outward_e100": gain_grid,
        "strict_gain_lower": inputs["strict_gain_lower"],
        "E_score_lower_e15": grid_pair(e_score, 10**15)[0],
        "E_guide_abs_log_score_slope_upper_e45": slope_bound,
        "E_guide_log_score_loss_lower_outside_J_in_central_band": "1e-58",
    }, indent=2))


if __name__ == "__main__":
    main()
