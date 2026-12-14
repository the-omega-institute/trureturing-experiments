"""Verify that six eligible edited Pell profiles beat the optimized reference."""
from dataclasses import dataclass
from fractions import Fraction as F
import json
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run this certificate with assertions enabled")

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE / "ch39-folded-pell-finite-excess.py"))
LANGUAGE = run_path(str(HERE / "ch39-folded-pell-native-language.py"))
INTERVAL = NATIVE["Interval"]


class Fine(INTERVAL):
    grid = 10**90


@dataclass(frozen=True)
class Dual:
    value: Fine
    first: Fine

    @classmethod
    def wrap(cls, value):
        return value if isinstance(value, cls) else cls(Fine.wrap(value), Fine(0))

    def __add__(self, other):
        other = self.wrap(other)
        return Dual(self.value + other.value, self.first + other.first)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.value, -self.first)

    def __sub__(self, other):
        return self + -self.wrap(other)

    def __rsub__(self, other):
        return self.wrap(other) + -self

    def __mul__(self, other):
        other = self.wrap(other)
        return Dual(self.value * other.value, self.first * other.value + self.value * other.first)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.wrap(other)
        value = self.value / other.value
        return Dual(value, (self.first - value * other.first) / other.value)

    def __rtruediv__(self, other):
        return self.wrap(other) / self

    def square(self):
        return Dual(self.value.square(), 2 * self.value * self.first)

    def ratio_share(self):
        return Dual(self.value.ratio_share(), self.first / (1 + self.value).square())


def score_at(word, eta, trial):
    retention = 1 - eta
    e = eta / (2 - eta)
    n3 = word.count("3")
    ns = len(word) - n3
    scale = retention**n3 / (1 - e)**ns
    ratio = Dual(Fine(trial / scale), Fine(1 / scale))
    state = (ratio, Dual.wrap(0), Dual.wrap(0), Dual.wrap(0))
    for row in word:
        state = NATIVE["step"](state, row, Dual.wrap(retention))
    ratio, radial, t, _ = state
    score = 4 * (1 - radial.square()) * (1 + ratio).square() / ((1 + t).square() * (1 + ratio.square()))
    assert F(3, 4) < ratio.value.lo <= ratio.value.hi < F(4, 3)
    score_derivative_log_ratio = score.first * ratio.value / ratio.first
    slope = score_derivative_log_ratio / score.value
    transfer = 5 * F(7, 10)**len(word)
    return score.value, slope, transfer


def e36(lower, upper):
    scale = 10**36
    return [(lower * scale).__floor__(), (upper * scale).__ceil__()]


def routes(tail):
    follow = LANGUAGE["follow"]
    edges = NATIVE["DFA"]
    accept = NATIVE["ACCEPTING_TAGS"]
    swap = str.maketrans("12", "21")
    rooted = {0: ""}
    queue = [0]
    for tag in queue:
        for symbol, destination in zip("123", edges[tag], strict=True):
            if destination not in rooted:
                rooted[destination] = rooted[tag] + symbol
                queue.append(destination)
    assert len(rooted) == len(edges)
    result = []
    for period, suffix in (("123123", tail), ("123123".translate(swap), tail.translate(swap))):
        valid = []
        for tag, prefix in sorted(rooted.items()):
            if follow(period, tag) == tag and follow(suffix, tag) in accept:
                finish = follow(suffix, tag)
                assert follow(prefix + period + suffix) == finish
                valid.append([tag, prefix, finish])
        assert valid
        result.append(valid)
    return result


def main():
    inputs = json.loads((HERE / "ch39-folded-pell-edited-profiles-inputs.json").read_text())
    eta = F(inputs["eta"])
    assert NATIVE["C_MIN"] < 1 - eta < NATIVE["C_MAX"]
    threshold = NATIVE["THRESHOLD"]
    reference = inputs["reference_suffix"]
    assert len(inputs["trials"]) == 7 and inputs["trials"][0]["suffix"] == reference
    assert len({spec["suffix"] for spec in inputs["trials"]}) == len(inputs["trials"])
    result = []
    for spec in inputs["trials"]:
        suffix = spec["suffix"]
        assert suffix.endswith("132") and set(suffix) <= set("123")
        if suffix == reference:
            assert len(suffix) == 8
        else:
            assert len(suffix) == 20
        word = "123123" * ((194 - len(suffix)) // 6) + suffix
        assert len(word) == 194
        score, slope, error = score_at(word, eta, F(spec["compensated_inlet"]))
        lower = score.lo - threshold - error

        # For f=log(score), -f'' >= 3/10 throughout the compact threshold ratio
        # interval. Bound its possible gain from this trial by f'(trial)^2/(2*mu).
        log_gain = max(abs(slope.lo), abs(slope.hi))**2 / F(3, 5)
        assert 0 <= log_gain < 1
        upper = score.hi / (1 - log_gain) - threshold + error
        if suffix == reference:
            assert upper < 0
        else:
            assert lower > 0
        result.append({"suffix": suffix, "optimized_excess_e36": e36(lower, upper),
                       "native_routes": routes(suffix)})
    print(json.dumps({"eta": inputs["eta"], "results": result}, indent=2))


if __name__ == "__main__":
    main()
