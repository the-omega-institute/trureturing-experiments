"""Replay the four R515 strict Pell witnesses with their original addresses."""

from contextlib import redirect_stdout
from fractions import Fraction
from itertools import product
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path
import sys


GRID = 10**1024
REPORT_SCALE = 10**21
BELL_THRESHOLD = Fraction(14, 5)


class MatrixInterval:
    """Closed interval with endpoints stored in units of 1/GRID."""

    def __init__(self, lower, upper):
        assert lower <= upper
        self.lower, self.upper = lower, upper

    @classmethod
    def point(cls, value):
        units = value * GRID
        return cls(floor(units), ceil(units))

    def __add__(self, other):
        if not isinstance(other, MatrixInterval):
            other = self.point(other)
        return self.__class__(self.lower + other.lower, self.upper + other.upper)

    __radd__ = __add__

    def __mul__(self, other):
        if not isinstance(other, MatrixInterval):
            other = self.point(other)
        products = tuple(a * b for a, b in product(
            (self.lower, self.upper), (other.lower, other.upper)
        ))
        return self.__class__(min(products) // GRID, -(-max(products) // GRID))

    __rmul__ = __mul__

    def __truediv__(self, other):
        assert other.lower > 0
        corners = tuple(product(
            (self.lower * GRID, self.upper * GRID), (other.lower, other.upper)
        ))
        return self.__class__(min(a // b for a, b in corners),
                              max(-(-a // b) for a, b in corners))

    def report(self):
        return [self.lower * REPORT_SCALE // GRID,
                -(-self.upper * REPORT_SCALE // GRID)]


def replay_word(witness, native, folded, pinch, gates, edges, positive, bell, retention):
    prefix, suffix = witness["prefix"], witness["suffix"]
    word = prefix + suffix
    indices = witness["address_indices"]
    assert len(word) == len(indices) == witness["rows"]
    assert set(word) <= set("123")
    assert native["follow"](prefix) == witness["cut_tag"]
    assert native["follow"](word) == witness["tag"]

    frame = folded["IDENTITY"]
    payload = tuple(tuple(MatrixInterval.point(Fraction(value, 10)) for value in row)
                    for row in native["SEED_PAYLOAD"])
    c = MatrixInterval.point(retention)
    for symbol, index in zip(word, indices, strict=True):
        assert type(index) is int and 0 <= index < len(gates)
        gate = gates[index]
        successor = folded["compose"](gate, frame)
        assert successor in edges[frame][int(symbol) - 1]
        frame = successor
        square = pinch["square_pinched"](payload, gate, 1, c)
        trace = pinch["trace"](square)
        payload = tuple(tuple(value / trace for value in row) for row in square)

    assert frame in positive
    score = pinch["trace"](pinch["multiply"](payload, bell))
    assert Fraction(score.lower, GRID) > BELL_THRESHOLD
    return score, frame


def main():
    if not __debug__:
        raise RuntimeError("The certificate requires Python assertions.")
    here = Path(__file__).resolve().parent
    inputs = json.loads((here / "ch39-folded-pell-four-tag-inputs.json").read_text())
    native = run_path(str(here / "ch39-folded-pell-native-language.py"))
    finite = run_path(str(here / "ch39-folded-pell-finite-excess.py"))
    folded, pinch, labeled_gates, rows, bell, basis = native["native_experiment"]()

    # This ordering is the R515 address convention.
    labels = sorted(labeled_gates)
    gates = tuple(labeled_gates[label] for label in labels)
    with redirect_stdout(sys.stderr):
        edges, positive, negative, forms = native["check_frames"](
            folded, pinch, gates, rows, bell, basis
        )
        native["check_quotient"](
            edges, frozenset({folded["IDENTITY"]}), positive, negative, forms
        )

    eta, retention = (Fraction(inputs[key]) for key in ("eta", "retention"))
    assert 0 < retention == 1 - eta < 1
    assert tuple(inputs["seed"]) == native["SEED"]
    assert sum(value**2 for value in native["SEED"]) == 10
    tags = [witness["tag"] for witness in inputs["witnesses"]]
    assert len(set(tags)) == len(tags) and set(tags) == native["ACCEPTING"]
    threshold_squared = BELL_THRESHOLD**2
    assert threshold_squared == finite["THRESHOLD"]

    witnesses = {}
    for witness in inputs["witnesses"]:
        score, frame = replay_word(
            witness, native, folded, pinch, gates, edges, positive, bell, retention
        )
        matrix_excess = (score * score + (-threshold_squared)).report()
        word = witness["prefix"] + witness["suffix"]
        # The historical seed has (R, s, t, h) = (3/4, 0, 0, 0).
        state = finite["pure_run"](finite["DirectInterval"](Fraction(3, 4)),
                                   word, retention)
        reduced_excess = finite["scaled"](
            finite["squared_score"](state) - threshold_squared, REPORT_SCALE
        )
        assert matrix_excess == reduced_excess == witness["squared_excess_e21"]
        assert matrix_excess[0] > 0
        witnesses[witness["tag"]] = {
            "cut_tag": witness["cut_tag"],
            "rows": len(word),
            "word": word,
            "native_address_indices": witness["address_indices"],
            "terminal_frame_doubled": frame,
            "signed_excess_e21": (score + (-BELL_THRESHOLD)).report(),
            "direct_native_squared_excess_e21": matrix_excess,
            "reduced_squared_excess_e21": reduced_excess,
        }
    return {
        "eta": inputs["eta"],
        "retention": inputs["retention"],
        "seed": inputs["seed"],
        "threshold_squared": str(threshold_squared),
        "matrix_grid": "1e-1024",
        "reduced_grid": "1e-165",
        "interval_units": "1e-21",
        "address_signs": [tuple(tuple(int(2 * q) for q in address[1:])
                                for address in label) for label in labels],
        "witnesses": witnesses,
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
