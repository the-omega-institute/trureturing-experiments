"""Replay marked Hopf phase and common native continuations at the two cubic seams."""

from collections import Counter
from contextlib import redirect_stdout
from functools import cache
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


def main():
    ctx.prec = 176
    directory = Path(__file__).resolve().parent
    with redirect_stdout(StringIO()):
        source = run_path(str(directory / "native-seam-height-signatures.py"))
        registry = run_path(str(directory / "native-seam-turn-height-order.py"))
    turns = source["hopf"]["spatial"]["orbit"]["turns"]
    parameter, letters, axis = (turns[name] for name in ("T", "LETTERS", "AXIS"))
    multiply, conjugate, dot = (turns[name] for name in ("multiply", "conjugate", "dot"))
    act, overlap, acute, junction = (turns[name] for name in ("act", "overlap", "acute", "junction"))
    transported_axes = Counter(multiply(multiply(conjugate(right), axis), right)
                               for _, right in letters)
    assert transported_axes == {(0, 0, 4, 0): 16, (0, 0, -4, 0): 16,
                                (0, 0, 0, 4): 16, (0, 0, 0, -4): 16}
    for coefficients, phase_sign in zip(registry["PHASES"], (1, -1), strict=True):
        factor = Poly.from_list(coefficients, parameter, domain=QQ).monic()
        root, = turns["real_roots"](factor)
        slope = source["cubic_root"](coefficients)
        shorts, longs = registry["matched_routes"](turns, root)

        def reduce(expression):
            return registry["reduce_rational"](expression, factor)

        @cache
        def point(vertex):
            return source["point"](vertex, parameter)

        @cache
        def hopf(vertex):
            spinor = point(vertex)
            numerator = multiply(multiply(spinor, axis), conjugate(spinor))[1:]
            length_squared = dot(spinor, spinor)
            return tuple(reduce(component / length_squared) for component in numerator)

        @cache
        def allowed(previous, current):
            choices = {}
            for address, gate in enumerate(letters):
                target = act(gate, current)
                if acute(overlap(current, target), root):
                    choices[address] = junction(previous, current, target).rem(factor).is_zero
            return choices

        def evaluate(expression):
            value = arb(0)
            for coefficient in expression.all_coeffs():
                value = value * slope + arb(str(coefficient))
            return value

        positive_heights = tuple(reduce(numerator / (1 + parameter**2))
                                 for numerator in (2 * parameter, 1 - parameter**2))
        assert all(evaluate(height) > arb(".6589") for height in positive_heights)
        signed_heights = {height for positive in positive_heights for height in (positive, -positive)}
        pairs = 0
        right_counts = Counter()
        for key, short_routes in shorts.items():
            for short in short_routes:
                for long in longs[key]:
                    pairs += 1
                    p, q = map(point, (short[-1], long[-1]))
                    assert all(reduce(a - b).is_zero
                               for a, b in zip(q, multiply(p, (0, phase_sign, 0, 0))))
                    assert hopf(short[-1])[0].is_zero and hopf(long[-1])[0].is_zero
                    short_gates, long_gates = allowed(*short[-2:]), allowed(*long[-2:])
                    common_acute = short_gates.keys() & long_gates.keys()
                    assert len(common_acute) == 32
                    right_counts[sum(short_gates.values()), sum(long_gates.values())] += 1
                    nonzero = 0
                    for address in common_acute:
                        gate = letters[address]
                        short_hopf = hopf(act(gate, short[-1]))
                        long_hopf = hopf(act(gate, long[-1]))
                        assert all((a + b).is_zero for a, b in zip(short_hopf, long_hopf))
                        if not short_hopf[0].is_zero:
                            assert short_hopf[0] in signed_heights
                            nonzero += 1
                    assert nonzero == 16
        assert pairs == 64 and right_counts == {(0, 0): 32, (2, 0): 32}
        print(f"{coefficients}: {pairs} pairs with marked phase {phase_sign:+d}i, "
              "32 common acute gates and 16 separated quotient heights per pair.")
    print("PASS: conditional on an exact next right turn, every two-turn route is terminal.")

    # The same obstruction on integer payloads, using actual chiral integrality.
    left, right = letters[5]
    assert left == (1, -1, -1, -1) and right == (1, 1, -1, 1)

    def move(state, rule):
        if rule == 0:
            numerator = tuple(5 * value for value in multiply(left, state))
            denominator = 6
        else:
            numerator = multiply(state, conjugate(right))
            denominator = 10
        if any(value % denominator for value in numerator):
            return None
        return tuple(value // denominator for value in numerator)

    payloads = [((1, 0, 1, 0), (1, 0, 0, -1), (0, 0, 1, -1)),
                ((0, 1, 0, -1), (0, 1, -1, 0), (1, 1, 0, 0))]
    for start, middle, end in payloads:
        initial = tuple(3 * value for value in start)
        tagged_middle = tuple(5 * value for value in middle)
        assert [move(initial, rule) for rule in (0, 1)] == [tagged_middle, None]
        assert [move(tagged_middle, rule) for rule in (0, 1)] == [None, end]
        assert [move(end, rule) for rule in (0, 1)] == [None, None]
        assert dot(start, start) == dot(middle, middle) == dot(end, end) == 2
        assert dot(start, middle) == dot(middle, end) == dot(start, end) == 1
    assert multiply(payloads[0][0], axis) == payloads[1][0]
    heights = [tuple(multiply(multiply(value, axis), conjugate(value))[1] // 2
                     for value in route) for route in payloads]
    assert heights == [(0, 0, -1), (0, 0, 1)]
    print("PASS: integer address 5 uses the same two enabled rules and sends heights 0,0 to -1,+1.")


if __name__ == "__main__":
    main()
