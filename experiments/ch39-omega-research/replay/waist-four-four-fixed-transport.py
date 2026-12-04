"""Eliminate rational acute four-edge pairs at the certified fixed transports."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_mpoly_ctx


def rational_linear_roots(polynomial, variable):
    degree = (1, 0) if variable == 0 else (0, 1)
    for factor, _ in polynomial.factor()[1]:
        if factor.degrees() == degree:
            coefficients = factor.to_dict()
            yield -coefficients.get((0, 0), 0) / coefficients[degree]


def certify(model, order, mounting, numerator, denominator):
    ring = fmpq_mpoly_ctx.get(("t", "s"), "lex")
    tau = ring.constant(fmpq(numerator, denominator))
    start, end, incoming = model["geometry"](order, mounting, model["exact"])
    first, second = (model["arm"](start, end, line, angle, tau)
                     for line, angle in zip(incoming, ring.gens(), strict=True))
    nonzero = first[0], second[0], first[6], second[6]
    remove = model["remove"]
    direct = model["direct"]
    reset = remove(direct["reset_equation"](first, second), nonzero)
    for signs in product((1, -1), repeat=5):
        phase = remove(direct["phase_equation"](first, second, signs), nonzero)
        resultant = reset.resultant(phase, "s")
        assert resultant and resultant.degrees() == (192, 0)
        for root in rational_linear_roots(resultant, 0):
            if not 0 < abs(root) < 1:
                continue
            fibre = reset.subs({0: root}).gcd(phase.subs({0: root}))
            assert fibre and not any(0 < abs(value) < 1
                                     for value in rational_linear_roots(fibre, 1)), (signs, root)
    print(f"{order}, {mounting:+d}: all 32 signs exclude rational marks at tau={numerator}/{denominator}.",
          flush=True)


if __name__ == "__main__":
    model = run_path(str(Path(__file__).with_name("waist-four-four-equal-first-elimination.py")))
    for denominator in (129, 1000):
        certify(model, Q(1, 3), -1, 1, denominator)
    for order, mounting, numerator in product((Q(3, 14), Q(1, 3)), (-1, 1), (-1, 1)):
        certify(model, order, mounting, numerator, 2)
