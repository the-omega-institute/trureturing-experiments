"""Check the equation dimension for all varying-transport 4+4 sign systems."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import fmpq_mpoly_ctx, fmpq_poly


def control_degree(polynomial):
    return max(t + s for t, s, _ in polynomial.to_dict())


def transport_content(polynomial):
    by_control_power = {}
    for (t, s, tau), coefficient in polynomial.to_dict().items():
        by_control_power.setdefault((t, s), {})[tau] = coefficient
    common = fmpq_poly([0])
    for coefficients in by_control_power.values():
        term = fmpq_poly([coefficients.get(k, 0) for k in range(max(coefficients)+1)])
        common = common.gcd(term)
        if common.degree() == 0:
            break
    return common


def check_mounting(model, order, mounting):
    ring = fmpq_mpoly_ctx.get(("t", "s", "tau"), "lex")
    t, s, tau = ring.gens()
    start, end, lines = model["geometry"](order, mounting, model["exact"])
    first, second = (model["arm"](start, end, line, angle, tau)
                     for line, angle in zip(lines, (t, s), strict=True))
    nonzero = first[0], second[0], first[6], second[6], 1 + tau*tau
    direct, remove = model["direct"], model["remove"]
    reset = remove(direct["reset_equation"](first, second), nonzero)
    assert transport_content(reset).degree() == 0
    reset_direct = reset.subs({2: 0})
    assert control_degree(reset_direct) == control_degree(reset)

    for signs in product((-1, 1), repeat=5):
        phase = remove(direct["phase_equation"](first, second, signs), nonzero)
        phase_direct = phase.subs({2: 0})
        assert control_degree(phase_direct) == control_degree(phase), signs
        assert reset_direct.gcd(phase_direct).degrees() == (0, 0, 0), signs
    print(f"{order}, {mounting:+d}: primitive reset and 32 coprime sign systems.", flush=True)


if __name__ == "__main__":
    helper = Path(__file__).with_name("waist-four-four-equal-first-elimination.py")
    model = run_path(str(helper))
    for order, mounting in product((Q(3, 14), Q(1, 3)), (-1, 1)):
        check_mounting(model, order, mounting)
