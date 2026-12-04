"""Test positive-dimensional fibres at rational common transport."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import fmpq_mpoly_ctx, fmpq_poly


EXPECTED = {
    (Q(3, 14), -1): (Q(-5499, 1141), Q(1141, 5499)),
    (Q(3, 14), 1): (Q(-7, 23), Q(23, 7)),
    (Q(1, 3), -1): (Q(-218, 97), Q(97, 218)),
    (Q(1, 3), 1): (Q(-138, 247), Q(247, 138)),
}


def univariate_transport(polynomial):
    terms = polynomial.to_dict()
    assert terms and all(t == s == 0 for t, s, _ in terms)
    degree = max(tau for _, _, tau in terms)
    return fmpq_poly([terms.get((0, 0, power), 0) for power in range(degree+1)])


def necessary_parameters(reset, phase, fixed_axis):
    eliminate = 1 - fixed_axis
    degrees = reset.degrees()[eliminate], phase.degrees()[eliminate]
    common = fmpq_poly([0])
    probes = 0
    for control in (0, 1, -1, 2, -2, 3):
        f = reset.subs({fixed_axis: control})
        g = phase.subs({fixed_axis: control})
        if (f.degrees()[eliminate], g.degrees()[eliminate]) != degrees:
            continue
        resultant = f.resultant(g, ("t", "s")[eliminate])
        if not resultant:
            continue
        common = common.gcd(univariate_transport(resultant))
        probes += 1
        if probes == 2:
            break
    assert probes == 2
    return {root for root, _ in common.roots()}


def admissible_common_factor(common, forbidden):
    # A numerical transport may specialize a forbidden polynomial to a unit.
    for factor in forbidden:
        assert factor
        while common.degrees() != (0, 0, 0):
            shared = common.gcd(factor)
            if shared.degrees() == (0, 0, 0):
                break
            common, remainder = divmod(common, shared)
            assert not remainder
    return common


def check_mounting(model, order, mounting):
    ring = fmpq_mpoly_ctx.get(("t", "s", "tau"), "lex")
    t, s, tau = ring.gens()
    start, end, lines = model["geometry"](order, mounting, model["exact"])
    first, second = (model["arm"](start, end, line, angle, tau)
                     for line, angle in zip(lines, (t, s), strict=True))
    forbidden = first[0], second[0], first[6], second[6], 1 + tau*tau
    direct, remove = model["direct"], model["remove"]
    reset = remove(direct["reset_equation"](first, second), forbidden)
    all_candidates = set()
    exceptional = {}
    for signs in product((-1, 1), repeat=5):
        phase = remove(direct["phase_equation"](first, second, signs), forbidden)
        candidates = necessary_parameters(reset, phase, 0) | necessary_parameters(reset, phase, 1)
        all_candidates.update(candidates)
        for parameter in candidates:
            f = reset.subs({2: parameter})
            g = phase.subs({2: parameter})
            assert f
            factors = [factor.subs({2: parameter}) for factor in forbidden]
            common = admissible_common_factor(f.gcd(g), factors)
            if common.degrees() != (0, 0, 0):
                exceptional.setdefault(str(parameter), set()).add(tuple(common.degrees()))
    ordered = tuple(map(str, sorted(all_candidates)))
    assert ordered == tuple(map(str, EXPECTED[order, mounting]))
    assert exceptional == {parameter: {(2, 2, 0)} for parameter in ordered}
    print(f"{order}, {mounting:+d}: rational candidates {list(ordered)}. "
          f"Nonconstant saturated gcds: {exceptional}.", flush=True)
    return exceptional


if __name__ == "__main__":
    helper = Path(__file__).with_name("waist-four-four-equal-first-elimination.py")
    model = run_path(str(helper))
    for order, mounting in product((Q(3, 14), Q(1, 3)), (-1, 1)):
        check_mounting(model, order, mounting)
