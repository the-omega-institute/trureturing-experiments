#!/usr/bin/env python3
"""Verify the shortest worst-case prefix after the first corner in the LCM reader."""

from flint import arb, ctx


def surviving_children(parent, digits, lower, upper):
    """Keep strictly interior residuals. An unresolved Arb comparison fails the replay."""
    children = {}
    for name, digit in digits.items():
        residual = 4 * parent - digit
        if lower < residual and residual < upper:
            children[name] = residual
        elif not (residual < lower or upper < residual):
            raise ArithmeticError(f"insufficient separation for {name}: {residual}")
    return children


def finite_horizon(depth):
    x = arb(4) ** -depth
    slope = (arb(1) / 2 if depth == 1 else x).exp()
    excess = slope - 1
    digits = {"A": -slope, "B": 1 - 2 * slope, "H": arb(2), "C": -3 * excess}
    lower = digits["B"] / 3
    upper = digits["H"] / 3
    frontier = [(2 / x - 4) * excess - 2]
    peak = 1
    steps = 0
    while frontier:
        next_frontier = []
        for parent in frontier:
            next_frontier.extend(surviving_children(parent, digits, lower, upper).values())
        frontier = next_frontier
        peak = max(peak, len(frontier))
        steps += 1
    return steps, peak


def uniform_horizon():
    """Check the compressed branches for all x = 4**(-d) with d >= 8."""
    limit = arb(4) ** -8
    zero = arb(0)
    # Positive, decreasing Taylor coefficients bound e/x, -f, and -(f+2)/x.
    # Here e = exp(x)-1 and f = ((2/x-3)*e-2)/x.
    excess = zero.union(limit / (1 - limit))
    exponential_ratio = arb(1).union(1 / (1 - limit))
    initial_ratio = arb(-2).union(-2 / (1 - limit))
    remainder_ratio = (-arb(7) / 6).union(-7 / (6 * (1 - limit)))
    # Translating the residual by e makes every center step multiplication by 4.
    digits = {"C": zero, "A": -1 + 2 * excess, "B": -1 + excess, "H": 2 + 3 * excess}
    lower = (-1 + excess) / 3
    upper = arb(2) / 3 + excess

    def children(residual):
        return surviving_children(residual, digits, lower, upper)

    # The first d-2 centers end at f/16. Before those steps the residual
    # ranges between f/64 and zero, where all noncentral symbols are rejected.
    assert set(children((initial_ratio / 64).union(zero))) == {"C"}
    first_fork = children(initial_ratio / 16)
    assert set(first_fork) == {"A", "B"}
    for name, multiplier in (("A", 2), ("B", 1)):
        assert set(children(first_fork[name])) == {"H"}
        # After H the residual is x*g. The next d-3 centers end at g/64.
        g = remainder_ratio - (4 * multiplier + 3) * exponential_ratio
        assert set(children((g / 256).union(zero))) == {"C"}
        frontier = [g / 64]
        expected_layers = ["AB", ""] if name == "A" else ["AB", "H", "C", "AB", ""]
        for expected in expected_layers:
            next_frontier = []
            for residual in frontier:
                active = children(residual)
                assert set(active) == set(expected), (name, expected, active)
                next_frontier.extend(active.values())
            frontier = next_frontier
        assert not frontier
    # On the longer branch the last live node occurs after
    # (d-2) centers, two steps, (d-3) centers and four final steps.
    return "2d+2"


def main():
    ctx.prec = 256
    initial = [finite_horizon(depth) for depth in range(1, 8)]
    assert initial == [(40, 9), (2, 2), (8, 4), (13, 6), (14, 4), (14, 4), (16, 4)]
    for depth, (steps, peak) in enumerate(initial, 1):
        print(f"first corner {depth}: {steps} extra substeps, peak {peak} unresolved prefixes")
    print(f"first corner d >= 8: {uniform_horizon()} extra substeps, certified uniformly")


if __name__ == "__main__":
    main()
