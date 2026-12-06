"""Four-level ADM energies for compensated transfers between spherical shells."""
from decimal import Decimal as D, localcontext
from itertools import combinations_with_replacement


RADII = tuple(map(D, ("5", "8", "12", "18")))
MASSES = tuple(map(D, (".35", ".6", ".75", "1")))


def junction(masses, radii=RADII):
    """Solve the unsquared ordinary jump at each radius, starting at a flat center."""
    enclosed = D(0)
    layers = []
    for radius, proper in zip(radii, masses):
        inside = (1 - 2*enclosed/radius).sqrt()
        outside = inside - proper/radius
        assert proper > 0 and outside > 0
        # For a held static surface the pressure/density ratio is (1/(F−F+)−1)/4.
        assert 0 <= (1/(inside*outside) - 1)/4 < 1
        enclosed = radius*(1 - outside**2)/2
        layers.append((enclosed, inside, outside))
    return layers


def response(masses=MASSES, radii=RADII):
    layers = junction(masses, radii)
    downstream = D(1)
    rates, weights = [], []
    for j in reversed(range(len(layers))):
        mass, inside, outside = layers[j]
        gap = 1/(radii[j] - 2*mass)
        if j+1 < len(layers):
            gap -= 1/(radii[j+1] - 2*mass)
        rates.append(downstream*outside)
        weights.append(gap/downstream)
        downstream *= outside/inside
    return rates[::-1], weights[::-1]


def transfer(rates, source, destination):
    direction = [D(0)]*len(rates)
    direction[source] = -1/rates[source]
    direction[destination] = 1/rates[destination]
    return direction


def four_levels(a, b, step):
    levels = []
    for left, right in ((0, 0), (1, 0), (0, 1), (1, 1)):
        perturbed = [mass + step*(left*da + right*db)
                     for mass, da, db in zip(MASSES, a, b)]
        levels.append(junction(perturbed)[-1][0])
    return levels


def mixed(levels):
    base, a_only, b_only, both = levels
    return both-a_only-b_only+base


def main():
    rates, weights = response()
    n = len(rates)
    step = D("1e-15")
    basis = [tuple(D(j == i) for j in range(n)) for i in range(n)]
    # Compare all ten independent entries with the raw junction's four forward levels.
    errors = []
    for i, j in combinations_with_replacement(range(n), 2):
        actual = mixed(four_levels(basis[i], basis[j], step))/step**2
        predicted = -rates[i]*rates[j]*sum(weights[max(i,j):])
        errors.append(abs(actual-predicted))
    assert max(errors) < D("1e-15")
    print(f"Maximum Hessian-entry error (ten four-level differences): {max(errors):.3E}")

    checks = [
        ("adjacent 1→2, 2→4", (0,1), (1,3), D(0)),
        ("overlap 1→3, 2→4", (0,2), (1,3), -weights[1]),
        ("reverse 1→3, 4→2", (0,2), (3,1), weights[1]),
    ]
    for label, first, second, expected in checks:
        a, b = transfer(rates, *first), transfer(rates, *second)
        print(label)
        for h in map(D, ("1e-5", "1e-10")):
            levels = four_levels(a, b, h)
            value = mixed(levels)/h**2
            assert abs(value-expected) < h
            print(f"  h={h:.0E}: M00,10,01,11 = " + ", ".join(f"{m:.30f}" for m in levels))
            print(f"  mixed/h² = {value:.12E}; predicted {expected:.12f}")
        if expected == 0:
            assert value != 0  # A finite, straight transfer retains a higher-order term.
    a = transfer(rates, 0, 2)
    base, single, _, _ = four_levels(a, [D(0)]*n, step)
    single_shift = (single-base)/step**2
    assert abs(single_shift + sum(weights[:2])/2) < step
    print(f"Single matched 1→3 shift/h² = {single_shift:.12f}")


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 80
        main()
