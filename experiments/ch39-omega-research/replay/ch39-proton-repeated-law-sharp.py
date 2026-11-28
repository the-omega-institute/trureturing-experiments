"""Check the exceptional triality thresholds on positive circle densities."""
from itertools import combinations


def cyclotomic_powers():
    """Coefficient vectors for exp(i*pi*j/6), reduced by X^4-X^2+1."""
    powers = []
    value = (1, 0, 0, 0)
    for _ in range(12):
        powers.append(value)
        a, b, c, d = value
        value = (-d, a, b + d, c)
    assert value == powers[0]
    return powers


def main():
    powers = cyclotomic_powers()
    for r in (6, 9):
        tested = invariant = 0
        for sites in combinations(range(12), r):
            for weights in [(1,) * r, tuple(range(1, r + 1))]:
                atoms = dict(zip(sites, weights, strict=True))
                rotated = {(j + 4) % 12: w for j, w in atoms.items()}
                # On the unit circle, mixed moments reduce to harmonics of the
                # exponent difference. Negative differences give conjugates.
                visible = True
                for degree in range(1, r):
                    if degree % 3 == 0:
                        continue
                    moment = tuple(sum(w * powers[(j * degree) % 12][q]
                                       for j, w in atoms.items()) for q in range(4))
                    if any(moment):
                        visible = False
                        break
                assert visible == (rotated == atoms)
                tested += 1
                invariant += int(visible)
        print(f"r={r}: {tested} mixtures, {invariant} invariant")

    for r in range(6, 31, 3):
        sides = r - 1
        first = next(k for k in range(1, sides + 1)
                     if any((2*a-k) % sides == 0 and (2*a-k) % 3
                            for a in range(k + 1)))
        assert first == r - 1
    print("positive regular polygon lower witnesses checked for r=6,9,...,30")


if __name__ == "__main__":
    main()
