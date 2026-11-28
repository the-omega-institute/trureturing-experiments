"""Test the repeated-component triality criterion using exact integer probabilities."""
from itertools import combinations, product


def rotate(component):
    a, b, c = component
    return c, a, b


def joint_counts(components, weights, degree):
    # The common multinomial and normalization factors cancel under rotation.
    return {
        (i, j, degree - i - j): sum(
            w * a**i * b**j * c**(degree - i - j)
            for (a, b, c), w in zip(components, weights, strict=True)
        )
        for i in range(degree + 1) for j in range(degree - i + 1)
    }


def main():
    # Each triple is a probability vector on one orbit after division by three.
    grid = [p for p in product(range(4), repeat=3) if sum(p) == 3]
    for r in range(1, 6):
        tested = invariant = 0
        for components in combinations(grid, r):
            for weights in {(1,) * r, tuple(range(1, r + 1))}:
                atoms = dict(zip(components, weights, strict=True))
                latent = atoms == {rotate(p): w for p, w in atoms.items()}
                counts = joint_counts(components, weights, r)
                visible = all(v == counts[rotate(k)] for k, v in counts.items())
                assert visible == latent, (atoms, latent, visible)
                tested += 1
                invariant += int(latent)
        print(f"r={r}: {tested} mixtures, {invariant} invariant")

    for r in range(1, 20):
        first = next((k for k in range(1, r + 1)
                      if any((2*a-k) % r == 0 and (2*a-k) % 3 != 0
                             for a in range(k + 1))), None)
        assert first == (r if r % 3 else None)
    print("regular polygons: orders 1 through 19 checked")


if __name__ == "__main__":
    main()
