"""Replay the two-tick trigram tables and the optimal conjugate-zero probe."""

import argparse
from collections import Counter
from itertools import combinations, product


TRIGRAMS = tuple((1, *signs) for signs in product((-1, 1), repeat=3))
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
PROTOCOLS = ("fresh", "reuse left", "reuse both", "swap")
UNIFORM = ((1536, 384, 240), (1024, 256, 64), (2048, 512, 512), (4096, 1024, 1024))
SAMPLE = ((48, 11, 6), (35, 10, 1), (62, 11, 11), (128, 24, 24))


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def multiply(p, q):
    w, x, y, z = p
    a, b, c, d = q
    return (w*a - x*b - y*c - z*d, w*b + x*a + y*d - z*c,
            w*c - x*d + y*a + z*b, w*d + x*c - y*b + z*a)


def conjugate(q):
    w, x, y, z = q
    return w, -x, -y, -z


def endpoint(left, right, second_left, second_right):
    """Each input is twice a unit rotor. The endpoint denominator is 16."""
    return multiply(multiply(second_left, multiply(left, conjugate(right))),
                    conjugate(second_right))


def return_table(rows, expected):
    totals = [[0, 0, 0] for _ in PROTOCOLS]
    for left, right, fresh_left, fresh_right in rows:
        choices = ((fresh_left, fresh_right), (left, fresh_right), (left, right), (right, left))
        for counts, (second_left, second_right) in zip(totals, choices):
            q = endpoint(left, right, second_left, second_right)
            flags = (sum(v != 0 for v in q) == 1, q[1:] == (0, 0, 0), q == (16, 0, 0, 0))
            for i, flag in enumerate(flags):
                counts[i] += flag
    print("second address | identity coset | projective identity | signed +1")
    for name, counts, reference in zip(PROTOCOLS, totals, expected):
        print(name, *counts, sep=" | ")
        require(tuple(counts) == reference, f"{name}: expected {reference}, got {counts}")


def swapped_differences(pairs, expected):
    differences = Counter()
    for left, right in pairs:
        plus = endpoint(left, right, right, left)
        minus = endpoint(conjugate(left), conjugate(right), conjugate(right), conjugate(left))
        require(plus[0] == minus[0], "conjugation changed the scalar part")
        for q in (plus, minus):
            require(sum(x*x for x in q) == 256 and sum(x != 0 for x in q) == 1,
                    f"unexpected swapped endpoint {q}/16")
        delta = tuple((a - b) // 16 for a, b in zip(plus[1:], minus[1:]))
        differences[delta] += 1
    shapes = Counter()
    for delta, count in differences.items():
        shapes[tuple(sorted(map(abs, delta)))] += count
    totals = (shapes[(0, 0, 0)], shapes[(0, 0, 2)], shapes[(0, 1, 1)])
    require(totals == expected and sum(totals) == sum(differences.values()),
            f"expected conjugate classes {expected}, got {shapes}")
    print("identical | opposite | distinct axes")
    print(*totals, sep=" | ")
    return differences


def optimal_probe(differences):
    """The signed axial and two-axis differences determine the worst projection."""
    for delta in product(range(-2, 3), repeat=3):
        shape = sorted(map(abs, delta))
        expected = {(0, 0, 0): 16, (0, 0, 2): 4, (0, 1, 1): 2}.get(tuple(shape), 0)
        require(differences[delta] == expected, f"multiplicity of {delta}: expected {expected}")
    # For sorted absolute coordinates x <= y <= z, a gap d requires
    # 2x >= d, y-x >= d, z-y >= d. Thus (x,y,z) >= d*(1,3,5)/2
    # coordinatewise. Unit norm bounds d by 2/sqrt(35).
    probe = (1, 3, 5)
    gap = min(abs(sum(a*b for a, b in zip(probe, delta))) for delta in differences if any(delta))
    norm_squared = sum(a*a for a in probe)
    require((gap, norm_squared) == (2, 35), "the probe did not attain its bound")
    print("nonzero difference vectors with multiplicity:")
    for delta, count in sorted(differences.items()):
        if any(delta):
            print(delta, count)
    print("optimal probe (1,3,5)/sqrt(35), gap 2/sqrt(35), absolute error < 1/sqrt(35)")


def prime_sign(phase):
    floor = phase.floor().unique_fmpz()
    require(floor is not None, f"could not certify a unique floor for {phase}")
    k = int(floor)
    require(k < phase < k + 1, f"could not exclude an integer boundary for {phase}")
    # Strict bounds also give floor(-phase) = -1-k, flipping the sign bit.
    return 2 * (k % 2) - 1


def zero_sample():
    try:
        from flint import acb, arb, ctx
    except ImportError as exc:
        raise SystemExit("--zeros requires python-flint 0.8 (pip install 'python-flint==0.8.*')") from exc
    with ctx.workprec(128):
        zeros = acb.zeta_zeros(1, 129)
        require(zeros[127].imag < 284 < zeros[128].imag, "could not certify the height cutoff")
        logs = [arb(p).log() for p in PRIMES]
        pi = arb.pi()
        rows = []
        fresh, shared = arb(0), arb(0)
        for zero in zeros[:128]:
            phases = [zero.imag * log_p for log_p in logs]
            signs = [prime_sign(phase / pi) for phase in phases]
            rows.append(tuple((1, *signs[i:i+3]) for i in range(0, 12, 3)))
            means = [phase.cos() for phase in phases[:6]]
            pairs = [means[i] * means[i + 3] for i in range(3)]
            fresh += (1 + sum(a*b for a, b in combinations(pairs, 2))) / 4
            shared += (1 + means[0]**2) * (1 + means[1]*means[2]) / 4
        print("\nFirst 128 positive zeta ordinates:")
        return_table(rows, SAMPLE)
        swapped_differences(((left, right) for left, right, _, _ in rows), (24, 53, 51))
        for name, total, lower, upper in (("six distinct", fresh, 246910, 246912),
                                          ("shared", shared, 368944, 368946)):
            mean = total / len(rows)
            require(lower < mean * 10**6 < upper, f"{name}: interval {mean} outside the published bounds")
            print(f"{name} mean conditional +1 probability: {mean}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zeros", action="store_true",
                        help="also certify the first 128 zero rows and smooth probabilities with python-flint 0.8")
    args = parser.parse_args()
    print("All 4096 four-address tuples:")
    return_table(product(TRIGRAMS, repeat=4), UNIFORM)
    print("\nAll 64 ordered address pairs:")
    differences = swapped_differences(product(TRIGRAMS, repeat=2), (16, 24, 24))
    optimal_probe(differences)
    if args.zeros:
        zero_sample()


if __name__ == "__main__":
    main()
