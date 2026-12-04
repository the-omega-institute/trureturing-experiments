"""Exact replay of the native four-tick routes and endpoint-chord moments."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod


def check(label, got, expected):
    if got != expected:
        raise ValueError(f"{label}: got {got!r}, expected {expected!r}")


def multiply(x, y):
    """Hamilton product of integer coordinate vectors, without rescaling."""
    w, i, j, k = x
    s, a, b, c = y
    return (w*s-i*a-j*b-k*c, w*a+i*s+j*c-k*b,
            w*b-i*c+j*s+k*a, w*c+i*b-j*a+k*s)


def bar(x):
    return (x[0], -x[1], -x[2], -x[3])


def difference(x, y):
    return tuple(a-b for a, b in zip(x, y))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def compose(x, y):
    """Both unit rotors and the result are stored at twice their true value."""
    value = multiply(x, y)
    if any(n % 2 for n in value):
        raise ValueError(f"Product outside doubled Hurwitz lattice: {value}")
    return tuple(n//2 for n in value)


ONE, I, J, K = (2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 2, 0), (0, 0, 0, 2)
TRIGRAMS = tuple((1, *s) for s in product((-1, 1), repeat=3))
STARTS = (ONE, I, J, K, *map(bar, (I, J, K)), (-2, 0, 0, 0),
          *product((-1, 1), repeat=4))
GATES = tuple(product(TRIGRAMS, repeat=2))
PRIMES = (2, 3, 5, 7, 11, 13)
PROGRAM = ((19, 17), (23, 1235), (29, 23), (47, 13398),
           (37, 1023), (41, 37), (43, 2665), (47, 602))


def conjugate(frame, q):
    return compose(compose(frame, q), bar(frame))


def frame_for(word):
    frame = ONE
    for rotor in word:
        frame = compose(frame, rotor)
    return frame


def guarded_trace(tag):
    state = tag * prod(PRIMES)
    states, emissions = [], []
    while state not in states:
        states.append(state)
        enabled = [(a, b) for a, b in PROGRAM if (state*a) % b == 0]
        if not enabled:
            return states, emissions
        check("uniquely enabled fraction", len(enabled), 1)
        emissions.append(gcd(state, prod(PRIMES)))
        a, b = enabled[0]
        state = state*a//b
    raise ValueError("Cycle before the halt")


def example_routes():
    a, b = (1, 1, 1, 1), (1, -1, 1, 1)
    routes = (
        (17, (a, a, b, b), [bar(K), bar(I), bar(J), bar(I), K], bar(J), bar(I),
         [510510, 570570, 10626, 13398, 47], [30030, 30030, 462, 462]),
        (31, (a, b, b, a), [bar(K), bar(I), bar(K), J, K], bar(I), I,
         [930930, 33670, 37310, 602, 47], [30030, 910, 910, 14]),
    )
    first = velocity((a, a), bar(K))
    second = velocity((b, b), bar(K))
    check("body-frame tangent dot product", dot(first, second), 0)
    check("nonzero equal speeds", dot(first, first) == dot(second, second) > 0, True)
    for tag, word, nodes, end_frame, marker, expected_trace, expected_addresses in routes:
        frame, states, addresses = ONE, [bar(K)], []
        for rotor in word:
            lab = conjugate(frame, rotor)
            check("laboratory trigram", lab in TRIGRAMS, True)
            addresses.append(prod(p for p, sign in zip(PRIMES, lab[1:]*2) if sign > 0))
            states.append(conjugate(lab, states[-1]))
            frame = compose(frame, rotor)
        check("spherical nodes", states, nodes)
        check("terminal frame", frame, end_frame)
        check("oriented tangent marker", conjugate(frame, I), marker)
        trace, emitted = guarded_trace(tag)
        check("integer trace", trace, expected_trace)
        check("emitted addresses", emitted, expected_addresses)
        check("addresses from the moving frame", addresses, emitted)
        print(f"tag {tag}: {trace}; addresses {emitted}; doubled nodes {states}")


def velocity(gate, q):
    """Tangent up to the common positive interpolation constant."""
    left, right = gate
    return difference(multiply((0, *left[1:]), q), multiply(q, (0, *right[1:])))


def census():
    # P and Q are the one-sided terminal frames for the two moving-frame words.
    frames = {}
    for a, b in product(TRIGRAMS, repeat=2):
        p, q = frame_for((a, a, b, b)), frame_for((a, b, b, a))
        frames[a, b] = p, q, compose(bar(q), p)

    axes = (I, J, K, bar(I), bar(J), bar(K))
    relative_counts = Counter(c for _, _, c in frames.values())
    check("one-sided relative factors", relative_counts, {ONE: 16, **{axis: 8 for axis in axes}})
    check("number of starting states", len(set(STARTS)), 24)
    tangents = {(g, x): velocity(g, x) for g in GATES for x in STARTS}
    successes = {start: Counter() for start in STARTS}
    factor_classes, chords = Counter(), Counter()
    seed = (3, 0, 0, 4)  # Numerator over 5.
    for a, b in product(GATES, repeat=2):
        pl, ql, left = frames[a[0], b[0]]
        pr, qr, right = frames[a[1], b[1]]
        factor_classes[left == ONE, right == ONE] += 1
        for start in STARTS:
            if multiply(left, start) != multiply(start, right):
                continue
            u, v = tangents[a, start], tangents[b, start]
            uu, vv = dot(u, u), dot(v, v)
            if uu and vv and dot(u, v) == 0:
                successes[start][left == ONE, uu == vv] += 1

        # Direct lab-frame endpoints have denominator 2*5*2 = 20.
        p_end = multiply(multiply(pl, seed), bar(pr))
        q_end = multiply(multiply(ql, seed), bar(qr))
        delta = difference(p_end, q_end)
        chord2 = Fraction(dot(delta, delta), 400)
        relative = difference(multiply(left, seed), multiply(seed, right))
        check("relative-factor chord", chord2, Fraction(dot(relative, relative), 100))
        chords[chord2] += 1

    check("factor classes (left identity, right identity)", factor_classes,
          {(True, True):256, (True, False):768, (False, True):768, (False, False):2304})
    for start, counts in successes.items():
        check(f"(global reunion, equal speed) at {start}", counts,
              {(True, False):96, (False, True):72})
    moments = [sum(n*d**j for d, n in chords.items()) / 4096 for j in range(1, 5)]
    check("even moments", moments,
          [Fraction(15, 8), Fraction(9, 2), Fraction(12), Fraction(13949604, 390625)])
    print(f"4096 ordered pairs; relative-factor classes {dict(factor_classes)}")
    print("Each of 24 Hurwitz starts: 96 global, unequal speed; 72 circular, equal speed.")
    print("Even chord moments at (3+4k)/5:", ", ".join(map(str, moments)))


if __name__ == "__main__":
    example_routes()
    census()
