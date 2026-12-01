"""Exact Weyl-orbit replay using the terminal real34 scalar certificate."""

from collections import Counter
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
N = 13
MODULUS = 3
STEPS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
STEPS += ((-1, -1, -1, -1),)
CHARACTERS = tuple(product(range(MODULUS), repeat=4))
ZERO = (0, 0, 0, 0)

# The first digest is the supplied terminal certificate identity. The other
# digests identify the accompanying proof and its executable dependencies
# from public base 04e0f1e966dfbf6b913dd98fc70b0a8927997e75.
SOURCE_HASHES = {
    "ch39-real34-center-color-holonomy.py":
        "612ce47d50ca7281b446f31813a44fae6aca3847235388ef8edea2740224aa2a",
    "ch39-real34-center-color-holonomy.md":
        "ae9ae14b51122a0557d18b74735bb08d4dc4cd9094774adf06d3a95b0026152b",
    "ch39-closed-five-link-three-clock38.py":
        "a7696c4b71136c6e4a59c705806fadef42e7afe42780f6aa90033aab09605fb1",
    "ch39-closed-five-link-three-patches.py":
        "f536462b52ae922d4081c44b227eade6eeeb2c360874742aac9b28bba686dc12",
    "ch39-full-index-three-local-patches.py":
        "aade421b02533957a698a45f151e6cdd815b9cd246293e5040d53b088e84eedf",
    "ch39-rh-driven-local-index-certificate.py":
        "524caca70a954c863af95b3c0fe6ca70a48469f346463f933fa7df7b0442ea80",
    "ch39-rh-driven-local-index-search.py":
        "d510f1a2fceb51e51ae926b448ef0a875a53ed4fae023e24e512c2ec60e71f02",
    "ch39-weyl-full-clock-endpoint.py":
        "81a691e593868ed9251c323fc79de37e2719a0102360a81c602867feb2c46956",
    "ch39-weyl-two-zero-clocks.py":
        "e345fb12f6341f689c4abe94277c760fefb3d2d1e855aaf1d1f4359524b52aaa",
}


def verify_sources():
    for name, expected in SOURCE_HASHES.items():
        digest = sha256((ROOT / name).read_bytes()).hexdigest()
        if digest != expected:
            raise ValueError(f"{name}: expected {expected}, got {digest}")
        print("SHA256", digest, name)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b)) % MODULUS


def neg(a):
    return tuple(-x % MODULUS for x in a)


def third(a, b):
    return tuple(-(x+y) % MODULUS for x, y in zip(a, b))


def line_phases(a):
    return tuple(dot(a, direction) for direction in STEPS)


def verify_scalar_interface():
    # Use the terminal assertion F_a(2)=0 with invertible kernels for all 81
    # characters, and charge conjugation F_{-a}(-2)=F_a(2).
    assert len(CHARACTERS) == 81
    assert {neg(a) for a in CHARACTERS} == set(CHARACTERS)
    for a in CHARACTERS:
        phases = line_phases(a)
        assert phases[:4] == a
        assert sum(phases) % MODULUS == 0
        assert tuple(N*b % MODULUS for b in phases[:4]) == a
        assert N*phases[4] % MODULUS == -sum(a) % MODULUS
        assert tuple(-b % MODULUS for b in phases) == line_phases(neg(a))

    # All 13th roots of a third root have denominator 39. Different roots
    # shift periodic Fourier labels without changing the twisted line.
    denominator = N*MODULUS
    for twist in range(MODULUS):
        roots = {r for r in range(denominator) if r % MODULUS == twist}
        canonical = N*twist
        assert canonical in roots and len(roots) == N
        for root in roots:
            assert {(root+MODULUS*k) % denominator for k in range(N)} == roots
    print("81 scalar inputs; 13-step roots, fifth edge and conjugation verified")


def orbit_inventory():
    ordered = [(a, b, third(a, b)) for a, b in product(CHARACTERS, repeat=2)]
    assert len(ordered) == 81**2
    counts = Counter(tuple(sorted(t)) for t in ordered)
    orders = tuple(permutations(range(3)))
    fixed = [
        sum(tuple(t[i] for i in p) == t for t in ordered)
        for p in orders
    ]
    assert sorted(fixed) == [81]*5 + [6561]
    assert sum(fixed) // len(orders) == len(counts) == 1161

    classes = Counter()
    orbit_sizes = Counter()
    affine_lines = set()
    for triple, multiplicity in counts.items():
        orbit = {tuple(triple[i] for i in p) for p in orders}
        assert len(orbit) == multiplicity
        orbit_sizes[multiplicity] += 1
        phases = tuple(line_phases(a) for a in triple)
        assert all(sum(column) % MODULUS == 0 for column in zip(*phases))
        assert all(sum(a[j] for a in triple) % MODULUS == 0 for j in range(4))
        # Image of every winding modulo 3, in the common diagonal basis.
        image = {tuple(dot(a, m) for a in triple) for m in CHARACTERS}
        rank = {1: 0, 3: 1, 9: 2}[len(image)]
        assert all(sum(h) % MODULUS == 0 for h in image)
        central = all(h[0] == h[1] == h[2] for h in image)
        assert central == (triple[0] == triple[1] == triple[2])
        if not central:
            a, b, c = triple
            assert len(set(triple)) == 3
            direction = tuple((y-x) % MODULUS for x, y in zip(a, b))
            assert c == tuple((x+2*d) % MODULUS for x, d in zip(a, direction))
            affine_lines.add(triple)
            assert rank == (1 if ZERO in triple else 2)
        classes[("central" if central else "noncentral", rank)] += 1

    # Independently generate the affine lines of F_3^4 using their points.
    directions = {min(a, neg(a)) for a in CHARACTERS if a != ZERO}
    assert len(directions) == 40
    generated_lines = {
        tuple(sorted(tuple((x+t*d) % MODULUS for x, d in zip(a, direction))
                     for t in range(MODULUS)))
        for a, direction in product(CHARACTERS, directions)
    }
    assert generated_lines == affine_lines
    assert orbit_sizes == {1: 81, 6: 1080}
    assert classes == {
        ("central", 0): 1,
        ("central", 1): 80,
        ("noncentral", 1): 40,
        ("noncentral", 2): 1040,
    }
    for (kind, rank), number in sorted(classes.items()):
        print(kind, "image rank", rank, "classes", number)
    print("ordered", len(ordered), "Weyl classes", len(counts),
          "noncentral", len(affine_lines))

    # Add the exact inertias of the certified conjugate color lines.
    half_line_dimension = 4*N**4 // 2
    certified_inertia = {a: (half_line_dimension, half_line_dimension)
                         for a in CHARACTERS}
    colored = {
        tuple(sum(certified_inertia[neg(a)][sign] for a in triple)
              for sign in range(2))
        for triple in counts
    }
    assert colored == {(171366, 171366)}
    negative, positive = colored.pop()
    assert (negative-positive)//2 == 0
    print("u^c full color inertia", (negative, positive), "index", 0,
          "(deduced from the terminal scalar certificate)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the verification assertions.")
    verify_sources()
    verify_scalar_interface()
    orbit_inventory()
