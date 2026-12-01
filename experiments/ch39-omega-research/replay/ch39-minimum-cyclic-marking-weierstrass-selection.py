#!/usr/bin/env python3
"""Check the cyclic marking and shortest Weierstrass half-periods exactly."""

from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
HALF_STEP = "ch39-native-half-step-kummer-serre-witness.py"
ARITHMETIC = "ch39-metric-serre-three-charge-self-dual-bundle.py"
INPUTS = {
    "ch39-native-half-step-kummer-serre-witness.md":
        "bd3170f5b65b0f75c1655002751658ec529cbd68cd85992a9be24a9ff494ebd5",
    HALF_STEP: "8a65e8adbdfbf0c865b048420bd49b6d3eecb393853c41712960610f4feeb8ad",
    ARITHMETIC: "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
}


def linear_combination(left, right, left_factor=1, right_factor=1):
    return tuple(
        tuple(left_factor * a + right_factor * b for a, b in zip(left_row, right_row))
        for left_row, right_row in zip(left, right)
    )


def reduce_mod_two(values):
    return tuple(value % 2 for value in values)


def alternating_matrix(form, pairs):
    entries = dict(zip(pairs, form))
    return tuple(
        tuple(entries.get((i, j), 0) - entries.get((j, i), 0) for j in range(4))
        for i in range(4)
    )


def check_marking(source, arithmetic):
    steps, rotation = source["STEPS"], source["ROTATION"]
    apply, quadratic = source["apply"], source["quadratic"]
    multiply, bilinear = arithmetic["multiply"], arithmetic["bilinear"]
    determinant = arithmetic["determinant"]
    identity = steps[:4]
    gram5 = tuple(tuple(5 * int(i == j) - 1 for j in range(4)) for i in range(4))
    polarization = alternating_matrix(source["F"], arithmetic["PAIRS"])

    rotations = [identity]
    for _ in range(5):
        rotations.append(multiply(rotations[-1], rotation))
    assert len(set(rotations)) == 5 and rotations[-1] == identity
    assert tuple(sum(power[i][j] for power in rotations[:5]) for i in range(4)
                 for j in range(4)) == (0,) * 16
    assert tuple(apply(rotation, vector) for vector in steps) == steps[1:] + steps[:1]

    marking = linear_combination(identity, rotation)
    conjugate = linear_combination(identity, rotations[4])
    inverse = linear_combination(rotation, rotations[3], -1, -1)
    assert multiply(marking, inverse) == identity
    assert determinant(marking) == determinant(rotation) == determinant(polarization) == 1
    assert apply(inverse, steps[0]) == (0, -1, 0, -1)
    for form in (gram5, polarization):
        assert multiply(tuple(zip(*rotation)), multiply(form, rotation)) == form
        assert multiply(tuple(zip(*marking)), form) == multiply(form, conjugate)
        assert multiply(tuple(zip(*marking)), multiply(form, marking)) != form

    adjoint_product = multiply(conjugate, marking)
    assert linear_combination(multiply(adjoint_product, adjoint_product), identity) == (
        linear_combination(adjoint_product, identity, 3, 0)
    )
    print("det(R)=det(I+R)=1; (I+R)^(-1)=-R-R^3; (A^*A)^2-3(A^*A)+I=0")

    powers = [identity]
    for _ in range(15):
        powers.append(multiply(powers[-1], marking))
    residues = [tuple(map(reduce_mod_two, matrix)) for matrix in powers]
    assert residues[3] == tuple(map(reduce_mod_two, rotations[4]))
    assert len(set(residues[:15])) == 15 and residues[15] == residues[0]

    expected_orbits = (
        set("1000 0100 0010 0001 1111".split()),
        set("0011 1110 0111 1100 0110".split()),
        set("0101 1101 1001 1011 1010".split()),
    )
    for k, expected in enumerate(expected_orbits):
        orbit = tuple(reduce_mod_two(apply(powers[k], v)) for v in steps)
        q = quadratic(orbit[0])
        assert set(map(source["bits"], orbit)) == expected
        assert all(quadratic(point) == q for point in orbit)
        assert q == int(k != 1)
        for exponent in range(k, 15, 3):
            assert {reduce_mod_two(apply(powers[exponent], v)) for v in steps} == set(orbit)
        print(f"k mod 3={k}, q={q}, orbit=" + " ".join(map(source["bits"], orbit)))
    assert set.union(*expected_orbits) == set(map(source["bits"], source["POINTS"])) - {"0000"}
    print("mod 2: (I+R)^3=R^4; 15 unit images, 3 orbit classes")

    length_values = []
    for matrix in (inverse, identity, marking, powers[2]):
        lengths = {bilinear(w, gram5, w) for w in (apply(matrix, v) for v in steps)}
        assert len(lengths) == 1
        length_values.append(lengths.pop())
    assert length_values == [6, 4, 6, 14]
    print("k=-1,0,1,2: 5*length^2=" + ",".join(map(str, length_values)))
    return gram5


def check_short_vectors(source, arithmetic, gram5):
    quadratic = source["quadratic"]
    zero = source["ZERO"]
    short_vectors = {4: set(), 6: set()}
    weierstrass_vectors = set()
    for coords in product(range(2), repeat=5):
        if min(coords) != 0 or max(coords) != 1:
            continue
        vector = tuple(value - coords[4] for value in coords[:4])
        length5 = arithmetic["bilinear"](vector, gram5, vector)
        assert length5 == sum((a - b)**2 for a, b in combinations(coords, 2))
        short_vectors[length5].add(vector)
        point = reduce_mod_two(vector)
        if point != zero and quadratic(point) == 0:
            assert length5 == 6
            weierstrass_vectors.add(vector)

    steps = source["STEPS"]
    assert short_vectors[4] == {tuple(sign * a for a in v) for sign, v in product((-1, 1), steps)}
    adjacent_vectors = {
        tuple(sign * (a + b) for a, b in zip(steps[i], steps[(i + 1) % 5]))
        for sign, i in product((-1, 1), range(5))
    }
    assert weierstrass_vectors == adjacent_vectors
    assert len(short_vectors[4]) == 10 and len(short_vectors[6]) == 20
    print("5*length^2<=6: 30 nonzero vectors; length numerators 4:10, 6:20")
    print(f"shortest nonzero Weierstrass half-period lifts={len(weierstrass_vectors)}, all signed adjacent sums")


def main():
    for name, digest in INPUTS.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(HERE / HALF_STEP))
    arithmetic = run_path(str(HERE / ARITHMETIC))
    check_short_vectors(source, arithmetic, check_marking(source, arithmetic))


if __name__ == "__main__":
    main()
