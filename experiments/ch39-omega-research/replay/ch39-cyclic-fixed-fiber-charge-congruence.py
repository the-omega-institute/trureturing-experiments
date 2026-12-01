#!/usr/bin/env python3
"""Exact fixed-fiber congruences and local clutching degrees on the native torus."""

from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
GEOMETRY = "ch39-cyclic-serre-family-characters-and-ckm.py"
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
    "ch39-cyclic-serre-explicit-first-zero-theta.md":
        "fc99fffabae4789d2cc6f2aa11139da92e20da48d543b707a0fcce0adefe93b7",
    "ch39-cyclic-serre-explicit-first-zero-theta.py":
        "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    "ch39-cyclic-five-step-orbit-serre-index.md":
        "63e211c675e583be119ee5faba98deb65df1308d8a6f6d953d2ec027710883b5",
    "ch39-cyclic-serre-minimal-reduced-equivariant-charge.md":
        "7ad225f8269c42df6971a8d671dd16889687f94c054089f01895c26e707df6f0",
    "ch39-four-jet-weierstrass-cyclic-charge-two.md":
        "cc01191fed4229b2b91c61b0a21ac86d921abe62b7b2099a00a4bf6890f3333a",
    "ch39-four-jet-weierstrass-cyclic-charge-two.py":
        "54196599e49a30650aa3a14939ea3b589259ddae99b8141dc2417608be59a804",
    GEOMETRY:
        "2a3f3e0bd8fe20c45134288d828834c50f4239eb5481db212779dd830b04c395",
    "ch39-metric-serre-three-charge-self-dual-bundle.py":
        "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
}

FIVE = range(5)


def conjugacy_class(weight):
    return min(weight % 5, -weight % 5)


def local_degree(weight, tangent):
    """Complex zero multiplicity of the two local monomials."""
    if weight % 5 == 0:
        return 0
    first = weight * pow(tangent[0], -1, 5) % 5
    second = -weight * pow(tangent[1], -1, 5) % 5
    assert 1 <= first <= 4 and 1 <= second <= 4
    assert first * tangent[0] % 5 == weight % 5
    assert second * tangent[1] % 5 == -weight % 5
    return first * second


def main():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    print("source SHA-256 matches:", len(SOURCE_HASHES))

    geometry = run_path(str(HERE / GEOMETRY))
    tangent, canonical, spin, weights = geometry["check_geometry"]()
    assert tangent == (1, 3) and weights == [0, 3, 2, 2, 3]
    f_square = -2 * geometry["pfaffian"](geometry["PENTAGRAM"])
    assert f_square == 2
    inv_euler = pow(tangent[0] * tangent[1], -1, 5)
    assert inv_euler == 2
    degrees = tuple(local_degree(a, tangent) for a in range(3))
    assert degrees == (0, 3, 2)

    # All choices of generator and of eigenline order give the same residues.
    for generator, weight in product(range(1, 5), FIVE):
        scaled_tangent = tuple(generator * w % 5 for w in tangent)
        scaled_weight = generator * weight
        expected = -weight * weight * inv_euler % 5
        assert local_degree(scaled_weight, scaled_tangent) % 5 == expected
        assert local_degree(-scaled_weight, scaled_tangent) % 5 == expected
    print("complex tangent", tangent, "f^2", f_square, "local degrees", degrees)

    residues = Counter()
    realizations = 0
    for classes in product(range(3), repeat=5):
        reference_charge = sum(degrees[a] for a in classes)
        residue = -inv_euler * sum(a * a for a in classes) % 5
        assert reference_charge % 5 == residue
        residues[residue] += 1
        # At a free orbit each local modification has the same signed degree.
        # Check several positive, zero and negative targets in every residue.
        for target in range(-10, 16):
            difference = target - reference_charge
            if difference % 5 == 0:
                orbit_degree = difference // 5
                assert reference_charge + 5 * orbit_degree == target
                realizations += 1
    assert residues == {0: 53, 1: 45, 2: 50, 3: 50, 4: 45}
    print("243 labeled conjugacy tuples, residue counts", dict(sorted(residues.items())))
    print("free-orbit signed degree arithmetic targets checked:", realizations)

    theta_classes = []
    for shift in FIVE:
        classes = tuple(conjugacy_class(w + shift) for w in weights)
        theta_classes.append(classes)
        local_charge = sum(degrees[a] for a in classes)
        assert local_charge % 5 == -f_square % 5 == 3
        assert (sum((w + shift) ** 2 for w in weights)) % 5 == 1
        print(f"theta shift {shift}: {classes}, local charge {local_charge}, residue 3")

    # The actual-zero Serre Ext line uses the absent section character of L^2.
    lefschetz = geometry["lefschetz"]
    [present] = lefschetz(tangent, weights, 2, 0)
    [missing] = set(FIVE) - present
    assert missing == 2 and canonical == 1
    [lift] = [r for r in FIVE if (2 * r + missing + canonical) % 5 == 0]
    assert lift == 1
    serre_charge = 5 - f_square
    assert sum(degrees[a] for a in theta_classes[lift]) % 5 == serre_charge
    print("free Serre orbit: missing character", missing, "lift", lift,
          "classes", theta_classes[lift], "c2", serre_charge)

    # Independent length-four witness: ideal (normal, tangent^4).
    # Convert its pullback weights to direct fiber weights.
    local_length = 4
    socle = local_length - 1
    [jet_lift] = [r for r in FIVE if
                  (2 * r + canonical - socle * tangent[0]) % 5 == 0]
    assert jet_lift == 1
    jet_fiber = ((jet_lift - tangent[1]) % 5,
                 (jet_lift - local_length * tangent[0]) % 5)
    assert sum(jet_fiber) % 5 == 0 and set(jet_fiber) == {2, 3}
    jet_classes = (conjugacy_class(jet_fiber[0]), *theta_classes[jet_lift][1:])
    jet_charge = local_length - f_square
    assert jet_classes not in theta_classes
    assert sum(degrees[a] for a in jet_classes) % 5 == jet_charge == 2
    print("four-jet Serre: lift", jet_lift, "classes", jet_classes, "c2", jet_charge)

    assert spin == 3
    spin_classes = {conjugacy_class(spin),
                    conjugacy_class(spin + tangent[0])}
    assert spin_classes == {1, 2}
    assert all(sum(degrees[a] for a in (weight,) * 5) % 5 == 0
               for weight in range(3))
    print("constant identity or SU(2) spin-type fibers: residue 0")


if __name__ == "__main__":
    main()
