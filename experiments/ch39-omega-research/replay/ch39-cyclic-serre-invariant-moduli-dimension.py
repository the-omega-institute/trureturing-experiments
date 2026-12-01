#!/usr/bin/env python3
"""First-zero Serre witness and exact C5 deformation characters."""

from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
WITNESS = "ch39-cyclic-serre-explicit-first-zero-theta"
CHARACTER_CERTIFICATE = "ch39-cyclic-serre-family-characters-and-ckm"
SOURCE_HASHES = {
    WITNESS + ".md": "fc99fffabae4789d2cc6f2aa11139da92e20da48d543b707a0fcce0adefe93b7",
    WITNESS + ".py": "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    CHARACTER_CERTIFICATE + ".md": "4a47bd82621cadebc39eed0366cc82e3b7ce63766e333f4cd8bf872f9c5f0eee",
    CHARACTER_CERTIFICATE + ".py": "2a3f3e0bd8fe20c45134288d828834c50f4239eb5481db212779dd830b04c395",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
    "ch39-metric-serre-three-charge-self-dual-bundle.py":
        "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
}
FIVE = range(5)


def counts(weights):
    counter = Counter(weight % 5 for weight in weights)
    return tuple(counter[k] for k in FIVE)


def check_deformation_characters(certificate):
    tangent, canonical, _, fiber_powers = certificate["check_geometry"]()
    cyclotomic = certificate["cyclotomic"]
    lefschetz = certificate["lefschetz"]

    # Equivariant Serre duality identifies the final map's target
    # with H0(K L^2)^vee. The regular source misses one character
    # in its image, which fixes the determinant-trivial lift.
    squared_weights, = lefschetz(tangent, fiber_powers, 2, 0)
    dual_weights = {(-canonical - weight) % 5 for weight in squared_weights}
    extension_weight, = set(FIVE) - dual_weights
    shift, = [k for k in FIVE if (extension_weight - 2 * k) % 5 == 0]
    assert (canonical, extension_weight, shift) == (1, 2, 1)
    lifted_weights = [(weight + shift) % 5 for weight in fiber_powers]
    assert lifted_weights == [1, 4, 3, 3, 4]
    fixed_endomorphisms = [
        (0, (2 * weight) % 5, (-2 * weight) % 5) for weight in lifted_weights
    ]
    numerator_weights = tuple(weight for fiber in fixed_endomorphisms for weight in fiber)
    assert counts(numerator_weights) == (5, 2, 3, 3, 2)

    # RR on an abelian surface gives -chi(End0 E) = 4 c2.
    charge = 5 - 2
    dimension = 4 * charge
    assert dimension == 12

    # Work in Z[zeta]/Phi_5. At each nonidentity element,
    # -tr(H1) * det(1-g^{-1}|T^{1,0}) equals the fixed-point sum.
    # Enumerate all possible multisets with the RR dimension.
    numerators = {
        k: cyclotomic((k * weight, 1) for weight in numerator_weights)
        for k in range(1, 5)
    }
    solutions = []
    for weights in combinations_with_replacement(FIVE, dimension):
        if all(
            cyclotomic(
                (k * (weight - a * tangent[0] - b * tangent[1]),
                 -(-1) ** (a + b))
                for weight in weights
                for a, b in product(range(2), repeat=2)
            ) == numerators[k]
            for k in range(1, 5)
        ):
            solutions.append(counts(weights))
    assert solutions == [(2, 3, 2, 3, 2)]
    multiplicities, = solutions

    # The two-form pairing takes values in H2(O), of weight -canonical.
    target_weight = -canonical % 5
    for k in FIVE:
        assert multiplicities[k] == multiplicities[(target_weight - k) % 5]
    self_paired, = [k for k in FIVE if 2 * k % 5 == target_weight]
    assert multiplicities[self_paired] % 2 == 0

    # Twisting the Serre sequence by L leaves the subline trivial.
    # The missing character in H1(L^2 I_Z) maps onto H2(O).
    lifted_squared_weights = {(weight + 2 * shift) % 5 for weight in squared_weights}
    evaluation_cokernel, = set(FIVE) - lifted_squared_weights
    assert evaluation_cokernel == target_weight

    # H1(O) and the translation tangent both have weights 1,3.
    # Removing a translation orbit uses one copy of each.
    trace_weights = counts(tangent)
    assert trace_weights == (0, 1, 0, 1, 0)
    modulo_translation = tuple(
        multiplicity - trace for multiplicity, trace in zip(multiplicities, trace_weights)
    )
    assert modulo_translation == (2, 2, 2, 2, 2)

    print("K weight:", canonical, "extension weight:", extension_weight, "lift shift:", shift)
    print("L fiber weights:", lifted_weights)
    print("End0 fixed fibers:", fixed_endomorphisms)
    print("fixed-point numerator coefficients:", counts(numerator_weights))
    for k in range(1, 5):
        denominator = cyclotomic(
            (-k * (a * tangent[0] + b * tangent[1]), (-1) ** (a + b))
            for a, b in product(range(2), repeat=2)
        )
        trace = cyclotomic((k * j, multiplicities[j]) for j in FIVE)
        assert trace == cyclotomic((k * weight, 1) for weight in tangent)
        print(f"g^{k} D={denominator} numerator={numerators[k]} H1={trace}")
    # Average characters directly, using sum_{k=1}^4 zeta^{kj}
    # = 4 for j=0 and -1 otherwise.
    nonidentity_sum = 4 * multiplicities[0] - sum(multiplicities[1:])
    assert nonidentity_sum == -2
    assert (dimension + nonidentity_sum) // 5 == multiplicities[0] == 2
    print("Ext1_0 multiplicities:", multiplicities, "nonidentity trace sum:", nonidentity_sum)
    print("Ext1_0 complex/real:", dimension, 2 * dimension)
    print("C5-fixed complex/real:", multiplicities[0], 2 * multiplicities[0])
    print("pairing weight:", target_weight, "translation quotient:", modulo_translation)
    print("H0(E L) weight: 0; H1(E L) weights:", tangent, "evaluation cokernel:", evaluation_cokernel)


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    witness = run_path(str(HERE / (WITNESS + ".py")))
    certificate = run_path(str(HERE / (CHARACTER_CERTIFICATE + ".py")))
    witness["main"]()
    check_deformation_characters(certificate)


if __name__ == "__main__":
    main()
