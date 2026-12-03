"""Check conjugate charges, the spin pairing, and independent complex changes of basis."""
from hashlib import sha256
import json
from pathlib import Path

MODEL_PIN = "9714a9fd9f7e02b054158d6628d1c7b4eb93e60e"
MODEL_INPUTS = {
    "ch39-vortex-seven-chiral-kernels.md": "3f8928cf462c0c4dfb06d44c4adf49c02e5cb91a65bea574def341473bd60d9a",
    "ch39-three-family-flux-proton-remnant-mass-obstruction.md": "9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571",
}


def transpose(a):
    return list(map(list, zip(*a)))


def adjoint(a):
    return [[z.conjugate() for z in row] for row in transpose(a)]


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col, strict=True)) for col in zip(*b)] for row in a]


def scalar_identity(c):
    return [[c if i == j else 0 for j in range(3)] for i in range(3)]


def main():
    for name, digest in MODEL_INPUTS.items():
        if sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    charges = {"Q_up": (1, 2), "Q_down": (1, -1), "lepton_neutral": (1, 0),
               "lepton_charged": (1, -3), "u_c": (-1, -2), "d_c": (-1, 1), "e_c": (-1, 3)}
    pairs = [("Q_up", "u_c"), ("Q_down", "d_c"), ("lepton_charged", "e_c")]
    for left, right in pairs:
        assert all(x+y == 0 for x, y in zip(charges[left], charges[right], strict=True))
    spin = (2+3j, -4+1j)
    other = (-1+5j, 3-2j)
    j_other = (-other[1].conjugate(), other[0].conjugate())
    assert spin[0]*j_other[1]-spin[1]*j_other[0] == sum(x*y.conjugate() for x, y in zip(spin, other))
    # Gaussian integers only. U/5 and V/5 are unitary, with no numerical tolerance.
    u = [[3, 4j, 0], [4j, 3, 0], [0, 0, 5j]]
    v = [[5j, 0, 0], [0, 3, 4], [0, -4, 3]]
    assert multiply(adjoint(u), u) == multiply(adjoint(v), v) == scalar_identity(25)
    mass = multiply(transpose(u), v)
    assert multiply(adjoint(mass), mass) == scalar_identity(625)
    return {"model_pin": MODEL_PIN, "dual_charged_pairs": pairs, "unpaired": "lepton_neutral",
            "unit_normalized_mass_singular_values": [1, 1, 1],
            "basis_example_mass_denominator": 25, "integer_gram_diagonal": [625, 625, 625]}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions for this replay.")
    print(json.dumps(main(), indent=2))
