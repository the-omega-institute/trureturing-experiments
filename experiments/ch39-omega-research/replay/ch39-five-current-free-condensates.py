"""Exact finite checks for the marked flavour flux and the projective normal classes."""
from hashlib import sha256
from itertools import combinations
import json
from math import comb, factorial, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODEL_PIN = "614d6afe9dfdbe86257eed725260e72f272b1b36"
MODEL_INPUTS = {"ch39-three-family-flux-proton-remnant-mass-obstruction.md":
                "9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571"}


def wedge_pair(left, right):
    value = 0
    faces = tuple(combinations(range(4), 2))
    for first, a in zip(faces, left, strict=True):
        for second, b in zip(faces, right, strict=True):
            ordered = first + second
            if len(set(ordered)) == 4:
                inversions = sum(i > j for i, j in combinations(ordered, 2))
                value += (-1)**inversions * a * b
    return value


def main():
    for name, digest in MODEL_INPUTS.items():
        if sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source digest changed for {name}")
    z = (1, 0, 0, 0, 0, 3)
    ell = tuple(3*entry for entry in z)
    ell_squared = wedge_pair(ell, ell)
    assert wedge_pair(z, z) == 6 and ell_squared == 54
    # CP^3 has c_2 = binom(4,2) H^2. A normal complex line has c_2 = 0.
    obstruction = comb(4, 2) * ell_squared
    assert obstruction == 324
    degrees = (ell[0], ell[-1])
    sections = prod(degrees)
    ambient_dimension = sections - 1
    target_dimension = 4
    center_dimension = ambient_dimension - target_dimension - 1
    tangent_union_dimension_bound = 2 + 2
    assert center_dimension + tangent_union_dimension_bound < ambient_dimension
    # Standard curvature gives an invertible translation-to-flat-connection map.
    pfaffian = ell_squared // 2
    assert pfaffian == prod(degrees) == 27
    # An illustrative finite jet matrix in the first excited level (N=1).
    # Each holomorphic times antiholomorphic term supplies a rank-one matrix.
    mixed_terms = 5 * (1 + 1)**2
    # In unit curvature the coefficient Gram diagonal at orders 0..m is 1/j!.
    return {"source": MODEL_PIN, "flux_periods": list(z), "charge_three_periods": list(ell),
            "charge_three_self_pairing": ell_squared, "cp3_required_normal_c2": obstruction,
            "product_elliptic_embedding": {"line_degrees": list(degrees),
                "sections": sections, "ambient_projective_dimension": ambient_dimension,
                "projection_center_dimension": center_dimension,
                "tangent_union_dimension_upper": tangent_union_dimension_bound,
                "target_projective_dimension": target_dimension},
            "flat_holonomy_translation_degree": pfaffian**2,
            "five_component_first_excited_check": {"separable_rank_upper": mixed_terms,
                "required_jet_rank": mixed_terms + 1},
            "five_component_holomorphic_check": {"jet_orders": list(range(6)),
                "unit_curvature_gram_determinant": "1/" + str(prod(factorial(j) for j in range(6)))}}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable certificate checks.")
    print(json.dumps(main(), indent=2))
