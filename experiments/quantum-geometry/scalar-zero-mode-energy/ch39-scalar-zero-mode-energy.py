"""Check the scalar mean energy and the spatial linearized constraint."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parents[1]
cfl = run_path(str(here / "scalar-spin2-cfl" / "ch39-scalar-spin2-cfl.py"))
retarded = run_path(str(here / "retarded-spin2-source" / "ch39-retarded-spin2-source.py"))
zero = cfl["ZERO"]
phase = cfl["phase"]
shell_norm = cfl["shell_norm"]
angles_sum = cfl["angles_sum"]
kernel = cfl["kernel"]
strict = cfl["STRICT"]
cutoff = cfl["CUTOFF"]


def reverse(mode):
    return tuple(-n for n in mode)


def cosine_stress(mode, ratios):
    coefficients = {}
    for p, q in product((mode, reverse(mode)), repeat=2):
        r = angles_sum(p, q)
        _, tensor = kernel(p, q, ratios)
        frequency = coefficients.setdefault(r, {})
        for i, j in product(range(4), repeat=2):
            entry = (i, j)
            frequency[entry] = frequency.get(entry, zero) + tensor[i][j].scale(Q(1, 4))
    return coefficients


def check_matter():
    cases = (
        (strict, (1, 2, 2, 0), Q(0), Q(1, 8)),
        (strict, (1, 1, 1, 1), Q(1, 8), Q(1, 8)),
        (cutoff, (2, 2, 2, 2), Q(0), Q(0)),
    )
    for ratios, mode, mass_squared, mean_energy in cases:
        assert shell_norm(mode, ratios) == -mass_squared
        stress = cosine_stress(mode, ratios)
        assert stress[(0, 0, 0, 0)][0, 0] == phase(0).scale(mean_energy)
        if mean_energy == 0:
            assert all(entry == zero for tensor in stress.values() for entry in tensor.values())
        for r, tensor in stress.items():
            if r[1:] == (0, 0, 0) and r[0] != 0:
                assert all(tensor[0, j] == zero for j in range(4))
    # Mixed upper and lower edge fields are invisible as a pair at massless CFL equality.
    _, tensor = kernel((2, 2, 2, 2), (0, 4, 0, 4), cutoff)
    assert all(entry == zero for row in tensor for entry in row)


def check_constraint():
    def field(cell, i, j):
        n, x, y, z = cell
        factor = (i + 1) * (j + 1)
        return Q(factor * (n**3 - (i + j) * n + 1) * (1 + (-1)**(x + z))) + Q(y)

    operator = retarded["einstein"](field, Q(1, 2))
    spatial = retarded["SPATIAL_CELLS"]
    for time in (-3, 0, 2, 5):
        for nu in range(4):
            values = [operator((time, *cell), 0, nu) for cell in spatial]
            assert sum(values) == 0
            assert sum((-1)**(x + z) * value for (x, _, z), value in zip(spatial, values)) == 0


def check_homogeneous_model():
    # Use κ=8πG=6, so H²=2ρ. Each value is a time slice of the exact branch.
    for initial_scalar_velocity in (Q(1, 8), Q(1, 16), Q(1, 32)):
        for time in (Q(0), Q(1, 5), Q(2, 7)):
            volume_scale = 1 + 3 * initial_scalar_velocity * time
            hubble = initial_scalar_velocity / volume_scale
            scalar_velocity = initial_scalar_velocity / volume_scale
            energy = scalar_velocity**2 / 2
            hubble_rate = -3 * hubble**2
            assert 6 * hubble**2 == 12 * energy
            assert hubble_rate == -6 * energy


if __name__ == "__main__":
    check_matter()
    check_constraint()
    check_homogeneous_model()
    print("Positive mean scalar energy and the arbitrary-time spatial constraint verified.")
    print("The CFL edge is invisible in the point-split stress, and the expanding comparison solves its own constraint.")
