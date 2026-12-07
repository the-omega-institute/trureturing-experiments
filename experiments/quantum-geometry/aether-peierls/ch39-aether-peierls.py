from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from pathlib import Path
import runpy
import sys


default = Path(__file__).resolve().parents[1] / 'aether-cauchy' / 'ch39-aether-cauchy.py'
with redirect_stdout(StringIO()):
    reduction = runpy.run_path(sys.argv[1] if len(sys.argv) > 1 else str(default))
epsilon = reduction['epsilon']


def ward(time_derivative, spatial_derivatives, stress00, stress0, stress, vector_source):
    # Lower the second Lorentz index in 2J^mu_nu with signature (-+++).
    zero = -2 * time_derivative * stress00 - 2 * sum(
        d * source for d, source in zip(spatial_derivatives, stress0, strict=True)
    )
    spatial = tuple(
        2 * time_derivative * stress0[j]
        + 2 * sum(spatial_derivatives[i] * stress[i][j] for i in range(3))
        - time_derivative * vector_source[j]
        for j in range(3)
    )
    return zero, *spatial


def check_forced_constraints(time, wave, stress00, stress0, stress, vector_source):
    j00 = stress00
    j0 = tuple(-stress0[a] + vector_source[a] / 2 for a in range(3))
    delta, c1, c2, sigma = Q(1, 2), Q(1, 4), Q(1, 4), Q(2, 9)
    stress_trace = sum(stress[a][a] for a in range(3))
    trace = (stress_trace + (1 + delta * sigma) * j00) / 2
    right_K = [stress[a][b] - (a == b) * trace for a in range(3) for b in range(3)]
    trace_K = sum(right_K[i] for i in (0, 4, 8))
    for i in (0, 4, 8):
        right_K[i] -= c2 * trace_K / (2 + 3 * c2)
    force = (
        right_K
        + [sum(epsilon(a, b, j) * j0[j] for j in range(3)) for a in range(3) for b in range(3)]
        + [(vector_source[a] / 2 - c1 * j0[a]) / delta for a in range(3)]
    )
    sourced = (j00, j0, (Q(0),) * 3, Q(0))
    time_source = (time * j00, *(time * j for j in j0), Q(0), Q(0), Q(0), Q(0))

    def components(values):
        m, p, q, z = values
        return (m, *p, *q, z)

    derivative = [Q(0)] * 8
    for direction, symbol in enumerate(wave):
        observation = components(reduction['constraints'](force, direction))
        propagation = components(reduction['subsidiary'](sourced, direction))
        derivative = [
            value + symbol * (a + b)
            for value, a, b in zip(derivative, observation, propagation, strict=True)
        ]
    assert tuple(derivative) == time_source


curvature_smearing = (
    (Q(1, 3), Q(-3, 5), Q(7, 4)),
    (Q(-3, 5), Q(2, 7), Q(3, 8)),
    (Q(7, 4), Q(3, 8), Q(-5, 6)),
)
acceleration_smearing = (Q(4, 5), Q(-1, 3), Q(2, 9))
zero_stress = ((0, 0, 0),) * 3
for time, vector in (
    (Q(7, 3), (Q(1, 2), Q(-3, 4), Q(5, 9))),
    (Q(2, 5), (Q(0), Q(9, 17), Q(-2, 7))),
    (Q(0), (Q(2, 3), Q(0), Q(-5, 11))),
):
    contraction = tuple(sum(vector[j] * row[j] for j in range(3)) for row in curvature_smearing)
    curvature00 = -sum(x*y for x, y in zip(vector, contraction, strict=True)) / 2
    curvature0 = tuple(time * x / 2 for x in contraction)
    curvature = tuple(tuple(-time**2 * x / 2 for x in row) for row in curvature_smearing)
    assert ward(time, vector, curvature00, curvature0, curvature, (0, 0, 0)) == (0, 0, 0, 0)
    check_forced_constraints(time, vector, curvature00, curvature0, curvature, (Q(0),) * 3)

    acceleration00 = sum(x*y for x, y in zip(vector, acceleration_smearing, strict=True)) / 2
    acceleration0 = tuple(-time * x / 2 for x in acceleration_smearing)
    vector_source = tuple(2 * x for x in acceleration0)
    assert ward(time, vector, acceleration00, acceleration0, zero_stress, vector_source) == (0, 0, 0, 0)
    check_forced_constraints(time, vector, acceleration00, acceleration0, zero_stress, vector_source)
    if time:
        assert any(ward(time, vector, acceleration00, acceleration0, zero_stress, (0, 0, 0)))

print("Both exact source types satisfy the mixed Ward law.")
print("Erasing the aether source violates that law for the acceleration observable.")
print("Both sources propagate the exact forced constraint equations.")
