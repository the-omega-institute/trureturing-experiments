"""Exact Fourier-mode checks for the clock-slice mixed Ricci model."""

from dataclasses import dataclass
from fractions import Fraction as F


@dataclass(frozen=True)
class Action:
    shear: F = F(1)
    trace: F = F(0)
    curvature: F = F(1)
    lapse: F = F(0)
    lapse_curvature: F = F(0)
    lapse_gradient: F = F(0)
    curvature_square: F = F(0)
    ricci_square: F = F(0)
    lapse_trace: F = F(0)


def check_constraint_reduction(action, wave_square):
    shear = action.shear
    trace_mix = shear + 3 * action.trace
    shift_square = shear + action.trace
    curvature_mix = action.curvature + action.lapse_curvature
    lapse_trace = action.lapse_trace
    lapse_square = action.lapse + action.lapse_gradient * wave_square
    bare_potential = 2 * action.curvature * wave_square + (
        16 * action.curvature_square + 6 * action.ricci_square
    ) * wave_square**2
    determinant = shift_square * lapse_square - lapse_trace**2 / 4
    assert wave_square > 0 and determinant != 0
    kinetic = 2 * shear * (trace_mix * lapse_square - 3 * lapse_trace**2 / 4) / determinant
    potential = bare_potential - 4 * curvature_mix**2 * shift_square * wave_square**2 / determinant
    boundary = -4 * shear * lapse_trace * curvature_mix * wave_square / determinant

    for velocity, height in ((F(2), F(0)), (F(0), F(-3)), (F(4, 3), F(-7, 5))):
        shift_force = -trace_mix * velocity
        lapse_force = 3 * lapse_trace * velocity / 2 + 2 * curvature_mix * wave_square * height
        shift = -(lapse_square * shift_force + lapse_trace * lapse_force / 2) / determinant
        lapse = -(lapse_trace * shift_force / 2 + shift_square * lapse_force) / determinant

        assert shift_square * shift - lapse_trace * lapse / 2 + shift_force == 0
        assert -lapse_trace * shift / 2 + lapse_square * lapse + lapse_force == 0

        # For one Fourier mode, the squared Hessian and squared Laplacian
        # of the shift potential have the same spatially integrated norm.
        shear_term = action.shear * (3 * velocity**2 - 2 * velocity * shift + shift**2)
        trace_term = action.trace * (3 * velocity - shift)**2
        mixing_term = lapse_trace * lapse * (3 * velocity - shift)
        raw = shear_term + trace_term + mixing_term + lapse_square * lapse**2
        raw += 4 * curvature_mix * wave_square * lapse * height + bare_potential * height**2
        reduced = kinetic * velocity**2 + potential * height**2 + boundary * velocity * height
        assert raw == reduced

    assert kinetic != 0 and shear > 0
    scalar_frequency_square = -potential / kinetic
    tensor_frequency_square = (
        action.curvature * wave_square - action.ricci_square * wave_square**2
    ) / shear
    return kinetic, scalar_frequency_square, tensor_frequency_square


def check_tt_vertex():
    heavy_mass, light_mass, transverse, graviton = map(F, (3, 2, 4, F(1, 2)))
    heavy_energy = F(5)
    light_energy = heavy_energy - graviton
    assert heavy_energy**2 == heavy_mass**2 + transverse**2
    assert light_energy**2 == light_mass**2 + transverse**2 + graviton**2
    spatial_ricci = graviton**2 / 2
    spacetime_ricci = (graviton**2 - graviton**2) / 2
    # This is the unit-plus vertex multiplied by sqrt(2).
    assert spatial_ricci * transverse**2 == 2
    assert spacetime_ricci * transverse**2 == 0


def main():
    regular = Action(trace=F(1, 3), lapse=F(2), lapse_curvature=F(-1, 4),
                     lapse_gradient=F(1, 5), ricci_square=F(1, 2), lapse_trace=F(1))
    zero_shift_quadratic = Action(trace=F(-1), lapse=F(1), lapse_trace=F(2))
    tuned_mixing = Action(lapse=F(1), lapse_gradient=F(-1), lapse_trace=F(2))
    stable_gradient = Action(lapse_gradient=F(1))
    stable_quartic = Action(lapse_gradient=F(2), curvature_square=F(-1))

    for wave_square in (F(1, 16), F(1, 64), F(1, 256)):
        for action in (regular, zero_shift_quadratic, tuned_mixing):
            kinetic, scalar, tensor = check_constraint_reduction(action, wave_square)
            assert kinetic > 0 and scalar < 0 < tensor
        assert check_constraint_reduction(tuned_mixing, wave_square)[1] == (
            -3 * wave_square**2 / (2 + wave_square)
        )
        assert check_constraint_reduction(stable_gradient, wave_square) == (2, wave_square, wave_square)
        assert check_constraint_reduction(stable_quartic, wave_square) == (2, 8 * wave_square**2, wave_square)
    check_tt_vertex()
    print("Exact lapse and shift reduction passed in all five clock sectors at three nonzero wave numbers.")
    print("Regular massive-lapse and tuned-mixing fixtures have an unstable scalar and a stable long-wave tensor.")
    print("Zero lapse mass permits stable k^2 and k^4 scalar fixtures. Fixed-mass cubic unit plus = sqrt(2).")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
