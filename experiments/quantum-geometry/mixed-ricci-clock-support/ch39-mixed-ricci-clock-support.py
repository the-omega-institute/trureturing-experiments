"""Exact propagation front of the centered quartic clock stencil."""

from fractions import Fraction as F


def laplacian(field, spacing):
    sample = range(min(field) - 1, max(field) + 2)
    return {
        index: (field.get(index - 1, 0) - 2 * field.get(index, 0) + field.get(index + 1, 0))
        / spacing**2
        for index in sample
    }


def advance_term(field, spacing, dispersion):
    lap = laplacian(field, spacing)
    bilap = laplacian(lap, spacing)
    return {index: lap.get(index, 0) - dispersion * value for index, value in bilap.items()}


def advance(previous, current, spacing, time_step, dispersion):
    return {
        index: 2 * current.get(index, 0) - previous.get(index, 0) + time_step**2 * value
        for index, value in advance_term(current, spacing, dispersion).items()
    }


def check_mesh(spacing):
    dispersion = F(1)
    time_step = spacing**2 / 4
    squared_cfl = time_step**2 * (1 / spacing**2 + 4 * dispersion / spacing**4)
    assert squared_cfl < 1
    one_sided_step = -time_step**2 * dispersion / spacing**4
    previous = {0: F(1)}
    current = {
        index: previous.get(index, 0) + time_step**2 * value / 2
        for index, value in advance_term(previous, spacing, dispersion).items()
    }
    for tick in range(1, 8):
        assert min(current) == -2 * tick and max(current) == 2 * tick
        front = one_sided_step**tick / 2
        assert current[-2 * tick] == current[2 * tick] == front
        curvature = laplacian(current, spacing)
        curvature_front = -4 * front / spacing**2
        assert -4 * curvature[-2 * tick - 1] == -4 * curvature[2 * tick + 1] == curvature_front
        previous, current = current, advance(previous, current, spacing, time_step, dispersion)

    previous, current = {}, {0: time_step}
    for tick in range(1, 8):
        radius = 2 * (tick - 1)
        front = time_step * one_sided_step**(tick - 1)
        assert min(current) == -radius and max(current) == radius
        assert current[-radius] == current[radius] == front
        curvature_both_ends = laplacian(laplacian(current, spacing), spacing)
        assert 16 * curvature_both_ends[2 * tick] == 16 * front / spacing**4
        assert curvature_both_ends[-2 * tick] == curvature_both_ends[2 * tick]
        previous, current = current, advance(previous, current, spacing, time_step, dispersion)
    assert 2 * spacing / time_step == 8 / spacing
    print(f"a={spacing}: strict CFL, exact support front at 2 cells per tick, speed {8 / spacing}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    for mesh in (F(1), F(1, 2), F(1, 4), F(1, 8)):
        check_mesh(mesh)
