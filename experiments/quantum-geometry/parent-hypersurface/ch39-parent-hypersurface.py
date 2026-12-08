#!/usr/bin/env python3
"""Exact coordinate controls for the normal ADM descriptor."""

from fractions import Fraction as F


def dot(first, second):
    return sum(x * y for x, y in zip(first, second))


def apply(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def check_descriptor():
    lapse, lapse_time = F(5, 3), F(7, 9)
    lapse_gradient = (F(2, 5), F(-1, 7), F(3, 8))
    smear, smear_time = F(3, 4), F(-2, 3)
    smear_gradient = (F(-3, 11), F(1, 9), F(4, 7))
    xi_time = smear / lapse
    derivative_time = (smear_time - xi_time * lapse_time) / lapse
    derivative_space = tuple(
        (e - xi_time * n) / lapse for e, n in zip(smear_gradient, lapse_gradient)
    )

    metric = ((F(2), F(1), F(0)), (F(1), F(2), F(0)), (F(0), F(0), F(3)))
    inverse = ((F(2, 3), F(-1, 3), F(0)),
               (F(-1, 3), F(2, 3), F(0)),
               (F(0), F(0), F(1, 3)))
    curvature = ((F(1, 4), F(2, 7), F(-1, 9)),
                 (F(2, 7), F(-2, 5), F(1, 3)),
                 (F(-1, 9), F(1, 3), F(3, 8)))

    # At B=0, g_00=-N², g_0i=0 and xi has only a time component.
    metric00_variation = xi_time * (-2 * lapse * lapse_time) - 2 * lapse ** 2 * derivative_time
    metric0i_variation = tuple(-lapse ** 2 * component for component in derivative_space)
    canonical_shift = apply(inverse, tuple(
        smear * n - lapse * e for n, e in zip(lapse_gradient, smear_gradient)
    ))
    assert metric00_variation == -2 * lapse * smear_time
    assert apply(metric, canonical_shift) == metric0i_variation
    assert any(canonical_shift)
    for row in curvature:
        metric_row_time = tuple(2 * lapse * value for value in row)
        assert tuple(xi_time * value for value in metric_row_time) == tuple(
            2 * smear * value for value in row
        )

    tilt = (F(6, 5), F(6, 5), F(0))
    lorentz_factor = F(7, 5)
    mediator = (F(1, 8), F(-3, 7), F(2, 3))
    assert lorentz_factor ** 2 == 1 + dot(tilt, apply(inverse, tilt))
    normal_mediator = dot(tilt, apply(inverse, mediator)) / lorentz_factor
    for normal, covector_time in (
        (lorentz_factor, (F(1, 3), F(-2, 7), F(1, 2))),
        (normal_mediator, (F(2, 9), F(4, 7), F(-3, 10))),
    ):
        # The time component of the covector is -N times its normal coefficient.
        lie_variation = tuple(
            xi_time * time - lapse * normal * dxi
            for time, dxi in zip(covector_time, derivative_space)
        )
        shifted_velocity = tuple(
            (time + normal * gradient) / lapse
            for time, gradient in zip(covector_time, lapse_gradient)
        )
        canonical_variation = tuple(
            smear * velocity - normal * gradient
            for velocity, gradient in zip(shifted_velocity, smear_gradient)
        )
        assert lie_variation == canonical_variation
    label_time = F(4, 11)
    assert xi_time * label_time == smear * (label_time / lapse)


if __name__ == '__main__':
    check_descriptor()
    print('normal ADM multiplier and covector variations verified exactly')
