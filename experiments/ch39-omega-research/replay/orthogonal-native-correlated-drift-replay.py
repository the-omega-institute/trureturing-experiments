"""Replay exact filter identities for correlated latitude drift."""

from fractions import Fraction as Q


TANGENT_SQUARED = Q(1, 3)
AXIAL_SQUARED = Q(2, 3)
PHASES = ((Q(3, 5), Q(4, 5)), (Q(-3, 5), Q(4, 5)), (Q(5, 13), Q(-12, 13)))


def add(first, second):
    return tuple(x + y for x, y in zip(first, second))


def scale(coefficient, vector):
    return tuple(coefficient * value for value in vector)


def dot(first, second):
    return sum(x * y for x, y in zip(first, second))


def wedge(first, second):
    return first[0] * second[1] - first[1] * second[0]


def rotate(vector, cosine, sine):
    x, y = vector
    return cosine * x - sine * y, sine * x + cosine * y


def convolve(first, second):
    return tuple(sum(x * y for i, x in enumerate(first) for j, y in enumerate(second)
                     if i + j == lag)
                 for lag in range(len(first) + len(second) - 1))


def check_nominal_return():
    # For Q fixing W, the coefficients are ordered as constant and cosine.
    # K = sqrt(1/3) X + sqrt(2/3) W, so KᵀQK has this order of weights.
    quadratic = (AXIAL_SQUARED, TANGENT_SQUARED)
    amplitude = add(scale(Q(1, 6), (1, 2)), scale(Q(1, 2), quadratic))
    assert amplitude == (Q(1, 2), Q(1, 2))

    for cosine, sine in (*PHASES, (-1, 0), (1, 0)):
        assert cosine**2 + sine**2 == 1
        assert Q(1, 6) * (1 + 2 * cosine) + Q(1, 2) * (
            AXIAL_SQUARED + TANGENT_SQUARED * cosine
        ) == Q(1, 2) * (1 + cosine)

        # For right increments, K × QᵀK/2 supplies the horizontal
        # gradient. Its (X,Y) coefficients have the common factor
        # sqrt(AXIAL_SQUARED * TANGENT_SQUARED)/2.
        scaled_gradient = (sine, cosine - 1)
        latitude = (1, 0, 1)
        rotated_latitude = (cosine, -sine, 1)
        from_cross_product = (
            wedge(latitude[1:], rotated_latitude[1:]),
            wedge((latitude[2], latitude[0]), (rotated_latitude[2], rotated_latitude[0])),
        )
        assert scaled_gradient == from_cross_product
        gradient_squared = AXIAL_SQUARED * TANGENT_SQUARED * dot(
            scaled_gradient, scaled_gradient
        ) / 4
        assert gradient_squared == Q(1, 9) * (1 - cosine)
        if cosine == -1:
            assert scaled_gradient == (0, -2)
            assert gradient_squared == Q(2, 9)


def check_axis_coefficients():
    # In coordinates with W third, ||K_perp||² = 1/3. Keep the
    # common ||K_perp|| factor out of the horizontal vectors.
    for cosine, sine in PHASES:
        assert cosine**2 + sine**2 == 1
        g_zero = (1 - cosine, -sine)
        g_previous = rotate(g_zero, cosine, sine)
        g_next = rotate(g_zero, cosine, -sine)
        g_squared = TANGENT_SQUARED * dot(g_zero, g_zero)
        assert g_squared == 2 * TANGENT_SQUARED * (1 - cosine)

        # H = [J_previous, J_current]/2 in the rotating frame.
        h_axial = TANGENT_SQUARED * wedge((cosine, sine), (1, 0)) / 2
        assert h_axial == -TANGENT_SQUARED * sine / 2
        filter_variance = 2 + 4 * cosine**2
        # Only the shared innovation in neighboring u_j contributes.
        gauge_axial = -TANGENT_SQUARED * wedge(g_next, g_previous) / 2
        assert gauge_axial == -g_squared * sine * cosine
        assert filter_variance * h_axial + gauge_axial == (
            -TANGENT_SQUARED * sine * (1 + 2 * cosine)
        )

        first_tap, middle_tap, last_tap = 1, -2 * cosine, 1
        earlier = scale(last_tap, g_zero)
        next_earlier = add(scale(middle_tap, g_zero), scale(last_tap, g_next))
        later = scale(first_tap, g_zero)
        previous_later = add(scale(middle_tap, g_zero), scale(first_tap, g_previous))
        assert wedge(earlier, next_earlier) == -last_tap**2 * sine * dot(g_zero, g_zero)
        assert wedge(previous_later, later) == -first_tap**2 * sine * dot(g_zero, g_zero)
        assert wedge(earlier, next_earlier) != 0 and wedge(previous_later, later) != 0

        gradient_squared = AXIAL_SQUARED * TANGENT_SQUARED
        assert gradient_squared == Q(2, 9)
        assert gradient_squared * g_squared / 2 == Q(2, 27) * (1 - cosine)

        # At the half turn the horizontal gradient is along -Y.
        # Each endpoint has two independent innovations with this
        # same Y coefficient before subtraction.
        assert g_zero[1] == g_next[1] == -sine
        endpoint_variance = 4 * gradient_squared * TANGENT_SQUARED * sine**2
        assert endpoint_variance == Q(8, 27) * sine**2

    # After factoring k_perp² sin(theta), these are the universal
    # coefficient lists in increasing powers of cos(theta).
    product_term = convolve((-Q(1, 2),), (2, 0, 4))
    gauge_term = (0,) + convolve((-2, 2), (1,))
    assert product_term == (-1, 0, -2)
    assert add(product_term, gauge_term) == (-1, -2, 0)


def check_notch_telescoping():
    extra_filter = (Q(3, 7), Q(-1, 4), Q(2, 9))
    zero = (0, 0)
    for cosine, sine in PHASES:
        # A(z) = (1-lambda^-1 z)(1-lambda z) times extra_filter.
        # Complex filter coefficients are planar pairs and lambda is
        # the rotation by -theta.
        notch = (1, -2 * cosine, 1)
        full_filter = convolve(notch, extra_filter)
        quotient = [(0, 0)] * (len(extra_filter) + 1)
        for lag, tap in enumerate(extra_filter):
            quotient[lag] = add(quotient[lag], (tap, 0))
            quotient[lag + 1] = add(quotient[lag + 1], scale(tap, (-cosine, sine)))

        padded = [zero, *quotient, zero]
        assert tuple(add(current, scale(-1, rotate(previous, cosine, sine)))
                     for previous, current in zip(padded, padded[1:])) == tuple(
                         (tap, 0) for tap in full_filter
                     )

        # Verify all innovation coefficients separately in an eight-block
        # product, so the test is independent of innovation values.
        phase = {0: (1, 0)}
        for block in range(1, 9):
            phase[block] = rotate(phase[block - 1], cosine, -sine)

        def boundary_coefficient(block, innovation):
            lag = block - innovation
            if not 0 <= lag < len(quotient):
                return zero
            return rotate(quotient[lag], *phase[block])

        for count in (1, 2, 4, 8):
            for innovation in range(1 - len(full_filter), count + 1):
                coefficient = zero
                for block in range(1, count + 1):
                    lag = block - innovation
                    if 0 <= lag < len(full_filter):
                        coefficient = add(coefficient, scale(full_filter[lag], phase[block]))
                boundary = add(boundary_coefficient(count, innovation),
                               scale(-1, boundary_coefficient(0, innovation)))
                assert coefficient == boundary


def check_finite_sample_weight():
    projection = (Q(3, 7), Q(-5, 9))
    g_zero = (Q(1, 5), Q(2, 7))
    for cosine, sine in PHASES:
        for taps in ((Q(1), Q(-1, 2), Q(5, 7)), (1, -2 * cosine, 1)):
            memory = len(taps) - 1
            filtered_vector = (0, 0)
            phase_vector = g_zero
            for tap in taps:
                filtered_vector = add(filtered_vector, scale(tap, phase_vector))
                phase_vector = rotate(phase_vector, cosine, -sine)

            # Applying the filter to a rotating vector multiplies its
            # squared norm by the filter's squared spectral weight.
            phase = (1, 0)
            spectral = (0, 0)
            for tap in taps:
                spectral = add(spectral, scale(tap, phase))
                phase = rotate(phase, cosine, -sine)
            spectral_weight = dot(spectral, spectral)
            assert dot(filtered_vector, filtered_vector) == dot(g_zero, g_zero) * spectral_weight

            correlation = tuple(dot(taps[:len(taps)-lag], taps[lag:])
                                for lag in range(len(taps)))
            for count in (1, 3, 8, 32):
                current = g_zero
                filtered_current = filtered_vector
                readout_weights = []
                interior_weights = []
                for _ in range(count):
                    current = rotate(current, cosine, -sine)
                    filtered_current = rotate(filtered_current, cosine, -sine)
                    readout_weights.append(dot(projection, current))
                    interior_weights.append(dot(projection, filtered_current))

                coefficients = tuple(sum(tap * readout_weights[innovation + lag]
                                         for lag, tap in enumerate(taps)
                                         if 0 <= innovation + lag < count)
                                     for innovation in range(-memory, count))
                variance = dot(coefficients, coefficients)
                covariance_variance = correlation[0] * dot(readout_weights, readout_weights)
                covariance_variance += 2 * sum(
                    correlation[lag] * dot(readout_weights[:-lag], readout_weights[lag:])
                    for lag in range(1, len(taps))
                )
                assert variance == covariance_variance
                assert coefficients[memory:count] == tuple(interior_weights[:max(0, count - memory)])

                if spectral_weight == 0:
                    assert sum(value != 0 for value in coefficients) <= 2 * memory


def check_infinite_notch_boundary():
    # Check a geometric tail with an actual pole outside the unit disk.
    ratio = Q(2, 7)
    for cosine, sine in PHASES:
        second_tap = ratio - 2 * cosine
        tail_first_tap = 1 - 2 * cosine * ratio + ratio**2
        denominator = (1 - ratio * cosine, ratio * sine)
        reciprocal = scale(1 / dot(denominator, denominator),
                           (denominator[0], -denominator[1]))
        geometric_tail = scale(tail_first_tap, reciprocal)
        phases = [(1, 0)]
        for _ in range(13):
            phases.append(rotate(phases[-1], cosine, -sine))

        for prehistory in (0, 1):
            nominal = (-1, 0) if prehistory == 0 else (
                -cosine - second_tap, -sine
            )
            for count in (2, 5, 12):
                prefix = (0, 0)
                for block in range(1, count + 1):
                    lag = block + prehistory
                    tap = second_tap if lag == 1 else tail_first_tap * ratio**(lag - 2)
                    prefix = add(prefix, scale(tap, phases[block]))
                tail = scale(ratio**(count - 1 + prehistory),
                             rotate(geometric_tail, *phases[count + 1]))
                assert add(prefix, tail) == nominal


if __name__ == '__main__':
    check_nominal_return()
    check_axis_coefficients()
    check_notch_telescoping()
    check_finite_sample_weight()
    check_infinite_notch_boundary()
    print('PASS. Notch factorization, finite and infinite boundary terms, axial drift, and exact spectral variance.')
