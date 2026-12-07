from fractions import Fraction as Q


def coefficients(s, tau):
    alpha, c2 = Q(1, 2), Q(1, 4)
    inertia = 2 * (2 + 3 * c2) / c2
    h_sq = 4 / (inertia * alpha)
    scalar_speed_sq = h_sq * (2 - alpha) / 2
    transverse_speed_sq = Q(1, 2)
    fields = ((Q(1, 4), Q(1, 2), Q(1, 2)), (Q(1, 2), Q(3, 4), Q(1, 2)))
    assert sum(weight / mass for mass, _, weight in fields) == (2 - alpha) / alpha
    moment = sum(weight / (tau**2 + mass + speed * s) for mass, speed, weight in fields)
    response = moment / (1 + moment)
    vector = tau / (tau**2 + transverse_speed_sq * s + tau**2 * moment)
    scalar = tau * (1 - response) / (tau**2 + scalar_speed_sq * s - h_sq * s * response)
    return vector, scalar


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def main():
    for tau in (Q(1, 3), Q(2), Q(7, 2)):
        vector, scalar = coefficients(0, tau)
        assert vector == scalar > 0

    k = (Q(1, 3), Q(-1, 2), Q(2, 3))
    source = (Q(1, 2), Q(2, 5), Q(-3, 4))
    s = dot(k, k)
    wave, scalar = coefficients(s, Q(2))
    assert wave != scalar
    direction = dot(k, source)
    transverse = [value - component * direction / s for value, component in zip(source, k)]
    assert dot(k, transverse) == 0
    response = []
    for i in range(3):
        row = []
        for j in range(3):
            identity = int(i == j)
            modal = wave * (k[i] * transverse[j] + k[j] * transverse[i]) / 2
            modal += scalar * (k[i] * k[j] / s - Q(identity, 3)) * direction
            assembled = wave * (k[i] * source[j] + k[j] * source[i]) / 2
            assembled += (scalar - wave) * k[i] * k[j] * direction / s
            assembled -= scalar * Q(identity, 3) * direction
            assert modal == assembled
            row.append(assembled)
        response.append(row)
    assert sum(response[i][i] for i in range(3)) == 0

    tensor = ((Q(2), Q(1, 2), Q(0)), (Q(1, 2), Q(1), Q(-1, 4)), (Q(0), Q(-1, 4), Q(-3)))
    contraction = [dot(row, k) for row in tensor]
    longitudinal_vertex = dot(k, contraction) / s
    reverse = [wave * value + (scalar - wave) * longitudinal_vertex * component
               for value, component in zip(contraction, k)]
    assert sum(dot(left, right) for left, right in zip(tensor, response)) == dot(source, reverse)
    print("Exact shared rest coefficient and both mixed tensor contractions verified.")


if __name__ == "__main__":
    main()
