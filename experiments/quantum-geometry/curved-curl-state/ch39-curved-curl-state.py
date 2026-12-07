"""Exact checks for the curved, full-torus horizontal curl sector."""

from fractions import Fraction as F


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum(
        (-1)**column * entry * determinant([
            row[:column] + row[column + 1:] for row in matrix[1:]
        ])
        for column, entry in enumerate(matrix[0])
    )


def check_killing_chart():
    scale = F(4)
    base = (-1, 1 / scale, scale**4)  # Order t, x, z.
    fiber = 1 / scale
    shift = (F(1, 5), F(2, 7), F(-1, 9))
    metric = [
        [(base[i] if i == j else 0) + fiber * shift[i] * shift[j] for j in range(3)]
        + [fiber * shift[i]]
        for i in range(3)
    ] + [[fiber * component for component in shift] + [fiber]]
    assert determinant(metric) == -scale**2

    tilt, gamma = F(3, 8), F(5, 4)
    assert gamma**2 == 1 + tilt**2 / fiber
    vector = (gamma, 0, 0, tilt / fiber - gamma * shift[0])
    covector = tuple(dot(row, vector) for row in metric)
    assert covector == (-gamma + shift[0] * tilt, shift[1] * tilt, shift[2] * tilt, tilt)
    assert dot(vector, covector) == -1

    # Proper-time rescaling f=s and the expansion and mixing potentials.
    epsilon, c2, alpha, beta = F(2), F(7, 2), F(1), F(1, 3)
    volume = scale
    assert volume / fiber == scale**2
    log_weight_rate = epsilon / scale
    assert c2 * log_weight_rate**2 / alpha == F(7, 8)
    assert beta * log_weight_rate == F(1, 6)


def curl_symbol_squared(momentum):
    kx, ky, _ = momentum
    return kx**2 + ky**2


def check_oblique_symbol():
    kx, ky, kz, length = F(3), F(4), F(12), F(13)
    transverse_length = F(5)
    polarization = (-ky / transverse_length, kx / transverse_length, 0)
    assert dot(polarization, polarization) == 1
    assert dot(polarization, (kx, ky, kz)) == 0
    assert kx * polarization[1] - ky * polarization[0] == transverse_length
    assert (-kx) * (-polarization[1]) - (-ky) * (-polarization[0]) == transverse_length
    assert curl_symbol_squared((kx, ky, kz)) == transverse_length**2
    assert curl_symbol_squared((-kx, -ky, -kz)) == transverse_length**2
    for axial in (0, kz, -kz):
        assert curl_symbol_squared((0, 0, axial)) == 0

    # At s=1, eps=1, rho=1, and rho'/rho comes from the directional metric.
    transverse_squared = curl_symbol_squared((kx, ky, kz))
    assert transverse_squared + kz**2 == length**2
    rho_rate = (transverse_squared - 4 * kz**2) / (2 * length**2)
    assert rho_rate == F(-551, 338)
    assert rho_rate / 2 == F(-551, 676)  # Common diagonal transport.

    ca, cx, coupling = F(1, 2), F(2, 3), F(1, 3)
    signed_speeds = (ca, cx, -ca, -cx)
    assert min(abs(ci - cj) for i, ci in enumerate(signed_speeds)
               for cj in signed_speeds[i + 1:]) == F(1, 6)
    # In h=1/(i K), the conjugation equation is [D,T1]=offdiag(B0).
    b0_ay = -ca * coupling / (2 * cx)
    assert b0_ay == F(-1, 8)
    assert b0_ay / (ca - cx) == F(3, 4)
    assert b0_ay / (ca + cx) == F(-3, 28)
    assert transverse_squared / (2 * ca * length) == F(25, 13)


if __name__ == "__main__":
    check_killing_chart()
    check_oblique_symbol()
    print("Oblique Killing chart, variable normalization and local curl symbol verified.")
