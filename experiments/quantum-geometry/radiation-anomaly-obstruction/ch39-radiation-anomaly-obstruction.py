"""Check a signed occupation fixture and the radiation trace coefficients."""

from fractions import Fraction as Q


def main():
    # Each tuple is (sign weight, mass squared, curvature coupling, population scale).
    massive = ((-2, 1, Q(3, 16), Q(1)), (1, 2, Q(3, 16), Q(1, 2)))
    # In n_i(k) = t_i f(k/m_i), the ordinary d3, d5 and d7 coefficients use
    # one common m_i^4 weight. The geometric d7 term uses m_i^2.
    number = sum(c * t * m2**2 for c, m2, xi, t in massive)
    geometry = sum(c * t * m2 * (Q(9, 8) - 6 * xi) for c, m2, xi, t in massive)
    assert number == geometry == 0
    d3, d5, d7 = number, number / 2, -number / 8 + geometry
    assert (d3, d5, d7) == (0, 0, 0)

    # Fix hbar=A=1, and express the anomaly in inverse pi squared units.
    massless_weight = 1
    anomaly_energy = Q(massless_weight, 960)
    anomaly_pressure = Q(5, 3) * anomaly_energy
    assert -anomaly_energy + 3 * anomaly_pressure == Q(1, 240)
    # Conservation on each power a^-j sets P=(j/3-1)rho.
    assert tuple(3 * (Q(j, 3) - 1) - 1 for j in (3, 4, 5, 7, 8)) == (-1, 0, 1, 3, 4)
    print("All three signed massive number coefficients vanish")
    print("The remaining anomaly trace is 1/240 in hbar H^4 / pi^2 units")


if __name__ == "__main__":
    main()
