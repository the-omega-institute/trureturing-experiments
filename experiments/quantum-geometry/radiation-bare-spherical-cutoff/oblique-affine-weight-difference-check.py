from fractions import Fraction as F

# Exact constants for the slow-domain inclusion and endpoint simplification.
assert F(2, 256) == F(1, 128) < F(1, 12)
assert 1 - F(3, 2) * F(2, 256) == F(253, 256) > F(7, 8)
lambda_floor = F(7, 8) / F(3, 2)**2
assert lambda_floor == F(7, 18) and 1 / lambda_floor < 4
assert (4 * lambda_floor)**12 > 64
assert F(2, 9) * F(23, 12) * (8 - 1) == F(161, 54) > 2
assert 2**32 > 64**5
assert F(9, 2) > F(5, 2)
assert F(48, 23 * 16) == F(3, 23)
assert 1 / (1 - F(3, 23)) < 2
assert 1 + 4 * F(81, 64) + F(9, 64) == F(397, 64) < 7
assert F(4, 3) / 8 == F(1, 6)
assert 2 * 7 == 14 and 14 * 12 == 168
assert 2 * 168 == 336
assert 2 * 76 * 2646 == 402192

def charge_product(n, t):
    cutoff = n**4
    s = t / n**2
    correction = F(3, 4) * s**2
    L = (1 + correction) / (1 - correction)
    J = 2 * s / (1 - correction)
    ell = J**2 / (2 * L * (L + 1))
    assert L**2 == 1 + F(3, 4) * J**2
    assert 1 / L == 1 - F(3, 2) * ell
    return cutoff * ell

for n in (4, 5, 32, 128):
    R = n**4
    p1, p2 = (charge_product(n, t) for t in (F(6, 5), F(7, 5)))
    assert p1 == F(36 * R, 25 * R + 27)
    assert p2 == F(196 * R, 100 * R + 147)
    assert 1 < p1 < p2 < 2
    den = 2500 + F(6375, R) + F(3969, R**2)
    assert den <= 2500 + F(6375, 256) + F(3969, 256**2) < 2600
    assert p2 - p1 == 1300 / den > F(1, 2)
assert F(196, 100) - F(36, 25) == F(13, 25)

# Check the finite profile identities and sharp box bounds with exact
# rational algebra inputs. The analytic proof uses the actual Hankel kernels.
cases = 0
for p1, p2 in ((F(1), F(2)), (F(3, 2), F(7, 4)), (F(17, 10), F(171, 100))):
    h = p2 - p1
    for i in (F(4, 3), F(2), F(9)):
        for iL in (F(1, 3), i / 2, i * F(99, 100)):
            for Y in (F(3, 2), F(7, 4), F(9, 5)):
                assert 2 < Y**2 and (1 + Y)**2 < 8
                B0sq = (Y / (1 + Y))**2
                w0 = 1 - 1 / Y**2
                kinetic = i - iL
                slope = B0sq * (i - w0 * iL)
                assert slope == (kinetic * Y**2 + iL) / (1 + Y)**2
                assert slope > i / (1 + Y)**2 > F(1, 6)
                assert 0 < w0 * iL < i
                F1 = 1 - p1 * w0 * iL / (1 + p1 * i)
                F2 = 1 - p2 * w0 * iL / (1 + p2 * i)
                assert F2 < F1
                M1 = B0sq * (1 + p1 * i) * F1
                M2 = B0sq * (1 + p2 * i) * F2
                gap = h * slope
                assert M2 - M1 == gap
                assert B0sq * (h * i * F2 + (1 + p1 * i) * (F2 - F1)) == gap

                for factor in (F(1, 2), F(1), F(3, 2)):
                    E = factor * gap
                    E1, E2 = E / 3, 2 * E / 3
                    ds = [M2 + s2 * E2 - M1 - s1 * E1
                          for s1 in (-1, 1) for s2 in (-1, 1)]
                    assert min(ds) == gap - E and max(ds) == gap + E
                    assert (min(ds) < 0) == (E > gap)
                    assert (min(ds) == 0) == (E == gap)
                    cases += 1
print(f"exact rational bounds, charge fixture and {cases} weighted-profile endpoint boxes passed")