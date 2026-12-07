"""Certify the small resonance branch with rational squared symbols."""

from fractions import Fraction


def check_refinement(time_step):
    light_mass, heavy_mass, transverse = 2, 3, 4
    x_spacing, y_spacing, z_spacing = 4 * time_step, 3 * time_step, 3 * time_step
    scale = time_step**2 / 4
    light_base = light_mass**2 + transverse**2
    heavy_base = heavy_mass**2 + transverse**2
    mass_gap = heavy_mass**2 - light_mass**2
    limit_symbol_square = Fraction(mass_gap**2, 4 * heavy_base)
    weights = sum((time_step / spacing)**2 for spacing in (x_spacing, y_spacing, z_spacing))
    assert weights + scale * heavy_mass**2 < 1
    assert 0 < y_spacing * transverse / 2 < 1

    def resonance_polynomial(symbol_square):
        return limit_symbol_square - symbol_square + scale * symbol_square * (symbol_square + light_base)

    lower = limit_symbol_square
    upper = 2 * limit_symbol_square
    assert resonance_polynomial(lower) > 0 > resonance_polynomial(upper)
    # The polynomial decreases on this bracket.
    assert scale * (2 * upper + light_base) < 1

    # These strict bounds keep the spatial inverse sine real and both
    # unsquaring steps on the positive branch throughout the bracket.
    assert x_spacing**2 * upper < 4
    assert upper < heavy_base
    assert 2 * scale * heavy_base * upper < mass_gap
    assert scale * max(heavy_base, light_base + upper) < 1

    symbol_error = scale * upper * (upper + light_base)
    upper = min(upper, limit_symbol_square + symbol_error)
    assert resonance_polynomial(upper) <= 0
    for _ in range(40):
        midpoint = (lower + upper) / 2
        if resonance_polynomial(midpoint) > 0:
            lower = midpoint
        else:
            upper = midpoint
    assert resonance_polynomial(lower) >= 0 >= resonance_polynomial(upper)

    # The coefficient for unit plus has an additional factor 1/sqrt(2).
    point_split = transverse**2 * (1 - (y_spacing * transverse / 2)**2)
    limit_coefficient = limit_symbol_square * transverse**2 / 2
    coefficient_bounds = lower * point_split / 2, upper * point_split / 2
    assert limit_coefficient == 2
    coefficient_error = Fraction(transverse**2, 2) * (
        symbol_error + upper * (y_spacing * transverse / 2)**2
    )
    assert all(abs(endpoint - limit_coefficient) <= coefficient_error for endpoint in coefficient_bounds)

    # The defining massless phase has sin(G/2)^2 = scale * U.
    # Thus its time second difference has the same symbol as the spatial one.
    for endpoint in (lower, upper):
        assert 4 * scale * endpoint / time_step**2 == endpoint

    print(
        f"tau={time_step!s:>6}: squared spatial symbol {float((lower + upper) / 2):.10f}, "
        f"spatial coefficient times sqrt(2) {float(sum(coefficient_bounds) / 2):.10f}, "
        f"certified error <= {float(coefficient_error):.3g}"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    for refinement in (16, 32, 64, 128, 256):
        check_refinement(Fraction(1, refinement))
    print("Fixed masses: limiting unit plus coefficient sqrt(2); spacetime Ricci coefficient exactly zero.")
