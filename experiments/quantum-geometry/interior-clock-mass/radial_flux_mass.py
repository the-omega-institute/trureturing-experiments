"""Check the linearized mass constraint with exact crossing-shell mass jumps."""
from null_shell_delay import lapse_squared


def source(m, final_mass, r):
    # 48 pi times the chiral vacuum flux in units of hbar times central charge.
    i = final_mass - m
    return (i*i*r + 2*i*(r - 2*final_mass)*(r - m)) / (r**3 * (r-2*m)**2)


def mass_slopes(m, final_mass, low, high, n):
    # Independent Simpson integral of the smooth stress constraint in retarded time.
    dr = (high-low)/n
    early = late = 0.0
    for j in range(n+1):
        r = low + j*dr
        q = source(m, final_mass, r)
        late_integrand = 2*q/lapse_squared(final_mass, r)
        weight = 1 if j in (0, n) else 4 if j % 2 else 2
        late += weight * late_integrand
        early += weight * late_integrand * lapse_squared(m, r)/lapse_squared(final_mass, r)
    return early * dr/3, late * dr/3


def exact_junctions(m, final_mass, low, high, n, scale):
    # Traverse the ingoing layer from the outermost outgoing shell inward.
    initial_region, final_region = m, final_mass
    dr = (high-low)/n
    for j in range(n):
        r = high - (j+0.5)*dr
        late_energy = scale * source(m, final_mass, r) * 2*dr/lapse_squared(final_mass, r)
        new_final = final_region - late_energy
        # Four-lapse matching, evaluated as mass increments to avoid cancellation.
        early_energy = late_energy * lapse_squared(initial_region, r)/lapse_squared(final_region, r)
        new_initial = initial_region - early_energy
        assert min(new_initial, new_final-new_initial) > 0
        lhs = lapse_squared(new_initial, r) * lapse_squared(final_region, r)
        rhs = lapse_squared(initial_region, r) * lapse_squared(new_final, r)
        assert abs(lhs-rhs) < 5e-15
        initial_region, final_region = new_initial, new_final
    return m - initial_region, final_mass - final_region


def replay():
    args = (1, 2, 6, 10)
    early, late = mass_slopes(*args, 2048)
    print(f'unit flux: early mass deficit={early:.9f}, late={late:.9f}, '
          f'ingoing jump increment={early-late:.9f}')
    errors = []
    for scale in (0.08, 0.04, 0.02):
        first, last = exact_junctions(*args, 2048, scale)
        assert abs(last/scale-late) < 1e-7
        error = abs(first-scale*early)
        errors.append(error)
        print(f'scale={scale}: exact early={first:.9f}, late={last:.9f}, '
              f'early linearization error={error:.4g}')
    assert all(3.8 < larger/smaller < 4.2 for larger, smaller in zip(errors, errors[1:]))
    assert lapse_squared(1, 8)/lapse_squared(2, 8) == 1.5
    assert mass_slopes(1, 1, 6, 10, 128) == (0, 0)


if __name__ == '__main__':
    replay()
