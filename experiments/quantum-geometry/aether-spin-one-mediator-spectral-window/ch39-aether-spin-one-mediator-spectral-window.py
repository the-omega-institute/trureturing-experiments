from fractions import Fraction as Q


def check_schur_cut():
    # Positive full-rank spectral matrix and normalization g.
    density_aa, density_ba, density_bb = Q(5), Q(-2), Q(1)
    coupling = Q(3, 7)
    comparison = coupling * (density_aa - density_ba**2 / density_bb)
    assert comparison > 0
    diagonal_imag = -coupling * density_bb / 2
    mixed_imag = -coupling * density_ba / 2
    wave_imag = -coupling * density_aa / 2

    for mixed_real, diagonal_real in ((Q(3), Q(2)), (Q(1, 2), Q(-5)), (Q(0), Q(0))):
        denominator = diagonal_real**2 + diagonal_imag**2
        shift_real = -(mixed_real * diagonal_real + mixed_imag * diagonal_imag) / denominator
        shift_imag = -(mixed_imag * diagonal_real - mixed_real * diagonal_imag) / denominator
        schur_imag = wave_imag + mixed_real * shift_imag + mixed_imag * shift_real
        density = density_aa + 2 * density_ba * shift_real
        density += density_bb * (shift_real**2 + shift_imag**2)
        assert -2 * schur_imag == coupling * density
        assert -2 * schur_imag >= comparison
        if diagonal_real == 0:
            assert shift_imag == 0
            assert -2 * schur_imag == comparison
        else:
            assert shift_imag != 0
            assert -2 * schur_imag > comparison


def check_deweighted_mass():
    momentum_squared = Q(5, 3)
    wave_margin = Q(1, 2)
    fields = ((Q(1, 4), Q(1, 2), Q(9, 100)), (Q(9, 16), Q(7, 8), Q(1, 25)))
    assert sum(weight / (1 - speed) for _, speed, weight in fields) == wave_margin
    # Cut masses are divided by 2π for this exact rational check.
    cut = [
        (mass + speed * momentum_squared, weight * (mass + speed * momentum_squared) * momentum_squared)
        for mass, speed, weight in fields
    ]
    assert sum(weight / (energy * momentum_squared) for energy, weight in cut) == Q(13, 100)
    assert sum(weight / (energy * momentum_squared) for energy, weight in cut) <= wave_margin

    # On [Λ²/4, Λ²/2], model a uniform positive lower density after deweighting.
    for cutoff in (8, 16, 32):
        width = Q(cutoff**2, 4)
        inverse_square_coupling = Q(1, cutoff**2)
        inverse_linear_coupling = Q(1, cutoff)
        assert inverse_square_coupling * width == Q(1, 4) <= wave_margin
        assert inverse_linear_coupling * width > wave_margin


if __name__ == "__main__":
    check_schur_cut()
    check_deweighted_mass()
    print("Exact complex Schur cut, deweighted spectral mass and cutoff scaling verified.")
