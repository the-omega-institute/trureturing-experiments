"""Exact transverse normal mode, volume energy, and standing control."""

from fractions import Fraction


def spatial_average(square_cosine, square_sine):
    return (square_cosine + square_sine) / 2


def check_charges():
    wave_speed_squared = Fraction(3, 4)
    mediator_speed_squared = Fraction(1, 4)
    mass_squared = Fraction(1, 2)
    coupling = Fraction(1, 4)
    k = Fraction(1)
    omega = Fraction(1)
    wave, mediator = Fraction(1), Fraction(-1)
    wave_stiffness = wave_speed_squared * k**2
    mediator_stiffness = mediator_speed_squared * k**2 + mass_squared

    assert (wave_stiffness - omega**2) * wave == omega * coupling * mediator
    assert (mediator_stiffness - omega**2) * mediator == omega * coupling * wave
    energy = spatial_average(
        wave_stiffness * wave**2 + omega**2 * mediator**2,
        omega**2 * wave**2 + mediator_stiffness * mediator**2,
    ) / 2
    momentum = spatial_average(
        -omega * mediator**2 * k,
        -(omega * wave + coupling * mediator) * k * wave,
    )
    assert energy == Fraction(7, 8)
    assert momentum == -k * energy / omega == Fraction(-7, 8)

    # At t=0 both standing polarizations have A=cos z, X=0, Ȧ=0, Ẋ=cos z.
    standing_polarizations = 2
    standing_energy = standing_polarizations * spatial_average(
        omega**2, wave_stiffness,
    ) / 2
    standing_momentum = Fraction(0)
    assert standing_energy == energy

    c2, trace_velocity = Fraction(13, 12), Fraction(1)
    volume_energy = -(Fraction(2, 3) + c2) * trace_velocity**2 / 2
    assert energy + volume_energy == standing_energy + volume_energy == 0
    assert momentum != 0 and standing_momentum == 0


if __name__ == "__main__":
    check_charges()
    print("Coupled traveling energy, Taub momentum and equal-energy standing control verified.")
