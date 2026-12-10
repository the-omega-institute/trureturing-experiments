"""Check exact fluxes and the rest-coefficient increase in the radiation collision."""

from fractions import Fraction as Q


def verify() -> None:
    for step in range(1, 20):
        speed = Q(1, 3) + Q(step, 100)
        velocity = (1 - 3 * speed**2) / (2 * speed)
        gamma_squared = 1 / (1 - velocity**2)
        pressure_ratio = 3 * (1 - speed**2) / (9 * speed**2 - 1)
        density_ratio_squared = (1 - speed**2) / (speed**2 * (9 * speed**2 - 1))
        assert 0 < velocity < 1 and speed**2 < Q(1, 3)
        assert (velocity + speed) / (1 + velocity * speed) == 1 / (3 * speed)
        assert pressure_ratio - 1 == Q(4, 3) * gamma_squared * (
            velocity**2 + velocity / speed
        )
        assert pressure_ratio - 1 == 4 * gamma_squared * (
            velocity**2 + speed * velocity
        )
        assert density_ratio_squared == gamma_squared * (1 + velocity / speed)**2
        assert pressure_ratio**3 / density_ratio_squared**2 == (
            1 + (1 - 3 * speed**2)**3 / (9 * speed**2 - 1)
        )

    velocity_floor = Q(99, 100)
    speed_cap = Q(42, 125)
    assert min(Q(63, 64), Q(10523, 10648)) > velocity_floor**2
    assert 3 * speed_cap**2 + 2 * velocity_floor * speed_cap > 1
    assert 1 + (1 - 3 * speed_cap**2)**3 / (9 * speed_cap**2 - 1) > Q(5, 2)**3
    print("19 exact shock fixtures and the certified rest-coefficient floor passed")


if __name__ == "__main__":
    verify()
