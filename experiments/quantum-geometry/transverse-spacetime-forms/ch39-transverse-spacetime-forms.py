"""Replay the high-frequency ray criterion on a moving spatial zero."""

from cmath import exp as complex_exp
from math import exp, fsum


TIME_LEFT = 1.10
TIME_RIGHT = 1.60
TIME_ORIGIN = 1.0


def weighted_samples(count):
    step = (TIME_RIGHT - TIME_LEFT) / count
    samples = []
    for i in range(count):
        eta = TIME_LEFT + (i + 0.5) * step
        phase = (eta - 1.35) / 0.25
        bump = exp(1 - 1 / (1 - phase**2))
        samples.append((eta - TIME_ORIGIN, step * eta * bump / 2))
    return samples


def minimum_ray_average(samples, speed, chirp, direction_count):
    """Minimize analytically over the starting position at each tested direction."""
    total = fsum(mass for _, mass in samples)
    best = float("inf")
    for i in range(direction_count + 1):
        velocity = speed * (2 * i / direction_count - 1)
        moment = sum(
            mass * complex_exp(1j * (velocity * delay + chirp * delay**2))
            for delay, mass in samples
        )
        best = min(best, total - abs(moment))
    return best


def main():
    for speed in (0.57, 0.81):
        coarse = weighted_samples(320)
        fine = weighted_samples(640)
        moving = minimum_ray_average(fine, speed, 7.5, 240)
        stationary = minimum_ray_average(fine, speed, 0, 240)
        step_change = abs(moving - minimum_ray_average(coarse, speed, 7.5, 240))
        assert moving > 0.005
        assert abs(stationary) < 1e-14
        assert step_change < 1e-8
        print(f"speed={speed:.2f}, moving minimum={moving:.9f}, stationary minimum={stationary:.2g}")


if __name__ == "__main__":
    main()
