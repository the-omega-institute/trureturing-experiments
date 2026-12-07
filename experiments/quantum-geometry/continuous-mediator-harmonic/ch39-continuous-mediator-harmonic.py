"""Exact companion intertwining and spectral energy test over Q."""

from fractions import Fraction


def move(position, shift):
    """Change one physical and two auxiliary coordinates by a fixed shear."""
    physical = list(position)
    physical[0] += shift * physical[-1]
    physical[-2] -= shift * physical[-1]
    return tuple(physical)


def companion(state, speed_squared):
    position, velocity = state
    return velocity, tuple(s * p for s, p in zip(speed_squared, position))


def resolvent(state, speed_squared, z):
    position, velocity = state
    return (
        tuple((z * x + y) / (z**2 - s) for x, y, s in zip(position, velocity, speed_squared)),
        tuple((s * x + z * y) / (z**2 - s) for x, y, s in zip(position, velocity, speed_squared)),
    )


def gauge_readout(state, hat_speed_squared):
    position, velocity = state
    beta = Fraction(1, 5)
    return ((position[-1] + beta * velocity[-1],),
            (velocity[-1] + beta * hat_speed_squared * position[-1],))


def physical_energy(left, right, speed_squared):
    left_pos, left_vel = left
    right_pos, right_vel = right
    return (sum(s * a * b for s, a, b in zip(speed_squared, left_pos, right_pos))
            + sum(a * b for a, b in zip(left_vel, right_vel)))


def test_cluster(count):
    continuum = tuple((Fraction(1, 3) + Fraction(j, 4 * count))**2 for j in range(count))
    metric = Fraction(1)
    tilde = Fraction(3, 4)**2
    hat = Fraction(7, 8)**2
    physical = (*continuum, metric)
    speeds = (*physical, tilde, hat)
    assert max(continuum) < tilde < hat < metric

    shift = Fraction(2, 7)
    size = len(speeds)
    full = (tuple(Fraction(j + 1, j + 2) for j in range(size)),
            tuple(Fraction((-1)**j, j + 3) for j in range(size)))
    def change(state, weight):
        return tuple(move(part, weight) for part in state)

    def flow(state):
        return change(companion(change(state, -shift), speeds), shift)

    def readout(state):
        return gauge_readout(change(state, -shift), hat)

    def reduced(state):
        return tuple(part[:-2] for part in change(state, -shift))

    modal = change(full, -shift)
    assert change(modal, shift) == full
    assert readout(flow(full)) == companion(readout(full), (hat,))

    z = Fraction(5, 4)
    full_resolvent = change(resolvent(modal, speeds, z), shift)
    assert readout(full_resolvent) == resolvent(readout(full), (hat,), z)

    # In modal coordinates the physical spectral projection zeros both auxiliary rows.
    projected = change(tuple(part[:-2] + (0, 0) for part in modal), shift)
    assert readout(projected) == ((0,), (0,))
    assert reduced(flow(projected)) == companion(reduced(projected), physical)

    other = change((modal[1][:-2] + (0, 0), modal[0][:-2] + (0, 0)), shift)
    left, right = reduced(projected), reduced(other)
    assert physical_energy(left, left, physical) > 0
    assert (physical_energy(reduced(flow(projected)), right, physical)
            == physical_energy(left, reduced(flow(other)), physical))

    # The real companion uses T(p,v)=(v,c²p); the frequency-domain flow is iT.
    assert flow(projected)[0] == projected[1]


if __name__ == "__main__":
    for sample_count in (4, 32, 128):
        test_cluster(sample_count)
    print("Exact gauge-wave and resolvent intertwining and physical energy verified.")
