"""Exact transport moments and linear tidal response for a periodic stream pair."""

from fractions import Fraction as Q
from itertools import product


def coefficient_moments(streams):
    """Return the constant and cosine coefficients of T in lab energy weights."""
    matrix = {}
    for i, j in product(range(4), repeat=2):
        matrix[i, j] = tuple(
            sum(weight[k]*velocity[i]*velocity[j] for velocity, weight in streams)
            for k in (0, 1)
        )
    return matrix


def branch(command, speed):
    streams = [
        ((1, speed, s*speed, r*speed), (Q(1, 4), Q(command*s*r, 4)))
        for s, r in product((-1, 1), repeat=2)
    ]
    streams.append(((1, -speed, 0, 0), (Q(1), Q(0))))
    for velocity, (constant, cosine) in streams:
        assert sum(v*v for v in velocity[1:]) < 1
        assert constant >= abs(cosine)
        # Along a stream the derivative of cos(x1-speed*t) has this sine coefficient.
        assert (speed-velocity[1])*cosine == 0
    return coefficient_moments(streams)


def wave_operator(modes):
    """Apply the normalized wave operator to real cos(k*x-omega*t) modes."""
    return {(k, omega): coefficient*(k*k-omega*omega)
            for (k, omega), coefficient in modes.items() if k*k != omega*omega}


def check_pressure_budget():
    limit = Q(1, 2)
    pressures = (Q(1, 8), Q(1, 4), Q(1, 8))
    axes = ((1, 0, 0), (0, Q(3, 5), Q(4, 5)), (0, Q(-4, 5), Q(3, 5)))
    assert all(sum(a*b for a, b in zip(left, right)) == int(i == j)
               for (i, left), (j, right) in product(enumerate(axes), repeat=2))
    def kinetic_moments(principal, density):
        rest = density-sum(principal)/limit**2
        assert rest >= 0 and all(p >= 0 for p in principal)
        streams = [((1, *(sign*limit*v for v in direction)), (p/(2*limit**2), 0))
                   for direction, p in zip(axes, principal) for sign in (-1, 1)]
        streams.append(((1, 0, 0, 0), (rest, 0)))
        return coefficient_moments(streams)

    moments = kinetic_moments(pressures, Q(2))
    assert all(moments[0, i] == (0, 0) for i in range(1, 4))
    assert moments[0, 0] == (2, 0)
    assert all(moments[i+1, j+1][0] == sum(p*v[i]*v[j] for p, v in zip(pressures, axes))
               for i, j in product(range(3), repeat=2))
    trace = sum(moments[i, i][0] for i in range(1, 4))
    assert trace == moments[0, 0][0]*limit**2 == Q(1, 2)
    assert moments[2, 3] == (Q(3, 50), 0)

    difference = (Q(0), Q(1, 4), Q(-1, 4))
    minimum = sum(map(abs, difference))/2
    positive = kinetic_moments(tuple(max(0, p) for p in difference), Q(2))
    negative = kinetic_moments(tuple(max(0, -p) for p in difference), Q(2))
    for moments in (positive, negative):
        assert moments[0, 0] == (2, 0)
        assert all(moments[0, i] == (0, 0) for i in range(1, 4))
        assert sum(moments[i, i][0] for i in range(1, 4)) == minimum == Q(1, 4)
    assert all(positive[i+1, j+1][0]-negative[i+1, j+1][0] ==
               sum(p*v[i]*v[j] for p, v in zip(difference, axes))
               for i, j in product(range(3), repeat=2))
    return minimum


def main():
    speed = Q(1, 3)
    positive, negative = (branch(command, speed) for command in (1, -1))
    constant_diagonal = (Q(2), Q(2, 9), Q(1, 9), Q(1, 9))
    for tensor, command in ((positive, 1), (negative, -1)):
        for i, j in product(range(4), repeat=2):
            base = constant_diagonal[i] if i == j else 0
            shear = Q(command, 9) if (i, j) in ((2, 3), (3, 2)) else 0
            assert tensor[i, j] == (base, shear)
        for j in range(4):
            assert speed*tensor[0, j][1]-tensor[1, j][1] == 0

    stress_difference = positive[2, 3][1]-negative[2, 3][1]
    source = {(1, speed): stress_difference}
    amplitude = stress_difference/(1-speed**2)
    particular = {(1, speed): amplitude}
    causal = {**particular, (1, Q(1)): -amplitude*(1+speed)/2,
              (1, Q(-1)): -amplitude*(1-speed)/2}
    assert amplitude == Q(1, 4)
    assert wave_operator(particular) == wave_operator(causal) == source
    assert all(k != 0 for k, _ in causal)
    assert sum(causal.values()) == sum(omega*a for (_, omega), a in causal.items()) == 0
    # At t=x1=0, the normalized cross tide is -1/2 the second time derivative.
    tides = tuple(sum(omega**2*a for (_, omega), a in modes.items())/2
                  for modes in (particular, causal))
    assert tides == (Q(1, 72), Q(-1, 9))
    minimum_trace = check_pressure_budget()

    print(f"common density {constant_diagonal[0]}, zero flux, diagonal stress {constant_diagonal[1:]}")
    print(f"stress difference cosine coefficient {stress_difference}, particular metric coefficient {amplitude}")
    print(f"normalized cross tide at t=x1=0 for particular and zero-data solutions {tides}")
    print(f"fixed-speed kinetic budget attained and minimum common pressure trace {minimum_trace}")


if __name__ == "__main__":
    main()
