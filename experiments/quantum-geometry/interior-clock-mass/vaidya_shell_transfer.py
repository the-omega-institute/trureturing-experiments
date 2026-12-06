"""Compare a transparent shell's energy change with independent ray timing."""
from math import exp, log1p

from null_shell_delay import lapse_squared


def profile(v, duration, gain):
    t = v / duration
    return 1 + gain * t*t*(3 - 2*t), 6 * gain * t*(1 - t) / duration


def smooth_ray(initial, duration, gain, steps=800):
    # Integrate radius, log outgoing energy ratio and log ray separation.
    y = (initial, 0.0, 0.0)
    h = duration / steps

    def rhs(v, state):
        r = state[0]
        mass, mdot = profile(v, duration, gain)
        assert r > 2 * mass
        return lapse_squared(mass, r)/2, -2*mdot/(r-2*mass), mass/r**2

    def shift(state, rate, dt):
        return tuple(z + dt * dz for z, dz in zip(state, rate))

    for i in range(steps):
        v = i*h
        a = rhs(v, y)
        b = rhs(v+h/2, shift(y, a, h/2))
        c = rhs(v+h/2, shift(y, b, h/2))
        d = rhs(v+h, shift(y, c, h))
        y = tuple(z + h*(k+2*l+2*m+n)/6 for z, k, l, m, n in zip(y, a, b, c, d))
    return y[0], exp(y[1]), exp(y[2])


def star_difference(mass, start, end):
    return end - start + 2*mass*log1p((end-start)/(start-2*mass))


def vacuum_advance(radius, mass, dv):
    """Invert the exact Schwarzschild null travel time inside a vacuum gap."""
    low, high = radius, radius + dv / 2
    for _ in range(52):
        mid = (low + high)/2
        if 2*star_difference(mass, radius, mid) < dv:
            low = mid
        else:
            high = mid
    return (low + high)/2


def pulse_train(initial, duration, gain, layers):
    radius, outer, retained = initial, 1, 1.0
    dv = duration/layers
    for j in range(layers):
        radius = vacuum_advance(radius, outer, dv/2)
        next_outer, _ = profile((j+1)*dv, duration, gain)
        assert radius > 2 * next_outer
        retained *= lapse_squared(next_outer, radius)/lapse_squared(outer, radius)
        radius = vacuum_advance(radius, next_outer, dv/2)
        outer = next_outer
    return radius, retained


def replay(initial, duration, gain):
    final, retained, separation = smooth_ray(initial, duration, gain)
    outside = 1 + gain
    transfer = separation * lapse_squared(1, initial)/lapse_squared(outside, final)
    assert abs(retained * transfer - 1) < 1e-10
    # Neighboring launches carry the same exterior mass profile.
    dr = 1e-4
    late = [smooth_ray(initial + s*dr, duration, gain)[0] for s in (-1, 1)]
    timed = star_difference(outside, *late)/star_difference(1, initial-dr, initial+dr)
    assert abs(retained * timed - 1) < 5e-8
    errors = []
    for layers in (8, 32, 128):
        r, e = pulse_train(initial, duration, gain, layers)
        errors.append(max(abs(r - final)/final, abs(e - retained)))
    if gain:
        assert errors[2] < errors[1] / 10 < errors[0] / 100
    else:
        assert abs(transfer-1) < 1e-12 and retained == 1
    assert errors[-1] < 2e-5
    print(f'R_i={initial:g}, duration={duration:g}, mass gain={gain:g}: '
          f'energy retained={retained:.9f}, time stretch={timed:.9f}, '
          f'128-layer error={errors[-1]:.3g}')


if __name__ == '__main__':
    for geometry in ((5, 6, 0.5), (4, 1, 0.7), (8, 15, 1.3), (5, 6, 0)):
        replay(*geometry)
