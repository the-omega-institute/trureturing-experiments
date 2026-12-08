"""Conserved rotating line stress with massive ends and its axial radiation."""

from fractions import Fraction
from math import asin, cos, fsum, isclose, sin, sqrt


def close(actual, expected):
    assert isclose(actual, expected, rel_tol=3e-9, abs_tol=3e-9), (actual, expected)


def profile(x, v_squared, tau, excess):
    """Comoving tension, energy per length, and normalized tension derivative."""
    tension = tau + v_squared * excess * (1 - x*x) / 2
    energy = tension + excess * (1 - v_squared * x*x)
    derivative = -v_squared * excess * x
    return tension, energy, derivative


def exact_balance(mass, radius, speed, excess):
    omega = speed / radius
    v_squared = speed**2
    tau = mass * omega**2 * radius / (1 - v_squared)
    assert tau * (1 - v_squared) == mass * omega**2 * radius
    for index in range(-16, 17):
        x = Fraction(index, 16)
        tension, energy, derivative = profile(x, v_squared, tau, excess)
        assert tension >= tau > 0 and energy >= tension
        assert (1 - v_squared*x*x) * derivative == -v_squared*x*(energy - tension)
        assert (energy == tau) == (excess == 0)
        if abs(x) == 1:
            assert tension == tau
    return tau


def line_nodes(mass, radius, speed, tau, excess, panels=2048):
    """Simpson weights for the line, using s = sin(angle)/omega.

    Each tuple stores the position parameter s and the weighted laboratory
    energy and tension. The massive ends are added as separate atoms.
    """
    omega = speed / radius
    endpoint_angle = asin(speed)
    step = 2 * endpoint_angle / panels
    nodes = []
    for index in range(panels + 1):
        angle = -endpoint_angle + index * step
        w = cos(angle)
        s = sin(angle) / omega
        tension, energy, _ = profile(s/radius, speed**2, tau, excess)
        weight = step/3 * (1 if index in (0, panels) else 2 if index % 2 == 0 else 4)
        # ds = w d(angle)/omega. Lab energy is e/w and lab tension is T*w.
        nodes.append((s, weight * energy/omega, weight*tension*w*w/omega))
    endpoint_energy = mass / sqrt(1 - speed**2)
    nodes.extend((sign*radius, endpoint_energy, 0.0) for sign in (-1, 1))
    return nodes


def local_tensor(weighted_energy, weighted_tension, speed, normal, tangent):
    momentum = tuple(weighted_energy*speed*component for component in tangent)
    stress = tuple(
        tuple(weighted_energy*speed**2*tangent[i]*tangent[j]
              - weighted_tension*normal[i]*normal[j] for j in range(2))
        for i in range(2)
    )
    return momentum, stress


def check_energy_condition(energy, momentum, stress):
    """Evaluate the energy flux for timelike and null observer directions.

    The general dominant-energy proof uses the orthonormal comoving frame;
    this finite scan independently checks representative boosted fluxes.
    """
    for observer in ((0, 0), (0.4, -0.3), (1, 0), (0, -1), (0.6, 0.8)):
        flux_zero = energy - sum(momentum[i] * observer[i] for i in range(2))
        flux = tuple(momentum[i] - sum(stress[i][j] * observer[j] for j in range(2))
                     for i in range(2))
        assert flux_zero >= 0
        assert flux_zero**2 - sum(component**2 for component in flux) >= -3e-12*energy**2


def check_weak_conservation(nodes, omega):
    """Compare time derivatives of the pairings with spatial stress fluxes."""
    normal = (cos(0.37), sin(0.37))
    tangent = (-normal[1], normal[0])
    # Precompute the source tensors on the quadrature nodes.
    kinematics = []
    for s, energy, tension in nodes:
        speed = omega*s
        momentum, stress = local_tensor(energy, tension, speed, normal, tangent)
        check_energy_condition(energy, momentum, stress)
        position = tuple(s*component for component in normal)
        velocity = tuple(speed*component for component in tangent)
        acceleration = tuple(-omega**2*s*component for component in normal)
        kinematics.append((position, velocity, acceleration, energy, momentum, stress))

    omission = []
    count = 0
    for x_power in range(7):
        for y_power in range(7 - x_power):
            derivatives = [[], [], []]
            fluxes = [[], [], []]
            kinetic_x_fluxes = []
            for (x, y), velocity, acceleration, energy, momentum, stress in kinematics:
                f = x**x_power * y**y_power
                gradient = (
                    x_power*x**(x_power-1)*y**y_power if x_power else 0,
                    y_power*x**x_power*y**(y_power-1) if y_power else 0,
                )
                dot_f = sum(velocity[i]*gradient[i] for i in range(2))
                derivatives[0].append(energy * dot_f)
                fluxes[0].append(sum(momentum[i]*gradient[i] for i in range(2)))
                for i in range(2):
                    derivatives[i+1].append(energy*acceleration[i]*f + momentum[i]*dot_f)
                    fluxes[i+1].append(sum(stress[i][j]*gradient[j] for j in range(2)))
                if (x_power, y_power) == (1, 0):
                    kinetic_x_fluxes.append(momentum[0]*dot_f)
            for derivative, flux in zip(derivatives, fluxes):
                close(fsum(derivative), fsum(flux))
                count += 1
            if (x_power, y_power) == (1, 0):
                omission.append(fsum(derivatives[1]) - fsum(kinetic_x_fluxes))
    assert len(omission) == 1 and abs(omission[0]) > 1e-8
    return count, omission[0]


def charges(nodes, omega):
    energy = fsum(energy for _, energy, _ in nodes)
    inertia = fsum(energy*s*s for s, energy, _ in nodes)
    angular_momentum = omega * inertia
    kinetic = fsum(energy*(omega*s)**2 for s, energy, _ in nodes)
    tension = fsum(tension for _, _, tension in nodes)
    close(kinetic, omega*angular_momentum)
    close(tension, kinetic)
    for angle in (0, 0.19, 0.71):
        normal = (cos(angle), sin(angle))
        tangent = (-normal[1], normal[0])
        actual = fsum(local_tensor(energy, tension, omega*s, normal, tangent)[1][0][1]
                      for s, energy, tension in nodes)
        # Half of the second derivative of Q_xy = inertia*sin(2 omega t)/2.
        close(actual, -omega**2*inertia*sin(2*angle))
    return energy, angular_momentum, inertia, tension


def check_case(speed):
    mass, radius = Fraction(2), Fraction(1)
    d = Fraction(3, 7)
    tau = exact_balance(mass, radius, speed, Fraction(0))
    assert exact_balance(mass, radius, speed, d) == tau
    mass, radius, speed, tau, d = map(float, (mass, radius, speed, tau, d))
    omega = speed / radius
    w = sqrt(1 - speed**2)
    angle = asin(speed)
    ng_nodes = line_nodes(mass, radius, speed, tau, 0)
    excess_nodes = line_nodes(mass, radius, speed, tau, d)
    cases = [charges(nodes, omega) for nodes in (ng_nodes, excess_nodes)]
    energy, angular_momentum, inertia, tension = cases[0]

    # Closed-form NG charges, evaluated independently of the tensor quadrature.
    close(energy, 2*mass/w + 2*tau*angle/omega)
    close(angular_momentum, tau*(angle + speed*w)/omega**2)
    close(inertia, angular_momentum/omega)
    close(tension, tau*(angle + speed*w)/omega)
    ratio = inertia / (2*mass*radius**2)
    close(ratio, (angle + speed*w)/(2*speed*w*w))
    assert ratio > 1

    # Independently integrate the explicit excess-energy solution via elementary moments.
    a0 = (angle + speed*w) / (2*speed)
    a2 = (angle - speed*w*(1 - 2*speed**2)) / (8*speed**3)
    b0 = angle / speed
    b2 = (angle - speed*w) / (2*speed**3)
    expected_delta_energy = 2*radius*d*(speed**2*(b0-b2)/2 + a0)
    expected_delta_inertia = radius**3*d*(a0-a2)
    assert expected_delta_energy > 0 and expected_delta_inertia > 0
    delta_energy = cases[1][0] - energy
    delta_inertia = cases[1][2] - inertia
    close(delta_energy, expected_delta_energy)
    close(cases[1][1] - angular_momentum, omega*expected_delta_inertia)
    close(delta_inertia, expected_delta_inertia)
    close(cases[1][3] - tension, omega**2*expected_delta_inertia)
    assert all(larger > smaller for smaller, larger in zip(cases[0], cases[1]))

    # The excess balance uses the original line tensors. At an NG node,
    # w² times the laboratory energy equals the laboratory tension.
    def line_slack(nodes):
        return fsum((1-(omega*s)**2)*energy - tension
                    for s, energy, tension in nodes[:-2])

    close(line_slack(ng_nodes), 0)
    slack = line_slack(excess_nodes)
    # Integral of w³ on the normalized half segment, using cos⁴(angle).
    w_cubed_integral = (3*angle + speed*w*(5 - 2*speed**2)) / (8*speed)
    close(slack, 2*radius*d*w_cubed_integral)
    close(delta_energy - 2*omega**2*delta_inertia, slack)
    assert slack > 0

    count, omission = check_weak_conservation(ng_nodes, omega)
    excess_count, excess_omission = check_weak_conservation(excess_nodes, omega)
    print(f"v={speed:.6f} E={energy:.9f} J={angular_momentum:.9f} axial ratio={ratio:.9f}")
    print(f"  Excess line: dE={expected_delta_energy:.9f} "
          f"dJ={omega*expected_delta_inertia:.9f} dE-2*omega^2*dI={slack:.9f}")
    print(f"  Weak continuity {count + excess_count} checks; missing tension residuals "
          f"{omission:.9f}, {excess_omission:.9f}")
    return ratio


def main():
    ratios = [check_case(speed) for speed in
              (Fraction(1, 20), Fraction(3, 5), Fraction(4, 5), Fraction(12, 13))]
    assert all(larger > smaller for smaller, larger in zip(ratios, ratios[1:]))
    print("NG minimizes energy, angular momentum, inertia and integrated tension in every tested case.")


if __name__ == "__main__":
    main()
