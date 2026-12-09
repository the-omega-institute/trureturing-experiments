"""Replay four-momentum, orbital recoil and retarded strain of two vertices."""

from fractions import Fraction as Q
from math import isqrt


ENERGY = Q(1)
MOMENTUM = Q(1, 2)
TRANSVERSE = Q(3, 10)
RECOIL = Q(2, 5)
OFFSET = Q(5, 4)
COLLISION_TIME = Q(2)
TIME_HALF_WIDTH = Q(1, 4)


def four_momentum(energy, spatial):
    assert energy > 0 and energy**2 > sum(component**2 for component in spatial)
    return (energy, *spatial)


def orbital_angular_momentum(position, momentum):
    x, y, z = position
    px, py, pz = momentum[1:]
    return y*pz - z*py, z*px - x*pz, x*py - y*px


def check_vertex(position, incoming, outgoing):
    assert tuple(map(sum, zip(*incoming))) == tuple(map(sum, zip(*outgoing)))
    orbital_in = tuple(map(sum, zip(*(orbital_angular_momentum(position, p) for p in incoming))))
    orbital_out = tuple(map(sum, zip(*(orbital_angular_momentum(position, p) for p in outgoing))))
    assert orbital_in == orbital_out
    return orbital_out


def complete_branch(record, collision_time):
    """Return all changes of legs and each subsystem's outgoing orbital charge."""
    assert record in (-1, 1) and collision_time > OFFSET
    carrier_speed = OFFSET / collision_time
    carriers = tuple(four_momentum(ENERGY, (0, side*carrier_speed*ENERGY, 0))
                     for side in (-1, 1))
    stationary_record = four_momentum(ENERGY, (0, 0, 0))
    origin_legs = (*carriers, stationary_record)
    assert check_vertex((0, 0, 0), origin_legs, origin_legs) == (0, 0, 0)
    incoming, outgoing, target_axial, actuator_axial = [], [], [], []
    for side, carrier in zip((-1, 1), carriers):
        position = (0, side*OFFSET, 0)
        assert tuple(collision_time*p/carrier[0] for p in carrier[1:]) == position
        incident_target = four_momentum(ENERGY, (side*MOMENTUM, 0, 0))
        incident_actuator = four_momentum(ENERGY, (-side*MOMENTUM, 0, 0))
        target = four_momentum(ENERGY, (0, side*TRANSVERSE, side*record*RECOIL))
        actuator = four_momentum(ENERGY, (0, -side*TRANSVERSE, -side*record*RECOIL))
        for momentum in (incident_target, incident_actuator, target, actuator):
            assert sum(component**2 for component in momentum[1:]) == MOMENTUM**2
        site_in = (incident_target, incident_actuator, carrier)
        site_out = (target, actuator, carrier)
        assert check_vertex(position, site_in, site_out) == (0, 0, 0)
        assert orbital_angular_momentum(position, incident_target)[0] == 0
        assert orbital_angular_momentum(position, incident_actuator)[0] == 0
        assert orbital_angular_momentum(position, carrier) == (0, 0, 0)
        target_axial.append(orbital_angular_momentum(position, target)[0])
        actuator_axial.append(orbital_angular_momentum(position, actuator)[0])
        incoming.extend((position, p) for p in site_in)
        outgoing.extend((position, p) for p in site_out)
    assert target_axial == [record*OFFSET*RECOIL]*2
    assert actuator_axial == [-value for value in target_axial]
    return incoming, outgoing, sum(target_axial), sum(actuator_axial)


def radiative_cross(legs):
    # At fixed retarded time, the normalized field of an active leg tends
    # to p_y*p_z/(E-p_x) along the sight line.
    return sum(py*pz/(energy-px) for _, (energy, px, py, pz) in legs)


def cross_on_arrival(legs, radius, distance):
    cross = Q(0)
    for position, (energy, px, py, pz) in legs:
        v_dot_b = (radius*px - position[1]*py) / energy
        denominator = distance - v_dot_b
        assert denominator > 0
        cross += radius * py*pz / (energy*denominator)
    return cross


def check_compact_pulse(strain_gap):
    assert COLLISION_TIME - TIME_HALF_WIDTH > OFFSET
    # Integral of (1-x²)^2 from -1 to 1, with T=2+x/4.
    amplitude = Q(1) / (TIME_HALF_WIDTH * 2 * (1 - Q(2, 3) + Q(1, 5)))
    assert amplitude == Q(15, 4)
    sample = Q(17, 8)
    x = (sample - COLLISION_TIME) / TIME_HALF_WIDTH
    assert abs(x) < 1
    slope = -4 * amplitude * x * (1 - x*x) / TIME_HALF_WIDTH
    curvature_gap = -strain_gap * slope / 2
    assert slope == Q(-45, 2) and curvature_gap == Q(54, 5)
    return sample, curvature_gap


def main():
    branches = {record: complete_branch(record, COLLISION_TIME) for record in (-1, 1)}
    assert branches[-1][0] == branches[1][0]
    assert all(radiative_cross(incoming) == 0 for incoming, _, _, _ in branches.values())
    _, positive, positive_target, positive_actuator = branches[1]
    _, negative, negative_target, negative_actuator = branches[-1]
    assert (positive_target, positive_actuator, negative_target, negative_actuator) == (1, -1, -1, 1)
    assert all(orbital_angular_momentum((0, 0, 0), p) == (0, 0, 0)
               for _, p in positive)

    step = radiative_cross(positive)
    strain_gap = step - radiative_cross(negative)
    assert strain_gap == 8*TRANSVERSE*RECOIL/ENERGY == Q(24, 25)
    shear = ENERGY*step/4
    angular = positive_target/(2*OFFSET)
    squared_momentum = MOMENTUM**2
    assert angular**2 <= squared_momentum
    assert shear**2 == angular**2 * (squared_momentum - angular**2)
    assert squared_momentum**2 - 4*shear**2 == (TRANSVERSE**2 - RECOIL**2)**2

    radius = 3
    squared_distance = radius**2 + OFFSET**2
    distance = Q(isqrt(squared_distance.numerator), isqrt(squared_distance.denominator))
    assert distance**2 == squared_distance
    first_arrival = COLLISION_TIME + distance - radius
    finite_strain_gap = cross_on_arrival(positive, radius, distance) - cross_on_arrival(negative, radius, distance)
    assert first_arrival == Q(9, 4) and finite_strain_gap == Q(14976, 16675)
    sample, curvature_gap = check_compact_pulse(strain_gap)

    print("All three vertices conserve four-momentum and total orbital angular momentum")
    print(f"Positive-command axial target/actuator transfers {positive_target}, {positive_actuator}")
    print(f"Normalized outgoing cross strain step gap {strain_gap}")
    print(f"At R={radius}, first retarded arrival u={first_arrival}, cross strain gap {finite_strain_gap}")
    print(f"Smooth collision-time ensemble at u={sample}: normalized outgoing cross tide gap {curvature_gap}")
    print(f"Sharp tradeoff: s={shear}, j={angular}, k={squared_momentum}")


if __name__ == "__main__":
    main()
