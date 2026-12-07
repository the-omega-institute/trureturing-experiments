"""Replay exact inverse Ward flux and its calibrated minimax error."""

from fractions import Fraction as F
from heapq import heappop, heappush
from itertools import product


def staggered_fluxes(periods, spacings, mass, vertex_value):
    axes = range(len(periods))
    signature = (-1,) + (1,) * (len(periods) - 1)

    def sites(*shifted_axes):
        return product(*(
            range(shifted_axes.count(axis) % 2, 2 * periods[axis], 2)
            for axis in axes
        ))

    def shift(site, axis, half_steps):
        moved = list(site)
        moved[axis] = (site[axis] + half_steps) % (2 * periods[axis])
        return tuple(moved)

    def difference(field, site, axis):
        return (field(shift(site, axis, 1)) - field(shift(site, axis, -1))) / spacings[axis]

    def second(field, site, mu, nu):
        return difference(lambda p: difference(field, p, nu), site, mu)

    def box(field, site):
        return sum(signature[axis] * second(field, site, axis, axis) for axis in axes)

    def scalar(site):
        return F(vertex_value(tuple(index // 2 for index in site)))

    def square(site):
        return scalar(site) ** 2

    residuals = {site: box(scalar, site) - mass ** 2 * scalar(site) for site in sites()}

    def corrected_stress(site, mu, nu):
        # Opposite half shifts of the two bilocal scalar arguments.
        bilocal = F(0)
        for first, second_shift in product((-1, 1), repeat=2):
            left = shift(shift(site, mu, first), nu, second_shift)
            right = shift(shift(site, mu, -first), nu, -second_shift)
            bilocal += first * second_shift * scalar(left) * scalar(right)
        improvement = second(square, site, mu, nu) / 4
        if mu == nu:
            improvement -= signature[mu] * box(square, site) / 4
            improvement += signature[mu] * scalar(site) * residuals[site] / 2
        return -bilocal / (4 * spacings[mu] * spacings[nu]) + improvement

    stresses = {
        (mu, nu, site): corrected_stress(site, mu, nu)
        for mu, nu in product(axes, repeat=2)
        for site in sites(mu, nu)
    }
    if len(periods) == 2:
        assert any(value for (mu, nu, _), value in stresses.items() if mu != nu)

    readings = {}
    for nu in axes:
        for midpoint in sites(nu):
            left = shift(midpoint, nu, -1)
            right = shift(midpoint, nu, 1)
            calibration = difference(scalar, midpoint, nu)
            flux = sum(
                signature[mu] * difference(lambda p: stresses[mu, nu, p], midpoint, mu)
                for mu in axes
            )
            assert flux == calibration * (residuals[left] + residuals[right]) / 2
            readings[nu, left] = calibration, flux
    return residuals, readings


def odd_start(means):
    assert len(means) % 2 == 1
    return sum((-1) ** index * value for index, value in enumerate(means))


def check_staggered_orbits():
    profile = (0, 1, 3)
    residuals, readings = staggered_fluxes((3,), (F(1),), F(0), lambda p: profile[p[0]])
    assert tuple(residuals.values()) == (-4, -1, 5)
    assert tuple(readings.values()) == ((1, F(-5, 2)), (2, 4), (-3, F(-3, 2)))
    means = tuple(flux / calibration for calibration, flux in readings.values())
    assert means == (F(-5, 2), F(2), F(1, 2))
    reconstructed = tuple(odd_start(means[i:] + means[:i]) for i in range(3))
    assert reconstructed == tuple(residuals.values())
    raw_errors = (1, -1, -1)
    noisy_means = tuple(
        (flux + error) / calibration
        for (calibration, flux), error in zip(readings.values(), raw_errors)
    )
    error = abs(odd_start(noisy_means) - reconstructed[0])
    assert error == sum(1 / abs(calibration) for calibration, _ in readings.values()) == F(11, 6)

    def two_axis_profile(site):
        time, space = site
        return profile[time] + 2 * (-1) ** space + F((time + 1) * space, 3)

    two_residuals, two_readings = staggered_fluxes(
        (3, 2), (F(1), F(2)), F(1, 3), two_axis_profile
    )
    for space in range(2):
        time_means = tuple(
            flux / calibration
            for calibration, flux in (two_readings[0, (2 * time, 2 * space)] for time in range(3))
        )
        assert odd_start(time_means) == two_residuals[0, 2 * space]
    for time in range(3):
        forward, reverse = (two_readings[1, (2 * time, space)] for space in (0, 2))
        assert forward[0] == -reverse[0] != 0
        assert forward[1] / forward[0] == reverse[1] / reverse[0]

    checkerboard, even_readings = staggered_fluxes(
        (2,), (F(1),), F(0), lambda p: (-1) ** p[0]
    )
    assert tuple(checkerboard.values()) == (4, -4)
    assert tuple(even_readings.values()) == ((-2, 0), (2, 0))
    _, flat_readings = staggered_fluxes((3,), (F(1),), F(0), lambda p: int(p[0] == 2))
    assert tuple(flat_readings.values()) == ((0, 0), (1, F(1, 2)), (-1, F(-1, 2)))

    print("Odd staggered orbit reconstructs (-4, -1, 5) with sharp raw-noise error 11/6")
    print("Even staggered orbit has residual (4, -4) and zero corrected flux")


def cover_distances(vertices, edges, start):
    neighbors = {(vertex, side): [] for vertex in vertices for side in (-1, 1)}
    for (left, right), weight in edges.items():
        for side in (-1, 1):
            neighbors[left, side].append(((right, -side), weight))
            neighbors[right, -side].append(((left, side), weight))
    queue = [(F(0), start)]
    distances = {}
    while queue:
        distance, vertex = heappop(queue)
        if vertex in distances:
            continue
        distances[vertex] = distance
        for neighbor, weight in neighbors[vertex]:
            if neighbor not in distances:
                heappush(queue, (distance + weight, neighbor))
    return distances


def check_graph_minimax():
    weights = {(0, 1): F(1), (1, 2): F(1, 2), (2, 0): F(1, 3), (3, 0): F(1, 5)}
    from_plus = cover_distances(range(5), weights, (3, 1))
    from_minus = cover_distances(range(5), weights, (3, -1))
    distance = from_plus[3, -1]
    assert distance == F(67, 30) == from_minus[3, 1]
    potential = {
        vertex: from_minus[vertex, 1] - from_plus[vertex, 1]
        for vertex in range(4)
    }
    assert potential[3] == distance
    for (left, right), weight in weights.items():
        assert abs(potential[left] + potential[right]) / 2 <= weight
    # Both signs of the potential can give zero observations with allowed noise.
    for sign in (-1, 1):
        means = {
            edge: sign * (potential[edge[0]] + potential[edge[1]]) / 2
            for edge in weights
        }
        assert all(abs(-means[edge]) <= weight for edge, weight in weights.items())
        walk = ((3, 0), (0, 1), (1, 2), (2, 0), (3, 0))
        assert odd_start(tuple(means[edge] for edge in walk)) == sign * distance
        assert sum(weights[edge] for edge in walk) == distance

    zero_weights = dict.fromkeys(((0, 1), (1, 2), (2, 0)), F(0))
    assert cover_distances(range(3), zero_weights, (0, 1))[0, -1] == 0
    assert (4, -1) not in cover_distances(range(5), weights, (4, 1))
    bipartite = {(0, 1): F(1), (1, 2): F(1, 2)}
    assert (0, -1) not in cover_distances(range(3), bipartite, (0, 1))
    print("Weighted graph minimax error is 67/30, attained by opposite residuals")


def check_indexed_minimax():
    readings = ((0, 1, F(3)), (1, 0, F(0)), (1, 2, F(1, 2)),
                (2, 0, F(1, 3)), (0, 2, F(9)))
    representatives = {}
    for index, (left, right, budget) in enumerate(readings):
        key = (min(left, right), max(left, right))
        selected = representatives.get(key)
        if selected is None or budget < readings[selected][2]:
            representatives[key] = index

    assert representatives == {(0, 1): 1, (1, 2): 2, (0, 2): 3}
    weights = {key: readings[index][2] for key, index in representatives.items()}
    plus = cover_distances(range(3), weights, (0, 1))
    minus = cover_distances(range(3), weights, (0, -1))
    distance = plus[0, -1]
    assert distance == F(5, 6) == minus[0, 1]
    potential = tuple(minus[vertex, 1] - plus[vertex, 1] for vertex in range(3))
    assert potential[0] == distance

    walk = (1, 2, 3)
    assert sum(readings[index][2] for index in walk) == distance
    for sign in (-1, 1):
        endpoint_means = tuple(sign * (potential[left] + potential[right]) / 2
                               for left, right, _ in readings)
        assert all(abs(mean) <= budget for mean, (_, _, budget)
                   in zip(endpoint_means, readings))
        assert odd_start(tuple(endpoint_means[index] for index in walk)) == sign * distance

    # One compatible noisy transcript has mutually different parallel readings.
    residual = (F(1, 4), F(-1, 2), F(3, 4))
    true_means = tuple((residual[left] + residual[right]) / 2 for left, right, _ in readings)
    observed = tuple(mean + budget for mean, (_, _, budget) in zip(true_means, readings))
    compressed = {key: observed[index] for key, index in representatives.items()}
    assert observed[0] != observed[1] and observed[3] != observed[4]
    for mean, (left, right, budget) in zip(true_means, readings):
        expanded = compressed[min(left, right), max(left, right)]
        assert abs(expanded - mean) <= budget

    bipartite = ((0, 1, F(0)), (1, 0, F(2)), (1, 2, F(1, 2)))
    for radius in (F(0), F(17, 9), F(10**6)):
        magnitude = abs(radius) + 1
        for sign in (-1, 1):
            alternating = (sign * magnitude, -sign * magnitude, sign * magnitude)
            assert abs(alternating[0]) > radius
            assert all(alternating[left] + alternating[right] == 0
                       for left, right, _ in bipartite)
    print("Indexed Ward minimax radius 5/6, with reversed readings and a zero budget")


if __name__ == "__main__":
    check_staggered_orbits()
    check_graph_minimax()
    check_indexed_minimax()
    print("Inverse staggered Ward replay passed")
