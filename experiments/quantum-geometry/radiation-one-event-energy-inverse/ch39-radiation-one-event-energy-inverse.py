"""Exact cone calculations for the one-event energy inverse."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
EXPECTED = (
    ("compact.md", "8de2bc3327c54a97445a9cc6b19780575d6e8c27841b20143785df21d34ac78e"),
    ("point.md", "cd690dee250866050a9c2f681dbe907cf62af5007a1b637d08157fe01625a402"),
    ("weyl.md", "00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b"),
)


def check_sources(arguments):
    paths = (
        tuple(map(Path, arguments))
        if arguments else tuple(HERE / "pinned" / name for name, _ in EXPECTED)
    )
    if len(paths) != len(EXPECTED):
        raise SystemExit("Supply the compact Wick, one-event Wick, and Weyl READMEs.")
    for path, (_, expected) in zip(paths, EXPECTED):
        actual = sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise SystemExit(f"{path} had digest {actual}; expected {expected}")


def cone_lag(radius):
    """Cone mean of the even test profile F(q) = q^2 + q^4."""
    return radius**2 / 3 + radius**4 / 5


def pairing_primitive(lower):
    """Integral from lower to the late edge for G(q) = (2-q)_+^4."""
    return max(Q(2) - lower, Q(0))**5 / 5


def main(arguments):
    check_sources(arguments)
    time, radius = Q(5), Q(2)
    source_time = time - radius

    # Let u=v^2 s^2 in a neighborhood of the target.
    # In the original radial coordinates P0(su) is
    # h'' v^2 - 4h'v + 4hv/r with h=s^3 and r=T-s-v.
    h, dh = source_time**3, 3 * source_time**2
    physical_jet = (-4 * dh + 4 * h / radius) / source_time
    weighted_derivative = -source_time**3 + 3 * radius * source_time**2
    cone_jet = -4 * weighted_derivative / (source_time * radius)
    assert physical_jet == cone_jet == -18

    covariance = cone_lag(radius)
    endpoint = radius**2 + radius**4
    time_slope = endpoint / (2 * radius)
    radial_slope = endpoint / (2 * radius) - covariance / radius
    null_slope = time_slope - radial_slope - covariance / time
    assert covariance == Q(68, 15) and null_slope == Q(34, 25)
    assert null_slope / source_time == Q(34, 75)

    vertex = Q(1, 16)
    vertex_reading = cone_lag(vertex) / (time * vertex)
    compensated = null_slope / source_time - vertex_reading
    assert compensated == Q(34, 75) - Q(1283, 307200)
    for denominator in (32, 64, 128):
        vertex /= 2
        assert vertex == Q(1, denominator)
        new_reading = cone_lag(vertex) / (time * vertex)
        assert 0 < new_reading < vertex_reading / 2
        vertex_reading = new_reading
    cone_derivative = (radius**2 + radius**4) / radius - covariance / radius
    assert covariance + radius * cone_derivative == endpoint

    # A pairing fixture with zero F has no vertex-slot terms. Use rational
    # unit vectors approaching the direction opposite (1,0,0).
    anti_mean = pairing_primitive(source_time - radius) / (2 * radius)
    assert anti_mean == Q(1, 20)
    assert not pairing_primitive((time + source_time - radius) / 2)
    previous_error = anti_mean
    for parameter in (3, 5, 10, 50):
        half_sine = Q(parameter**2 - 1, parameter**2 + 1)
        half_cosine = Q(2 * parameter, parameter**2 + 1)
        dot = 1 - 2 * half_sine**2
        transverse = 2 * half_sine * half_cosine
        assert dot**2 + transverse**2 == 1
        angular_weight = 1 + dot
        separation = 2 * radius * half_sine
        assert separation**2 == 2 * radius**2 * (1 - dot)
        mean = pairing_primitive(source_time - separation / 2) / separation
        reported_normalized_mixed = angular_weight * mean / source_time**2
        recovered = reported_normalized_mixed * source_time**2 / angular_weight
        error = abs(recovered - anti_mean)
        assert 0 < error < previous_error
        previous_error = error
    assert previous_error < Q(1, 2000)
    primitive = 2 * radius * anti_mean
    assert primitive == Q(1, 5)
    # Differentiating the lower endpoint 2s - T gives -2G(2s - T).
    assert -2 * (2 - (2 * source_time - time))**4 == -2

    print(f"normal jet={cone_jet}, lag reading={null_slope / source_time}")
    print(f"antipodal covariance={anti_mean}, pairing primitive={primitive}")
    print("pinned inputs, exact normalizations, and compensated recovery passed")


if __name__ == "__main__":
    main(sys.argv[1:])
