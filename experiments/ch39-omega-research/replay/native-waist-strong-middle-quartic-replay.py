"""Check the coordinate-waist implicit systems and signed right-gap jets."""

from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Rational, diag, expand, simplify, symbols

replay = run_path(str(Path(__file__).with_name("native-waist-double-collapse-replay.py")))
D = replay["angular"]
PAIRING = replay["pairing_coefficients"]
NORMAL = Matrix([1, 0, 0])
METRIC = diag(Rational(1, 2), D, D)
r, b, u, sigma, c = symbols("r b u sigma c")
variables = (r, b, u, sigma)
origin = dict.fromkeys((*variables, c), 0)


def area(vertices):
    return sum((left.cross(right) for left, right in zip(vertices, vertices[1:])), Matrix.zeros(3, 1))


def clock(vertices):
    return sum((right-left).dot(right-left) for left, right in zip(vertices, vertices[1:]))


def right(start, waypoint, end):
    return (waypoint-start).dot(METRIC*(end-waypoint))


def check():
    initial = Matrix([r, r*sigma, 1])
    weak_end = Matrix([-r, -r*sigma, 1])
    waypoint = Matrix([u, 1+b, c])
    divided_weak = expand(right(initial, weak_end, waypoint)/r)
    strong = Matrix([0, 0, 1])
    first_jacobian = Matrix([[0, -2, 0, 0], [-2, 0, 2, 0], [-2, 0, 0, 0], [-1, 0, -1, -2*D]])
    assert simplify(first_jacobian.det()) != 0
    for a, sign in product((-1, 1), repeat=2):
        end = Matrix([a*c, -a*u, -1-b])
        path = (initial, weak_end, waypoint, end)
        first_mid = Matrix([sign*r*sigma, 1, sign*r])
        first_comparison = (initial, first_mid, end)
        spin = area(path)-area(first_comparison)
        rows = Matrix([*spin, divided_weak])
        assert rows.jacobian(variables).subs(origin) == first_jacobian
        assert rows.diff(c).subs(origin).is_zero_matrix
        assert expand(spin[0].subs(dict.fromkeys(variables, 0))) == 0
        clock_difference = clock(path)-clock(first_comparison)
        assert clock_difference.diff(b).subs(origin) == 4
        assert expand(clock_difference.subs(dict.fromkeys(variables, 0))) == 2*c**2

        last_mid = Matrix([-u, 1+b, -c])
        last_comparison = (initial, last_mid, end)
        spin = area(path)-area(last_comparison)
        strong_pairing = right(weak_end, waypoint, end)
        last_pairing = right(*last_comparison)
        last_rows = Matrix([spin[1], spin[2], divided_weak, (strong_pairing+last_pairing)/2])
        last_jacobian = Matrix([[-2, 0, 4, 0], [-2, 0, 0, 0], [-1, 0, -1, -2*D], [0, -D, -a*D, 0]])
        assert (last_rows.jacobian(variables).subs(origin)-last_jacobian).applyfunc(simplify).is_zero_matrix
        assert simplify(last_jacobian.det()) != 0
        assert last_rows.diff(c).subs(origin).is_zero_matrix
        jets = {r: 0, b: -c**2/2, u: -a*c**2/2, sigma: a*c**2/(4*D)}
        assert all(simplify(row.subs(jets).expand().coeff(c, degree)) == 0
                   for row in last_rows for degree in (0, 1, 2))
        difference = expand(strong_pairing-last_pairing)
        assert simplify(difference.subs(jets).expand().coeff(c, 3)-(D-Rational(1, 2))) == 0
        assert simplify(difference.diff(b, c).subs(origin)+2*D) == 0

        base = dict.fromkeys(variables, 0)
        angular_waypoint, angular_mid, perturbed_end = (point.subs(base) for point in (waypoint, last_mid, end))
        strong_jet = PAIRING(NORMAL, strong, angular_waypoint, perturbed_end)[1]
        comp_jet = PAIRING(NORMAL, strong, angular_mid, perturbed_end)[1]
        assert simplify(strong_jet.subs(c, 0)-D) == 0
        assert simplify(comp_jet.subs(c, 0)-D) == 0
        assert simplify((strong_jet-comp_jet).diff(c).subs(c, 0)) == 0
    print("Coordinate waist: both implicit Jacobians invertible, with required clock and area jets.")
    print("Incoming/outgoing quartic baseline D positive. Divided native-last right gap is -2 D tau + (D-1/2)c^2.")


if __name__ == "__main__":
    check()
