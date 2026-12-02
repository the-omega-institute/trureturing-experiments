"""Check the finite inequalities for fixed-energy half-turn rigidity."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
ANGULAR = "ch39-fixed-energy-two-doublet-projections"
MASS = "ch39-fixed-scale-crossing-predicts-four-light-dirac-masses"
SOURCE_HASHES = {
    ANGULAR + ".md": "bbf5ba287565e2a3b4c9f0d22dd64195868c62f5a8add66f4f7ffacba02d2a25",
    ANGULAR + ".py": "3f5db82abad4d984ca5453d127b6b9b30519e6db7fc94c0d1b90a7dd352815da",
    MASS + ".md": "7a7694eaf8102367156ae71a6333667d2ff992c93427ba429a7a32387259a6d6",
    MASS + ".py": "227d026a2e0e02a5aaa51a8610a805561ce258a398da1b54c03d2612068f4dac",
}


def verify_hashes(hashes):
    for name, digest in hashes.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name


def verify_field_table(source, weights):
    fields = source["FIELDS"]
    assert tuple((name, charge) for name, charge, _, _ in fields) == (
        ("Q", 1), ("U", -4), ("D", 2), ("L", -3), ("E", 6),
    )
    projector = source["UNIVERSAL_PROJECTOR"]
    dot = source["dot"]
    assert projector == (5, 3, -8)
    assert tuple(dot(projector, weights[name]) for name, _, _, _ in fields) == (-4, 0, -4, 4, 4)
    assert sum(max(0, coefficient) for coefficient in projector) == 8
    assert tuple(map(sum, zip(*weights.values(), strict=True))) == (Fraction(8, 3),) * 3
    print("P.B in field order Q,U,D,L,E: (-4, 0, -4, 4, 4)")


def ground_window(theta, a, b, target, phase_radius):
    assert 4 * theta(5) < arb("4.1")
    assert (3 * arb("0.12")).exp() * theta(3) + arb("0.48") < 2
    assert 2 * (-4 * arb("0.17")).exp() > theta(4)

    unit_shift = arb(2).sqrt() * phase_radius
    assert unit_shift < arb("0.000354")
    assert (arb("0.12").sqrt() - 6 * unit_shift)**2 > arb("0.118")
    assert (arb("0.17").sqrt() - 3 * unit_shift)**2 > arb("0.16")

    def tail(gap):
        return arb("4.1") * (-(a - 5) * gap).exp() / (2 * a * gap)

    even_tail = arb("1e-46")
    odd_tail = arb("1e-62")
    assert tail(arb("0.118")) < even_tail
    assert tail(arb("0.16")) < odd_tail
    projection_error = 2 * arb.pi() * arb("5/8") * arb("0.02")
    assert target - projection_error > arb("14.19")
    assert target + projection_error + even_tail < arb("14.36")

    def doublet_exposure(root):
        square = root**2
        return 2 * ((a * square).expint(1) - (b * square).expint(1))

    assert doublet_exposure(arb("0.000654")) > arb("14.36")
    assert doublet_exposure(arb("0.000846")) + odd_tail < arb("14.19")
    print("spread <= 0.02: 14.19 < W_Q < 14.36 and 0.0003 < sqrt(s) < 0.0012")


def complex_tail(theta, phase_radius):
    radius = arb("0.01")
    two_fold_shift = 6 * arb(2).sqrt() * phase_radius
    circle = arb("0.1")
    s_ceiling = arb("1.44e-6")
    high_floor = arb("0.17")
    resolvent = (
        2 * radius * max(s_ceiling.sqrt() / (circle - s_ceiling),
                         high_floor.sqrt() / (high_floor - circle))
        + radius**2 / (high_floor - circle)
    )
    assert resolvent < 1
    assert high_floor - circle < circle - s_ceiling

    separating_real_part = arb("0.08")
    imaginary_bound = 2 * radius * (2 * (separating_real_part + radius**2)).sqrt() + radius**2
    assert separating_real_part > radius**2
    assert separating_real_part**2 + imaginary_bound**2 < circle**2
    gap = arb("0.059")
    assert arb("0.12") / 2 - radius**2 > gap
    assert separating_real_part > gap
    assert 2 * (5 * radius**2).exp() * theta(arb("2.5")) < 10
    trace_integral_cap = 10 * (-(891 - 5) * gap).exp() / (891 * gap)
    assert two_fold_shift < radius
    cauchy_cap = trace_integral_cap / (radius**2 - two_fold_shift**2)
    assert cauchy_cap < arb("1e-18")
    print("each heavy or even exposure variation < 1e-18 y^2 for 0 < |y| <= 6 sqrt(2)/4000")


def light_pair(a, b, phase_radius):
    s_floor, s_ceiling = arb("9e-8"), arb("1.44e-6")
    u_max = (3 * arb(2).sqrt() * phase_radius)**2
    c = (5 + arb(5).sqrt()) / 20
    block_error = arb(50)
    eigenvalue_fraction = arb("0.39")
    assert 4 * c < arb("1.45")
    assert 1 - c.sqrt() - block_error * u_max > eigenvalue_fraction
    assert (s_ceiling.sqrt() + u_max.sqrt())**2 < arb("0.08")
    assert 2 * block_error / eigenvalue_fraction < 260

    endpoint_floor = arb("3e-8")
    assert eigenvalue_fraction * s_floor > endpoint_floor
    low_endpoint = (-b * endpoint_floor).exp() / endpoint_floor
    assert a + low_endpoint < 893
    assert a**2 / 2 + low_endpoint * (b + 1 / endpoint_floor) < 401000
    assert 2 * 893 + 401000 * 4 * c * s_ceiling < 1800
    assert 260 + 1800 < 2100

    log_slope = arb("0.55") / (s_ceiling + u_max)
    assert 2 - 4 * c > arb("0.55")
    assert log_slope > 200000
    margin = 8 * 200000 - 10 * 2100 - 50 * arb("1e-18")
    assert margin > 1500000
    assert 1500000 / (2 * arb.pi()) > 230000
    assert 230000 * phase_radius**2 < arb("0.02")
    print("d log(det)/d(y^2) > 200000, light exposure error < 2100 y^2")
    print("balance < -3000000 t^2 at near crossings, spread > 230000 t^2 in the punctured tube")


def main():
    ctx.prec, ctx.threads = 256, 1
    verify_hashes(SOURCE_HASHES)
    mass = run_path(str(HERE / (MASS + ".py")))
    verify_hashes(mass["SOURCES"])
    angular = run_path(str(HERE / (ANGULAR + ".py")))
    angular["check_angular_bound"]()
    source = run_path(str(HERE / (mass["MOVING"] + ".py")))
    window = run_path(str(HERE / (mass["WINDOW"] + ".py")))
    weights, _, a, target = mass["crossing_inputs"](source)
    b = arb((mass["KK"] // source["MU0"])**2)
    assert b == 4 * 10**26 and 891 < a < 892
    verify_field_table(source, weights)
    mass["check_gram_gaps"]()
    _, momentum = window["lattice_shells"]()

    def theta(time):
        rate = arb(time)
        return (sum(count * (-rate * energy).exp() for energy, count in momentum.items())
                + window["gaussian_cube_tail"](rate))

    phase_radius = arb("1/4000")
    ground_window(theta, a, b, target, phase_radius)
    complex_tail(theta, phase_radius)
    light_pair(a, b, phase_radius)


if __name__ == "__main__":
    main()
