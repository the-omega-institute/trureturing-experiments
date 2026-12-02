"""Directed Arb certificate for the two fixed scalar masses at zero Wilson angle."""

from hashlib import sha256
from itertools import product
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SPECTRUM = "ch39-two-fixed-mass-periodic-scalars.py"
PERIODIC = "ch39-periodic-scalars-zero-wilson-crossing.py"
INPUTS = {
    SPECTRUM: "ed8f9b6f796550843ce7da2ac2cb54b5b140d3ac6196519efb580bf4e49c4009",
    PERIODIC:
        "45f6316dcf0f9ca6681b7eea1012730a478495dc89db2c80c31925d3ffb3ae0f",
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
}


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def load_component_counts():
    for name, expected in INPUTS.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == expected, name)
    spectrum = run_path(str(HERE / SPECTRUM))
    periodic = run_path(str(HERE / PERIODIC))
    winding_source = periodic["WINDING_REPLAY"]
    winding_path = HERE / winding_source
    require(sha256(winding_path.read_bytes()).hexdigest() == periodic["SOURCES"][winding_source],
            "original representation and mass inputs")
    original = run_path(str(winding_path))
    dimensions = tuple(color * weak for _, color, weak in original["FAMILY"])
    require(dimensions == (6, 3, 3, 2, 1), "representation dimensions")
    massless = sum(d * n for d, n in zip(dimensions, spectrum["LIGHT"], strict=True))
    massive = sum(d * (original["COPIES"] + n)
                  for d, n in zip(dimensions, spectrum["HEAVY"], strict=True))
    fermion_cap = 2 * 4 * sum(dimensions)
    require((massless, massive, fermion_cap) == (15, 153, 120), "component counts")
    require((original["MASS"], original["KK"]) == (10**9, 2 * 10**16), "physical scales")
    return massless, massive, fermion_cap, (arb(original["MASS"]) / original["KK"])**2


def quadratic_histograms(cutoff):
    dual, momentum = {}, {}
    for coordinates in product(range(-cutoff, cutoff + 1), repeat=4):
        squares = sum(x*x for x in coordinates)
        if squares:
            linear = sum(coordinates)
            q5 = 5*squares - linear**2
            q = squares + linear**2
            dual[q5] = dual.get(q5, 0) + 1
            momentum[q] = momentum.get(q, 0) + 1
    return dual, momentum


def epstein(power, cutoff, dual, momentum):
    """Split the Mellin integral at pi and use Poisson on the lower half."""
    pi, root5 = arb.pi(), arb(5).sqrt()
    high = arb(0)
    for q5, count in dual.items():
        q = arb(q5) / 5
        high += count * (pi * q).gamma_upper(power) / q**power
    low = sum(count * (pi*q).expint(power-1) for q, count in momentum.items())
    partial = (high + pi**power * (root5 * (low + arb(1)/(power-2))
                                   - arb(1)/power)) / factorial(power-1)

    first = cutoff + 1
    ratio = (arb(first+1)/first)**3 * (-pi*(2*first+1)/2).exp()
    require(ratio < 1, "geometric tail ratio")
    gaussian_tail = 80*first**3 * (-pi*first**2/2).exp() / (1-ratio)
    require(pi*first**2/2 > power, "upper Mellin tail bound")
    error = pi**power * (1 + root5) * gaussian_tail / factorial(power-1)
    require(error < arb("1e-25"), "directed Epstein tail")
    # Widen symmetrically to enclose the omitted nonnegative contribution.
    return partial + arb(0, error.upper())


def main():
    ctx.prec = 192
    ctx.threads = 1
    massless, massive, fermion_cap, s = load_component_counts()
    pi, root5 = arb.pi(), arb(5).sqrt()
    cutoff = 6
    dual, momentum = quadratic_histograms(cutoff)
    z3 = epstein(3, cutoff, dual, momentum)
    z4 = epstein(4, cutoff, dual, momentum)
    c0 = 3*z4/(8*root5*pi**8)
    b0 = z3/(8*root5*pi**6)

    # On the exact diameter shells, sum q_*^(-5/2) <=
    # 2^(5/2) [20*zeta(2) + 10*zeta(4)].
    z_half = 4*arb(2).sqrt() * (20*arb(2).zeta() + 10*arb(4).zeta())
    half_moment = 3*pi.sqrt()*z_half/(64*root5*pi**5)
    correction = s*s.sqrt()*half_moment
    c_lower = c0-s*b0
    c_upper = c_lower+correction
    b_lower = b0-s.sqrt()*half_moment
    require(arb("43.53313183338") < z3 < arb("43.53313183340"), "Z(3)")
    require(arb("37.48421840245") < z4 < arb("37.48421840247"), "Z(4)")
    require(arb("0.00066251504281377532554") < c0 <
            arb("0.00066251504281377532556"), "C(0) enclosure")
    require(arb("0.00066251504281376899726") < c_lower < c_upper <
            arb("0.00066251504281376899728"), "C(s) enclosure")
    require(arb("0.00253131054941") < b_lower < b0 <
            arb("0.00253131205093"), "B(s) enclosure")

    v_upper = (fermion_cap-massless)*c0 - massive*c_lower
    pi_upper = 4*v_upper - 2*massive*s*b_lower
    require(v_upper < arb("-0.0318007220"), "upper bound for V/M^4")
    require(pi_upper < arb("-0.1272028882"), "upper bound for Pi/M^4")

    print(f"complex scalars = {massless} massless + {massive} massive; fermion cap/C(0) = {fermion_cap}")
    print(f"s = {s.str(24)}")
    print(f"Z_q*(3) = {z3.str(20)}")
    print(f"Z_q*(4) = {z4.str(20)}")
    print(f"C(0) = {c0.str(25)}")
    print(f"B(0) = {b0.str(25)}")
    print(f"C(s) > {c_lower.lower().str(25, radius=False)} (rounded display)")
    print(f"C(s) < {c_upper.upper().str(25, radius=False)} (rounded display)")
    print(f"B(s) > {b_lower.lower().str(25, radius=False)} (rounded display)")
    print("V/M^4 < -0.0318007220; Pi/M^4 < -0.1272028882")
    print(f"directed calculation of the two upper bounds: {v_upper.str(24)}, {pi_upper.str(24)}")


if __name__ == "__main__":
    main()
