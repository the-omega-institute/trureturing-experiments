"""Check the M=609 Wilson curvature and its one-field Maxwell mass bounds."""

from argparse import ArgumentParser
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


BASELINE_SHA256 = "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9"
ANGLE_BOX = F("6.899"), F("6.8995")
M_KK = 2 * 10**16
PUBLISHED_FLOOR = F("2.3049")
LOCAL_FLOOR = F("2.7134")


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def check_geometry():
    gram = [[F(i == j) - F(1, 5) for j in range(4)] for i in range(4)]
    inverse = [[F(i == j) + 1 for j in range(4)] for i in range(4)]
    for i in range(4):
        for j in range(4):
            require(sum(gram[i][k] * inverse[k][j] for k in range(4)) == (i == j),
                    "G0 inverse")
    direction = (0, 0, 1, -1)
    norm = sum(direction[i] * inverse[i][j] * direction[j] for i in range(4) for j in range(4))
    require(norm == 2, "Wilson Maxwell norm")
    print(f"e^T G0^(-1) e = {norm}")
    return norm


def check_local_curvature():
    path = Path(__file__).with_name("ch39-finite-routed-wilson-trace.py")
    require(sha256(path.read_bytes()).hexdigest() == BASELINE_SHA256, "pinned finite trace source")
    trace = run_path(str(path))
    require(trace["ANGLES"] == ANGLE_BOX and trace["SENDERS"] * trace["RECEIVERS"] == 609,
            "pinned angle and marks")
    a, b = ANGLE_BOX
    ball, tilt = trace["ball"], trace["tilt"]
    stiffness = trace["matter_bounds"]()
    _, r_a, variance_a = trace["at_609"](a, curvature=True)
    _, r_b, variance_b = trace["at_609"](b, curvature=True)
    require(trace["derivative"](a, r_a, stiffness) < 0 < trace["derivative"](b, r_b, stiffness),
            "strict endpoint signs")
    n = trace["SENDERS"] * 609
    response_change = r_b - r_a
    # Log-convex centered numerator and the two supporting tangents of log Z.
    variance_upper = (max(variance_a.upper(), variance_b.upper()) + n * response_change**2 / 4) * (
        n * (tilt(b) - tilt(a)) * response_change / 4).exp()
    curvature_lower = ball(trace["STIFFNESS"][0]) - (2 * arb.pi())**2 * variance_upper
    require(curvature_lower > ball(LOCAL_FLOOR), "strict local curvature floor")
    print(f"609 marks on {float(a)}–{float(b)} nanoturns, certified H'' floor {curvature_lower.str(16)}")


def square_root(value):
    with localcontext() as context:
        context.prec = 35
        return (Decimal(value.numerator) / value.denominator).sqrt()


def check_mass(norm):
    for curvature, upper_125, upper_130 in (
        (PUBLISHED_FLOOR, "5.822e-15", "6.055e-15"),
        (LOCAL_FLOOR, "5.366e-15", "5.581e-15"),
    ):
        mass_factor = curvature / norm
        # Squared rational bounds determine the verdict. Square roots display values.
        for mass, upper in ((125, upper_125), (130, upper_130)):
            coupling_sq = F(mass**2, M_KK**2) / mass_factor
            require(coupling_sq < F(upper)**2, f"outward coupling ceiling for {mass} GeV")
            y_sq, gut_sq = 36 * coupling_sq, 60 * coupling_sq
            if curvature == LOCAL_FLOOR and mass == 130:
                require(y_sq < F("3.349e-14")**2 and gut_sq < F("4.323e-14")**2,
                        "outward SM and GUT ceilings at one matching scale")
            print(f"H'' > {float(curvature):g}, m <= {mass} GeV"
                  f"  g_q < {upper} (cut {square_root(coupling_sq):.12E})"
                  f"  g_Y cut {square_root(y_sq):.12E}  g_1 cut {square_root(gut_sq):.12E}")

    kinetic_sq_floor = LOCAL_FLOOR * F(M_KK**4, 130**2)
    require(kinetic_sq_floor > F("5.068e30")**2, "outward kinetic floor")
    print("For m <= 130 GeV, f_d > 5.068e30 GeV")


def write_figure(path, norm):
    from matplotlib import pyplot as plt

    fig, ax = plt.subplots(figsize=(8.2, 4.7), layout="constrained")
    x = [0, 8]
    ax.axhspan(125, 130, color="#edbb5a", alpha=0.45, label="125–130 GeV target")
    for floor, color, style in (
        (PUBLISHED_FLOOR, "#607182", "--"),
        (LOCAL_FLOOR, "#00776c", "-"),
    ):
        y = [float(square_root(floor / norm)) * M_KK * point * 1e-15 for point in x]
        ax.plot(x, y, style, color=color, linewidth=2, label=rf"Mass floor, $H''>{float(floor):g}$")
    cut = float(square_root(F(130**2, M_KK**2) / (LOCAL_FLOOR / norm))) * 1e15
    ax.vlines(cut, 0, 130, color="#00776c", linewidth=1, linestyle=":")
    ax.plot(cut, 130, marker="o", color="#00776c", markerfacecolor="white")
    ax.annotate(f"130 GeV ceiling\n≈ {cut:.4f} × 10⁻¹⁵",
                xy=(cut, 130), xytext=(6.1, 79), fontsize=10,
                arrowprops={"arrowstyle": "->", "color": "#00776c"})
    ax.set(xlim=(0, 8), ylim=(0, 200), xlabel=r"Unit-charge coupling $g_q$  ($10^{-15}$)",
           ylabel="Tree-level mass (GeV)", title="M = 609 short-line Maxwell truncation")
    ax.set_axisbelow(True)
    ax.grid(alpha=0.18)
    ax.legend(loc="upper left", frameon=False)
    with plt.rc_context({"svg.hashsalt": "ch39-finite-routed-wilson-maxwell-mass"}):
        fig.savefig(path, format="svg", metadata={"Date": None})
    plt.close(fig)
    path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines()) + "\n")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--figure", type=Path, help="also generate the SVG plot using Matplotlib")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    norm = check_geometry()
    check_local_curvature()
    check_mass(norm)
    if args.figure:
        write_figure(args.figure, norm)


if __name__ == "__main__":
    main()
