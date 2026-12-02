#!/usr/bin/env python3
"""Certify the CKM box and regenerate the three-character obstruction figure."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from flint import acb, arb, ctx
from sympy import I, Matrix, eye, simplify, symbols, zeros


FLAVORS = ("u", "c", "t")
COLUMNS = ("d", "s", "b")
PAIRS = tuple(combinations(range(3), 2))

# Table 2, 1 TeV, arXiv:2510.01312v2. The four marginals are in radians.
PARAMETERS = (
    ("0.22622", "0.22786"),
    ("0.04233", "0.04317"),
    ("0.00369", "0.00385"),
    ("1.116", "1.162"),
)
MODULI = (
    (("0.97414481", "0.97451456"), ("0.22429378", "0.22589183"), ("0.00368999", "0.00385000")),
    (("0.22414380", "0.22576219"), ("0.97322789", "0.97363438"), ("0.04231704", "0.04315630")),
    (("0.00847304", "0.00900718"), ("0.04155301", "0.04244620"), ("0.99906091", "0.99909742")),
)
# Strict decimal lower bounds for the spectral residual divided by the column gap.
FACTORS = (
    ("0.89803527", "0.89726675", "0.05438048"),
    ("0.99765047", "0.25503638", "0.99995434"),
    ("0.30070806", "0.99102920", "0.99627383"),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exact_checks():
    reversal = Matrix([[0, 0, 1], [0, 1, 0], [1, 0, 0]])

    def reverse_conjugate(matrix):
        return reversal * matrix.conjugate() * reversal

    x, y, z, eigenvalue = symbols("x y z lambda", real=True)
    link = y + I * z
    odd = Matrix([[x, link, 0], [link.conjugate(), 0, -link],
                  [0, -link.conjugate(), -x]])
    require(reverse_conjugate(odd) == -odd, "odd coordinate form")
    polynomial = odd.charpoly("lambda")
    characteristic = polynomial.as_expr().subs(polynomial.gen, eigenvalue)
    require(simplify(characteristic - eigenvalue *
                     (eigenvalue**2 - x**2 - 2 * y**2 - 2 * z**2)) == 0,
            "operator norm from the odd characteristic polynomial")

    # Two fixed-by-T columns, with an imaginary off-diagonal coherence.
    directions = Matrix([[1, -1], [1, 1], [1, -1]])
    kernel = Matrix([[2, I], [-I, 2]])
    coherent = directions * kernel * directions.H / 3
    common_null = Matrix([1, 0, -1])
    require(kernel.eigenvals() == {1: 1, 3: 1}, "positive coherent kernel")
    require(coherent.rank() == 2 and coherent * common_null == zeros(3, 1)
            and reverse_conjugate(coherent) != coherent, "T-odd coherence with an equal-modulus null line")

    distinct = Matrix([[1, 1, 1], [1, -1, I], [1, 1, -1]])
    target = Matrix([[2, I, 0], [-I, 2, 0], [0, 0, 5]])
    inverse = distinct.inv()
    fitted = inverse * target * inverse.H
    require((distinct * fitted * distinct.H - target).applyfunc(simplify) == zeros(3),
            "three-direction congruence interpolation")

    vector = Matrix([3, 0, 4]) / 5
    projector = vector * vector.H
    residual = projector - reverse_conjugate(projector)
    require((25 * residual).eigenvals() == {7: 1, -7: 1, 0: 1},
            "sharp residual for a simple line with unit spectral gap")
    require(vector.dot(reversal * vector) == 1 - (vector[0] - vector[2])**2,
            "sharp modulus bound on the antiunitary overlap")
    require(projector + eye(3) != reverse_conjugate(projector + eye(3)),
            "a positive scalar shift preserves the residual")


def certify():
    ctx.prec, ctx.threads = 192, 1
    angle12, angle23, angle13, phase = (arb(lo).union(arb(hi)) for lo, hi in PARAMETERS)
    s12, c12 = angle12.sin_cos()
    s23, c23 = angle23.sin_cos()
    s13, c13 = angle13.sin_cos()
    rotation = acb(0, phase).exp()
    matrix = (
        (c12 * c13, s12 * c13, s13),
        (abs(s12 * c23 + c12 * s23 * s13 * rotation),
         abs(c12 * c23 - s12 * s23 * s13 * rotation), s23 * c13),
        (abs(s12 * s23 - c12 * c23 * s13 * rotation),
         abs(c12 * s23 + s12 * c23 * s13 * rotation), c23 * c13),
    )
    for row, (values, limits) in enumerate(zip(matrix, MODULI, strict=True)):
        for column, (value, (lo, hi)) in enumerate(zip(values, limits, strict=True)):
            label = FLAVORS[row] + COLUMNS[column]
            require(arb(lo) < value < arb(hi), f"strict enclosure for |V_{label}|")
            print(f"|V_{label}| in ({lo}, {hi})")

    jarlskog = s12 * c12 * s23 * c23 * s13 * c13**2 * phase.sin()
    require(arb("0.00003057690") < jarlskog < arb("0.00003353204"),
            "strict positive Jarlskog interval")
    print("J in (0.00003057690, 0.00003353204)")

    gaps = []
    for (left, right), factors in zip(PAIRS, FACTORS, strict=True):
        separation = []
        for first, second, factor in zip(MODULI[left], MODULI[right], factors, strict=True):
            lo1, hi1 = map(Fraction, first)
            lo2, hi2 = map(Fraction, second)
            gap = max(lo1 - hi2, lo2 - hi1)
            lower = Fraction(factor)
            require(0 < gap < 1 and 0 < lower and lower**2 < gap**2 * (2 - gap**2),
                    "strict spectral factor proved with rational arithmetic")
            separation.append(gap)
        pair = FLAVORS[left] + FLAVORS[right]
        print(f"{pair}: separations {[f'{float(gap):.8f}' for gap in separation]}, "
              f"max modulus error > {float(max(separation) / 2):.9f}, "
              f"residual factors {factors}")
        gaps.append(tuple(separation))

    free = min(map(max, gaps)) / 2
    require(free > Fraction("0.37"), "all equal-row assignments excluded")
    print(f"arbitrary pair: max modulus error > {float(free):.9f}")
    print(f"arbitrary pair, d column only: error > {float(min(row[0] for row in gaps) / 2):.9f}")
    print(f"fixed u/t pair: max modulus error > {float(max(gaps[1]) / 2):.9f}")
    fixed_factor, free_factor = (max(FACTORS[1], key=Fraction),
                                 min((max(row, key=Fraction) for row in FACTORS), key=Fraction))
    print(f"global gap factors: fixed > {fixed_factor}, arbitrary > {free_factor}")
    return gaps


def draw_figure(gaps, path):
    import matplotlib

    matplotlib.use("svg")
    matplotlib.rcParams.update({"svg.hashsalt": "ch39-ckm", "svg.fonttype": "none"})
    import matplotlib.pyplot as plt

    colors = ("#22649c", "#a74e26", "#237869")
    fig, (moduli, bounds) = plt.subplots(
        1, 2, figsize=(9.5, 3.7), gridspec_kw={"width_ratios": (1.1, 1)})
    fig.subplots_adjust(left=0.10, right=0.95, bottom=0.18, top=0.78, wspace=0.49)
    fig.suptitle("Equal-modulus rows in the 1 TeV CKM box", x=0.10, y=0.95,
                 ha="left", fontsize=15, fontweight="bold")
    moduli.set_title("Certified reference moduli", loc="left", fontsize=11)
    for row, (name, color) in enumerate(zip(FLAVORS, colors, strict=True)):
        for column, (lo, hi) in enumerate(MODULI[row]):
            center = (float(lo) + float(hi)) / 2
            moduli.errorbar(center, 2 - column + (1 - row) * 0.19,
                            xerr=(float(hi) - float(lo)) / 2, color=color,
                            fmt="o", markersize=4.5, capsize=3,
                            label=name if column == 0 else None)
    moduli.set_yticks((2, 1, 0), COLUMNS)
    moduli.set_ylim(-0.5, 2.5)
    moduli.set_xlim(-0.037, 1.037)
    moduli.set_xlabel("CKM entry modulus")
    moduli.legend(loc="upper center", bbox_to_anchor=(0.54, 0.98), ncol=3,
                  fontsize=8, frameon=False, columnspacing=0.85, handletextpad=0.15)

    bounds.set_title("Lower bounds from equal rows", loc="left", fontsize=11)
    for rank, (pair, entries) in enumerate(zip(PAIRS, gaps, strict=True)):
        column = max(range(3), key=entries.__getitem__)
        value = float(entries[column] / 2)
        bounds.barh(2 - rank, value, height=0.48, color="#22649c" if rank == 0 else "#52647a", zorder=3)
        bounds.text(value - 0.012, 2 - rank, f"{value:.9f}", color="white",
                    ha="right", va="center", fontsize=9, fontweight="bold")
        names = " / ".join(FLAVORS[row] for row in pair)
        bounds.text(-0.020, 2 - rank, names, ha="right", va="center", fontsize=9)
        bounds.text(value + 0.009, 2 - rank, COLUMNS[column], color="#394052",
                    va="center", fontsize=9)
    bounds.set_yticks(())
    bounds.set_ylim(-0.55, 2.55)
    bounds.set_xlim(0, 0.55)
    bounds.set_xlabel("Maximum single-entry modulus error")
    for panel in (moduli, bounds):
        panel.set_axisbelow(True)
        panel.grid(axis="x", color="#e0e4ea", linewidth=0.8)
        panel.spines[["top", "right", "left"]].set_visible(False)
        panel.spines["bottom"].set_color("#c3cad4")
        panel.tick_params(length=0, pad=5)
    fig.savefig(path, metadata={"Date": None})
    plt.close(fig)
    lines = path.read_text(encoding="utf-8").splitlines()
    path.write_text("\n".join(line.rstrip() for line in lines) + "\n", encoding="utf-8")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--figure", type=Path, help="generate a research SVG with Matplotlib")
    args = parser.parse_args()
    exact_checks()
    gaps = certify()
    if args.figure is not None:
        draw_figure(gaps, args.figure)


if __name__ == "__main__":
    main()
