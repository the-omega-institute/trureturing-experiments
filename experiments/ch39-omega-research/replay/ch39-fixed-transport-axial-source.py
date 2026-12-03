"""Recompute exact index codes, a GW contact check, and a 19-site determinant."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from flint import acb, acb_mat, arb, ctx


HERE = Path(__file__).resolve().parent
PINS = {
    "ch39-off-graph-instanton-certificate.json": "7352dd481a3e1366a5653db1cf43ced45993425fccfc37828e88ee733e09cc65",
    "ch39-same-zero-prime-transport-alias.json": "8ac62617a2e756cad998b86b9f7b3554ccd9e7100a44f0b07ecd1d719bf0b1b8",
    "ch39-rank-five-lattice-chiral-three-index.md": "434dbbdcb37b5d1e9264b16b61704f3d6a7d9e13830764d58d855d02e6edb2c4",
    "ch39-arc-relative-determinant.py": "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b",
    "第五壳边站关联的三种手征零模.md": "188d78652c6d5f0adf9bfb60a8d059b9d2ebcea4101a3b060e2d0919db71f8b8",
}
TOLERANCE = "1e-35"


def require(condition, *detail):
    if not condition:
        raise ArithmeticError(detail)


def agrees(value, expected):
    delta = value - expected
    require(delta.contains(0) and abs(delta) < arb(TOLERANCE), value, expected)


def diagonal(values):
    return acb_mat([[item if i == j else 0 for j in range(len(values))]
                    for i, item in enumerate(values)])


def exact_codes(inputs):
    bubbles = json.loads(inputs["ch39-off-graph-instanton-certificate.json"])
    reference = bubbles["background"]["reference_index"]
    count = bubbles["multi_bubble"]["guaranteed_bubble_count"]
    cap = bubbles["multi_bubble"]["energy_cap"]
    lower, upper = bubbles["multi_bubble"]["guaranteed_index_interval_inclusive"]
    require((reference, count, cap, lower, upper) == (3, 8, 82, -5, 11))
    alias = json.loads(inputs["ch39-same-zero-prime-transport-alias.json"])
    approximate = sorted((alias["reference_index"], *alias["competitor_indices"]))
    require(alias["first_clock_onset"] is None and alias["named_actual_hit"] is None)
    require(approximate == [0, 3, 6])
    exact = sorted((reference, *bubbles["multi_bubble"]["single_bubble_indices"]))
    signed = [-3, 0, 3]
    require(exact == [2, 3, 4])
    require(all(len({n % 4 for n in row}) == 3 for row in (exact, approximate, signed)))
    require([n % 9 for n in signed] == [6, 0, 3])
    require([n % 6 for n in (0, 3)] == [0, 3])
    require([n % 12 for n in (-3, 3)] == [9, 3])

    # Energy gives |I| < cap/(2 sqrt(5)). These comparisons are rational.
    require(20 * 18**2 < cap**2 < 20 * 19**2)
    intervals = ((range(lower, upper + 1), 17), (range(-18, 19), 37))
    for indices, period in intervals:
        require(len(indices) == len({n % period for n in indices}) == period)
        # sin(pi/N) > sin(31/(10 N)) >= this Taylor lower bound.
        x = Fraction(31, 10 * period)
        require(x - x**3 / 6 > Fraction(3, period))
        require(arb.pi() > arb(31) / 10)

    # Limit values for the two opposing real sources. Neighboring powers
    # below/above zero attain the same sup-norm separation.
    powers = [[str(Fraction(2)**n), str(Fraction(2)**(-n))] for n in signed]
    for n in range(-18, 18):
        distance = max(Fraction(2)**n, Fraction(2)**(-n-1))
        require(distance >= 1)
    require(max(Fraction(1, 2), 1) == 1 and 2 * (1 - Fraction(1, 3)) == 1 + Fraction(1, 3))

    # Published four-axis rank-five fluxes, ordered 12,13,14,23,24,34.
    fluxes = [(-1, 0, 0, 0, 0, 0), (0, -1, 0, 0, 0, -3),
              (1, 1, 0, 0, 0, 3), (-1, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0)]
    indices = [a*f - b*e + c*d for a, b, c, d, e, f in fluxes]
    require(indices == [0, 0, 3, 0, 0])
    rank = [2 * 13**4 - n for n in indices]
    require(rank == [57122, 57122, 57119, 57122, 57122])
    return {
        "quarter_turn": {
            "exact_2_3_4": [n % 4 for n in exact],
            "same_zero_0_3_6": [n % 4 for n in approximate],
            "signed_0_plus_minus_3_order_minus_zero_plus": [n % 4 for n in signed],
            "three_sector_1_1_1": [1, 1, 1],
        },
        "optimal_known_sign_codes": {
            "minus3_0_plus3_mod9": [6, 0, 3],
            "0_plus3_mod6": [0, 3],
            "minus3_plus3_mod12": [9, 3],
        },
        "off_graph_guaranteed_period": 17,
        "energy_cap_sufficient_period": 37,
        "two_opposite_real_sources_at_minus3_0_3": powers,
        "rank_five_block_indices": indices,
        "rank_five_positive_kernel_ranks": rank,
    }


def gw_check():
    chirality = diagonal([1] * 3 + [-1] * 3 + [1, -1])
    unit = diagonal([1] * 8)
    d = diagonal([0] * 3 + [2] * 3 + [arb(8) / 5] * 2)
    d[6, 7] = arb(4) / 5
    d[7, 6] = -arb(4) / 5
    contact = unit - d / 2
    for entry in chirality * d + d * chirality - d * chirality * d:
        agrees(entry, 0)
    phase = diagonal([acb(0, 1)] * 3 + [acb(0, -1)] * 3 + [acb(0, 1), acb(0, -1)])
    corrected_reference = (d + contact).det()
    agrees(corrected_reference, acb(arb(136) / 5))
    agrees((d + phase * contact).det() / corrected_reference, acb(0, -1))
    bare = (d + phase).det() / (d + unit).det()
    agrees(bare, acb(-arb(77) / 333, -arb(14) / 333))
    return {"contact_ratio": "-i", "bare_ratio": "(-77-14i)/333"}


def actual_shell(inputs):
    source = "ch39-arc-relative-determinant.py"
    geo = {"__name__": source}
    exec(compile(inputs[source], source, "exec"), geo)
    ctx.prec = 256
    ordinate_number = 11366
    phases = geo["phases"](acb.zeta_zero(ordinate_number).imag)
    clock = [(i, j, d, u) for i, j, d, u in geo["edges"] if d in (724, 804)]
    quiet = sorted(set(range(19)) - {site for i, j, _, _ in clock for site in (i, j)})
    require(len(clock) == 12 and len(quiet) == 10)
    original = geo["matrix"](0, phases)
    boundary = acb_mat(22, 19)
    for row, (i, j, d, unit) in enumerate(clock):
        boundary[row, i] = -1
        boundary[row, j] = unit * phases[d]
    for row, site in enumerate(quiet, start=12):
        for col in range(19):
            boundary[row, col] = original[site, col]
    adjoint = boundary.conjugate().transpose()
    imaginary = acb(0, 1)
    kernel = acb_mat(41, 41)
    for i in range(22):
        for j in range(19):
            kernel[i, 22+j] = imaginary * boundary[i, j]
            kernel[22+j, i] = imaginary * adjoint[j, i]
    determinants = {}
    for unit in (acb(1), imaginary, -imaginary, acb(2)):
        matrix = kernel + diagonal([unit] * 22 + [1 / unit] * 19)
        determinants[str(unit)] = matrix.det()
    baseline = determinants[str(acb(1))]
    require(baseline.real > 0 and baseline.imag.contains(0))
    gram = (diagonal([1] * 19) + adjoint * boundary).det()
    agrees(baseline / gram, 1)
    for unit in (imaginary, -imaginary, acb(2)):
        agrees(determinants[str(unit)] / baseline, unit**3)

    # Resolve the three C3 characters by a Fourier vector on each free orbit
    # and the fixed station vector in the trivial character. Then check the
    # determinant for a phase applied only to that character.
    sites = geo["sites"]
    rotation = [sites.index((y, z, x)) for x, y, z in sites]
    clock_pairs = [(i, j) for i, j, _, _ in clock]
    row_rotation = [clock_pairs.index((rotation[i], rotation[j])) for i, j in clock_pairs]
    row_rotation += [12 + quiet.index(rotation[i]) for i in quiet]
    require(all((boundary[row_rotation[i], rotation[j]] - boundary[i, j]).contains(0)
                for i in range(22) for j in range(19)))

    def fourier_columns(permutation, character):
        remaining = set(range(len(permutation)))
        columns = []
        while remaining:
            first = min(remaining)
            second = permutation[first]
            if first == second:
                remaining.remove(first)
                if character == 1:
                    columns.append([int(i == first) for i in range(len(permutation))])
                continue
            third = permutation[second]
            require(len({first, second, third}) == 3 and permutation[third] == first)
            remaining.difference_update((first, second, third))
            coefficients = {first: 1, second: character.conjugate(), third: character}
            columns.append([coefficients.get(i, 0) / arb(3).sqrt()
                            for i in range(len(permutation))])
        return acb_mat(columns).transpose()

    omega = acb(-arb(1) / 2, arb(3).sqrt() / 2)
    dimensions = []
    for character in (acb(1), omega, omega.conjugate()):
        left = fourier_columns(row_rotation, character)
        right = fourier_columns(rotation, character)
        block = left.conjugate().transpose() * boundary * right
        rows, columns = block.nrows(), block.ncols()
        dimensions.append([rows, columns])
        transformed = acb_mat(rows + columns, rows + columns)
        for i in range(rows):
            for j in range(columns):
                transformed[i, rows+j] = imaginary * block[i, j]
                transformed[rows+j, i] = imaginary * block[i, j].conjugate()
        sector_base = (transformed + diagonal([1] * (rows + columns))).det()
        require(sector_base.real > 0 and sector_base.imag.contains(0))
        numerator = (transformed + diagonal([imaginary] * rows + [-imaginary] * columns)).det()
        agrees(numerator / sector_base, imaginary)
    require(dimensions == [[8, 7], [7, 6], [7, 6]])
    return {
        "zeta_ordinate_number": ordinate_number,
        "shape": [22, 19],
        "character_shapes": dimensions,
        "direct_ratios_at_i_minus_i_2": ["-i", "i", "8"],
        "quarter_turn_applied_to_one_character": ["i", "i", "i"],
        "absolute_residual_bound": TOLERANCE,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="read the pinned inputs from the replay ZIP")
    args = parser.parse_args()
    if args.archive:
        with ZipFile(args.archive) as replay:
            inputs = {name: replay.read(name) for name in PINS}
    else:
        inputs = {name: (HERE / name).read_bytes() for name in PINS}
    for name, expected in PINS.items():
        require(sha256(inputs[name]).hexdigest() == expected, name)
    ctx.prec = 256
    print(json.dumps({"exact_codes": exact_codes(inputs), "finite_gw": gw_check(),
                      "actual_shell": actual_shell(inputs)}, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
