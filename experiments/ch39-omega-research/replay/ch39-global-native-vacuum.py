"""Recompute the full-torus certificate for the grounded Berry determinant."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx, fmpz

HERE = Path(__file__).resolve().parent
PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
GEOMETRY_SHA256 = "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"
CHARGES = (1, 2, 3, 4, 6)
MODES = [(a, b) for a, b in product(range(-3, 4), repeat=2)
         if (a > 0 or (a == 0 and b > 0)) and abs(a + b) <= 3]


def require(condition, label):
    if not condition:
        raise ValueError(label)


def shell():
    path = HERE / "ch39-shell-clock-holonomy.py"
    require(sha256(path.read_bytes()).hexdigest() == GEOMETRY_SHA256, "geometry hash")
    source = run_path(str(path))
    sites, directed, _ = source["build"]()
    pole = sites.index(source["POLE"])
    keep = [i for i in range(len(sites)) if i != pole]
    edges = [(i, j, a, b, u, v)
             for (i, j), (a, b, (u, v)) in directed.items() if i < j]
    require(len(sites) == 19 and len(edges) == 135, "shell size")
    require(all(directed.get((pole, i)) == (0, 0, (1, 0)) for i in keep), "pole spokes")
    clock_edges = [(i, j, a, b) for i, j, a, b, _, _ in edges if a or b]
    require({j for _, j, _, _ in clock_edges} == {6, 7, 8}, "clock columns")
    require(Counter((a, b) for _, _, a, b in clock_edges) == {(1, 0): 6, (0, 1): 6},
            "clock addresses")
    mirror = [sites.index((y, x, z)) for x, y, z in sites]
    require(mirror[pole] == pole and all(
        directed[mirror[i], mirror[j]] == (a, b, (u, -v))
        for (i, j), (a, b, (u, v)) in directed.items()
    ), "clock-preserving Berry reflection")
    reached = {keep[0]}
    for _ in keep:
        reached |= {j for (i, j), (a, b, _) in directed.items()
                    if i in reached and j != pole and (a, b) == (0, 0)}
    require(reached == set(keep), "unclocked interior connectivity")
    address, (u, v) = source["transport"]((0, 2, 6, 0), directed)
    require(address == (0, 0) and (u, v) == (20451, -308)
            and (2 * u)**2 % (u*u + 3*v*v) != 0, "unclocked Berry holonomy")
    faces = Counter()
    for i, j, k in combinations(range(len(sites)), 3):
        chords = sorted(2 * (source["R"] - source["dot"](sites[m], sites[n]))
                        for m, n in ((i, j), (j, k), (k, i)))
        if chords == [32, 724, 804]:
            (a, b), (u, v) = source["transport"]((i, j, k, i), directed)
            require((a, b) in ((1, -1), (-1, 1)), "reference face address")
            faces[u, a * v] += 1
    require(faces == {(816, 23): 3, (816, -23): 3}, "reference face phases")
    return keep, edges


def determinant(keep, edges, charge):
    """Accumulate edge quadratic forms with the pole value set to zero."""
    index = {site: i for i, site in enumerate(keep)}
    size = len(keep)
    base = acb_mat(size, size)
    clocks = {}
    sqrt3 = arb(3).sqrt()
    for i, j, a, b, u, v in edges:
        for endpoint in (i, j):
            if endpoint in index:
                row = index[endpoint]
                base[row, row] += 1
        if i not in index or j not in index:
            continue
        row, col = index[i], index[j]
        unit = acb(u, sqrt3 * v) / arb(u*u + 3*v*v).sqrt()
        entry = -unit**charge
        if a or b:
            clocks[row, col] = (a, b, entry)
        else:
            base[row, col], base[col, row] = entry, entry.conjugate()

    normalization = 19**size

    def evaluate(z, w):
        matrix = acb_mat(base)
        for (row, col), (a, b, entry) in clocks.items():
            value = entry * z**a * w**b
            matrix[row, col], matrix[col, row] = value, value.conjugate()
        value = matrix.det()
        require(value.real > 0 and value.imag.contains(0), "grounded determinant positivity")
        return value.real / normalization

    return evaluate


def coefficients(evaluate, order):
    """Project onto real cosines with the exact alias-free grid identity."""
    require(order >= 7, "DFT order")
    spacing = 2 * arb.pi() / order
    roots = [acb(0, spacing * j).exp() for j in range(order)]
    samples = [(j, k, evaluate(roots[j], roots[k]))
               for j, k in product(range(order), repeat=2)]
    total = sum(value for _, _, value in samples)
    cosines = [(spacing * j).cos() for j in range(order)]
    bounds = {
        (a, b): 2 * sum(value * cosines[(a*j + b*k) % order]
                        for j, k, value in samples) / total
        for a, b in MODES
    }
    return total / order**2, bounds


def axis_bounds(bounds):
    dx, dy = -bounds[1, 0], -bounds[0, 1]
    for (a, b), value in bounds.items():
        positive_part = value.max(arb(0)) * (abs(a) + abs(b))
        dx -= positive_part * abs(a)
        dy -= positive_part * abs(b)
    require(dx > arb(77) / 1000 and dy > arb(78) / 1000, "positive full-torus gap")
    return dx, dy


def reference():
    """Verify the integer inputs of the height argument and the reference angle."""
    chords = (244, 724, 804)
    factors = {d: dict(fmpz(d * (3468 - d)).factor()) for d in chords}
    square_classes = {d: [int(p) for p, e in factors[d].items() if e % 2] for d in chords}
    require(square_classes == {244: [2, 13, 31, 61], 724: [2, 7, 181],
                               804: [2, 3, 37, 67]}, "independent square classes")
    traces = {d: 2 * (1734 - d) for d in chords}
    require(all(n % 1734 for n in traces.values()), "nonintegral root traces")
    height = acb.zeta_zero(11661).imag
    theta = {d: (1 - arb(d) / 1734).acos() for d in chords}
    delta = (height * (theta[724] - theta[804])).cos().acos()
    require(arb(".14965576381076") < delta < arb(".14965576381078"), "reference arc")
    return height, delta, square_classes


def verify():
    ctx.prec, ctx.threads = 192, 1
    require(len(MODES) == 18, "cosine mode count")
    keep, edges = shell()
    height, delta, square_classes = reference()
    charges = {}
    for charge in CHARGES:
        evaluate = determinant(keep, edges, charge)
        mean, bounds = coefficients(evaluate, 11)
        comparison_mean, comparison = coefficients(evaluate, 7)
        require(mean.overlaps(comparison_mean) and all(
            value.overlaps(comparison[mode]) for mode, value in bounds.items()
        ), f"q={charge} grid agreement")
        dx, dy = axis_bounds(bounds)
        normalized_minimum = 1 + sum(bounds.values())
        origin = evaluate(acb(1), acb(1))
        require((mean * normalized_minimum).overlaps(origin), f"q={charge} origin")
        reference_gap = (1 + dx.min(dy) * (1 - (charge * delta).cos())
                         / (2 * normalized_minimum)).log()
        require(reference_gap > 0, f"q={charge} separation of the full reference locus")
        charges[str(charge)] = {
            "mean_determinant": mean.str(27),
            "normalized_cosine_coefficients": {
                f"{a},{b}": value.str(27) for (a, b), value in bounds.items()
            },
            "axis_gap_coefficients": [value.str(24) for value in (dx, dy)],
            "log_minimum_H_over_19": origin.log().str(26),
            "lower_bound_on_log_excess_at_reference_difference": reference_gap.str(24),
        }
    return {
        "geometry_commit": PIN,
        "geometry_sha256": GEOMETRY_SHA256,
        "precision_bits": ctx.prec,
        "dft_orders": [7, 11],
        "charges": charges,
        "reference_ordinate_index": 11661,
        "reference_ordinate": height.str(30),
        "reference_difference_radians": delta.str(26),
        "height_radical_square_classes": {str(d): primes for d, primes in square_classes.items()},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare with the published balls")
    options = parser.parse_args()
    result = verify()
    if options.check:
        published = json.loads(Path(__file__).with_suffix(".json").read_text(encoding="utf-8"))
        require(result == published, "published certificate differs from recomputation")
        print("Verified 18 cosine modes in each of 5 sectors; both DFT grids agree.")
    else:
        print(json.dumps(result, indent=2))
