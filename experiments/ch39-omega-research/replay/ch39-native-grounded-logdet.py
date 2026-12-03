"""Uniform, massless grounded magnetic determinant at the 105-winding target.

Run with python-flint 0.9.0. All interval comparisons use Arb/Acb.
Geometry and target conventions are reconstructed from the fixed source pin.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path
from runpy import run_path
import json

from flint import acb, acb_mat, arb, ctx

PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
SOURCE_HASHES = {
    "ch39-shell-clock-holonomy.py": "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    "ch39-height-independent-flavor-vacuum.py": "37b60842538835134a5c4179b6929876e99590d5714c2cb5f6c86f4ba7e35a17",
    "ch39-mincut-reference-ckm-action.py": "adb9fd645c86cf1efd6dc2d54f06dd8c1ff409ab760a5907d7804bea5feed5b5",
    "ch39-chiral-neutral-flavor-phase.py": "891e3439f4b50c84180c2c351ab48601f9fc9692e9c203252cc10ae4c820ba12",
    "ch39-arc-relative-determinant.py": "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b",
    "ch39-shell-clock-ckm-blocks.py": "dbee5ab11587f4704a6c68373a4d764caefa818ddc5a5634c8b5a1bdf99a3dc7",
}
R = 867
POLE = (17, 17, 17)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def determinant(x, y, z):
    return sum(x[i]*(y[(i+1)%3]*z[(i+2)%3]-y[(i+2)%3]*z[(i+1)%3])
               for i in range(3))


def primitive(u, v):
    divisor = gcd(u, v)
    return u//divisor, v//divisor


def multiply(left, right):
    u, v = left
    a, b = right
    return primitive(u*a-3*v*b, u*b+v*a)


def unit(pair):
    u, v = pair
    return acb(u, arb(3).sqrt()*v)/arb(u*u+3*v*v).sqrt()


def geometry():
    first = sorted(set(permutations((1, 5, 29)))) + sorted(set(permutations((13, 13, 23))))
    sites = first + sorted(v for v in product(range(30), repeat=3)
                           if dot(v, v) == R and v not in first)
    edges = {}
    for i, j in combinations(range(len(sites)), 2):
        x, y = sites[i], sites[j]
        length = 2*(R-dot(x, y))
        if length > 804:
            continue
        u = R*(R+dot(POLE, x)+dot(x, y)+dot(y, POLE))
        v = -17*determinant(POLE, x, y)
        if length == 200:
            u, v = -u, -v
        a, b = int(length == 724), int(length == 804)
        u, v = primitive(u, v)
        edges[i, j] = a, b, (u, v)
        edges[j, i] = -a, -b, (u, -v)
    pole = sites.index(POLE)
    keep = [i for i in range(len(sites)) if i != pole]
    require(len(sites) == 19 and len(edges) == 270, "source graph size")
    require(all((pole, i) in edges and edges[pole, i] == (0, 0, (1, 0))
                for i in keep), "unit pole edges")
    # Exchange Cartesian coordinates 2 and 3. The original signed clock
    # addresses are preserved, while the Berry factor is conjugated.
    reflection = [sites.index((v[0], v[2], v[1])) for v in sites]
    require(reflection[pole] == pole, "reflection fixes ground")
    require(all(edges[reflection[i], reflection[j]] == (a, b, (u, -v))
                for (i, j), (a, b, (u, v)) in edges.items()), "reflection identity")
    return sites, edges, pole, keep, reflection


def target(sites, edges):
    # Reconstruct singlet_at and reference_angles from the fixed source.
    phases = []
    for i, j, k in combinations(range(len(sites)), 3):
        path = ((i, j), (j, k), (k, i))
        if not all(e in edges for e in path):
            continue
        chords = sorted(2*(R-dot(sites[u], sites[v])) for u, v in path)
        if chords != [32, 724, 804]:
            continue
        a = b = 0
        z = (1, 0)
        for edge in path:
            m, n, g = edges[edge]
            a, b, z = a+m, b+n, multiply(z, g)
        require((a, b) in ((1, -1), (-1, 1)), "difference-clock triangle")
        u, v = z
        phases.append((u, a*v))
    require(len(phases) == 6, "reference face count")
    conjugates = Counter((u, -v) for u, v in phases)
    require(Counter(phases) == conjugates, "exact cancellation of sine coefficient")
    amplitude = sum(unit(z).real for z in phases)/6
    require(amplitude > 0, "reference cosine amplitude")
    height = acb.zeta_zero(11661).imag
    gap = height*((1-arb(724)/(2*R)).acos()-(1-arb(804)/(2*R)).acos())
    reference = amplitude*gap.cos()
    angle = -(reference/amplitude).acos()
    require(arb("-.14965576381078") < angle < arb("-.14965576381076"),
            "source reference-angle branch")
    x = arb("-.01046")
    return x, x-angle, angle, height, phases


def jet(edges, keep, q, x, y):
    n = len(keep)
    H = acb_mat(n, n)
    dx, dy, dxx, dxy, dyy = [acb_mat(n, n) for _ in range(5)]
    for i, site_i in enumerate(keep):
        # Count ALL incident edges, including the removed pole edge.
        H[i, i] = sum(u == site_i for u, v in edges)
        for j, site_j in enumerate(keep[i+1:], i+1):
            if (site_i, site_j) not in edges:
                continue
            a, b, g = edges[site_i, site_j]
            value = -(unit(g)*acb(0, a*x+b*y).exp())**q
            factors = (1, acb(0, q*a), acb(0, q*b),
                       -(q*a)**2, -q*q*a*b, -(q*b)**2)
            for matrix, factor in zip((H, dx, dy, dxx, dxy, dyy), factors, strict=True):
                matrix[i, j] = value*factor
                matrix[j, i] = matrix[i, j].conjugate()
    det = H.det()
    require(det.imag.contains(0) and det.real > 0, "positive determinant enclosure")
    inv = H.inv()
    X, Y = inv*dx, inv*dy
    derivatives = [X.trace(), Y.trace(),
                   (inv*dxx-X*X).trace(), (inv*dxy-X*Y).trace(),
                   (inv*dyy-Y*Y).trace()]
    require(all(z.imag.contains(0) for z in derivatives), "real derivatives")
    return det.real.log(), [z.real for z in derivatives]


def crosscheck_frozen(root, sites, edges, angle):
    for name, digest in SOURCE_HASHES.items():
        require(sha256((root/name).read_bytes()).hexdigest() == digest,
                "frozen source hash: " + name)
    shell = run_path(str(root/"ch39-shell-clock-holonomy.py"))
    original_sites, original_edges, _ = shell["build"]()
    require(sites == original_sites and edges == original_edges, "frozen integer graph")
    flavor = run_path(str(root/"ch39-chiral-neutral-flavor-phase.py"))
    reference = run_path(str(root/"ch39-mincut-reference-ckm-action.py"))
    ctx.prec = 256
    original_angle = reference["reference_angles"](flavor)[0]
    require(angle.overlaps(original_angle), "frozen reference angle")
    # Original increasing-address Hermitian matrix entries use the same
    # unit Berry factor and the positive clock phase on that entry.
    for i, j, chord, berry in flavor["geom"]["edges"]:
        a, b, g = edges[i, j]
        require((a, b) == (int(chord == 724), int(chord == 804)),
                "original clock convention")
        require((unit(g)-berry).contains(0), "original Berry convention")
    return True


def verify(frozen_root=None):
    ctx.prec = 256
    sites, edges, pole, keep, reflection = geometry()
    x, y, reference_angle, height, phases = target(sites, edges)
    if frozen_root is not None:
        crosscheck_frozen(frozen_root, sites, edges, reference_angle)
    data = {}
    jets = {}
    bounds = {
        2: (("-.072838", "-.072837"), (".240879", ".240881")),
        -4: (("-.223211", "-.223210"), (".753746", ".753747")),
    }
    for q in (2, -4):
        S, derivatives = jet(edges, keep, q, x, y)
        jets[q] = derivatives
        for derivative, (lower, upper) in zip(derivatives[:2], bounds[q], strict=True):
            require(arb(lower) < derivative < arb(upper), "strict derivative interval")
        require(derivatives[2] > 0 and derivatives[2]*derivatives[4] > derivatives[3]**2,
                "positive definite Hessian at target")
        data[str(q)] = {"logdet": S.str(22),
                        "certified_gradient_bounds": bounds[q],
                        "gradient": [v.str(22) for v in derivatives[:2]],
                        "hessian_xx_xy_yy": [v.str(22) for v in derivatives[2:]]}
    joint = [a+b for a, b in zip(jets[2], jets[-4], strict=True)]
    require(joint[0] < 0 < joint[1], "joint gradient")
    return {
        "source_pin": PIN,
        "source_sha256": SOURCE_HASHES,
        "frozen_source_crosschecked": frozen_root is not None,
        "separation": {"direction": [0, -1], "upper_bounds": ["-.240879", "-.753746"]},
        "precision_bits": ctx.prec,
        "pole_index": pole,
        "pole_degree": len(keep),
        "reference_zero_index": 11661,
        "reference_zero_height": height.str(22),
        "reference_angle": reference_angle.str(22),
        "target": [x.str(22), y.str(22)],
        "reference_face_numerators": phases,
        "reflection_permutation": reflection,
        "charges": data,
        "joint_gradient": [v.str(22) for v in joint[:2]],
        "joint_hessian_xx_xy_yy": [v.str(22) for v in joint[2:]],
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--frozen-replay", type=Path,
                        help="cross-check the six source files extracted from the fixed pin")
    args = parser.parse_args()
    print(json.dumps(verify(args.frozen_replay), indent=2))
