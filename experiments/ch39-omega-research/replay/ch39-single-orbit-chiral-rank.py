"""Replay the fixed shell contact, one-hop zero witness, and Gaussian checks."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx
from sympy import I, Matrix, diag, expand, eye, simplify, sqrt, symbols, zeros

MODEL = "7badc8183762647835a77b384e02cd71df8c2822"
GRAPH = "ch39-shell-clock-holonomy.py"
GRAPH_SHA256 = "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"
BANDS = (11, 17, 19)
ORBIT = (6, 7, 8)
OMEGA = (-1 + I * sqrt(3)) / 2
SCALE = 10**12


def shell():
    graph = Path(__file__).with_name(GRAPH)
    if sha256(graph.read_bytes()).hexdigest() != GRAPH_SHA256:
        raise ValueError("Pinned graph SHA-256 mismatch")
    source = run_path(str(graph))
    sites, edges, _ = source["build"]()
    assert len(sites) == 19 and len(edges) == 270
    live = [i for i, site in enumerate(sites) if site != source["POLE"]]
    ground = {i: j for j, i in enumerate(live)}
    image = [sites.index((y, z, x)) for x, y, z in sites]
    assert tuple(ground[image[live[i]]] for i in ORBIT) == (7, 8, 6)
    assert all(edges.get((image[i], image[j])) == edges.get((i, j))
               for i, j in product(range(19), repeat=2))
    basis = eye(18)
    rotation = Matrix.hstack(*(basis[:, ground[image[i]]] for i in live))
    character_sum = sum((expand(OMEGA**(-k % 3)) * rotation**k
                         for k in range(3)), zeros(18))
    profiles = {
        11: character_sum * (basis[:, 0] - basis[:, 2]),
        17: character_sum * (basis[:, 9] - basis[:, 10]),
        19: character_sum * basis[:, 6],
    }
    degree = Counter(i for i, _ in edges)
    laplacian = Matrix([[degree[i] if i == j else -int((i, j) in edges)
                         for j in live] for i in live])
    x = profiles[19]
    y = Matrix([-5 if i in ORBIT else 1 for i in live])
    for p, f in profiles.items():
        assert (rotation * f - OMEGA * f).applyfunc(expand) == zeros(18, 1)
        assert (laplacian * f - p * f).applyfunc(expand) == zeros(18, 1)
        assert tuple(f[i] for i in ORBIT) == tuple(x[i] if p == 19 else 0 for i in ORBIT)
    assert rotation * y == y and laplacian * y == 19 * y
    assert tuple(x[i] for i in ORBIT) == (1, OMEGA.conjugate(), OMEGA)
    grounded_edges = {(ground[i], ground[j]): edge for (i, j), edge in edges.items()
                      if i in ground and j in ground}
    return [sites[i] for i in live], grounded_edges, profiles, y


def point_contact(weight, profiles):
    return Matrix([[expand(sum(w * u * v for w, u, v in zip(weight, left, right)))
                    for right in profiles.values()] for left in profiles.values()])


def contact_checks(profiles, y):
    x = profiles[19]
    h = x.conjugate()
    up = [expand(a.conjugate() * b * c) for a, b, c in zip(x, y, h)]
    down = [expand(b * c.conjugate()) for b, c in zip(y, h)]
    assert up == down == [-5 * value for value in x]
    assert point_contact(up, profiles) == diag(0, 0, -15)
    extra = [point_contact([value.conjugate()**2 for value in profiles[p]], profiles)
             for p in (11, 17)]
    combined = point_contact(up, profiles) + sum(extra, zeros(3))
    assert combined == diag(6, 6, -15)
    return {
        "undressed_up_down_and_charged_lepton_diagonal": [0, 0, -15],
        "two_additional_geometric_weights_give_diagonal": [6, 6, -15],
    }


def outward_box(value):
    lower = (SCALE * value).lower().floor().unique_fmpz()
    upper = (SCALE * value).upper().ceil().unique_fmpz()
    assert lower is not None and upper is not None
    return [int(lower), int(upper)]


def magnetic_witness(sites, edges, profiles):
    ctx.prec = 192
    zero = acb.zeta_zero(1)
    assert zero.real == arb(1) / 2
    gamma = zero.imag
    assert arb(14) < gamma < arb(15)
    assert arb(14).zeta_nzeros() == 0 and arb(15).zeta_nzeros() == 1
    theta = {d: (1 - arb(d) / 1734).acos() for d in (244, 724, 804)}
    clock_u = acb(0, (theta[724] - theta[244]) * gamma).exp()
    clock_v = acb(0, (theta[804] - theta[244]) * gamma).exp()
    root = arb(3).sqrt()
    omega = acb(-1, root) / 2
    exact_roots = (1, OMEGA, OMEGA.conjugate())
    ball_roots = (acb(1), omega, omega.conjugate())
    amplitude = {sign * a: sign * b for sign, (a, b) in
                 product((1, -1), zip(exact_roots, ball_roots))}
    amplitude[0] = acb(0)
    coefficients = {}
    contacts = {}
    for p, profile in profiles.items():
        sums = defaultdict(lambda: 0)
        transported = {}
        for dst in ORBIT:
            value = acb(0)
            for src, f in enumerate(profile):
                if not f or (src, dst) not in edges:
                    continue
                a, b, (u, v) = edges[src, dst]
                norm_squared = u*u + 3*v*v
                value += amplitude[f] * acb(u, root*v) / arb(norm_squared).sqrt() * clock_u**a * clock_v**b
                if dst == ORBIT[0]:
                    sums[a, b] += f * (u + I * sqrt(3)*v) / sqrt(norm_squared)
            transported[dst] = value
        terms = {key: simplify(value) for key, value in sorted(sums.items())}
        coefficients[str(p)] = [
            {"U_V_powers": [a, b], "coefficient": str(value)}
            for (a, b), value in terms.items() if value
        ]
        # Evaluate the original site sum independently of the rank-one formula.
        x = profiles[19]
        direct = -5 * sum(transported[i] * amplitude[x[i]]**2 for i in ORBIT)
        reduced = -15 * transported[ORBIT[0]]
        assert (direct - reduced).contains(0)
        contacts[str(p)] = {
            "real": outward_box(direct.real),
            "imag": outward_box(direct.imag),
        }
        if p == 11:
            expected = {
                (0, 0): -2 * I / sqrt(17329),
                (0, 1): -67 * I / sqrt(1591),
                (1, 0): 29 * I / sqrt(301),
            }
            assert terms == expected
            assert not direct.contains(0)
    return {
        "zero_index_counted_with_multiplicity": 1,
        "zero_count_at_14_and_15": [0, 1],
        "box_denominator": SCALE,
        "gamma_box": outward_box(gamma),
        "orbit_coordinates": [sites[i] for i in ORBIT],
        "H_f_p_at_site_6_Laurent_coefficients": coefficients,
        "Y_row_p_column_19_with_H_on_row_leg_and_identity_on_column_leg": contacts,
        "other_two_columns_exactly_zero": True,
        "rank": 1,
    }


def schur(kernel, light, heavy):
    return (kernel.extract(light, light) - kernel.extract(light, heavy)
            * kernel.extract(heavy, heavy).inv() * kernel.extract(heavy, light))


def gaussian_checks():
    # Two light and one heavy coordinate on each side, at a fixed parameter.
    left = Matrix([[8, 1, 2], [1, 7, 1], [2, 1, 4]])
    right = Matrix([[10, 2, 1], [2, 6, 3], [1, 3, 5]])
    u = Matrix([2, 3, 1])
    v = Matrix([[3, 1, 2]])
    g = 2
    kernel = left.row_join(g * u * v).col_join((g * v.T * u.T).row_join(right))
    light, heavy = [0, 1, 3, 4], [2, 5]
    reduced = schur(kernel, light, heavy)
    alpha = u[2]**2 / left[2, 2]
    beta = v[2]**2 / right[2, 2]
    u_light = u[:2, :] - (left[:2, 2:] / left[2, 2]) * u[2]
    v_light = v[:, :2] - (right[2:, :2] / right[2, 2]) * v[2]
    cross = reduced[:2, 2:]
    assert cross == g / (1 - g*g*alpha*beta) * u_light * v_light
    assert cross.rank() == 1

    # Both bare heavy blocks are singular while the joint heavy block is invertible.
    singular = kernel.copy()
    singular[2, 2] = singular[5, 5] = 0
    singular_cross = schur(singular, light, heavy)[:2, 2:]
    assert singular_cross.rank() == 1
    z = symbols("z")
    bare = diag(0, 4)
    ones = Matrix([[1, 1], [1, 1]])
    pencil = bare.row_join(ones).col_join(ones.row_join(bare))
    assert expand((z*eye(4) - pencil).det()
                  - ((z-3)**2 - 5) * ((z-1)**2 - 5)) == 0
    return {
        "gaussian_pole_pencil_det": "((z-3)^2-5)*((z-1)^2-5)",
        "gaussian_regular_bare_resummed_cross": [
            [str(entry) for entry in row] for row in cross.tolist()
        ],
        "gaussian_singular_bare_resummed_cross": [
            [str(entry) for entry in row] for row in singular_cross.tolist()
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    sites, edges, profiles, y = shell()
    print(json.dumps({
        "model_commit": MODEL,
        "graph_source_sha256": GRAPH_SHA256,
        "bands": BANDS,
        "grounded_orbit": ORBIT,
        **contact_checks(profiles, y),
        "magnetic_witness": magnetic_witness(sites, edges, profiles),
        **gaussian_checks(),
    }, indent=2))
