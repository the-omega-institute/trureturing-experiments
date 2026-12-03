"""Certify the first-zero mixed-prime direct masses and phase-uniform bounds.

Requires SymPy 1.14.0 and python-flint 0.9.0. Run beside the pinned shell
source in replay/ or in the extracted replay archive.
"""
import json
from hashlib import sha256
from itertools import permutations
from pathlib import Path

import sympy as sp
from flint import acb, acb_mat, arb, ctx

COMMIT = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
SOURCE = "experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py"
SOURCE_SHA256 = "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"
POLE = (17, 17, 17)
BANDS = (11, 17, 19)
ctx.prec = 192
ctx.threads = 1

if not __debug__:
    raise RuntimeError("Run without -O to enable the certificate checks.")
source = Path(__file__).with_name(Path(SOURCE).name).read_bytes()
assert sha256(source).hexdigest() == SOURCE_SHA256
shell = {"__name__": "pinned_shell_holonomy"}
exec(compile(source, SOURCE, "exec"), shell)
shell["certificate"]()
sites, edges, _ = shell["build"]()
keep = [site for site, xyz in enumerate(sites) if xyz != POLE]
order = len(keep)
eye = sp.eye(order)
degree = {i: sum((i, j) in edges for j in range(len(sites))) for i in keep}
B = sp.Matrix(order, order,
              lambda i, j: degree[keep[i]] if i == j else -int((keep[i], keep[j]) in edges))
assert order == 18 and len(edges) == 270

x = sp.Symbol("x")
cubic = x**3 - 41*x**2 + 537*x - 2201
prime_factor = sp.prod(x-p for p in BANDS)
minimal = (x-1)*(x*x-28*x+191)*cubic*prime_factor
characteristic = minimal*cubic*prime_factor**2
assert B.charpoly(x).as_expr() == sp.expand(characteristic)


def projector(p):
    quotient = sp.div(minimal, x-p, x)[0]
    evaluated = sp.zeros(order)
    for coeff in sp.Poly(quotient, x).all_coeffs():
        evaluated = evaluated*B + coeff*eye
    return evaluated / quotient.subs(x, p)


P = {p: projector(p) for p in BANDS}
for p, left in P.items():
    assert left == left.T
    assert left.trace() == 3 and B*left == p*left
    for r, right in P.items():
        assert left*right == (left if p == r else sp.zeros(order))


def to_ball(m):
    return acb_mat([[arb(int(z.p))/int(z.q) for z in row] for row in m.tolist()])


Pball = {p: to_ball(value) for p, value in P.items()}

height_lo = "14.13472514173469379045725198356247"
height_hi = "14.13472514173469379045725198356248"
height = acb.zeta_zero(1).imag
assert 0 < arb(height_lo) < height < arb(height_hi)
assert arb(height_lo).zeta_nzeros() == 0
assert arb(height_hi).zeta_nzeros() == 1


def theta(chord):
    return (1 - arb(chord)/(2*shell["R"])).acos()


clock_724 = (theta(724)-theta(244))*height
clock_804 = (theta(804)-theta(244))*height
sqrt3 = arb(3).sqrt()


def magnetic(q, *, clock_sign=1, berry_sign=1):
    H = acb_mat(order, order)
    for i, s in enumerate(keep):
        H[i, i] = degree[s]
        for j in range(i + 1, order):
            t = keep[j]
            if (s, t) not in edges:
                continue
            a, b, (u, v) = edges[s, t]
            berry = acb(u, berry_sign*v*sqrt3)/arb(u*u+3*v*v).sqrt()
            clock = acb(0, clock_sign*(a*clock_724+b*clock_804)).exp()
            H[i, j] = -(berry*clock)**q
            H[j, i] = H[i, j].conjugate()
    return H


def trace_cycle(H):
    return (Pball[11]*H*Pball[17]*H*Pball[19]*H).trace()


def test_coordinate_symmetries():
    matrices = {}
    for coords in permutations(range(3)):
        sign = (-1)**sum(a > b for i, a in enumerate(coords) for b in coords[i+1:])
        site_map = [sites.index(tuple(y[i] for i in coords)) for y in sites]
        assert site_map[sites.index(POLE)] == sites.index(POLE)
        for (i, j), (a, b, (u, v)) in edges.items():
            assert edges[site_map[i], site_map[j]] == (a, b, (u, sign*v))
        indexed_map = [keep.index(site_map[y]) for y in keep]
        matrix = sp.zeros(order)
        for j, i in enumerate(indexed_map):
            matrix[i, j] = 1
        assert B*matrix == matrix*B
        matrices[coords] = matrix
    return matrices


def leading_minors(matrix):
    return [int(matrix[:size, :size].det()) for size in range(1, matrix.rows + 1)]


def phase_uniform_bounds(rotation):
    # For every unit link, the energy of x lies between the B and
    # signless-form energies of |x|. Check the graph and the subspace
    # constraints used in the report to bound those two real forms.
    assert all((s, sites.index(POLE)) in edges for s in keep)
    degree_matrix = sp.diag(*B.diagonal())
    assert max(B.diagonal()) == 18
    signless = 2*degree_matrix - B
    fixed = (eye + rotation + rotation.T)/3
    fixed_flavor = fixed*sum(P.values(), sp.zeros(order))
    orbits = sorted({tuple(j for j in range(order) if fixed[i, j]) for i in range(order)})
    assert len(orbits) == 6 and all(len(orbit) == 3 for orbit in orbits)
    high, = [orbit for orbit in orbits if B[orbit[0], orbit[0]] == 18]
    low, = [orbit for orbit in orbits if B[orbit[0], orbit[0]] == 14]
    assert fixed_flavor[high[0], :] == -5*fixed_flavor[low[0], :]

    def indicator(orbit):
        return sp.Matrix([int(i in orbit) for i in range(order)])

    # Absolute values reverse the sign of the fixed inter-orbit ratio.
    frame = sp.Matrix.hstack(5*indicator(high) + indicator(low),
                             *(indicator(orbit) for orbit in orbits if orbit not in (high, low)))
    gram = frame.T*frame
    neutral = frame.T*B*frame
    upper = frame.T*signless*frame
    lower_minors = leading_minors(3*neutral - 7*gram)
    upper_minors = leading_minors(29*gram - upper)
    assert all(value > 0 for value in lower_minors + upper_minors)
    return {
        "grounded_degrees_by_orbit": [int(B[orbit[0], orbit[0]]) for orbit in orbits],
        "absolute_value_space_gram_diagonal": list(map(int, gram.diagonal())),
        "neutral_3_minus_gram_7_leading_minors": lower_minors,
        "gram_29_minus_signless_leading_minors": upper_minors,
        "all_compressions_squared_mass_closed_bounds": ["1", "35"],
        "fixed_slice_squared_mass_open_bounds": ["7/3", "29"],
        "all_compressions_mass_ratio_upper_bound": "sqrt(35)",
        "fixed_slice_mass_ratio_strict_upper_bound": "sqrt(87/7)",
    }


def fixed_sector_embedding(rotation):
    invariant = (eye+rotation+rotation.T)/3
    columns = []
    for p in BANDS:
        assert (rotation*P[p]).trace() == (rotation.T*P[p]).trace() == 0
        joint = invariant*P[p]
        assert joint.T == joint and joint*joint == joint and joint.trace() == 1
        column = joint.columnspace()[0]
        column_norm = to_ball(column.T*column)[0, 0].real.sqrt()
        columns.append(to_ball(column)/column_norm)
    E = acb_mat([[column[i, 0] for column in columns] for i in range(order)])
    assert (E.conjugate().transpose()*E).contains(to_ball(sp.eye(3)))
    return E


def positive_spectrum(matrix):
    roots = sorted(matrix.eig(), key=lambda z: float(z.real.mid()))
    assert all(root.imag.contains(0) for root in roots)
    roots = [root.real for root in roots]
    assert 0 < roots[0] < roots[1] < roots[2]
    return roots


def spectral_projectors(matrix, roots, identity):
    projectors = []
    for i, root in enumerate(roots):
        current = identity
        for j, other in enumerate(roots):
            if i != j:
                current = current*(matrix - other*identity)/(root-other)
        projectors.append(current)
    return projectors


def vandermonde(roots):
    return (roots[1]-roots[0])*(roots[2]-roots[0])*(roots[2]-roots[1])


def signed_jarlskog(embedding, clock_sign=1, berry_sign=1):
    U, D = (embedding.transpose()*magnetic(q, clock_sign=clock_sign, berry_sign=berry_sign)*embedding
            for q in (-4, 2))
    assert U.overlaps(U.conjugate().transpose()) and D.overlaps(D.conjugate().transpose())
    roots_u, roots_d = positive_spectrum(U), positive_spectrum(D)
    identity = to_ball(sp.eye(3))
    Pu, Pd = (spectral_projectors(m, r, identity) for m, r in ((U, roots_u), (D, roots_d)))
    J = (Pu[0]*Pd[0]*Pu[1]*Pd[1]).trace().imag
    C = U*D-D*U
    comparison = (C*C*C).trace().imag/(6*vandermonde(roots_u)*vandermonde(roots_d))
    assert J.overlaps(comparison)
    sin13sq = (Pu[0]*Pd[2]).trace().real
    sin12sq = (Pu[0]*Pd[1]).trace().real/(1-sin13sq)
    sin23sq = (Pu[1]*Pd[2]).trace().real/(1-sin13sq)
    prefactor = (sin12sq*(1-sin12sq)*sin23sq*(1-sin23sq)*sin13sq).sqrt()*(1-sin13sq)
    assert prefactor > 0
    angles = {"sin2_theta12": sin12sq, "sin2_theta23": sin23sq, "sin2_theta13": sin13sq}
    return J, J/prefactor, roots_u, roots_d, angles


def enclose(value, lower, upper):
    assert arb(lower) < value < arb(upper), (value, lower, upper)
    return [lower, upper]


def negate_decimal(value):
    return value[1:] if value.startswith("-") else "-" + value


def verify():
    permutations_by_coordinates = test_coordinate_symmetries()
    assert magnetic(0).contains(to_ball(B))
    assert trace_cycle(to_ball(B)).contains(0)
    expected = {1: ("-0.000464507568618", "-0.000464507568617"),
                -4: ("0.017877883573236", "0.017877883573237"),
                2: ("-0.003379972106594", "-0.003379972106593")}
    cycles = {}
    reflection = to_ball(permutations_by_coordinates[(0, 2, 1)])
    for q, (lo, hi) in expected.items():
        forward = magnetic(q)
        reversed_links = magnetic(q, clock_sign=-1, berry_sign=-1)
        reflected_geometry = magnetic(q, berry_sign=-1)
        assert forward.conjugate().overlaps(reversed_links)
        assert (reflection*forward*reflection.transpose()).overlaps(reflected_geometry)
        cycles[str(q)] = {
            "forward": enclose(trace_cycle(forward).imag, lo, hi),
            "reverse_all_links": enclose(trace_cycle(reversed_links).imag, negate_decimal(hi), negate_decimal(lo)),
            "reflect_geometry_only": enclose(trace_cycle(reflected_geometry).imag, lo, hi),
        }
    rotation = permutations_by_coordinates[(1, 2, 0)]
    E = fixed_sector_embedding(rotation)
    J, sin_delta, u, d, angles = signed_jarlskog(E)
    J_rev, sin_rev, u_rev, d_rev, _ = signed_jarlskog(E, clock_sign=-1, berry_sign=-1)
    J_mirror, sin_mirror, u_mirror, d_mirror, _ = signed_jarlskog(E, berry_sign=-1)
    for roots in (u_rev, u_mirror):
        assert all(forward.overlaps(other) for forward, other in zip(u, roots))
    for roots in (d_rev, d_mirror):
        assert all(forward.overlaps(other) for forward, other in zip(d, roots))
    assert J.overlaps(-J_rev) and sin_delta.overlaps(-sin_rev)
    assert J.overlaps(J_mirror) and sin_delta.overlaps(sin_mirror)
    j_lo, j_hi = "0.00000469026434185210", "0.00000469026434185212"
    sin_lo, sin_hi = "0.99456134595880197", "0.99456134595880199"
    conditional = {}
    for name, j, sine, sign in (
        ("forward", J, sin_delta, 1),
        ("reverse_all_links", J_rev, sin_rev, -1),
        ("reflect_geometry_only", J_mirror, sin_mirror, 1),
    ):
        j_bounds = (j_lo, j_hi) if sign == 1 else (negate_decimal(j_hi), negate_decimal(j_lo))
        sin_bounds = (sin_lo, sin_hi) if sign == 1 else (negate_decimal(sin_hi), negate_decimal(sin_lo))
        conditional[name] = {"J": enclose(j, *j_bounds), "sin_delta": enclose(sine, *sin_bounds)}
    def mass_ratios(roots):
        pairs = {"m2/m1": (1, 0), "m3/m1": (2, 0), "m3/m2": (2, 1)}
        return {name: (roots[hi]/roots[lo]).sqrt().str(18) for name, (hi, lo) in pairs.items()}

    assert u[0] < d[0] and u[-1] < d[-1]
    return {
        "first_zero_height_open_interval": [height_lo, height_hi],
        "prime_bands_and_ranks": [[p, int(P[p].trace())] for p in BANDS],
        "cycle_trace_imaginary_open_intervals": cycles,
        "conditional_J_and_sin_delta_open_intervals": conditional,
        "positive_simple_spectra_arb_balls": {"up": [z.str(16) for z in u], "down": [z.str(16) for z in d]},
        "masses_in_common_units_arb_balls": {
            sector: [root.sqrt().str(18) for root in roots]
            for sector, roots in (("up", u), ("down", d))
        },
        "mass_ratios_arb_balls": {"up": mass_ratios(u), "down": mass_ratios(d)},
        "joint_max_over_min_mass_arb_ball": (d[-1]/u[0]).sqrt().str(18),
        "forward_squared_sines_arb_balls": {name: value.str(18) for name, value in angles.items()},
        "phase_uniform_bounds": phase_uniform_bounds(rotation),
        "geometry_source": {"commit": COMMIT, "path": SOURCE, "sha256": SOURCE_SHA256},
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, allow_nan=False))
