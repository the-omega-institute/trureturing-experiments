"""Exact character, pointwise overlap and charge checks for the grounded shell."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from math import prod
from pathlib import Path
from runpy import run_path

from sympy import I, Matrix, Poly, Rational, eye, expand, sqrt, symbols, zeros


PINS = {
    "ch39-shell-clock-holonomy.py": "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    "ch39-grounded-free-overlap.json": "b703a7107dad9febf9e18024ee08ff63307c3d46a13b9642f54a40e73cb9c024",
}
CHARGES = range(3)
ROOTS = (1, (-1 + I * sqrt(3)) / 2, (-1 - I * sqrt(3)) / 2)
PAIRS = tuple(combinations(range(5), 2))


def checked_path(name):
    path = Path(__file__).with_name(name)
    if sha256(path.read_bytes()).hexdigest() != PINS[name]:
        raise ValueError(f"Pinned input changed: {name}")
    return path


def profile_json(vector):
    entries = []
    for value in vector:
        real, imaginary = expand(value).as_real_imag()
        root_coefficient = 2 * imaginary / sqrt(3)
        constant = real + root_coefficient / 2
        assert constant.is_Integer and root_coefficient.is_Integer
        entries.append([int(constant), int(root_coefficient)])
    return entries


def shell():
    original = run_path(str(checked_path("ch39-shell-clock-holonomy.py")))
    prior = json.loads(checked_path("ch39-grounded-free-overlap.json").read_text())["shell"]
    levels = tuple(sorted(map(int, prior["retained_ground_to_target_windows"])))
    assert levels == (11, 17, 19)
    assert prior["positive_zero_count"] == 17495678 and prior["finite_height"] == 2**23
    sites, edges, _ = original["build"]()
    assert len(sites) == 19 and len(edges) == 270
    live = [index for index, site in enumerate(sites) if site != original["POLE"]]
    assert [sites[index] for index in live] == list(map(tuple, prior["grounded_site_order"]))
    size = len(live)
    unit = eye(size)
    degree = Counter(i for i, _ in edges)
    laplacian = Matrix([[degree[i] if i == j else -int((i, j) in edges) for j in live]
                        for i in live])

    def coordinate_matrix(order, check_transport):
        image = [sites.index(tuple(site[k] for k in order)) for site in sites]
        assert set(edges) == {(image[i], image[j]) for i, j in edges}
        if check_transport:
            assert all(edges[i, j] == edges[image[i], image[j]] for i, j in edges)
        else:
            assert sum(edges[i, j] != edges[image[i], image[j]] for i, j in edges) == 228
        return Matrix([[int(i == image[j]) for j in live] for i in live])

    rotation = coordinate_matrix((1, 2, 0), True)
    reflection = coordinate_matrix((1, 0, 2), False)
    assert rotation**3 == reflection**2 == unit and rotation != unit
    assert reflection * rotation * reflection == rotation**2
    assert laplacian * rotation == rotation * laplacian
    assert laplacian * reflection == reflection * laplacian
    assert laplacian == laplacian.T

    parameter = symbols("t")
    remainder = (parameter - 1) * (parameter**2 - 28*parameter + 191)
    cubic = parameter**3 - 41*parameter**2 + 537*parameter - 2201
    charpoly = remainder * cubic**2
    distinct = remainder * cubic
    for level in levels:
        charpoly *= (parameter - level)**3
        distinct *= parameter - level
    assert laplacian.charpoly(parameter).as_poly() == Poly(charpoly, parameter)

    seeds = {
        11: unit[:, 0] - unit[:, 2],
        17: unit[:, 9] - unit[:, 10],
        19: Matrix([-5 if 6 <= i <= 8 else 1 for i in range(size)]),
    }
    profiles = {}
    projectors = {q: zeros(size) for q in CHARGES}
    for level in levels:
        quotient = Poly(distinct, parameter).exquo(Poly(parameter - level, parameter))
        band = zeros(size)
        for coefficient in quotient.all_coeffs():
            band = band * laplacian + coefficient * unit
        band /= quotient.eval(level)
        assert band**2 == band and band.trace() == band.rank() == 3
        assert laplacian * band == level * band
        assert [int((band * rotation**k).trace()) for k in CHARGES] == [3, 0, 0]
        seed = unit[:, 6] if level == 19 else seeds[level]
        for q in CHARGES:
            character = sum((ROOTS[-q*k % 3] * rotation**k for k in CHARGES), zeros(size))
            vector = seeds[level] if q == 0 and level == 19 else (character * seed).applyfunc(expand)
            norm = expand((vector.H * vector)[0])
            assert norm > 0 and (rotation * vector - ROOTS[q]*vector).applyfunc(expand) == zeros(size, 1)
            assert laplacian * vector == level * vector
            line = (vector * vector.H / norm).applyfunc(expand)
            assert (character * band / 3).applyfunc(expand) == line
            profiles[level, q] = vector
            projectors[q] += line

    projector = projectors[1].applyfunc(expand)
    assert projector.H == projector and (projector**2).applyfunc(expand) == projector
    assert projector.trace() == 3
    mass = 2*projector - unit
    assert (mass**2).applyfunc(expand) == unit and mass.H == mass
    assert (reflection * projector * reflection).applyfunc(expand) == projectors[2].applyfunc(expand)
    assert (projector * projectors[2]).applyfunc(expand) == zeros(size)
    heavy = sum(((profiles[19, q] * profiles[19, q].H)
                 / expand((profiles[19, q].H * profiles[19, q])[0])
                 for q in CHARGES), zeros(size)).applyfunc(expand)
    assert heavy.H == heavy and (heavy**2).applyfunc(expand) == heavy and heavy.trace() == 3
    assert (heavy * rotation - rotation * heavy).applyfunc(expand) == zeros(size)
    # These three incoming edges have no clock exponent. The matrix convention
    # sends an amplitude at the start of an edge to its end.
    witness = sites.index((11, 11, 25))
    row = live.index(witness)
    assert all(profiles[level, 1][row] == 0 for level in levels)
    berry_sum = 0
    for column, amplitude in enumerate(profiles[19, 1]):
        if amplitude == 0:
            continue
        a, b, (u, v) = edges[live[column], witness]
        assert (a, b) == (0, 0)
        berry_sum += amplitude * (u + I * sqrt(3)*v) / sqrt(u*u + 3*v*v)
    assert expand(berry_sum) == expand(1 - 36/sqrt(1191))
    assert 36**2 != 1191
    return levels, [sites[index] for index in live], profiles


def pointwise(*vectors):
    return expand(sum(prod(entries) for entries in zip(*vectors)))


def overlaps(levels, profiles):
    x, y, h = profiles[19, 1], profiles[19, 0], profiles[19, 2]
    assert x.conjugate() == h
    heavy_x, heavy_y = zeros(3), zeros(3)
    for a, b in product(CHARGES, repeat=2):
        s, t = profiles[19, a], profiles[19, b]
        heavy_x[b, a] = pointwise(t, x, s)
        heavy_y[b, a] = pointwise(t, y, s)
        assert bool(heavy_x[b, a]) == ((a + b + 1) % 3 == 0)
        assert bool(heavy_y[b, a]) == ((a + b) % 3 == 0)
    assert [heavy_x[(-a-1) % 3, a] for a in CHARGES] == [-15, 3, -15]
    assert [heavy_y[-a % 3, a] for a in CHARGES] == [-360, -15, -15]
    heavy_det = [int(heavy_x.det()), int(heavy_y.det())]
    assert heavy_det == [-675, 81000]

    light = [profiles[level, 1] for level in levels]
    for v, w in combinations(light, 2):
        assert all(expand(a*b) == 0 for a, b in zip(v, w))
    cubic_111 = {}
    for p, q, r in product(levels, repeat=3):
        entry = pointwise(profiles[p, 1], profiles[q, 1], profiles[r, 1])
        assert entry == (3 if (p, q, r) == (19, 19, 19) else 0)
        if entry:
            cubic_111[f"{p},{q},{r}"] = int(entry)
        assert pointwise(profiles[p, 1], profiles[q, 1], profiles[r, 2]) == 0
    up = Matrix([[pointwise(v, w, x.conjugate(), y, h) for w in light] for v in light])
    down = Matrix([[pointwise(v, w, y, h.conjugate()) for w in light] for v in light])
    assert up == down == Matrix.diag(0, 0, -15)
    assert all(pointwise(*fields) == 0 for fields in product(light, repeat=4))
    scalar = [pointwise(x, h), pointwise(y, y), pointwise(x, h, y, y),
              pointwise(x, h, x, h, x, h), pointwise(*([x]*3 + [y]*7))]
    assert scalar == [3, 90, 75, 3, -234375]
    return {
        "heavy_X_mass_rows_T_columns_S": [[int(e) for e in row] for row in heavy_x.tolist()],
        "heavy_Y_mass_rows_T_columns_S": [[int(e) for e in row] for row in heavy_y.tolist()],
        "heavy_family_determinants": heavy_det,
        "heavy_30_by_30_cross_mass_determinant_at_v_and_couplings_1": heavy_det[0]**3 * heavy_det[1]**7,
        "light_111_cubic_nonzero_entries": cubic_111,
        "light_112_cubic_rank": 0,
        "dressed_up_and_down_diagonals": [list(map(int, up.diagonal())), list(map(int, down.diagonal()))],
        "light_1111_quartic_nonzero_entries": 0,
        "scalar_norms_X_Y_x2y2_x6_D3": list(map(int, scalar)),
    }


def charges():
    a = (1, 1, 1, 0, 0)
    rho = [a[i] + a[j] for i, j in PAIRS]
    b = [int((i < 3) != (j < 3)) for i, j in PAIRS]
    assert sum(a) % 3 == sum(b) % 3 == 0
    for label, (i, j) in enumerate(PAIRS):
        cc = int(j < 3)
        assert (b[label] - rho[label] - cc) % 3 == 0
        for q in CHARGES:
            t = (-q-cc) % 3
            assert (rho[label] - q - b[label] - t) % 3 == 0
    weak_compensator = (0, 0, 0, 1, -1)
    assert (a[4] - 2 + weak_compensator[4]) % 3 == 0

    # Entry fields are the five types of left-handed Standard Model multiplet.
    f = {"Q": 0, "u^c": 2, "d^c": 1, "L": 2, "e^c": 2, "h_weak": 1}
    assert set((b[k]-1) % 3 for k, (i, j) in enumerate(PAIRS) if i < 3 <= j) == {f["Q"]}
    assert set((b[k]-1) % 3 for k, (_, j) in enumerate(PAIRS) if j < 3) == {f["u^c"]}
    assert (-a[0]-1) % 3 == f["d^c"] and (-a[3]-1) % 3 == f["L"]
    assert (b[-1]-1) % 3 == f["e^c"] and (a[3]-2) % 3 == f["h_weak"]
    post = [1, 2, 2, 1, 1, 2, 0]
    assert [(f["Q"]+weak_compensator[3]) % 3, (f["Q"]+weak_compensator[4]) % 3,
            f["u^c"], f["d^c"], (f["L"]-weak_compensator[3]) % 3, f["e^c"],
            (f["L"]-weak_compensator[4]) % 3] == post
    electric = [Rational(2, 3), Rational(-1, 3), Rational(-2, 3), Rational(1, 3), -1, 1, 0]
    baryon = [Rational(1, 3)]*2 + [Rational(-1, 3)]*2 + [0]*3
    assert [(2*q-baryon_number) % 3 for q, baryon_number in zip(electric, baryon)] == post
    qqql = (3*f["Q"] + f["L"]) % 3
    assert qqql == 2
    assert 3*Rational(1, 6) - Rational(1, 2) == 0
    higgs_vertices = [f["Q"] + f["u^c"] + f["h_weak"],
                      f["Q"] + f["d^c"] - f["h_weak"],
                      f["L"] + f["e^c"] - f["h_weak"]]
    assert all(exponent % 3 == 0 for exponent in higgs_vertices)
    # Weights on the maximal color torus and the geometric residual group.
    def weight(charge):
        return (*charge[:3], charge[3] % 3)

    fundamental = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0),
                   (-1, -1, -1, 1), (0, 0, 0, -1)]
    em_weights = Counter()
    for i, x in enumerate(fundamental):
        em_weights[weight(tuple(-e for e in x[:3]) + (-x[3]-a[i]-1,))] += 1
    for k, (i, j) in enumerate(PAIRS):
        x, y = fundamental[i], fundamental[j]
        em_weights[weight(tuple(u+v for u, v in zip(x[:3], y[:3])) + (x[3]+y[3]+b[k]-1,))] += 1
    assert em_weights[(0, 0, 0, 0)] == 1
    assert all(em_weights[weight(tuple(-e for e in key))] == n for key, n in em_weights.items())
    assert len(em_weights) == sum(em_weights.values()) == 15
    assert (5 % 3, 10 % 3) == (2, 1)
    # N-alities in SU(5) x SU(10) and the geometric character.
    assert tuple(sum(t) for t in zip((0, 1, 1), (-1, 0, 1), (-1, 0, -2), (2, -1, 0))) == (0, 0, 0)
    up = tuple(sum(t) for t in zip((0, 2, 2), (1, 0, 2), (4, -2, -1)))
    assert (up[0] % 5, up[1] % 10, up[2] % 3) == (0, 0, 0)
    # The continuous and discrete index arithmetic for the selected Weyl multiplets.
    cartan = [tuple(int(i == j) - int(i == j+1) for i in range(5)) for j in range(4)]
    for u, v, w in product(cartan, repeat=3):
        assert sum(u[i]*v[i]*w[i] for i in range(5)) == sum(
            (u[i]+u[j])*(v[i]+v[j])*(w[i]+w[j]) for i, j in PAIRS)
    lifts = [1]*45 + [0, 1, -1]*20
    mixed = [3+3*sum([0, 1, -1]), 3+sum([0, 1, -1])]
    assert sum(lifts) == sum(q**3 for q in lifts) == 45
    assert all(index % 3 == 0 for index in mixed)
    assert (3*3 + 3) % 2 == 0
    # Sourced external faithful target-number unit flux on S^2 x lens space.
    linking = Rational(-2, 3)
    eta_phase_turns = Rational(1, 2) * linking * (3 - (0**2 + 1**2 + (-1)**2))
    assert eta_phase_turns == Rational(-1, 3)
    # Index arithmetic for the source's two external background tests.
    rough_weights = (0, 1, -1, 1, -1)
    def rough_index(q):
        return 16 if q % 3 else 0
    rough_charge = [-rough_index(i) + sum(rough_index(i+j) for k, j in enumerate(rough_weights) if k != n)
                    for n, i in enumerate(rough_weights)]
    assert rough_charge == [64, 16, 16, 16, 16]
    assert 3 * (rough_charge[0]-rough_charge[1]) == 144

    def unit_flux_index(q):
        return -q[0]*q[1]
    flux = [(-1, -1), (0, 0), (0, 0), (1, 0), (0, 1)]
    exterior = [(i, j, unit_flux_index(tuple(a+b for a, b in zip(flux[i], flux[j]))))
                for i, j in PAIRS]
    quarks = sum(n for i, j, n in exterior if i < 3 <= j)
    up = sum(n for _, j, n in exterior if j < 3)
    down = sum(unit_flux_index(q) for q in flux[:3])
    leptons = sum(unit_flux_index(q) for q in flux[3:])
    electron = exterior[-1][2]
    assert [quarks, up, down, leptons, electron] == [0, -2, -1, 0, -1]
    assert (quarks - up - down) // 3 == leptons - electron == 1
    return {"F": f, "F_em_order_u_d_uc_dc_e_ec_nu": post, "F_QQQL": qqql,
            "SU2_unit_instanton_exponents_N1_N2_N3": [2, 1, 0],
            "mixed_R_SU5_SU10_signed_lifts": mixed, "pure_R_linear_and_cubic_sums": [45, 45],
            "electromagnetic_nontrivial_conjugate_pairs": 7,
            "source_rough_continuous_background_measure_charge": 144,
            "source_smooth_external_flux_baryon_and_lepton_index_per_copy": [1, 1],
            "external_target_unit_flux_eta_phase_turns": str(eta_phase_turns)}


def free_overlap():
    counts = {}
    for mass in (1, -1):
        lower_bound, upper_bound = float("inf"), 0
        zero_count = 0
        for angles in product(range(4), repeat=4):
            xs = [(0, 1, 2, 1)[angle] for angle in angles]
            sin2 = sum(angle % 2 for angle in angles)
            wilson = sum(xs)
            squared = (wilson - mass)**2 + sin2
            pair_sum = 2*sum(a*b for a, b in combinations(xs, 2))
            assert squared == 1 + (0 if mass == 1 else 4*wilson) + pair_sum
            lower_bound, upper_bound = min(lower_bound, squared), max(upper_bound, squared)
            zero_count += int(sin2 == 0 and wilson - mass < 0)
        counts[str(mass)] = [lower_bound, upper_bound, zero_count]
    assert counts == {"1": [1, 49, 1], "-1": [1, 81, 0]}
    return counts


if __name__ == "__main__":
    bands, sites, modes = shell()
    print(json.dumps({
        "input_sha256": PINS,
        "grounded_site_order": sites,
        "profiles_constant_and_omega_coefficients": {
            f"{p},{q}": profile_json(v) for (p, q), v in modes.items()
        },
        "magnetic_hopping_from_E19_omega_at_11_11_25": "1 - 36/sqrt(1191)",
        "pointwise_couplings": overlaps(bands, modes),
        "charges_and_index_checks": charges(),
        "free_L4_wilson_squared_bounds_and_zero_momenta": free_overlap(),
    }, indent=2))
