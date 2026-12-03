"""Check the fixed shell spectrum, the free Wilson sign, and signed CKM witnesses."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from urllib.request import urlopen

from flint import acb, acb_mat, arb, ctx, fmpz_mat


ROOT = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/"
PROJECT = "experiments/ch39-omega-research/"
GRAPH_PIN = "31a3360bbac4e72767b4f10b344f66482c8b2904"
FLAVOR_PIN = "44565c709255232978daa86b7b553019b312918c"
GRAPH = ("replay/ch39-shell-clock-holonomy.py",
         "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84")
FLAVOR = ("standalone/ch39-cubic-shell-higgs-yukawa/replay.py",
          "dbb30d657118c4caa0b26cd5a7e8e1c37ca35638b9d9118249a3fafd18e25c13")


def pinned_source(commit, file):
    name, digest = file
    local = Path(__file__).with_name("inputs") / ("graph.py" if file == GRAPH else "flavor.py")
    if local.exists():
        data = local.read_bytes()
    else:
        with urlopen(ROOT + commit + "/" + PROJECT + name, timeout=30) as response:
            data = response.read()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Fixed source hash mismatch for {name}")
    namespace = {"__name__": Path(name).stem}
    exec(compile(data, name, "exec"), namespace)
    return namespace


def neutral_spectrum(sites, edges):
    pole = sites.index((17, 17, 17))
    interior = [index for index in range(len(sites)) if index != pole]
    degrees = Counter(i for i, _ in edges)
    assert len(interior) == 18 and len(edges) == 270
    assert all((i, pole) in edges for i in interior)
    matrix = fmpz_mat([[degrees[i] if i == j else -int((i, j) in edges)
                        for j in interior] for i in interior])
    unit, factors = matrix.charpoly().factor()
    assert unit == 1
    assert sum(poly.degree() * exponent for poly, exponent in factors) == 18
    linear = {int(-poly[0]): exponent for poly, exponent in factors if poly.degree() == 1}
    assert linear == {1: 1, 11: 3, 17: 3, 19: 3}
    detector = interior.index(sites.index((13, 13, 23)))
    state = fmpz_mat([[int(i == detector)] for i in range(18)])
    ones = fmpz_mat([[1] for _ in interior])
    assert matrix * ones == ones
    assert matrix * (18 * state - ones) == 19 * (18 * state - ones)
    return {
        "vertices_including_pole": len(sites),
        "undirected_edges": len(edges) // 2,
        "characteristic_factors_coefficients_low_to_high_and_multiplicity":
            sorted(([int(c) for c in poly.coeffs()], int(exponent)) for poly, exponent in factors),
        "log_B_positive_rank": 17,
        "site_weights_at_1_and_19": ["1/18", "17/18"],
    }


def flavor_inputs(sites, edges, flavor):
    n = len(sites)
    rotation = [sites.index((y, z, x)) for x, y, z in sites]
    reflection = [sites.index((y, x, z)) for x, y, z in sites]
    for (i, j), (a, b, (u, v)) in edges.items():
        assert edges[rotation[i], rotation[j]] == (a, b, (u, v))
        assert edges[reflection[i], reflection[j]] == (a, b, (u, -v))
    rot, refl = (flavor["perm_matrix"](indices) for indices in (rotation, reflection))
    omega = acb(-1, arb(3).sqrt()) / 2
    character = (flavor["identity"](n) + rot * omega.conjugate() + rot**2 * omega) * (arb(1) / 3)
    seeds = [i for i in range(n) if i < min(rotation[i], rotation[rotation[i]])]
    assert len(seeds) == 6 and 6 in seeds
    orbit = seeds.index(6)
    column = flavor["column"]
    normalize = flavor["normalize"]
    basis = flavor["matrix_columns"]([normalize(column(character, i)) for i in seeds])
    adjoint = flavor["adjoint"]
    assert (basis * adjoint(basis) - character).contains(acb_mat(n, n))
    arithmetic = flavor["matrix_columns"]([
        normalize(column(character, 0) - column(character, 2)),
        normalize(column(character, 9) - column(character, 10)),
        column(basis, orbit),
    ])
    source = column(character, 6) * 3
    site_vertex = acb_mat(n, n)
    for i in range(n):
        site_vertex[i, i] = -5 * source[i, 0]
    assert (refl * site_vertex.conjugate() * refl - site_vertex).contains(acb_mat(n, n))
    vertex = acb_mat(6, 6)
    vertex[orbit, orbit] = -5
    assert (basis.transpose() * site_vertex * basis).contains(vertex)
    mirror = adjoint(basis) * refl * basis.conjugate()
    return edges, Counter(i for i, _ in edges), mirror, basis, adjoint(basis) * arithmetic, vertex


def signed_zeros(flavor, inputs):
    rows = []
    for index, lower, upper in [(1, -577, -576), (2, 495, 496)]:
        height, guard = flavor["zero_height"](index)
        assert arb(35).log() < 4 < arb("14.13") < height
        signs = [flavor["zero_test"](index, time, inputs) for time in (height, -height)]
        for row in signs:
            assert all(block["negative_zero_positive"] == [3, 0, 3]
                       for block in row["directed_diagonal"].values())
            assert row["variants"]["arithmetic_F/directed_cube"]["ckm"]["jarlskog"] == "0"
        j_plus, j_minus = [arb(row["variants"]["positive_D/directed_cube"]["ckm"]["jarlskog"])
                           for row in signs]
        scale = arb(10)**13
        assert lower < j_plus * scale < upper
        assert -upper < j_minus * scale < -lower
        rows.append({
            "index": index,
            "zero_certificate": guard,
            "J_at_positive_height_in_units_of_1e-13": [lower, upper],
            "J_at_negative_height_in_units_of_1e-13": [-upper, -lower],
        })
    return rows


def free_wilson():
    # Counts and square gaps on L=4, checked with the same Clifford matrices as the source.
    identity2 = acb_mat([[1, 0], [0, 1]])
    pauli = [acb_mat([[0, 1], [1, 0]]), acb_mat([[0, -acb(0, 1)], [acb(0, 1), 0]]),
             acb_mat([[1, 0], [0, -1]])]

    def kron(left, right):
        return acb_mat([[left[i // 2, j // 2] * right[i % 2, j % 2]
                         for j in range(4)] for i in range(4)])

    gamma = [kron(pauli[0], sigma) for sigma in pauli] + [kron(pauli[1], identity2)]
    gamma5 = gamma[0] * gamma[1] * gamma[2] * gamma[3]
    identity4 = kron(identity2, identity2)
    assert gamma5.trace() == 0 and gamma5**2 == identity4
    min_gaps, zero_momenta = {}, {}
    for mass in (1, -1):
        squares, zeros = [], 0
        for modes in product(range(4), repeat=4):
            wilson = sum((0, 1, 2, 1)[k] for k in modes)
            sine = [(0, 1, 0, -1)[k] for k in modes]
            a = (wilson - mass) * identity4
            for matrix, value in zip(gamma, sine):
                a += (acb(0, value) * matrix)
            h = gamma5 * a
            square = (wilson - mass)**2 + sum(value**2 for value in sine)
            assert h == h.conjugate().transpose()
            assert h.trace() == 0 and h**2 == square * identity4
            squares.append(square)
            zeros += int(not any(sine) and wilson < mass)
        min_gaps[str(mass)] = min(squares)
        zero_momenta[str(mass)] = zeros
    assert min_gaps == {"1": 1, "-1": 1} and zero_momenta == {"1": 1, "-1": 0}
    return {"lattice_side": 4, "momentum_count": 256, "min_H_W_squared": min_gaps,
            "positive_spin_rank_each_mass_and_momentum": 2, "zero_momenta_of_D": zero_momenta}


def positive_transfer_cp(flavor):
    # Exact spectrum follows from the vanishing determinant of H_d - 4I and
    # the sum of its three squared off-diagonal moduli.
    i = acb(0, 1)
    down = acb_mat([[4, 1, -i], [1, 4, 1], [i, 1, 4]])
    norm = arb(3).sqrt()
    values = [4 - norm, arb(4), 4 + norm]
    assert (4 - norm) > 0
    assert all((1 / (1 + value)) > 0 for value in values)
    up = [flavor["site_vector"](3, j) for j in (0, 1)]
    pu, pc = [vector * vector.transpose() for vector in up]
    cp = []
    for data in (down, down.conjugate()):
        pd, ps = [flavor["spectral_projector"](data, values, j) for j in (0, 1)]
        cp.append((pu * pd * pc * ps).trace().imag)
    expected = 1 / (6 * norm)
    assert (cp[0] - expected).contains(0) and (cp[1] + expected).contains(0)
    assert cp[1] < 0 < cp[0]
    return {"down_mass_squared_spectrum": ["4-sqrt(3)", "4", "4+sqrt(3)"],
            "transfer": "(I+H_d)^(-1)", "signed_J": ["1/(6sqrt(3))", "-1/(6sqrt(3))"]}


def main():
    ctx.prec = 256
    graph = pinned_source(GRAPH_PIN, GRAPH)
    flavor = pinned_source(FLAVOR_PIN, FLAVOR)
    sites, edges, _ = graph["build"]()
    return {
        "precision_bits": ctx.prec,
        "source_sha256": {GRAPH_PIN: GRAPH[1], FLAVOR_PIN: FLAVOR[1]},
        "neutral": neutral_spectrum(sites, edges),
        "wilson": free_wilson(),
        "signed_cubic_zero_readouts": signed_zeros(flavor, flavor_inputs(sites, edges, flavor)),
        "reflection_positive_pair": positive_transfer_cp(flavor),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must remain enabled.")
    print(json.dumps(main(), allow_nan=False, indent=2))
