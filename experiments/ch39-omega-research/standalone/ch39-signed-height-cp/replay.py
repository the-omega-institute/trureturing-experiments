"""Replay the fixed-shell CP isometries and the first-zero flavor counterexample."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx


GRAPH_SHA = "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"
HIGGS_SHA = "dbb30d657118c4caa0b26cd5a7e8e1c37ca35638b9d9118249a3fafd18e25c13"
CHARGES = (-4, -3, 1, 2, 6)


def load(path, expected_hash):
    source = path.read_bytes()
    if sha256(source).hexdigest() != expected_hash:
        raise ValueError(f"Pinned source hash mismatch for {path}")
    module = {"__name__": "_fixed_public_source"}
    exec(compile(source, str(path), "exec"), module)
    return module


def distance(x, y):
    return sum((a-b)**2 for a, b in zip(x, y))


def exact_geometry(graph, sites, edges):
    pole = sites.index(graph["POLE"])
    assert (len(sites), len(edges)) == (19, 270)
    assert all((i, pole) in edges for i in range(len(sites)) if i != pole)
    outer = [x for x in sites if sum(x) == min(map(sum, sites))]
    assert outer == sites[:6]
    for x in outer:
        distances = sorted(distance(x, y) for y in outer if y != x)
        assert distances[0] == 32 < distances[1]
    addresses = {x: i for i, x in enumerate(sites)}
    rotation = [addresses[y, z, x] for x, y, z in sites]
    reflection = [addresses[y, x, z] for x, y, z in sites]
    counts = []
    for axes in permutations(range(3)):
        image = [addresses[tuple(x[a] for a in axes)] for x in sites]
        parity = sum(axes[i] > axes[j] for i in range(3) for j in range(i+1, 3)) % 2
        berry_changes = 0
        for (i, j), (a, b, (u, v)) in edges.items():
            assert distance(sites[i], sites[j]) == distance(sites[image[i]], sites[image[j]])
            mapped = edges[image[i], image[j]]
            assert mapped == (a, b, (u, (-1)**parity * v))
            berry_changes += mapped[2] != (u, v)
        counts.append({"axes": axes, "parity": parity, "berry_pairs_changed": berry_changes})
    assert reflection[pole] == pole == rotation[pole]
    for i in range(len(sites)):
        assert reflection[reflection[i]] == i
        assert reflection[rotation[reflection[i]]] == rotation[rotation[i]]
    witness_rows = []
    for path, expected in (
        ((0, 2, 6, 0), ((0, 0), (20451, -308))),
        ((0, 7, 9, 0), ((1, 0), (442, -3))),
    ):
        assert pole not in path
        clock, berry = graph["transport"](path, edges)
        assert (clock, berry) == expected
        mirror = tuple(reflection[i] for i in path)
        assert graph["transport"](mirror, edges) == (clock, (berry[0], -berry[1]))
        witness_rows.append({"sites": path, "reflected_sites": mirror,
                             "clock": clock, "berry": berry})
    determinant = graph["det"](sites[pole], sites[0], sites[2])
    assert determinant == 3536
    assert graph["det"](sites[pole], sites[reflection[0]], sites[reflection[2]]) == -3536
    return rotation, reflection, {
        "sites": len(sites), "undirected_edges": len(edges)//2, "grounded_pole_id": pole,
        "coordinate_permutations": counts, "grounded_triangles": witness_rows,
        "pole_chord_determinant_0_2": determinant,
    }


def exact_profile(support, rotation):
    # (a,b) means a+b*omega. The character column uses 1, omega^2, omega.
    profile = [(0, 0)] * len(rotation)
    for seed, multiplier in support:
        for a, b in ((1, 0), (-1, -1), (0, 1)):
            u, v = profile[seed]
            profile[seed] = u + multiplier*a, v + multiplier*b
            seed = rotation[seed]
    return profile


def arithmetic_frames(higgs, edges, rotation, reflection):
    n = len(rotation)
    identity = higgs["identity"]
    adjoint = higgs["adjoint"]
    to_columns = higgs["matrix_columns"]
    normalize = higgs["normalize"]
    omega = acb(-1, arb(3).sqrt()) / 2
    rot, refl = map(higgs["perm_matrix"], (rotation, reflection))
    char = (identity(n) + omega.conjugate()*rot + omega*rot**2) / 3
    seeds = [i for i in range(n) if i < min(rotation[i], rotation[rotation[i]])]
    assert len(seeds) == 6 and 6 in seeds
    basis = to_columns([normalize(higgs["column"](char, i)) for i in seeds])
    degrees = Counter(i for i, _ in edges)
    neutral = [[degrees[i] if i == j else -int((i, j) in edges)
                for j in range(n)] for i in range(n)]
    supports = (((0, 1), (2, -1)), ((9, 1), (10, -1)), ((6, 1),))
    phases, real_columns = [], []
    for level, support in zip((11, 17, 19), supports):
        profile = exact_profile(support, rotation)
        for i, (a, b) in enumerate(profile):
            actual = tuple(sum(neutral[i][j]*profile[j][k] for j in range(n)) for k in (0, 1))
            assert actual == (level*a, level*b)
        reflected = [(profile[j][0] - profile[j][1], -profile[j][1]) for j in reflection]
        for power, (u, v) in enumerate(((1, 0), (0, 1), (-1, -1))):
            # (u+v*omega)^2 = x+y*omega.
            x, y = u*u-v*v, 2*u*v-v*v
            for sign in (1, -1):
                rotated = [(sign*(x*a-y*b), sign*(x*b+y*a-y*b)) for a, b in profile]
                if reflected == rotated:
                    phase = (u+v*omega) * (1 if sign == 1 else acb(0, 1))
                    phases.append((power, sign))
        assert len(phases) == len(real_columns) + 1
        real_columns.append(phase*normalize(acb_mat([[a+b*omega] for a, b in profile])))
    assert phases[-1] == (0, 1)  # The Higgs source profile is fixed by the involution.
    f = adjoint(basis) * to_columns(real_columns)
    s = adjoint(basis) * refl * basis.conjugate()
    assert (s*f.conjugate() - f).contains(acb_mat(6, 3))
    b = acb_mat(6, 6)
    b[seeds.index(6), seeds.index(6)] = -5
    assert (s*b.conjugate()*s.transpose() - b).contains(acb_mat(6, 6))
    return degrees, basis, s, f, b, phases


def bounds(x, digits):
    scaled = x * 10**digits
    lower = int(scaled.lower().floor().unique_fmpz())
    upper = int(scaled.upper().ceil().unique_fmpz())
    return [lower, upper, digits]


def interval_flavor(higgs, edges, degrees, basis, s, f, b, gamma):
    zero_block = acb_mat(6, 6)
    adjoint = higgs["adjoint"]
    spectrum = higgs["spectrum"]
    project = higgs["spectral_projector"]
    blocks = [{}, {}]
    positive = [{}, {}]
    for q in CHARGES:
        for branch, height in enumerate((gamma, -gamma)):
            blocks[branch][q] = adjoint(basis) * higgs["hopping"](edges, degrees, q, height) * basis
        plus, minus = (row[q] for row in blocks)
        assert (minus - s*plus.conjugate()*adjoint(s)).contains(zero_block)
        for branch, directed in enumerate((plus**3 - minus**3, minus**3 - plus**3)):
            values = spectrum(directed)
            assert values[2] < 0 < values[3]
            positive[branch][q] = higgs["positive_frame"](directed, values)
        ep, em = (row[q] for row in positive)
        cp_ep = s*ep.conjugate()
        assert (em*adjoint(em) - cp_ep*adjoint(cp_ep)).contains(zero_block)

    def readout(orient, frames, arithmetic):
        left = []
        spectra = []
        for qr in (-4, 2):
            words = [higgs["pieces"](row[1].transpose(), row[qr], b)[2] for row in blocks]
            el, er = (f, f) if arithmetic else (frames[1], frames[qr])
            y = el.transpose() * (words[orient] - words[1-orient]) * er
            if arithmetic:
                assert all(z.real.contains(0) for z in y.entries())
            k = y.conjugate()*y.transpose()
            values = spectrum(k)
            assert values[0] > 0
            spectra.extend(values)
            left.append([project(k, values, i) for i in range(3)])
        up, down = left
        mixing = [(p*q).trace().real for p in up for q in down]
        j = (up[0]*down[0]*up[1]*down[1]).trace().imag
        return spectra, mixing, j

    arithmetic = [readout(i, positive[i], True) for i in range(2)]
    assert all(row[2].contains(0) for row in arithmetic)
    plus, minus = [readout(i, positive[i], False) for i in range(2)]
    for left, right in zip(plus[:2], minus[:2]):
        assert all((x-y).contains(0) for x, y in zip(left, right))
    assert plus[2] < 0 < minus[2] and (plus[2]+minus[2]).contains(0)
    return {
        "transported_positive_spaces_J_gamma": bounds(plus[2], 15),
        "transported_positive_spaces_J_minus_gamma": bounds(minus[2], 15),
        "arithmetic_frame_directed_J": [0, 0],
        "paired_spectra_and_all_nine_weak_moduli_agree": True,
        "basis": "same left frame within each branch, destination rows, no refit",
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("graph", type=Path)
    parser.add_argument("higgs", type=Path)
    parser.add_argument("--precision", type=int, default=256)
    args = parser.parse_args()
    ctx.prec = args.precision
    graph = load(args.graph, GRAPH_SHA)
    higgs = load(args.higgs, HIGGS_SHA)
    sites, edges, _ = graph["build"]()
    rotation, reflection, geometry = exact_geometry(graph, sites, edges)
    degrees, basis, s, f, b, phases = arithmetic_frames(higgs, edges, rotation, reflection)
    gamma, height = higgs["zero_height"](1)
    delta = (1 - arb(724)/1734).acos() - (1 - arb(244)/1734).acos()
    phase_imag = (gamma*delta).sin()
    assert not phase_imag.contains(0)
    # Marking only one oriented triangle and its reflected counterpart gives an odd bias.
    marked_difference = 6*arb(3).sqrt()*phase_imag / arb(442**2 + 3*3**2).sqrt()
    assert not marked_difference.contains(0)
    result = {
        "source_sha256": {"graph": GRAPH_SHA, "higgs": HIGGS_SHA},
        "integer_geometry": geometry,
        "arithmetic_rephasings_omega_power_and_i_squared": phases,
        "first_actual_zero": height,
        "sin_of_first_zero_724_clock": bounds(phase_imag, 9),
        "real_W_clock_triangle_minus_reflection_at_gamma": bounds(marked_difference, 9),
        "first_zero_cp": interval_flavor(higgs, edges, degrees, basis, s, f, b, gamma),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
