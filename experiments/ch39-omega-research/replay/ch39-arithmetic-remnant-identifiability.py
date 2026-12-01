"""Integer replay of character identifiability on the closed shell-clock connection."""
from collections import Counter
from itertools import permutations, product
import json
from math import gcd, prod
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
FIELDS = ("Q", "u^c", "d^c", "L", "e^c", "N", "H")
HYPERCHARGE = (1, -4, 2, -3, 6, 0, 3)  # 6Y
THREE_B = (1, -1, -1, 0, 0, 0, 0)
LEPTON = (0, 0, 0, 1, -1, -1, 0)
YUKAWA = ((1, 1, 0, 0, 0, 0, 1),
          (1, 0, 1, 0, 0, 0, -1),
          (0, 0, 0, 1, 1, 0, -1),
          (0, 0, 0, 1, 0, 1, 1))


def dot(row, charges):
    return sum(a*b for a, b in zip(row, charges, strict=True))


def determinant(matrix):
    n = len(matrix)
    result = 0
    for indices in permutations(range(n)):
        inversions = sum(a > b for j, a in enumerate(indices) for b in indices[j+1:])
        result += (-1)**inversions * prod(row[i] for row, i in zip(matrix, indices))
    return result


def shell_connection():
    # Use the published geometry. All path identities below use integer addresses.
    source = run_path(str(ROOT / "ch39-sm-clock38-representation-indices.py"))
    closed = source["closed"]
    edges, sites = closed["paths"]()
    step, shift, size = closed["STEPS"], closed["shift"], closed["N"]
    for start in product(range(size), repeat=4):
        pos, a, b = start, 0, 0
        for j in range(5):
            p, q = edges.get((pos, j), (0, 0))
            a, b = a + p, b + q
            pos = shift(pos, step[j])
        assert pos == start and (a, b) == (0, 0)
    reps = {name: (y, weights) for name, y, weights, _ in source["REPS"]}
    reps.update(N=(0, (0,)), H=(3, (1, -1)))
    assert tuple(reps[name][0] for name in FIELDS) == HYPERCHARGE
    powers = []
    for name in FIELDS:
        y, weights = reps[name]
        assert all((y+s) % 2 == 0 for s in weights)
        powers.append(tuple((y+s)//2 for s in weights))
    equalities = []
    for left, right, shared in (("Q", "d^c", 1), ("Q", "H", 1), ("u^c", "L", -2)):
        i, j = FIELDS.index(left), FIELDS.index(right)
        assert shared in powers[i] and shared in powers[j]
        equalities.append(tuple(int(k == i)-int(k == j) for k in range(len(FIELDS))))
    det = determinant((*YUKAWA, *equalities))
    assert det == -1
    # The three nonzero powers use the published, signed-orientation index certificate.
    fixed_index = (0, 3, 2, 0)
    full_indices = {name: colors*sum(fixed_index[abs((y+s)//2)] for s in weights)
                    for name, y, weights, colors in source["REPS"]}
    fermion_indices = [full_indices.get(name, 0) for name in FIELDS[:-1]]
    assert fermion_indices == [9, 6, 9, 5, 0, 0]
    return {"index_residues_38": [i % 3 for i in fermion_indices],
            "five_step_starts": size**4, "coordinate_edges": sum(j < 4 for _,j in edges),
            "fifth_edges": sum(j == 4 for _,j in edges), "sites": len(sites),
            "powers": powers, "determinant": det}


def physical_character(charges):
    _, _, _, lepton, _, _, higgs = charges
    return (-higgs % 3, (lepton+higgs) % 3)


def native_return():
    native = run_path(str(ROOT / "ch39-shell-native-triality.py"))
    multiply, power, link = (native[name] for name in ("multiply", "power", "link"))
    value = (1, 0)
    for count, (a,b,c) in native["triangles"]:
        triangle = multiply(link(a,b), multiply(link(b,c), link(c,a)))
        if count < 0:
            triangle = (triangle[0], -triangle[1])
        value = multiply(value, power(triangle, abs(count)))
    omega = power(value, 4)
    assert value == (3,1) and omega == (-1,1)
    assert len({power(value, j) for j in range(12)}) == 12 and power(value,12) == (1,0)
    return {"native_twelfth_root": value, "native_cube_root": omega}


def classify(index_residues):
    minor = tuple(tuple(row[j] for j in (1, 2, 4, 5)) for row in YUKAWA)
    assert determinant(minor) == 1
    solutions = [c for c in product(range(3), repeat=7) if all(dot(r, c)%3 == 0 for r in YUKAWA)]
    fibers = Counter()
    probe_values = set()
    assert len({y % 12 for y in HYPERCHARGE}) == len(FIELDS)
    one_copy_invariant = 0
    oriented_torsion = []
    for c in solutions:
        q, _, _, l, _, _, h = c
        lift = (q, -q-h, -q+h, l, -l+h, -l-h, h)
        assert tuple(s % 3 for s in lift) == c
        assert all(3*s == (3*q-h)*b + 3*(l+h)*ell + h*y
                   for s, b, ell, y in zip(lift, THREE_B, LEPTON, HYPERCHARGE))
        a, b = physical_character(c)
        fibers[a, b] += 1
        proton, weinberg = (3*q+l) % 3, 2*(l+h) % 3
        assert (proton, weinberg) == ((a+b)%3, (2*b)%3)
        assert (proton != 0 and (proton+weinberg)%3 == 0) == (a == 0 and b != 0)
        probe_values.add((proton, weinberg))
        exponent = dot(index_residues, c[:-1]) % 3
        assert exponent == 2*proton % 3 and (3*exponent) % 3 == 0
        one_copy_invariant += exponent == 0
        # Both orientations of every field must agree whenever torsion spectra coincide.
        values = {}
        for y, charge in zip(HYPERCHARGE, c):
            for sign in (1, -1):
                values.setdefault(sign*y % 12, set()).add(sign*charge % 3)
        if all(len(chars) == 1 for chars in values.values()):
            oriented_torsion.append(c)
    center = {tuple(k*b % 3 for b in THREE_B) for k in range(3)}
    assert len(solutions) == 27 and len(fibers) == len(probe_values) == 9
    assert set(fibers.values()) == {3} and set(oriented_torsion) == center
    assert {c for c in solutions if physical_character(c) == (0,0)} == center
    assert one_copy_invariant == 9
    lines = {min((a,b), (-a % 3,-b % 3)) for a,b in fibers if a or b}
    assert len(lines) == 4
    return {"one_copy_invariant_38": one_copy_invariant, "yukawa_unit_minor": determinant(minor), "labelled_assignments": len(solutions),
            "singlet_characters": len(fibers), "nontrivial_kernels": len(lines),
            "torsion_fields_and_duals": len(oriented_torsion)}


def ultraviolet_examples():
    old = run_path(str(ROOT / "ch39-flavor-remnant-proton-model.py"))
    matter, anomalies = old["Multiplet"], old["anomalies"]
    qqql = run_path(str(ROOT / "ch39-baryon-triality-operator-floor.py"))["qqql"]()
    assert qqql == 4
    light_reps = ((1,2), (-1,1), (-1,1), (0,2), (0,1), (0,1))
    heavy_reps = ((2,3), (2,-3), (1,6), (1,-6), (1,0), (1,0))
    examples = {}
    for label, x, spectators in (
        ("3B+L", (1,-1,-1,1,-1,-1,0), (-6,-6,6,6,6,6)),
        ("2Y-B+L", (0,-1,1,0,1,-1,1), (0,0,0,0,0,0)),
    ):
        light = [matter(name, col, weak, y, s, 3) for name,(col,weak),y,s in
                 zip(FIELDS[:-1], light_reps, HYPERCHARGE[:-1], x[:-1], strict=True)]
        heavy = [matter(f"heavy{j}", 0, w, y, s) for j,((w,y),s) in
                 enumerate(zip(heavy_reps, spectators, strict=True))]
        assert all(dot(row, x) == 0 for row in YUKAWA)
        total, doublets = anomalies(light+heavy)
        assert total == (0,)*11 and doublets == 14
        sums = [f.x+g.x for f,g in zip(heavy[::2], heavy[1::2])]
        assert all(abs(s) in (0,12) for s in sums)
        assert gcd(12,3) == 3
        proton = 3*x[0]+x[3]
        weinberg = 2*(x[3]+x[6])
        examples[label] = {"proton_charge": proton, "weinberg_charge": weinberg,
                           "heavy_pair_charges": sums, "physical": physical_character(x),
                           "local_anomalies": total, "weak_doublets": doublets}
    assert [row["proton_charge"]%3 for row in examples.values()] == [1,0]
    return {"examples": examples, "QQQL_component_coefficient": qqql}


if __name__ == "__main__":
    connection = shell_connection()
    print(json.dumps({**native_return(), **connection, **classify(connection["index_residues_38"]),
                      **ultraviolet_examples()},
                     sort_keys=True, separators=(",", ":")))
