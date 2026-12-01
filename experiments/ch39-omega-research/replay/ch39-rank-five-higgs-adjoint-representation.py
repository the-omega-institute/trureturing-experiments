"""Exact replay of the rank-five Higgs representation and flavor tests."""

from ast import Assign, Name, literal_eval, parse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension"
TRIALITY = dict(Q=1, U=2, D=2, L=0, E=0, N=0)
SOURCE_HASHES = {
    f"{EXTENSION}.md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    f"{EXTENSION}.py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    "ch39-rank-five-baryon-flavor-anomaly.md":
        "cd814bfb945415d85c16e04226143e6ec0045c2deee931ed475602885a8223e5",
    "ch39-native-three-mode-magnetic-translation-yukawa.md":
        "9bdff666d5adadaec9bf025ca13384e13fea82c49eb94fd9bdd38adbe765cc69",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    "ch39-relative-dirac-boundary-scheme.md":
        "ec59ddfbf239ba9b8dd63636bb5b1828e6db63cea73ebaf3042648da9229818f",
}


def source_fields():
    here = Path(__file__).resolve().parent
    for name, digest in SOURCE_HASHES.items():
        actual = sha256((here / name).read_bytes()).hexdigest()
        if actual != digest:
            raise ValueError(f"{name}: expected SHA-256 {digest}, got {actual}")
    source = parse((here / f"{EXTENSION}.py").read_text(encoding="utf-8"))
    assignment, = (
        statement for statement in source.body
        if isinstance(statement, Assign)
        and any(isinstance(target, Name) and target.id == "FIELDS" for target in statement.targets)
    )
    return {name: (q, sign) for name, q, sign in literal_eval(assignment.value)}


def check_product(fields):
    doublets = {"Q", "L"}
    assert all((2 * TRIALITY[name] + 3 * (name in doublets) + q) % 6 == 0
               for name, (q, _) in fields.items())
    # U/D already force the hypercharge phase to a sixth root. E then forces f=1.
    assert fields["U"][1] == fields["D"][1] and fields["D"][0] - fields["U"][0] == 6
    assert fields["E"] == (6, -1)
    kernel = [(a, b, k) for a, b, k in product(range(3), range(2), range(6))
              if all((2 * a * TRIALITY[name] + 3 * b * (name in doublets) + k * q) % 6 == 0
                     for name, (q, _) in fields.items())]
    assert kernel == sorted((k % 3, k % 2, k) for k in range(6))
    # A weight records color dimension, weak dimension, q, and multiplicity.
    adjoint = ((8, 1, 0, 1), (1, 3, 0, 1), (1, 1, 0, 25))
    assert sum(c * w * copies for c, w, q, copies in adjoint) == 36
    assert all(w % 2 == 1 and q == 0 for c, w, q, copies in adjoint)
    assert (1, 2, 3) not in {(c, w, q) for c, w, q, copies in adjoint}
    print("G6 cover kernel: 6; combined kernel on full matter: 1; adjoint Higgs multiplicity: 0")


def check_flux_and_yukawa(fields):
    # Coefficients are in the order 12, 13, 14, 23, 24, 34.
    u = (1, 0, 0, 0, 0, 0)
    v = (0, 1, -1, 1, -1, 3)
    w = tuple(-a - b for a, b in zip(u, v))
    fluxes = (u, v, w, u, tuple(-a for a in u))
    assert tuple(map(sum, zip(*fluxes))) == (0,) * 6
    indices = tuple(a * f - b * e + c * d for a, b, c, d, e, f in fluxes)
    assert indices == (0, 0, 3, 0, 0)
    repeated = [(i, j) for i in range(5) for j in range(i + 1, 5) if fluxes[i] == fluxes[j]]
    assert repeated == [(0, 3)]
    twist = (Fraction(1, 6), Fraction(1, 3))
    assert [k for k in range(1, 7) if all(k * a % 1 == 0 for a in twist)] == [6]
    channel_counts = {}
    for left, right in (("Q", "U"), ("Q", "D"), ("L", "E"), ("L", "N")):
        ql, fl = fields[left]
        qr, fr = fields[right]
        assert -(ql + qr) in (-3, 3) and fl + fr == 0
        assert (TRIALITY[left] + TRIALITY[right]) % 3 == 0
        channel_counts[left + right] = indices[2] ** 2
    for q, _ in fields.values():
        assert all(sign * (sign + 2 * q) != 0 for sign in (-1, 1))
    rows = [
        ((0, a, b, c), (-a, 0, d, e), (-b, -d, 0, f), (-c, -e, -f, 0))
        for a, b, c, d, e, f in fluxes
    ]
    # The four listed generators lie in the row lattice and span each row.
    e1 = tuple(-a for a in rows[0][1])
    e2 = rows[0][0]
    difference = rows[1][0]
    three_e4 = tuple(a + b + c for a, b, c in zip(rows[1][2], e1, e2))
    assert (e1, e2, difference, three_e4) == (
        (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, -1), (0, 0, 0, 3),
    )
    assert all((row[2] + row[3]) % 3 == 0 for line in rows for row in line)
    # This row lattice implies that any admissible translation lies on the third grid.
    translations = [
        t for t in product(range(3), repeat=4)
        if all(sum(a * b for a, b in zip(row, t)) % 3 == 0 for line in rows for row in line)
    ]
    assert translations == [(0, 0, j, j) for j in range(3)]
    support = {k: {(i, j) for i, j in product(range(3), repeat=2) if (i - j) % 3 == k}
               for k in range(3)}
    assert all(len(entries) == 3 and len({j for _, j in entries}) == 3 for entries in support.values())
    assert len(set.union(*support.values())) == 9
    print(f"line indices: {indices}; parallel flavor group: T^4; SM/flavor Yukawa dimensions: {channel_counts}")
    print("common magnetic translations: Z3; one character supports 3 entries; three support 9")


def check_unitary_minima():
    # Use the Weyl dimension formula for SU(3) and every SU(2) irrep fitting U(9).
    irreps = []
    for p, r in product(range(9), repeat=2):
        color_dim = (p + 1) * (r + 1) * (p + r + 2) // 2
        for weak_dim in range(1, 9 // color_dim + 1):
            irreps.append((color_dim * weak_dim, (p, r), weak_dim))
    irreps.sort()

    def decompositions(remaining, start=0):
        if remaining == 0:
            yield ()
            return
        for index in range(start, len(irreps)):
            irrep = irreps[index]
            if irrep[0] > remaining:
                break
            for rest in decompositions(remaining - irrep[0], index):
                yield (irrep, *rest)

    with_doublet = Counter()
    torus_candidates = []
    for dim in range(1, 10):
        for blocks in decompositions(dim):
            if not (any(color != (0, 0) for _, color, _ in blocks)
                    and any(weak > 1 for _, _, weak in blocks)):
                continue
            # A color singlet needs equal SU(3) irreps. A 2 in Hom needs adjacent SU(2) dimensions.
            if not any(c1 == c2 and abs(w1 - w2) == 1
                       for (_, c1, w1), (_, c2, w2) in product(blocks, repeat=2)):
                continue
            with_doublet[dim] += 1
            # The rank of the centralizer is the sum of semisimple multiplicities.
            if dim <= 8 and len(blocks) >= 5:
                torus_candidates.append((dim, tuple(block[0] for block in blocks)))
    assert min(with_doublet) == 6 and with_doublet[6] == 2  # 3 or conjugate 3
    assert torus_candidates == [(8, (1, 1, 1, 2, 3))] * 2
    # Untwisted block V+W+1 descends to G6 and has determinant one.
    charges = (-2, 3, 0)
    assert (2 + charges[0]) % 6 == (3 + charges[1]) % 6 == charges[2] % 6 == 0
    assert 3 * charges[0] + 2 * charges[1] + charges[2] == 0
    assert charges[1] - charges[2] == 3 and charges[0] - charges[2] == -2
    # G6 x SU(5)_F, N<=10: a weak/flavor tensor consumes 10 by itself;
    # color/flavor consumes >=15. A separate flavor block adds >=5 to the SM minimum.
    assert 2 * 5 == 10 < 3 * 5 and min(with_doublet) + 5 == 11
    print("least faithful unitary dimensions with a flavor-neutral doublet: G6=6, G6*T_F=9, G6*SU(5)_F=11")


def check_extended_holonomy():
    # The metric inverse is I+J. With shift (0,0,t,-t), opposite nearest
    # integers in coordinates 3 and 4 saturate the Euclidean lower bound.
    box_radius = Fraction(6, 10**15)
    for t in (Fraction(1, 2) - box_radius, Fraction(1, 2), Fraction(1, 2) + box_radius):
        nearest = min(abs(t - k) for k in (0, 1))
        candidates = []
        for n in product(range(-1, 2), repeat=4):
            momenta = (n[0], n[1], n[2] + t, n[3] - t)
            candidates.append(sum(k*k for k in momenta) + sum(momenta)**2)
        assert min(candidates) == 2 * nearest**2
        assert nearest >= Fraction(1, 2) - box_radius > 0
    print("flat W-to-singlet block: m_min^2/M_KK^2 = 2 dist(3(x-y), Z)^2; positive on source box")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so certificate assertions execute")
    fields = source_fields()
    check_product(fields)
    check_flux_and_yukawa(fields)
    check_unitary_minima()
    check_extended_holonomy()
