"""Replay the 19-line QQQL exchange witness from the pinned public shell."""
from itertools import permutations, product
from math import prod
from pathlib import Path
from hashlib import sha256
import json

from flint import acb, acb_mat, arb, ctx

SHELL = Path(__file__).with_name('ch39-arc-relative-determinant.py')
INDEX = 2_306_888_100_085
PRECISION = 512


def shell_namespace():
    source = SHELL.read_bytes()
    assert sha256(source).hexdigest() == 'cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b'
    scope = {"__name__": "published_shell"}
    # Increase the working precision before the public module builds its edge phases.
    assert source.count(b"ctx.prec=192") == 1
    source = source.replace(b"ctx.prec=192", f"ctx.prec={PRECISION}".encode())
    exec(compile(source, SHELL, "exec"), scope)
    return scope


def grassmann_witness():
    coefficients = {}
    for colors in permutations(range(3)):
        for weak_q, weak_l, spin_q, spin_l in product(range(2), repeat=4):
            a, b, c = colors
            word = ((a, weak_q, spin_q), (b, 1 - weak_q, 1 - spin_q),
                    (c, weak_l, spin_l), (3, 1 - weak_l, 1 - spin_l))
            inversions = sum(colors[i] > colors[j] for i in range(3) for j in range(i+1, 3))
            inversions += sum(word[i] > word[j] for i in range(4) for j in range(i+1, 4))
            signed = (-1)**(inversions + weak_q + weak_l + spin_q + spin_l)
            key = tuple(sorted(word))
            coefficients[key] = coefficients.get(key, 0) + signed
    assert sum(c != 0 for c in coefficients.values()) == 36
    assert coefficients[((0, 0, 0), (1, 0, 0), (2, 1, 1), (3, 1, 1))] == 4


def verify():
    shell = shell_namespace()
    z = acb.zeta_zero(INDEX)
    assert z.real == arb(1)/2 and z.imag > 0 and z.imag.rad() < arb("1e-35")
    clock = shell["phases"](z.imag)
    h = shell["matrix"](0, clock)
    eigenvalues, eigenvectors = h.eig(right=True, algorithm="rump")
    for e in eigenvalues:
        assert e.imag.contains(0)
    indices = sorted(range(19), key=lambda j: eigenvalues[j].real.mid())
    masses = [eigenvalues[j].real for j in indices]
    assert masses[0] > 0 and all(a < b for a, b in zip(masses[:-1], masses[1:], strict=True))

    # P_j e_6 from an enclosure of any nonzero vector on the eigenline.
    projections = []
    weights = []
    for j in indices:
        eigenvector = [eigenvectors[i, j] for i in range(19)]
        norm_sq = sum(abs(a)**2 for a in eigenvector)
        weights.append(abs(eigenvector[6])**2 / norm_sq)
        projections.append(acb_mat([[a * eigenvector[6].conjugate() / norm_sq]
                                    for a in eigenvector]))
    assert min(weights) > arb("1.5e-21")
    assert sum(weights).contains(1)

    # x_k = 2[1-cos(2*pi*k/32)]/a^2 at lattice spacing a = 1/4.
    nodes = [32 * (1 - (arb.pi()*k/16).cos()) for k in range(1, 17)]
    assert 0 < nodes[0] and all(a < b for a, b in zip(nodes[:-1], nodes[1:], strict=True))
    flipped = masses[:-1]
    anchor = masses[-1]
    numerator = lambda x: prod(x - q for q in nodes)
    rational_at_zero = numerator(0) / prod(flipped)
    residues = [numerator(-t) / prod((s-t) for j, s in enumerate(flipped) if i != j)
                for i, t in enumerate(flipped)]
    residues.append(-anchor*rational_at_zero)
    norm = sum(r**2 / b for r, b in zip(residues, weights, strict=True)).sqrt()
    minus_residues = [-r for r in residues[:-1]] + residues[-1:]
    up = [r / norm for r in residues]
    down = [r / norm for r in minus_residues]
    u = acb_mat([[int(i == 6)] for i in range(19)])
    v = sum((p * (r / b) for p, r, b in zip(projections, up, weights, strict=True)),
            acb_mat(19, 1))
    reflected = sum((p * (r / b) for p, r, b in zip(projections, down, weights, strict=True)),
                    acb_mat(19, 1))
    ident = acb_mat([[int(i == j) for j in range(19)] for i in range(19)])

    def dot(first, second):
        return (first.conjugate().transpose() * second)[0, 0]

    tolerance = arb("1e-32")

    def zero_ball(value):
        assert value.contains(0) and abs(value).upper() < tolerance, value

    zero_ball(dot(v, v) - 1)
    zero_ball(dot(reflected, reflected) - 1)
    zero_ball(dot(u, v) - dot(u, reflected))
    for x in [arb(0), *nodes]:
        propagator = (h + ident*x).inv()
        zero_ball(dot(v, propagator*v) - dot(reflected, propagator*reflected))
        first = dot(u, propagator*v)
        second = dot(u, propagator*reflected)
        if x == 0:
            zero_ball(first)
            predicted = -2*rational_at_zero/norm
            zero_ball(second - predicted)
            assert -arb("5.55727428950e-96") < predicted < -arb("5.55727428948e-96")
            assert -arb("5.55727428950e-96") < second.real < -arb("5.55727428948e-96")
        else:
            zero_ball(first - second)

    grassmann_witness()
    return dict(ordinal=INDEX, precision=PRECISION, height=z.imag.str(53),
                clock_arguments=[clock[d].arg().str(21) for d in (724,804)],
                smallest_mass_square=masses[0].str(21), largest_mass_square=anchor.str(21),
                wall_weight_min=min(weights).str(12), common_bare_overlap=sum(up).str(21),
                exact_common_positive_samples=len(nodes), reflected_static=predicted.str(24),
                strict_reflected_interval=["-5.55727428950e-96","-5.55727428948e-96"],
                grassmann_nonzero_monomials=36)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
