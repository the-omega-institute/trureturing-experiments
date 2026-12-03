#!/usr/bin/env python3
"""Enclose the five-step Wilson determinant's unit-charge current Hessian."""

from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import runpy

from flint import acb, acb_mat, arb, ctx


HERE = Path(__file__).resolve().parent
PERIOD = 16
MOMENTUM = (0, 0, 1, 15)
SCALE = 10**9
PINS = {
    "ch39-weyl-full-clock-endpoint.py": (
        "32bbb864ce6a2450e5c55b40bca3b2435d338b58",
        "81a691e593868ed9251c323fc79de37e2719a0102360a81c602867feb2c46956",
    ),
    "ch39-weyl-two-zero-clocks.py": (
        "9221afe0db243ede32ead101b23d4305f95da433",
        "e345fb12f6341f689c4abe94277c760fefb3d2d1e855aaf1d1f4359524b52aaa",
    ),
    "ch39-two-wilson-local-hypercharge.json": (
        "cbee7c1dca55196ca0df07180ae6517696f3058a",
        "eb42fed6df0be466eded26f74aeadbaff3fc03572215c8254ee38ef88e539834",
    ),
}


def adj(matrix):
    return matrix.conjugate().transpose()


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def interval(value, scale=SCALE):
    assert value.is_finite()
    ticks = scale * value
    return [int(bound.unique_fmpz()) for bound in (ticks.lower().floor(), ticks.upper().ceil())]


def encoded(matrix):
    return [[{"real": interval(z.real), "imag": interval(z.imag)} for z in row]
            for row in matrix.tolist()]


def load_inputs():
    for name, (_, digest) in PINS.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    source = runpy.run_path(str(HERE / "ch39-weyl-full-clock-endpoint.py"))
    prior = json.loads((HERE / "ch39-two-wilson-local-hypercharge.json").read_bytes())
    assert prior["lattice"]["period"] == PERIOD
    assert prior["actual_zero_and_spectral_bounds"]["witness_zero_index"] == 35
    return source, prior


def closure(r):
    prefixes = [acb(1)]
    for phase in r[:4]:
        prefixes.append(prefixes[-1] * phase)
    return [-r[4] * prefix for prefix in prefixes[:4]]


def phase_indices(p):
    return (*p, -sum(p) % PERIOD)


def propagator(constant, forward, backward, indices):
    symbol = constant + sum((row[n] + reverse[n] for row, reverse, n in
                             zip(forward, backward, indices)),
                            acb_mat(constant.nrows(), constant.nrows()))
    determinant = symbol.det()
    assert determinant.imag.contains(0) and not determinant.real.contains(0)
    return symbol.inv(), determinant.real < 0


def full_hessian(constant, hops, roots, closure_column):
    size = constant.nrows()
    forward = [[root * hop for root in roots] for hop in hops]
    backward = [[adj(matrix) for matrix in row] for row in forward]
    bubble = acb_mat(4, 4)
    diagonal_contacts = [acb(0) for _ in range(5)]
    negative_blocks = 0
    for a, b, c in product(range(PERIOD), repeat=3):
        # p3 + p4 is invariant along the external momentum orbit.
        indices = [phase_indices((a, b, j, (c - j) % PERIOD)) for j in range(PERIOD)]
        inverse = []
        for point in indices:
            green, negative = propagator(constant, forward, backward, point)
            inverse.append(green)
            negative_blocks += negative
        for j, point in enumerate(indices):
            next_j = (j + 1) % PERIOD
            next_point = indices[next_j]
            green, next_green = inverse[j], inverse[next_j]
            for i, n in enumerate(point):
                diagonal_contacts[i] += trace(green * (forward[i][n] + backward[i][n]))
            vertices = [acb(0, 1) * (row[n] - reverse[m])
                        for row, reverse, n, m in zip(forward, backward, point, next_point)]
            lifted = [vertices[i] + closure_column[i] * vertices[4] for i in range(4)]
            left = [green * adj(vertex) for vertex in lifted]
            right = [next_green * vertex for vertex in lifted]
            for i in range(4):
                for k in range(i, 4):
                    bubble[i, k] += trace(left[i] * right[k])
    for i in range(4):
        assert bubble[i, i].imag.contains(0)
        for j in range(i):
            bubble[i, j] = bubble[j, i].conjugate()
    assert all(z.imag.contains(0) for z in diagonal_contacts)
    contact = acb_mat([[
        (diagonal_contacts[i] if i == j else 0)
        + closure_column[i].conjugate() * closure_column[j] * diagonal_contacts[4]
        for j in range(4)] for i in range(4)])
    return bubble / PERIOD**4, contact / PERIOD**4, negative_blocks


def bare_hessian(hops, phases, lifted_source, prior):
    weak_links = [acb_mat([[-2 * hop[i, j] for j in range(2)] for i in range(2)]) for hop in hops]
    gradients = [phase - 1 for phase in phases]
    hessian = acb_mat(4, 4)
    weights = prior["actual_zero_and_spectral_bounds"]["ten_half_traces_1e12"]
    for (i, j), (lo, hi) in zip(combinations(range(5), 2), weights):
        u, v = weak_links[i], weak_links[j]
        weight = trace(u * v * adj(u) * adj(v)) / 2
        assert weight.imag.contains(0)
        assert lo < weight.real * 10**12 < hi
        row = [gradients[i] * lifted_source[j][k] - gradients[j] * lifted_source[i][k]
               for k in range(4)]
        if (i, j) in ((0, 1), (0, 4)):
            assert all(z.contains(0) for z in row)
        hessian += acb_mat([[weight.real * u.conjugate() * v for v in row] for u in row])
    return hessian


def main():
    if not __debug__:
        raise SystemExit("Run without -O so the interval checks are active.")
    ctx.prec = 128
    ctx.threads = 1
    source, prior = load_inputs()
    roots = [(acb(0, 2) * arb.pi() * n / PERIOD).exp() for n in range(PERIOD)]
    phases = [roots[n] for n in phase_indices(MOMENTUM)]
    column = closure(phases)
    basis = [[acb(int(i == j)) for j in range(4)] for i in range(4)]
    lifted_source = [*basis, column]
    gradient = acb_mat([[phase - 1] for phase in phases[:4]])
    assert sum(a * (phase - 1) for a, phase in zip(column, phases)).contains(phases[4] - 1)

    # Use the source's spin/weak ordering and extract the unchanged free singlet.
    doublet = source["transport"](35)
    free_constant, free_hops = source["transport"](None)
    singlet = tuple(acb_mat([[mat[2*i, 2*j] for j in range(4)] for i in range(4)])
                    for mat in (free_constant, *free_hops))
    bare = bare_hessian(doublet[1], phases, lifted_source, prior)
    doublet_result = full_hessian(*doublet, roots, column)
    singlet_result = full_hessian(singlet[0], singlet[1:], roots, column)

    table = prior["representations"]["triality_parity_charge_dimension"]
    representations = [table[name] for name in ("Q", "uc", "dc", "L", "ec")]
    weights = [sum(d * q*q // (1 + weak) for _, weak, q, d in representations
                   if weak == doublet) for doublet in (1, 0)]
    assert weights == [12, 96]
    assert all(count % 2 == 0 for count in (doublet_result[2], singlet_result[2]))
    bubble = weights[0] * doublet_result[0] + weights[1] * singlet_result[0]
    contact = weights[0] * doublet_result[1] + weights[1] * singlet_result[1]
    total = bubble + contact
    for matrix in (bare, total):
        assert all(z.contains(0) and abs(z) < arb("1e-20") for z in (matrix * gradient).entries())
    longitudinal_contact = (adj(gradient) * contact * gradient)[0, 0]
    assert longitudinal_contact.imag.contains(0) and not longitudinal_contact.real.contains(0)
    assert total[0, 0].imag.contains(0) and not total[0, 0].real.contains(0)
    assert bare[0, 0].real > 0
    print(json.dumps({
        "pins": PINS,
        "zero_index": 35,
        "period": PERIOD,
        "momentum_in_period_units": MOMENTUM,
        "wilson_shift": "139/40",
        "fourier_block_counts": {"4": PERIOD**4, "8": PERIOD**4},
        "negative_determinant_blocks": {"4": singlet_result[2], "8": doublet_result[2]},
        "charge_squared_weights_doublet_and_singlet": weights,
        "interval_denominator": SCALE,
        "bare": encoded(bare),
        "bubble": encoded(bubble),
        "contact": encoded(contact),
        "connected_hessian": encoded(total),
        "longitudinal_contact": interval(longitudinal_contact.real),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
