"""Uniform small-field stationarity exclusion in the original six-site model.

The floating-point SVD is diagnostic. Positive ball Gram minors and exact
rational inequalities establish all bounds used in the proof.
"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

import flint
import numpy as np
from flint import acb, acb_mat, arb, ctx


FOLDER = Path(__file__).resolve().parent
BASE = "094757d102fa9130d1137483e5f1458e29a17e38"
PAIR_REVISION = "6db5683b2a13f785ddce702cb234047801c667ad"
PAIR_SCRIPT = "ch39-sparse-six-site-all-amplitudes-yukawa.py"
PAIR_SHA256 = "cb489405a71d1bfc3f10070bed16663af398edf68b89f1712d703a8e8eec52c7"
SIGMA = F(173998, 100000)
FIELD_RADIUS = F(1, 256)
READOUT_RADIUS = F(1, 16384)
X_BOUND = 44
T_BOUND = 2
B_BOUND = 140
WZ_BOUND = 3000
WY_BOUND = 300
CUBIC_BOUND = 1008
QUINTIC_BOUND = 6


def midpoint(matrix):
    return np.array([[complex(matrix[i, j]) for j in range(matrix.ncols())]
                     for i in range(matrix.nrows())])


def ball(fraction):
    return arb(fraction.numerator) / fraction.denominator


def horizontal(left, right):
    return acb_mat([
        [left[i, j] for j in range(left.ncols())]
        + [right[i, j] for j in range(right.ncols())]
        for i in range(left.nrows())
    ])


def vertical(top, bottom):
    return acb_mat([
        [matrix[i, j] for j in range(matrix.ncols())]
        for matrix in (top, bottom) for i in range(matrix.nrows())
    ])


def flatten(matrix, indices):
    return acb_mat([[matrix[r, s]] for r, s in indices])


def gradient_vector(matrix, indices):
    return acb_mat([[matrix[r, 18 + s]] for r, s in indices])


def verify_original(pair, original, a, b, q, j, z, indices):
    adj, sub = pair["adj"], pair["sub"]
    model = original["w"]
    pair["zero_enclosure"](q - original["quadratic"](a, b, 6)
                           + 12 * original["quadratic"](a, b, 4))

    support = (0, 2, 5)
    occupied = pair["site_indices"](support)
    empty = pair["site_indices"](i for i in range(6) if i not in support)
    blocks = [
        acb_mat([[acb(2*i + col - row, 3*row + col - i) / 11
                  for col in range(3)] for row in range(3)])
        if i in support else acb_mat(3, 3)
        for i in range(6)
    ]
    field = model["diagonal"](blocks)
    x = flatten(field, indices)
    direct = original["compressed_yukawa"](x)
    pair["zero_enclosure"](z*x - acb_mat([[direct[r, s]]
                                         for r in range(3) for s in range(3)]))
    transposed = flatten(field.transpose(), indices)
    assert not (z*transposed).overlaps(z*x)

    h = model["full"](a, b, acb_mat(18, 18))
    w = model["full"](acb_mat(18, 18), acb_mat(18, 18), field)
    d = h + w
    mu = arb(17)/3
    cubic = acb_mat(36, 36)
    for field_positions in combinations(range(5), 3):
        term = pair["eye"](36)
        for pos in range(5):
            term = term * (w if pos in field_positions else h)
        cubic += term
    nonlinear = gradient_vector(6*cubic - 48*w**3 + 6*w**5, indices)
    y = flatten(field*adj(field)*field, indices)
    pair["zero_enclosure"](sub(nonlinear - j*y, empty, [0]))
    assert not sub(nonlinear - j*y, occupied, [0]).overlaps(acb_mat(27, 1))
    expanded = q*x - mu*x + nonlinear
    direct_gradient = gradient_vector(6*d**5 - 48*d**3 - mu*d, indices)
    pair["zero_enclosure"](expanded - direct_gradient)

    perturbation = model["diagonal"]([
        acb_mat([[acb(i+row+col+1, 2*i-row+col)/13
                  for col in range(3)] for row in range(3)])
        for i in range(6)
    ])
    variation = model["full"](acb_mat(18, 18), acb_mat(18, 18), perturbation)
    trace_derivative = pair["trace_derivative"]
    slope = (trace_derivative(d, variation, 6)
             - 12*trace_derivative(d, variation, 4)
             - mu*trace_derivative(d, variation, 2)/2)
    coordinate_slope = 2*(adj(flatten(perturbation, indices))*expanded)[0, 0].real
    assert (slope-coordinate_slope).contains(0)
    print("original quadratic, transposed compression, cubic/quintic gradient,"
          " empty block and direct trace derivative verified", flush=True)


def certify_triples(pair, q, j, z):
    adj, eye, sub = pair["adj"], pair["eye"], pair["sub"]
    certify_pd = pair["certify_pd"]
    totals = {}

    def positive(label, matrix):
        totals[label] = totals.get(label, 0) + certify_pd(matrix)

    def upper(label, matrix, bound):
        positive(label, bound**2*eye(matrix.ncols()) - adj(matrix)*matrix)

    def lower(label, matrix, bound):
        positive(label, adj(matrix)*matrix - bound**2*eye(matrix.ncols()))

    # This also gives the uniform readout gain ||Z|| < 1.
    upper("readout", adj(z), 1)
    numeric_min = float("inf")
    maxima = np.zeros(5)
    for support in combinations(range(6), 3):
        s = pair["site_indices"](support)
        e = pair["site_indices"](i for i in range(6) if i not in support)
        zs, ze = sub(z, range(9), s), sub(z, range(9), e)
        qes, qss, jes = sub(q, e, s), sub(q, s, s), sub(j, e, s)
        d = vertical(horizontal(qes, -adj(ze)),
                     horizontal(zs, acb_mat(9, 9)))
        lower("D", d, arb(1)/3000)
        lower("Z_E adjoint", adj(ze), arb(1)/8)
        wd = d.solve(vertical(acb_mat(27, 9), eye(9)))
        wy = d.solve(vertical(jes, acb_mat(9, 27)))
        x = sub(wd, range(27), range(9))
        t = sub(wy, range(27), range(27))
        residual = horizontal(qss, -adj(zs))
        a = residual*wd
        b = residual*wy
        combined = horizontal(a, x)
        lower("[A,X]", combined, ball(SIGMA))
        upper("X", x, X_BOUND)
        upper("T", t, T_BOUND)
        upper("B", b, B_BOUND)
        upper("W_z", wd, WZ_BOUND)
        upper("W_y", wy, WY_BOUND)
        for site in range(3):
            lower("site X", sub(x, range(9*site, 9*site+9), range(9)), arb(1)/100)

        sigma = float(np.linalg.svd(midpoint(combined), compute_uv=False)[-1])
        numeric_min = min(numeric_min, sigma)
        gains = [np.linalg.norm(midpoint(m), ord=2) for m in (x, t, b, wd, wy)]
        maxima = np.maximum(maxima, gains)
        print("S", support, "| approximate sigma_min([A,X])", f"{sigma:.9f}",
              "| all ball inequalities passed", flush=True)

    expected = {
        "readout": 9, "D": 720, "Z_E adjoint": 180, "[A,X]": 360,
        "X": 180, "T": 540, "B": 540, "W_z": 180, "W_y": 540, "site X": 540,
    }
    assert totals == expected, totals
    print("positive ball leading minors", totals, "| total", sum(totals.values()))
    print("minimum approximate sigma_min([A,X])", f"{numeric_min:.12f}")
    print("maximum approximate gains X,T,B,W_z,W_y", [float(v) for v in maxima])


def certify_radii():
    r, radius = READOUT_RADIUS, FIELD_RADIUS
    # Ten sextic words have three W factors and two H factors. The quartic
    # contributes one W^3 word, and the sextic has a single W^5 word.
    assert CUBIC_BOUND == 6*10*4**2 + 48
    assert QUINTIC_BOUND == 6
    assert X_BOUND*r + T_BOUND*radius**3 < radius
    contraction = 3*T_BOUND*radius**2
    assert contraction < 1
    gain = 45
    assert F(X_BOUND)/(1-T_BOUND*radius**2) < gain
    assert T_BOUND*gain**3*r**2 < F(1, 100)
    assert WZ_BOUND + WY_BOUND*gain*radius**2 < 3001
    error = B_BOUND + CUBIC_BOUND + T_BOUND + QUINTIC_BOUND*radius**2
    assert error*gain**3*r**2 < F(1, 2) < SIGMA - 1
    residual_per_field = SIGMA*(1-T_BOUND*radius**2)/X_BOUND - error*radius**2
    assert residual_per_field > F(1, 50)
    print("exact radii | z <=", r, "| field norm <=", radius,
          "| contraction <=", contraction)
    print("error coefficient after division by ||z|| <=", error*gain**3*r**2,
          "| occupied residual / (||x|| sqrt(1+mu^2)) >", residual_per_field)
    print("CERTIFIED: all 20 triples, sigma_min([A,X]) >", SIGMA,
          "| every nonzero field of norm <= 1/256 with support <= 3"
          " has a fixed-Z descent for all real mu.", flush=True)


def main():
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable certificate assertions.")
    assert sha256((FOLDER / PAIR_SCRIPT).read_bytes()).hexdigest() == PAIR_SHA256
    pair = run_path(str(FOLDER / PAIR_SCRIPT))
    pair["verify_source"]()
    ctx.threads = 1
    original = run_path(str(FOLDER / "ch39-shell-gw-sextic-spectral-mode.py"))
    ctx.prec = 320
    zero = acb.zeta_zero(43)
    lo = arb("129.57870419995605098576803390617997360864095")
    hi = arb("129.57870419995605098576803390617997360864096")
    assert zero.real == arb(1)/2 and lo < zero.imag < hi
    assert [int(v.zeta_nzeros().unique_fmpz()) for v in (lo, hi)] == [42, 43]
    assert original["w"]["h"].overlaps(zero.imag)
    print("source", BASE, "| pair source", PAIR_REVISION,
          "| python-flint", flint.__version__, "| bits", ctx.prec,
          "| zero 43: endpoint counts 42,43", flush=True)
    a, b, q, j, z, indices = pair["operators"](original["w"])
    verify_original(pair, original, a, b, q, j, z, indices)
    certify_triples(pair, q, j, z)
    certify_radii()


if __name__ == "__main__":
    main()
