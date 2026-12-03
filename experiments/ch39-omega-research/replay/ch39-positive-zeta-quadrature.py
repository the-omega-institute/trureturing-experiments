#!/usr/bin/env python3
"""Positive actual-zero cubature. Default replay uses only Python and Arb."""
import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

PRIMES = (2, 3, 5, 7)
PREFIX = 512
FREQ = sorted([m for m in product((-1, 0, 1), repeat=4) if m > (0,)*4]
              + [tuple(2*int(i == j) for i in range(4)) for j in range(4)])
D = 1 + 2*len(FREQ)
ORDINALS = (
    18, 31, 46, 56, 58, 60, 73, 77, 86, 88, 89, 90,
    116, 121, 123, 124, 137, 140, 144, 174, 177, 181, 185, 188,
    201, 211, 214, 221, 225, 226, 239, 244, 262, 264, 265, 269,
    270, 281, 284, 292, 306, 313, 324, 325, 346, 358, 364, 365,
    367, 381, 382, 387, 398, 400, 406, 408, 409, 418, 426, 429,
    430, 431, 435, 440, 441, 448, 450, 454, 455, 459, 461, 465,
    468, 469, 472, 474, 476, 479, 480, 485, 487, 489, 490, 491,
    495, 501, 504, 510, 512,
)
PINS = {
    "ch39-mixed-plaquette-index.py": (
        "2466382419731213a2822b8582185911e8520616",
        "f36442347a632fae1c0146bdd57fea9e1c5a3eaa04830343b85ec3909f0241bc"),
    "ch39-prime-basepoint-chiral.py": (
        "bd4072f14f6fd51117275c4dbe25102885d89871",
        "369071027df1f1b03d5321e9d3236a200e52f129727166518bdc2e1a1967e3e4"),
    "ch39-five-step-orientation-loop.py": (
        "2466382419731213a2822b8582185911e8520616",
        "7dd54272e12009159946affc774989eca4bb9e764a7c04b2a430eadfc6e7a4c1"),
}
P_DEN = 2**64
W_DEN = 2**48
BOUND_DEN = 10**24


def require(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def discover():
    """Float64 support discovery, never used as proof."""
    import numpy as np
    ctx.prec = 64
    ctx.threads = 1
    heights = np.array([float(z.imag) for z in acb.zeta_zeros(1, PREFIX)])
    angles = np.outer(heights, np.log([2, 3, 5, 7]))
    phase = np.array(FREQ) @ angles.T
    A = np.vstack([np.ones(len(heights)), np.cos(phase), np.sin(phase)])
    b = np.zeros(D)
    b[0] = 1
    # Find interior weights by minimizing log sum exp dual.
    M = A[1:]
    t = np.zeros(D-1)
    for it in range(100):
        v = t @ M
        p = np.exp(v-v.max())
        p /= p.sum()
        g = M @ p
        if np.linalg.norm(g, np.inf) < 1e-13:
            break
        H = (M*p) @ M.T - np.outer(g,g)
        step = np.linalg.solve(H,g)
        loss = np.log(np.exp(v-v.max()).mean()) + v.max()
        rate = 1.0
        while rate > 1e-8:
            w = (t-rate*step) @ M
            trial = np.log(np.exp(w-w.max()).mean()) + w.max()
            if trial < loss-1e-4*rate*(g @ step):
                break
            if trial <= loss and np.linalg.norm(g,np.inf) < 1e-7:
                break
            rate *= 0.5
        t -= rate*step
    else:
        raise RuntimeError("interior search failed")
    # Reduce the support without changing moments: eliminate an endpoint along a
    # null vector on the first D+1 active columns, taking a full SVD.
    active = list(range(len(heights)))
    while len(active) > D:
        chosen = active[:D+1]
        _, _, vh = np.linalg.svd(A[:,chosen], full_matrices=True)
        v = vh[-1]
        if v[np.argmax(abs(v))] < 0:
            v = -v
        ratios = np.where(v>1e-12, p[chosen]/np.maximum(v,1e-12), np.inf)
        k = int(np.argmin(ratios))
        p[chosen] -= ratios[k]*v
        p[chosen[k]] = 0
        active.remove(chosen[k])
    B = A[:,active]
    w = np.linalg.solve(B,b)
    require(w.min() > 0, 'float64 basic weights')
    return tuple(i+1 for i in active)


def dyadic_round(value, denominator):
    """Take the exact midpoint, round to nearest dyadic, ties upward."""
    integer = (value.mid() * denominator + arb(1)/2).floor().unique_fmpz()
    require(integer is not None, "unique rounded integer")
    return int(integer)


def bound(value):
    """Strict rational upper bound in units of 10^-24."""
    integer = (value.upper() * BOUND_DEN).ceil().unique_fmpz()
    require(integer is not None, "upper endpoint ceiling")
    result = int(integer) + 1
    require(value < arb(result)/BOUND_DEN, "strict upper bound")
    return result


def matrix_norm(matrix):
    return max(sum(abs(matrix[i, j]) for j in range(matrix.ncols())).upper()
               for i in range(matrix.nrows()))


def main(ordinals):
    ctx.prec, ctx.threads = 192, 1
    require(D == 89 and len(ordinals) == D and len(set(ordinals)) == D
            and min(ordinals) >= 1 and max(ordinals) <= PREFIX, "square support")
    modules = {}
    for filename, (_, digest) in PINS.items():
        path = Path(__file__).with_name(filename)
        require(sha256(path.read_bytes()).hexdigest() == digest, f"pinned {filename}")
        modules[filename] = run_path(str(path))
    helpers = modules["ch39-prime-basepoint-chiral.py"]
    mixed = modules["ch39-mixed-plaquette-index.py"]
    flux = modules["ch39-five-step-orientation-loop.py"]
    rows, angles = zip(*(helpers["actual_basepoint"](n) for n in ordinals))
    products = [[sum(k*a for k, a in zip(m, theta)) for theta in angles] for m in FREQ]
    A = arb_mat([[1]*D] + [[t.cos() for t in line] for line in products]
                + [[t.sin() for t in line] for line in products])
    # The inverse of the midpoint matrix is merely a proposal for the exact dyadic P.
    inverse = A.mid().inv()
    preconditioner_ints = [[dyadic_round(inverse[i, j], P_DEN) for j in range(D)]
                           for i in range(D)]
    P = arb_mat([[arb(v)/P_DEN for v in row] for row in preconditioner_ints])
    require(all(value.is_exact() for value in P.entries()), "exact dyadic preconditioner")
    eye = arb_mat([[int(i == j) for j in range(D)] for i in range(D)])
    target = arb_mat([[int(i == 0)] for i in range(D)])
    rho = matrix_norm(eye-P*A)
    require(rho < arb(2)**-50, "contraction")

    nums = [dyadic_round(P[i, 0], W_DEN) for i in range(D)]
    nums[nums.index(max(nums))] += W_DEN-sum(nums)
    require(min(nums) > 0 and sum(nums) == W_DEN, "positive rational unit mass")
    w = arb_mat([[arb(n)/W_DEN] for n in nums])
    require(all(value.is_exact() for value in w.entries()), "exact rational weight")
    residual = target-A*w
    preconditioned = matrix_norm(P*residual)
    correction = preconditioned/(1-rho)
    require(correction < arb(min(nums))/W_DEN, "strict positivity of implicit weights")
    moment = max((residual[1+i,0]**2 + residual[1+i+len(FREQ),0]**2).sqrt().upper()
                 for i in range(len(FREQ)))
    moment_budget = arb(4)/10**14
    require(moment < moment_budget, "uniform absolute complex moment error")
    # A direct character calculation checks the row ordering and actual weights.
    for m, line in zip(FREQ, products):
        actual = sum(arb(n)/W_DEN * acb(0, t).exp() for n, t in zip(nums, line))
        require(abs(actual) < moment_budget, f"complex moment {m}")

    # The pinned example has a nonconstant negative density and noncommuting loops.
    frame = flux["split_frame"](tuple(-x for x in flux["SHORT"]), flux["LONG"])
    require(flux["split_frame"](flux["SHORT"], flux["LONG"]) == helpers["FRAME"],
            "original frames agree")
    require(sum(map(mixed["pfaffian"], frame)) == -3, "negative index")
    h, a, alpha = arb(1)/256, arb(1)/2, arb(1)/100
    tau = 2*arb.pi()
    k = 3*tau + 2*tau**2*alpha + 2*a**2
    d = tau**3*alpha + 4*a**3
    c = 15/(4*arb.pi()**2)
    local_bias = c*(2*k*d*h+k**3*h**2)
    # q=-3+3b-c+2bc, with b=tau*alpha*(cos x1+cos x2),
    # c=tau*alpha*(cos x3+cos x4), so nonconstant Fourier l1 <= 8t+8t^2.
    t = tau*alpha
    nonconstant_l1 = 8*t + 8*t**2
    quadrature = nonconstant_l1*moment_budget
    raw_error = arb(1)/10**10
    readout_error = 6*raw_error/(8*arb.pi()**2*h**4)
    # Optional finite address precision: round the actual node to a dyadic
    # torus coordinate and bound the transported density difference.
    address_den = 2**40
    addresses = []
    for theta in angles:
        turns = [angle/tau for angle in theta]
        nearest = [dyadic_round(turn, address_den) for turn in turns]
        require(all(abs(turn-arb(n)/address_den) < arb(1)/address_den
                    for turn, n in zip(turns, nearest)), "finite coordinate precision")
        addresses.append([n % address_den for n in nearest])
    address_error = 8*c*k*d/address_den
    total = local_bias + quadrature + readout_error + address_error
    require(total < arb(1)/2, "integer recovery")
    values, densities = [], []
    for theta in angles:
        curvature, loops = mixed["test_field"](frame, theta, h, a, alpha)
        q = mixed["density"](curvature)
        val, _ = mixed["observable"](loops, h)
        b, e = [t*sum(theta[j].cos() for j in pair) for pair in ((0,1),(2,3))]
        polynomial = -3+3*b-e+2*b*e
        require((q-polynomial).contains(0), "pinned Fourier density")
        require(abs(val-polynomial) < local_bias, "pointwise local bias")
        require(abs(mixed["comm"](loops[(0,1)], loops[(2,3)])[0,3]) > arb(1)/10**11,
                "noncommuting loops")
        values.append(val)
        densities.append(polynomial)
    weights = [arb(n)/W_DEN for n in nums]
    mean = sum(weight*value for weight,value in zip(weights, values))
    mean_q = sum(weight*q for weight,q in zip(weights, densities))
    require(abs(mean_q+3) < quadrature, "finite density quadrature")
    require(abs(mean+3) < total, "weighted mixed trace cross-check")

    return {
        "source_commit_sha256": PINS,
        "arb_bits": ctx.prec,
        "candidate_prefix": PREFIX,
        "real_matrix_dimension": D,
        "frequency_representatives": FREQ,
        "height_dyadic_denominator": 2**100,
        "weight_dyadic_denominator": W_DEN,
        "rows_ordinal_height_lower_weight_numerator": [
            [row["n"], row["height_dyadic_numerators"][0], num]
            for row, num in zip(rows, nums)],
        "numbered_zero_checks": len(rows),
        "preconditioner_dyadic_denominator": P_DEN,
        "preconditioner_integer_sha256": sha256(json.dumps(preconditioner_ints, separators=(",",":")).encode()).hexdigest(),
        "bound_denominator": BOUND_DEN,
        "contraction_norm_upper": bound(rho),
        "preconditioned_residual_norm_upper": bound(preconditioned),
        "implicit_weight_correction_sup_upper": bound(correction),
        "rational_min_weight_numerator": min(nums),
        "rational_max_weight_numerator": max(nums),
        "complex_moment_error_upper": bound(moment),
        "conservative_complex_moment_error": "4e-14",
        "address_dyadic_denominator": address_den,
        "address_numerators_in_row_order": addresses,
        "worked_example": {
            "index": -3, "h": "1/256", "ordinary_real_trace_absolute_error": "1/10000000000",
            "curvature_bound_upper": bound(k), "first_derivative_bound_upper": bound(d),
            "local_bias_upper": bound(local_bias),
            "density_fourier_nonconstant_l1_upper": bound(nonconstant_l1),
            "quadrature_error_upper": bound(quadrature),
            "readout_error_upper": bound(readout_error),
            "finite_address_density_error_upper": bound(address_error),
            "total_error_upper": bound(total),
            "weighted_mixed_trace_estimate": helpers["center"](mean),
            "weighted_density_estimate": helpers["center"](mean_q),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--discover", action="store_true", help="search support with NumPy, then certify")
    args = parser.parse_args()
    print(json.dumps(main(discover() if args.discover else ORDINALS), indent=2, sort_keys=True))
