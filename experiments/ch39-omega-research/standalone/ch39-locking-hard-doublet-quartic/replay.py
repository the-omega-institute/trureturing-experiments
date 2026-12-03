"""Certify the hard weak-doublet quartic using the full characteristic polynomials."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
from sys import stderr
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import json

from flint import acb, arb, ctx
import numpy as np
import sympy as sp

PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
SOURCE_DIR = "experiments/ch39-omega-research/replay"
SOURCES = {
    "locking-scalar-spectrum": "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1",
    "locking-vector-spectrum": "65a4b48c33fe8948d00061838a210c84020d4d659a041362750600e56909bf40",
    "locking-coupling-match": "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1",
    "shell-zero-mass-hierarchy": "cadfaa0a49e8d6004e059c90a49295494532941b0f7a2d39847783ecda1c2ed4",
    "weighted-arc-zero-phase": "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b",
}
z, y, t, a, b = sp.symbols("z y t a b")


def load_sources(directory, download):
    paths = {}
    for name, digest in SOURCES.items():
        path = directory / f"ch39-{name}.py"
        if download:
            with urlopen(f"{RAW}/{PIN}/{SOURCE_DIR}/{path.name}", timeout=20) as response:
                data = response.read()
        else:
            data = path.read_bytes()
        assert sha256(data).hexdigest() == digest, path.name
        if download:
            path.write_bytes(data)
        paths[name] = path
    return {name: run_path(str(path)) for name, path in paths.items()}


def components(support):
    remaining = set(range(len(support)))
    while remaining:
        pending = [min(remaining)]
        block = []
        while pending:
            i = pending.pop()
            if i in remaining:
                remaining.remove(i)
                block.append(i)
                pending.extend(np.flatnonzero(support[i]))
        yield sorted(block)


def scalar_polynomials(scalar_source):
    wedge = scalar_source["CONTRACTIONS"]
    P = scalar_source["P"]
    labels = list(product(range(2), range(10), range(10)))
    L = np.zeros((50, 200), dtype=np.int64)
    for i, (field, row, col) in enumerate(labels):
        if field == 0:
            L[row::10, i] = [K[col, 3] for K in wedge]
    R = np.concatenate([P @ K for K in wedge])
    B2, C2, D2 = L.T @ L, L.T @ R, R.T @ R
    assert np.array_equal(D2, np.diag([2, 2, 2, 0, 0]))
    assert np.array_equal(B2 @ B2, B2)
    assert np.array_equal(B2 @ C2, C2)
    factors = Counter()
    for sign in (1, -1):
        J = np.column_stack([scalar_source["residual_column"](*label, sign) for label in labels])
        J = J.astype(np.int64)
        assert int(np.max(np.abs(J)))**2 * J.shape[0] < 2**62
        A = J.T @ J
        zeros = np.zeros_like(C2)
        constant = np.block([[2*A, zeros], [zeros.T, D2]])
        linear = np.block([[np.zeros_like(A), C2], [C2.T, np.zeros_like(D2)]])
        quadratic = np.zeros_like(constant)
        quadratic[:200, :200] = B2
        support = (constant != 0) | (linear != 0) | (quadratic != 0)
        for block in components(support):
            idx = np.ix_(block, block)
            # The Hessian is (M0 + y M1 + y² M2)/2 with t=y².
            M0, M1, M2 = (sp.Matrix(M[idx].tolist()) for M in (constant, linear, quadratic))
            polynomial = sp.Poly((2*z*sp.eye(len(block)) - M0 - y*M1 - y*y*M2).det(), z, y)
            assert all(j % 2 == 0 for (_, j), _ in polynomial.terms())
            in_t = sum(coef*z**i*t**(j//2) for (i, j), coef in polynomial.terms())
            for factor, n in sp.factor_list(in_t, z, t)[1]:
                factors[sp.Poly(factor, z).monic().as_expr().expand()] += n
    return factors


def vector_polynomials(vector_source):
    vector_source["verify"]()
    generators = []
    for i, j in combinations(range(5), 2):
        unit = sp.eye(5)[:, i] * sp.eye(5)[:, j].T
        generators.extend([((unit+unit.T)/2, i < 3 <= j),
                           (sp.I*(unit.T-unit)/2, i < 3 <= j)])
    for diag, divisor in [([1, -1, 0, 0, 0], 4), ([1, 1, -2, 0, 0], 12),
                          ([0, 0, 0, 1, -1], 4), ([-2, -2, -2, 3, 3], 60)]:
        generators.append((sp.diag(*diag)/sp.sqrt(divisor), False))
    gram = sp.Matrix([[sp.trace(U*V).simplify() for V, _ in generators] for U, _ in generators])
    assert gram == sp.eye(24)/2
    D = sp.Matrix([[(U*V+V*U)[3, 3].simplify() for V, _ in generators] for U, _ in generators])
    h, m = ([i for i, (_, mixed) in enumerate(generators) if mixed == flag]
            for flag in (False, True))
    assert D.extract(h, m) == sp.zeros(12)
    spectra = [D.extract(indices, indices).eigenvals() for indices in (h, m)]
    assert spectra == [{0: 9, sp.Rational(1, 2): 2, sp.Rational(4, 5): 1},
                       {0: 6, sp.Rational(1, 2): 6}]
    factors = Counter({z-b: 75})
    for sector, weights in zip((3, 1), spectra):
        for k, n in weights.items():
            block = sp.Matrix([[3*a+a*k*t, -sp.sqrt(sector*a*b)],
                               [-sp.sqrt(sector*a*b), b]])
            polynomial = (z*sp.eye(2)-block).det().expand()
            factors[polynomial] += n
    return factors


def trace_of_squares(factors, dimension):
    assert sum(n*sp.degree(poly, z) for poly, n in factors.items()) == dimension
    trace = 0
    for poly, n in factors.items():
        root_poly = sp.Poly(poly, z)
        coefficients = root_poly.all_coeffs()
        first = -coefficients[1]
        second = coefficients[2] if root_poly.degree() == 2 else 0
        trace += n*(first**2-2*second)
    return trace.expand()


def at_zero(poly, value):
    """Yield the mass and the coefficients of t and t² of each root."""
    coefficients = sp.Poly(poly, z).all_coeffs()
    total = -coefficients[1]
    total0, total1 = (value(total.subs(t, 0)), value(total.diff(t)))
    if len(coefficients) == 2:
        yield total0, total1, arb(0)
        return
    determinant = coefficients[2]
    det0, det1 = (value(determinant.subs(t, 0)), value(determinant.diff(t)))
    gap = (total0**2-4*det0).sqrt()
    assert gap > 0
    for sign in (-1, 1):
        # A vanishing constant determinant gives a root exactly at zero.
        mass = arb(0) if sign == -1 and determinant.subs(t, 0) == 0 else (total0+sign*gap)/2
        first = (total1*mass-det1)/(sign*gap)
        second = first*(total1-first)/(sign*gap)
        yield mass, first, second


def determinant_coefficients(factors, spin, gauge_inputs=None):
    def value(expr):
        if gauge_inputs:
            a_value, b_value = gauge_inputs
            return sum(arb(int(c.p))/int(c.q)*a_value**i*b_value**j
                       for (i, j), c in sp.Poly(expr, a, b).terms())
        return arb(int(expr.p))/int(expr.q)

    c = arb(3)/2 if spin == 1 else arb(5)/6
    names = ("mass_at_v_over_v2", "hard_quartic_at_v", "minus_mass_log_slope_over_v2",
             "minus_hard_quartic_log_slope", "light_log", "light_constant_at_v")
    sums = dict.fromkeys(names, arb(0))
    for poly, n in factors.items():
        for mass, first, second in at_zero(poly, value):
            if mass == 0:
                if first != 0:
                    assert first > 0
                    sums["light_log"] += n*first**2
                    sums["light_constant_at_v"] += n*first**2*(first.log()-c)
                continue
            assert mass > 0
            log_mass = mass.log()
            d1 = 2*mass*(log_mass-c+arb(1)/2)
            d2_half = log_mass-c+arb(3)/2
            sums["mass_at_v_over_v2"] += n*d1*first
            sums["hard_quartic_at_v"] += n*(d1*second+d2_half*first**2)
            sums["minus_mass_log_slope_over_v2"] += 4*n*mass*first
            sums["minus_hard_quartic_log_slope"] += 2*n*(2*mass*second+first**2)
    return {name: spin*total/(64*arb.pi()**2) for name, total in sums.items()}


def enclosed(value, lower, upper):
    assert arb(lower) < value < arb(upper), (value, lower, upper)


def verify(directory, download):
    ctx.prec = 180
    sources = load_sources(directory, download)
    scalar = scalar_polynomials(sources["locking-scalar-spectrum"])
    expected_scalar = {z: 116, z-2: 60, z-4: 49, z-6: 48, z-12: 8, z-48: 1,
                       z*z-10*z+12: 12, z-6-t/2: 42, z-10-t/2: 14}
    for total, det, count in [(7, 6, 6), (10, 12, 12), (14, 24, 6)]:
        expected_scalar[(z*z-(total+t/2)*z+det+3*t/2).expand()] = count
    assert scalar == Counter(expected_scalar)
    trace = sp.Poly(trace_of_squares(scalar, 410), t)
    assert trace.nth(1) == 566 and trace.nth(2) == 20

    # The pinned trace verifier prints a group census. Keep JSON on stdout.
    with redirect_stdout(stderr):
        vector = vector_polynomials(sources["locking-vector-spectrum"])
    trace = sp.Poly(trace_of_squares(vector, 123), t)
    assert trace.nth(1) == sp.Rational(144, 5)*a*a
    assert trace.nth(2) == sp.Rational(66, 25)*a*a

    cubic = sources["weighted-arc-zero-phase"]
    cubic["graph_blocks"]()
    numerator, denominator = sp.fraction(cubic["response"](3))
    cubic["positive_on_unit_interval"](denominator**2)
    _, _, match = sources["shell-zero-mass-hierarchy"]["parameters"]()
    S = determinant_coefficients(scalar, 1)
    prefactor = 1/(32*arb.pi()**2)
    enclosed(S["mass_at_v_over_v2"], ".92212227618359", ".92212227618360")
    enclosed(S["hard_quartic_at_v"], ".05969869162304", ".05969869162305")
    assert S["light_log"] == S["light_constant_at_v"] == 0
    assert (S["minus_hard_quartic_log_slope"]-20*prefactor).contains(0)

    def sample(epsilon):
        low, v, log_x, g5, g10 = match(epsilon, arb(1))
        assert (g5-g10).contains(0) and (g5-2*low).contains(0)
        V = determinant_coefficients(vector, 3, (g5**2, g10**2))
        total = {name: x+V[name] for name, x in S.items()}
        light_moment = arb(57)/50*low**4
        assert (V["light_log"]-3*light_moment*prefactor/2).contains(0)
        hard_slope = (20+3*(arb(66)/25*g5**4-light_moment))*prefactor
        assert (total["minus_hard_quartic_log_slope"]-hard_slope).contains(0)
        mass_slope = (566+arb(432)/5*g5**4)*prefactor
        assert (total["minus_mass_log_slope_over_v2"]-mass_slope).contains(0)
        time = total["mass_at_v_over_v2"]/total["minus_mass_log_slope_over_v2"]
        total["mass_zero_mu_over_v"] = time.exp()
        total["hard_quartic_at_mass_zero"] = (
            total["hard_quartic_at_v"]-time*total["minus_hard_quartic_log_slope"])
        return {"v_GeV": v, "g5": g5, "g10": g10,
                "lighter_bridge_mass_GeV": v*log_x.exp()*epsilon,
                "vector": V, "combined": total}

    def epsilon_at(u):
        evaluate = cubic["evaluated"]
        return evaluate(numerator, u)/evaluate(denominator, u)

    samples = []
    for index in range(11485, 11491):
        zero = acb.zeta_zero(index)
        assert zero.real == arb(1)/2 and zero.imag > 0
        eps = epsilon_at(1-1/(2*(zero.imag**2+arb(1)/4)))
        row = sample(eps)
        enclosed(row["v_GeV"], "760578745020976", "760578745020977")
        enclosed(row["lighter_bridge_mass_GeV"], "4.68e10", "4.70e10")
        V, total = row["vector"], row["combined"]
        enclosed(V["hard_quartic_at_v"], ".06067200277581", ".06067200277582")
        enclosed(total["mass_at_v_over_v2"], "1.35818114235459", "1.35818114235460")
        enclosed(total["hard_quartic_at_v"], ".12037069439885", ".12037069439886")
        enclosed(total["light_constant_at_v"], "-.00177185712025", "-.00177185712023")
        enclosed(total["light_log"], ".00079818729648", ".00079818729650")
        enclosed(total["minus_hard_quartic_log_slope"], ".12087924483903", ".12087924483905")
        enclosed(total["mass_zero_mu_over_v"], "1.74582583379885", "1.74582583379887")
        enclosed(total["hard_quartic_at_mass_zero"], ".05301343071128", ".05301343071131")
        samples.append({"index": index, "gamma": zero.imag, "epsilon": eps, **row})

    u = cubic["U"]
    numerator_derivative = numerator.diff(u)*denominator-numerator*denominator.diff(u)
    cubic["positive_on_unit_interval"](numerator_derivative)
    phase_enclosure = sample(epsilon_at(arb(0)).union(epsilon_at(arb(1))))
    enclosed(phase_enclosure["v_GeV"], "7.59e14", "7.63e14")
    phase_total = phase_enclosure["combined"]
    enclosed(phase_total["hard_quartic_at_v"], ".1203", ".1205")
    enclosed(phase_total["mass_zero_mu_over_v"], "1.7456", "1.7461")
    enclosed(phase_total["hard_quartic_at_mass_zero"], ".0529", ".0532")

    return {"pin": PIN, "precision_bits": ctx.prec,
            "scalar_factors": sorted((str(poly), n) for poly, n in scalar.items()),
            "vector_factors": sorted((str(poly), n) for poly, n in vector.items()),
            "scalar": S, "samples": samples, "all_cubic_phases": phase_enclosure}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="directory containing the five pinned Python sources")
    args = parser.parse_args()
    if args.pins:
        result = verify(args.pins, False)
    else:
        with TemporaryDirectory() as path:
            result = verify(Path(path), True)
    print(json.dumps(result, indent=2, default=lambda x: x.str(25)))
