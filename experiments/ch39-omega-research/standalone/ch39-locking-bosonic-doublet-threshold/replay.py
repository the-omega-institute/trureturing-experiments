"""Independent integer-moment and Arb replay of the fixed bosonic doublet response."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import json

from flint import acb, arb, ctx, fmpz_mat
import numpy as np
import sympy as sp

PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
SOURCES = {
    "locking-scalar-spectrum": "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1",
    "locking-coupling-match": "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1",
    "shell-zero-mass-hierarchy": "cadfaa0a49e8d6004e059c90a49295494532941b0f7a2d39847783ecda1c2ed4",
    "weighted-arc-zero-phase": "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b",
}
RATIONAL_MASSES = (0, 2, 4, 6, 10, 12, 48)


def load_pins(directory, download):
    for name, digest in SOURCES.items():
        path = directory / f"ch39-{name}.py"
        if download:
            with urlopen(f"{RAW}/{PIN}/experiments/ch39-omega-research/replay/{path.name}",
                         timeout=20) as response:
                data = response.read()
        else:
            data = path.read_bytes()
        assert sha256(data).hexdigest() == digest, path.name
        if download:
            path.write_bytes(data)
    return (run_path(str(directory / f"ch39-{name}.py"))
            for name in ("weighted-arc-zero-phase", "shell-zero-mass-hierarchy"))


def trace(matrix):
    return sum(int(matrix[i, i]) for i in range(matrix.nrows()))


def integer_matrix(matrix):
    return fmpz_mat(matrix.tolist())


def scalar_moments():
    """Build the five residuals directly, independently of the pinned spectrum code."""
    pairs = list(combinations(range(5), 2))
    P = np.diag([int(j < 3) for i, j in pairs])
    Q = np.eye(10, dtype=int) - P
    wedge = np.zeros((5, 10, 5), dtype=int)
    for row, (i, j) in enumerate(pairs):
        wedge[j, row, i] = 1
        wedge[i, row, j] = -1
    T0 = sum(k.T @ P @ k for k in wedge)
    assert np.array_equal(T0, np.diag([2, 2, 2, 0, 0]))
    R = np.concatenate([P @ k for k in wedge])
    labels = list(product(range(2), range(10), range(10)))
    L = []
    jacobians = [[], []]
    for field, row, col in labels:
        U = np.zeros((10, 10), dtype=int)
        Z = U.copy()
        (U if field == 0 else Z)[row, col] = 1
        L.append(np.concatenate([U @ k[:, 3] for k in wedge]))
        for residuals, sign in zip(jacobians, (1, -1)):
            dN = P @ U + sign * U.T @ P
            dT = sum(k.T @ dN @ k for k in wedge)
            terms = [dN + Q @ Z + sign * Z.T @ Q,
                     U @ Q + sign * P @ Z.T,
                     sign * U.T @ Q + P @ Z,
                     np.array([dN.trace()])]
            terms.extend(U @ k @ (T0-2*np.eye(5, dtype=int)) + P @ k @ dT
                         for k in wedge)
            residuals.append(np.concatenate([term.ravel() for term in terms]))
    L = np.column_stack(L)
    B2 = integer_matrix(L.T @ L)
    C2 = integer_matrix(L.T @ R)
    assert np.array_equal(R.T @ R, T0)
    assert B2*B2 == B2
    assert B2*C2 == C2
    assert trace(B2) == 40
    assert C2.transpose()*C2 == integer_matrix(T0)
    identity = integer_matrix(np.eye(200, dtype=int))
    # Rows of the moment table are tr(A^k), tr(A^k B), tr(C^T A^k C).
    moments = np.zeros((9, 3), dtype=object)
    for residuals in jacobians:
        J = np.column_stack(residuals)
        A = integer_matrix(J.T @ J)
        positive_poly = A*A - 10*A + 12*identity
        for eigenvalue in RATIONAL_MASSES[1:]:
            positive_poly = positive_poly*(A-eigenvalue*identity)
        assert A*positive_poly == fmpz_mat(200, 200)
        # The polynomial is nonzero at zero and zero at every positive root.
        assert (2*B2-C2*C2.transpose())*positive_poly == fmpz_mat(200, 200)
        power = identity
        for k in range(9):
            moments[k, 0] += trace(power)
            moments[k, 1] += sp.Rational(trace(power*B2), 2)
            moments[k, 2] += sp.Rational(trace(C2.transpose()*power*C2), 4)
            power = power*A

    # Invert moments over Q. For a conjugate pair use the sum and sqrt(13)
    # times the difference of its weights as the two unknowns.
    system = []
    rational_part, radical_part = 1, 0
    for k in range(9):
        system.append([s**k for s in RATIONAL_MASSES] + [rational_part, radical_part])
        rational_part, radical_part = (5*rational_part+13*radical_part,
                                        rational_part+5*radical_part)
    weights = sp.Matrix(system).inv()*sp.Matrix(moments.tolist())
    rows = {sp.Integer(s): tuple(weights[i, :]) for i, s in enumerate(RATIONAL_MASSES)}
    for sign in (-1, 1):
        rows[5+sign*sp.sqrt(13)] = tuple(
            sp.simplify((weights[7, j]+sign*weights[8, j]/sp.sqrt(13))/2)
            for j in range(3))
    expected = {
        0: (112, sp.Rational(3, 2), sp.Rational(3, 2)),
        2: (66, sp.Rational(3, 10), 0), 4: (49, 0, 0),
        6: (96, sp.Rational(45, 2), sp.Rational(3, 2)),
        10: (14, 7, 0), 12: (14, sp.Rational(27, 10), 0), 48: (1, 0, 0),
        5-sp.sqrt(13): (24, 3-6*sp.sqrt(13)/13, 0),
        5+sp.sqrt(13): (24, 3+6*sp.sqrt(13)/13, 0),
    }
    assert rows == expected
    assert sum(n for n, b, c in rows.values()) == 400
    assert sp.simplify(sum(b*s+c for s, (n,b,c) in rows.items())) == 283
    # B is B2/2 in each realification. tr(B^2) = 20.
    assert 2*trace(B2*B2)/4 == 20
    return rows


def group_weights():
    basis = []
    for i, j in combinations(range(5), 2):
        real, imag = sp.zeros(5), sp.zeros(5)
        real[i,j] = real[j,i] = sp.Rational(1,2)
        imag[i,j], imag[j,i] = -sp.I/2, sp.I/2
        basis.extend([(real, i < 3 <= j), (imag, i < 3 <= j)])
    for j in range(1, 5):
        diagonal = [1]*j + [-j] + [0]*(4-j)
        basis.append((sp.diag(*diagonal)/sp.sqrt(2*j*(j+1)), False))
    weak = sp.eye(5)[:, 3]
    anticommutator = sp.Matrix(24, 24, lambda i,j: sp.simplify(
        (weak.T*(basis[i][0]*basis[j][0]+basis[j][0]*basis[i][0])*weak)[0]))
    gram = sp.Matrix(24, 24, lambda i,j: sp.simplify(sp.trace(basis[i][0]*basis[j][0])))
    assert gram == sp.eye(24)/2
    cm = sum(anticommutator[i,i] for i, (_, mixed) in enumerate(basis) if mixed)
    ch = sp.trace(anticommutator)-cm
    assert (ch,cm) == (sp.Rational(9,5),3)
    assert sp.trace(anticommutator**2) == sp.Rational(66,25)
    return ch, cm


def as_arb(value):
    r = sp.Symbol("r")
    result = arb(0)
    for c in sp.Poly(sp.expand(value).subs(sp.sqrt(13),r),r).all_coeffs():
        result = result*arb(13).sqrt()+arb(int(c.p))/int(c.q)
    return result


def enclosed(value, lower, upper):
    assert arb(lower) < value < arb(upper), (value, lower, upper)


def scalar_response(rows, ratio):
    direct = arb(0)
    mixing = arb(0)
    for s, (_,b,c) in rows.items():
        mass = as_arb(s)
        f = mass*((mass/ratio**2).log()-1) if s else arb(0)
        direct += as_arb(b)*f
        mixing += as_arb(c)*(f+1+2*ratio.log())/(mass-1)
    return direct/(32*arb.pi()**2), mixing/(32*arb.pi()**2)


def vector_response(g5, g10, ch, cm, ratio):
    a,b = 3*g5**2,g10**2
    gap = ((a-b)**2+4*g5**2*g10**2).sqrt()
    masses = [a+b,(a+b+gap)/2,(a+b-gap)/2]
    weights = [as_arb(ch)*a/(a+b), as_arb(cm)*(1+(a-b)/gap)/2,
               as_arb(cm)*(1-(a-b)/gap)/2]
    assert (g5**2*sum(w*m for w,m in zip(weights,masses))-72*g5**4/5).contains(0)
    return 3*g5**2/(32*arb.pi()**2)*sum(
        w*m*((m/ratio**2).log()-arb(1)/3) for w,m in zip(weights,masses))


def verify(directory, download):
    ctx.prec = 180
    rows = scalar_moments()
    ch,cm = group_weights()
    direct,mixing = scalar_response(rows,arb(1))
    scalar = direct+mixing
    enclosed(scalar,".92212227618359",".92212227618360")
    enclosed(mixing,".00071294348366",".00071294348367")
    scalar_slope = 283/(16*arb.pi()**2)
    cubic, matching = load_pins(directory,download)
    cubic["graph_blocks"]()
    numerator,denominator = sp.fraction(cubic["response"](3))
    evaluate = cubic["evaluated"]
    _,_,fit = matching["parameters"]()
    output = {"scalar_rows":[[str(s),*[str(x) for x in row]] for s,row in rows.items()],
              "scalar_direct":str(direct),"scalar_mixing":str(mixing),
              "scalar_at_v":str(scalar),"scalar_minus_log_slope":str(scalar_slope),
              "samples":[]}
    for index in range(11485,11491):
        zero = acb.zeta_zero(index)
        assert zero.real == arb(1)/2 and zero.imag > 0
        u = 1-1/(2*(zero.imag**2+arb(1)/4))
        epsilon = evaluate(numerator,u)/evaluate(denominator,u)
        low,v,_,g5,g10 = fit(epsilon,arb(1))
        enclosed(v,"760578745020976","760578745020977")
        assert (g5-g10).contains(0) and (g5-2*low).contains(0)
        vector = vector_response(g5,g10,ch,cm,arb(1))
        slope = scalar_slope+27*g5**4/(10*arb.pi()**2)
        combined = scalar+vector
        enclosed(vector,".43605886617100",".43605886617101")
        enclosed(combined,"1.35818114235459","1.35818114235460")
        enclosed(slope,"2.43738985009808","2.43738985009809")
        enclosed(combined*v**2,"7.856e29","7.858e29")
        grid = {}
        for ratio in (arb(1)/2,arb(1),arb(2)):
            value = sum(scalar_response(rows,ratio))+vector_response(g5,g10,ch,cm,ratio)
            assert (value-combined+slope*ratio.log()).contains(0)
            grid[str(ratio)] = str(value)
        # Explicit quartic log slope of the entire scalar + vector potential.
        quartic_slope = -(20+3*arb(66)/25*g5**4)/(32*arb.pi()**2)
        output["samples"].append({"index":index,"gamma":str(zero.imag),
            "epsilon":str(epsilon),"g5":str(g5),"g10":str(g10),"v_GeV":str(v),
            "vector_at_v":str(vector),"combined_at_v":str(combined),
            "combined_GeV2":str(combined*v**2),"minus_log_slope":str(slope),
            "zero_mu_over_v":str((combined/slope).exp()),
            "grid_mu_over_v":grid,"quartic_explicit_log_slope":str(quartic_slope)})
    print(json.dumps(output,indent=2))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins",type=Path,help="directory containing the four pinned Python sources")
    args = parser.parse_args()
    if args.pins:
        verify(args.pins,False)
    else:
        with TemporaryDirectory() as directory:
            verify(Path(directory),True)
