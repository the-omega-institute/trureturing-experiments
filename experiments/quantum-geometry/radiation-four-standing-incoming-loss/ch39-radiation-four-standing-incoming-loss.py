"""Check the actual four-standing moving well and its oscillator corrections."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import product
from json import loads
from math import comb
from pathlib import Path
from runpy import run_path

import mpmath as mp

FROZEN_SHA = "9f045b36185cd895420491b1d20d4fa95e5c16902fb3ccc0fa466af2a214b248"
ZERO = (0,) * 6


def physical_family(frozen, cubic, quartic, root):
    s, *projective = root
    c = s**2
    sound = 1/mp.sqrt(3)
    volume = (2*mp.pi)**3
    alpha = mp.sqrt(2/volume)/(3*sound)

    def amplitude_map(t):
        matrix = mp.zeros(8)
        for i in range(4):
            omega = (i+1)*sound
            d = alpha*mp.sqrt(omega)
            b = 1/(omega*t)
            matrix[2*i, 2*i], matrix[2*i, 2*i+1] = -2*d*b, d
            matrix[2*i+1, 2*i], matrix[2*i+1, 2*i+1] = 3*d*b, -3*d
        return matrix

    raw = [z*(1 if i%2 == 0 else s) for i,z in enumerate([mp.mpf(1), *projective])]
    rotation = frozen["canonical_rotation"](mp.lu_solve(amplitude_map(c), mp.matrix(raw)))
    pull = frozen["pullback"]
    derivative = frozen["derivative"]

    def row(table, t, S):
        symbols = {m: volume*sum(frozen["real"](a)*t**(2*k)
                                 for k,a in enumerate(powers))
                   for m,powers in table.items()}
        return pull(symbols, amplitude_map(t)*S)

    negative = frozen["negative_hessian"](row(quartic, c, rotation))
    vector = mp.lu_solve(negative[1:, 1:], negative[1:, 0])
    shear = mp.eye(8)
    for i in range(6):
        shear[i+2, 1] = -vector[i]
        shear[0, i+2] = -(vector.T*frozen["symplectic"](3))[i]
    chart = rotation*shear
    normal = frozen["negative_hessian"](row(quartic, c, chart))
    assert min(mp.eigsy(normal, eigvals_only=True)) > 0
    assert mp.norm(normal[1:, 0]) < mp.mpf("1e-45")
    a = normal[0, 0]
    metric = (chart.T*chart)**-1
    free = {}
    for i in range(8):
        powers = [0]*8
        powers[i] = 2
        free[tuple(powers)] = (i//2+1)*sound/2
    free = pull(free, chart)

    def laplacian(symbol):
        result = defaultdict(mp.mpf)
        for i,j in product(range(8), repeat=2):
            for powers, value in derivative(derivative(symbol, i), j).items():
                result[powers] += metric[i,j]*value
        return result

    def family(h):
        t = c-h
        P3, P4 = row(cubic, t, chart), row(quartic, t, chart)
        L4 = laplacian(P4)
        result = defaultdict(mp.mpf)
        for terms, factor in zip((P4,P3,free,L4,laplacian(P3),laplacian(L4)),
                                 (1,1,1,-mp.mpf(1)/4,-mp.mpf(1)/4,mp.mpf(1)/32)):
            for powers, weight in terms.items():
                result[powers] += factor*weight
        return result

    return a, family


def verify_moving_powers(a, family):
    tolerance = mp.mpf("1e-40")
    initial = family(0)
    step = mp.mpf("1e-27")
    plus, minus = family(step), family(-step)
    slope = {m: (plus[m]-minus[m])/(2*step) for m in initial}
    C = initial[(3, 0)+ZERO]
    kappa = -slope[(4, 0)+ZERO]
    assert min(C,kappa,a) > 0
    K = 3*C/(4*kappa)
    ell = initial[(2,1)+ZERO]
    quartic_cross = slope[(3,1)+ZERO]
    b = (K**3*quartic_cross+K**2*ell-K)/(2*a*K**2)
    d0 = 3*K*K*quartic_cross+2*K*(ell-2*a*b)-mp.mpf(1)/4

    # These collected Taylor rows, unlike the numerical h-samples below, check
    # the support of every exponent down to h^-1 in the co-moving chart.
    polynomial = defaultdict(mp.mpf)
    for (i,j,*normal), at_zero in initial.items():
        normal = tuple(normal)
        for time_order, coefficient in ((0,at_zero),(1,slope[(i,j)+normal])):
            leading_order = -4*i+4*time_order
            if leading_order > -4:
                continue
            for nx,np in product(range(i+1),range(j+1)):
                order = leading_order+3*nx+np
                if order <= -4:
                    polynomial[(order,nx,np,normal)] += (
                        coefficient*comb(i,nx)*comb(j,np)*K**(i-nx)*b**(j-np))
    polynomial[(-8,0,0,ZERO)] -= b*K
    polynomial[(-7,0,1,ZERO)] -= K
    polynomial[(-4,1,1,ZERO)] -= mp.mpf(1)/4
    # Terms with derivative order two or greater in time only add scalar
    # -8 rows and pure transverse -4 rows at the displayed orders.
    allowed = {
        -12: {(0,0)},
        -8: {(0,0)},
        -6: {(0,2),(2,0)},
        -5: {(1,0)},
        -4: {(0,0),(1,1)},
    }
    for (order,nx,np,normal), value in polynomial.items():
        if (nx,np) not in allowed.get(order, set()):
            assert abs(value) < tolerance, (order,nx,np,normal,mp.nstr(value))
        elif order in (-12,-6) or (order == -4 and (nx,np)==(1,1)):
            assert normal == ZERO or abs(value) < tolerance
    assert abs(polynomial[(-6,0,2,ZERO)]+a*K*K) < tolerance
    assert abs(polynomial[(-6,2,0,ZERO)]+3*C*K/2) < tolerance
    assert abs(polynomial[(-4,1,1,ZERO)]-d0) < tolerance
    assert max(abs(value) for (order,x,p,normal),value in polynomial.items()
               if order == -8 and x == p == 0 and sum(normal) == 1) > tolerance

    previous = None
    for h in map(mp.mpf, ("1e-10","1e-11","1e-12")):
        actual = family(h)
        coefficient = sum(j*value*(K/h)**i*b**(j-1)
                          for (i,j,*normal),value in actual.items()
                          if j and not any(normal))
        # h^2 G_eta in physical coordinates matches the center speed K.
        defect = abs(h*h*coefficient-K)
        scaled_defect = defect/h
        if previous is not None:
            assert abs(scaled_defect/previous-1) < mp.mpf("0.01")
        previous = scaled_defect
        print("h",mp.nstr(h),"boosted velocity error / h",mp.nstr(scaled_defect,10))
    assert previous < mp.mpf("6.1e5")
    print("critical cubic",mp.nstr(C,11),"opening",mp.nstr(kappa,11),
          "well center factor",mp.nstr(K,11),"boost",mp.nstr(b,11))


def corrections_fixture():
    """Check all retained residual powers on noncommuting Hermite fixtures."""
    L = mp.diag([2,-1,-3,-5])
    M = mp.matrix([[3,1,2,0],[1,2,0,1],[2,0,1,2],[0,1,2,1]])
    P = mp.matrix([[1,2,0,1],[2,-1,2,0],[0,2,2,-1],[1,0,-1,2]])
    e0 = mp.matrix([1,0,0,0])
    A = mp.diag([-(2*j+1) for j in range(6)])
    X, D = mp.zeros(6), mp.zeros(6)
    for j in range(5):
        X[j,j+1] = X[j+1,j] = mp.sqrt(mp.mpf(j+1)/2)
    for j in range(4):
        D[j,j+2] = -mp.j*mp.sqrt((j+1)*(j+2))/2
        D[j+2,j] = D[j,j+2].conjugate()
    d = mp.mpf(7)/9

    def tensor(left,right):
        return mp.matrix([[left[i]*right[j] for j in range(6)] for i in range(4)])

    def left_solve(value):
        out = mp.matrix(value)
        for i in range(4):
            for j in range(6):
                out[i,j] = 0 if i == 0 else value[i,j]/(L[i,i]-2)
        return out

    for n in (0,1,2):
        chi = mp.matrix([int(j==n) for j in range(6)])
        mu = A[n,n]

        def right_solve(value):
            return mp.matrix([0 if j==n else value[j]/(A[j,j]-mu) for j in range(6)])

        chi1 = -right_solve(M[0,0]*X*chi)
        shift = (M[0,0]*X*chi1+P[0,0]*chi+d*D*chi)[n]
        assert abs(shift.imag) < mp.mpf("1e-70")
        chi2 = -right_solve(M[0,0]*X*chi1+(P[0,0]*mp.eye(6)+d*D)*chi)
        v0 = tensor(e0,chi)
        v1 = tensor(e0,chi1)
        v2 = tensor(e0,chi2)
        v3 = -left_solve(M*v0*X.T)
        v4 = -left_solve(M*v1*X.T+P*v0)
        state = {0:v0,1:v1,2:v2,3:v3,4:v4}
        residual = defaultdict(lambda: mp.zeros(4,6))
        for order,v in state.items():
            residual[order-8] += (L-2*mp.eye(4))*v
            residual[order-6] += v*(A-mu*mp.eye(6)).T
            residual[order-5] += M*v*X.T
            residual[order-4] += (P-shift*mp.eye(4))*v+d*v*D.T
        assert max(mp.norm(value) for k,value in residual.items() if k < -3) < mp.mpf("1e-70")
        assert mp.norm(residual[-3]) > 1
    print("finite oscillator residual checks", 3)


def main():
    mp.mp.dps = 85
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    for key,name in (("frozen","radiation-four-standing-frozen-channels"),
                     ("threshold","radiation-four-standing-threshold"),
                     ("two","radiation-two-standing-drift")):
        parser.add_argument("--"+key, type=Path, default=sibling/name/("ch39-"+name+".py"))
    parser.add_argument("--root-seed", type=Path,
                        default=sibling/"radiation-four-standing-threshold/root-seed.json")
    args = parser.parse_args()
    assert sha256(args.frozen.read_bytes()).hexdigest() == FROZEN_SHA
    frozen = run_path(str(args.frozen))
    assert sha256(args.threshold.read_bytes()).hexdigest() == frozen["THRESHOLD_SHA"]
    assert sha256(args.root_seed.read_bytes()).hexdigest() == frozen["ROOT_SHA"]
    threshold = run_path(str(args.threshold))
    assert sha256(args.two.read_bytes()).hexdigest() == threshold["PINS"]["two"][1]
    two = run_path(str(args.two))
    cubic, quartic = threshold["tables"](two["FourierPolynomial"],two["interpolate"])
    root = list(map(mp.mpf,loads(args.root_seed.read_text())["center"]))
    verify_moving_powers(*physical_family(frozen,cubic,quartic,root))
    corrections_fixture()


if __name__ == "__main__":
    main()
