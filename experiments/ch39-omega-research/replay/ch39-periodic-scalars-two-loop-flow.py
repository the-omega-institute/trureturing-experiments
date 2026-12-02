#!/usr/bin/env python3
"""Validated two-loop heat interpolation at zero Wilson angle."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py":
        "1eb4217abf64e6b6be38a20cf39a8ce4355d8a4163844f3d20b2d48e8dd4d883",
    "ch39-periodic-scalars-zero-wilson-crossing.py":
        "45f6316dcf0f9ca6681b7eea1012730a478495dc89db2c80c31925d3ffb3ae0f",
    "ch39-small-wilson-angle-excludes-all-common-matching-windows.py":
        "3c4cbd4f14ef7b8fbc3ac5560e9256ffd583d9a5ff6cb09f98a7b0f09b3b6778",
    "ch39-uniform-collision-gauge-window-on-interior.py":
        "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
}
P = (5, -3, -2)


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def ball(value):
    rational = F(value)
    return arb(rational.numerator) / rational.denominator


def box(lo, hi):
    return ball(lo).union(ball(hi))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def project(left, matrix):
    return tuple(dot(left, column) for column in zip(*matrix, strict=True))


def coefficients(model, source):
    reps = tuple((q, w, c) for q, c, w in model["FAMILY"])
    invariants = source["invariants"]
    dirac_beta, dirac_matrix = source["dirac_group"](reps)

    def scalars(representations):
        terms = tuple(invariants(*rep) for rep in representations)
        beta = tuple(sum(F(index[i], 3) for index, _ in terms) for i in range(3))
        matrix = tuple(tuple(sum(4 * index[i] * casimir[j]
                                 + (F(2, 3) * source["ADJOINT"][i] * index[i]
                                    if i == j else 0)
                                 for index, casimir in terms)
                             for j in range(3)) for i in range(3))
        return beta, matrix

    h_rep = (3, 2, 1)
    f_beta, f_matrix = scalars(reps * model["COPIES"])
    h_beta, h_matrix = scalars((h_rep,) * 8)
    two_d_beta, two_d_matrix = source["dirac_group"]((h_rep,) * 2)
    require(h_beta == two_d_beta == (F(4, 5), F(4, 3), 0), "doublet beta")
    require(f_beta == (6, 6, 6) and dirac_beta == (F(8, 3),) * 3, "family beta")
    delta = tuple(tuple(x-y for x, y in zip(a, b, strict=True))
                  for a, b in zip(h_matrix, two_d_matrix, strict=True))
    require(delta == ((F(27, 25), F(27, 5), 0), (F(9, 5), 1, 0), (0, 0, 0)),
            "scalar minus Dirac two-loop matrix")
    require(project(P, delta) == (0, 24, 0), "projection of matrix difference")
    # Reconstruct the SM from three Weyl families, one Higgs and gauge terms.
    s_beta, s_matrix = scalars((h_rep,))
    sm_beta = tuple(F(3, 2)*dirac_beta[i] + s_beta[i]
                    - F(11, 3)*source["ADJOINT"][i] for i in range(3))
    sm_matrix = tuple(tuple(F(3, 2)*dirac_matrix[i][j] + s_matrix[i][j]
                            - (F(34, 3)*source["ADJOINT"][i]**2 if i == j else 0)
                            for j in range(3)) for i in range(3))
    require(sm_beta == source["SM_BETA"] and sm_matrix == source["SM_MATRIX"], "SM")
    for label, beta, matrix in (("SM", sm_beta, sm_matrix), ("family", f_beta, f_matrix),
                                ("H", h_beta, h_matrix), ("Dirac", dirac_beta, dirac_matrix)):
        print(label, tuple(map(str, beta)), [tuple(map(str, row)) for row in matrix])
        print("  P matrix", tuple(map(str, project(P, matrix))))
    return (sm_beta, f_beta, h_beta, dirac_beta), (sm_matrix, f_matrix, h_matrix, dirac_matrix)


class Flow:
    def __init__(self, betas, matrices, mass, tail, floors=(10, 10, 10)):
        self.two_pi = 2 * arb.pi()
        self.norm = 2 * self.two_pi**2
        self.initial = tuple(2*self.two_pi/arb(g)**2
                             for g in ("0.467453", "0.63811", "1.0583"))
        self.mass_squared = ((arb(10**6))**2, (mass/1000)**2)
        self.betas = tuple(tuple(ball(x)/self.two_pi for x in (*b, dot(P, b)))
                           for b in betas[:3])
        self.matrices = tuple(tuple(tuple(ball(x)/self.norm for x in row)
                                    for row in (*B, project(P, B))) for B in matrices[:3])
        self.tail = tail
        self.floors = floors

    def jets(self, t, A, order):
        # f, df/dt and d²f/dt² along a solution of the zero-mode ODE.
        z = tuple(m*(-2*t).exp() for m in self.mass_squared)
        k = tuple((-x).exp() for x in z)
        weights = [(arb(1), *k)]
        if order >= 1:
            weights.append((arb(0), *(2*x*y for x, y in zip(z, k, strict=True))))
        if order >= 2:
            weights.append((arb(0), *(4*x*(x-1)*y for x, y in zip(z,k,strict=True))))
        b = [tuple(dot(w, row) for row in zip(*self.betas, strict=True)) for w in weights]
        B = [tuple(tuple(dot(w, col) for col in zip(*rows, strict=True))
                   for rows in zip(*self.matrices, strict=True)) for w in weights]
        inv = tuple(1/a for a in A)
        f = tuple(-bi-dot(row, inv) for bi, row in zip(b[0], B[0], strict=True))
        if order == 0:
            return (f,)
        inv1 = tuple(-v*x*x for v,x in zip(f[:3],inv,strict=True))
        df = tuple(-bi-dot(row, inv)-dot(old, inv1)
                   for bi,row,old in zip(b[1],B[1],B[0],strict=True))
        if order == 1:
            return f, df
        inv2 = tuple(2*v*v*x**3-d*x*x for v,d,x in zip(f[:3],df[:3],inv,strict=True))
        ddf = tuple(-bi-dot(row,inv)-2*dot(mid,inv1)-dot(old,inv2)
                    for bi,row,mid,old in zip(b[2],B[2],B[1],B[0],strict=True))
        return f, df, ddf

    def advance(self, t, h, state):
        A = state[:3]
        span = t.union(t+h)
        # First-exit tube for the truncated ODE and for the full ODE,
        # whose omitted heat weights give at most tail in each row.
        pad = arb("0.1")
        tube = tuple(a+arb(0,pad) for a in A)
        require(all(a > floor for a, floor in zip(tube, self.floors, strict=True)),
                "inverse coupling tube above the stated floors")
        speed = self.jets(span, tube, 0)[0]
        require(all(h*(abs(v)+self.tail) < pad for v in speed[:3]), "first-exit tube")
        require(speed[3]+self.tail < 0, "P strictly decreases")
        # Integral estimate of the difference from the truncated solution
        # with the same initial value: e^{Lh} h * omitted forcing.
        # The full/projected vector fields share the first three state coordinates.
        # A global norm bound L=0.25 below is checked for the projected row as well.
        f, df = self.jets(t, A, 1)
        ddf = self.jets(span, tube, 2)[2]
        error = arb(0, (self.tail*h*(h/4).exp()).upper())
        return tuple(a+h*(v+h*(d/2+h*dd/6))+error
                     for a,v,d,dd in zip(state,f,df,ddf,strict=True))

    def evolve(self, endpoints):
        t, step = arb(0), ball(F(1, 512))
        state = (*self.initial, dot(P, self.initial))
        results = []
        for end in endpoints:
            n = max(0, int(float(((end-t)/step).lower())) - 1)
            for _ in range(n):
                state = self.advance(t, step, state)
                t += step
            h = end-t
            # For interval endpoints the upper bound of h is used for the tube.
            require(0 < h < 3*step, "positive final step of bounded size")
            state = self.advance(t, h, state)
            t = end
            results.append(state)
        return results


def finish_to_kk(A_at_28, betas, matrices, trace_five, model):
    """Prove positivity and P<0 from t=28 to mu=M_KK."""
    window = run_path(str(HERE/"ch39-uniform-collision-gauge-window-on-interior.py"))
    _, momentum = window["lattice_shells"]()
    require(window["CUBE"] == 8 and sum(momentum.values()) == 17**4, "theta cube")

    def theta_upper(a):
        x = (-a).exp()
        return sum(n*x**q for q, n in momentum.items()) + window["gaussian_cube_tail"](a)

    T = (arb(model["KK"])/model["MATCHING_INPUT"]).log()
    step = (T-28)/512
    theta_max = ball("4.44")
    require(theta_upper(arb(1)) < theta_max, "periodic heat trace at a=1")
    scalar_exposure, dirac_exposure = arb(0), arb(0)
    # Whole right-end Riemann sums for monotone exact heat weights.
    # Drop the scalar mass exponent only in these upper bounds.
    for remaining in range(511, -1, -1):
        a = (2*remaining*step).exp()
        theta = theta_upper(a)
        fermion = 4*theta
        if a >= 5:
            gap_bound = trace_five*(-(a-5)*ball("0.12")).exp()
            if gap_bound < fermion:
                fermion = gap_bound
        scalar_exposure += step*theta
        dirac_exposure += step*fermion
    require(scalar_exposure < ball("3.20") and dirac_exposure < ball("7.20"),
            "full spectral exposures above t=28")
    exposures = (T-28, scalar_exposure, scalar_exposure, dirac_exposure)
    floor = 13
    twopi = 2*arb.pi()
    norm = 2*twopi**2
    for i in range(3):
        drop = sum(w*(ball(max(0,b[i]))/twopi +
                      sum(ball(max(0,x)) for x in B[i])/(floor*norm))
                   for w,b,B in zip(exposures,betas,matrices,strict=True))
        require(A_at_28[i]-drop > floor, "positive up to mu=M_KK")
    # Discard positive projected columns to upper bound P'.
    weights = (arb(1),theta_max,theta_max,4*theta_max)
    adverse = sum(w*sum(ball(max(0,-x)) for x in project(P,B))
                  for w,B in zip(weights,matrices,strict=True))
    require(A_at_28[3]<0 and -44/twopi+adverse/(floor*norm)<ball("-1.6"),
            "P remains negative up to mu=M_KK")
    print("t>=28 to mu=M_KK: full scalar/Dirac exposures < 3.20 / 7.20;",
          "A_i > 13, P derivative < -1.6")


def main():
    ctx.prec = 160
    ctx.threads = 1
    for name, digest in SOURCES.items():
        require(sha256((HERE/name).read_bytes()).hexdigest() == digest, name)
    old = run_path(str(HERE/"ch39-periodic-scalars-zero-wilson-crossing.py"))
    old["main"]()
    model = run_path(str(HERE/old["WINDING_REPLAY"]))
    source = run_path(str(HERE/"ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"))
    gram = run_path(str(HERE/"ch39-small-wilson-angle-excludes-all-common-matching-windows.py"))
    for name, digest in gram["SOURCE_HASHES"].items():
        gram["verify_source"](name,digest)
    gap, _, _, trace_five = gram["exposure_constants"]()
    require(gap**2 > arb("0.1199999"), "uniform half-role gap")
    betas, matrices = coefficients(model, source)
    require((model["COPIES"], model["MASS"], model["KK"], model["MATCHING_INPUT"])
            == (9, 10**9, 2*10**16, 10**3), "fixed model dimensions and mass inputs")
    a28 = (arb(2*10**13)*(-arb(28)).exp())**2
    kk_tail = old["flat_tail"](a28)
    fermion = trace_five*(-(a28-5)*ball("0.12")).exp()
    # Row-wise omitted forcing and state Lipschitz constant for A_i>10,
    # including directly accumulated projection P.
    norm = 8*arb.pi()**2
    twopi = 2*arb.pi()
    tail = arb("0.00000001")
    for weights in ((1,0,0),(0,1,0),(0,0,1),P):
        rows = [project(weights, B) for B in matrices]
        omit = sum(k * (abs(ball(dot(weights,b)))/twopi
                        + sum(abs(ball(x)) for x in row)/(10*norm))
                   for k,b,row in zip((kk_tail,kk_tail,fermion),betas[1:],rows[1:],strict=True))
        require(omit < tail, "omitted full-spectrum forcing")
        L = sum(abs(ball(x)) for row in rows[:3] for x in row)/(100*norm)
        require(L < arb("0.25"), "Lipschitz bound including P")
    print("t<=28: scalar KK tail", kk_tail.str(7), "fermion heat bound", fermion.str(7))
    fixed_mass = box("13673.79465","13673.79467")
    model_fixed = Flow(betas, matrices, fixed_mass, tail)
    t0 = twopi*dot(P,model_fixed.initial)/44
    tlo, thi = ball("24.77"), ball("24.80")
    fixed = model_fixed.evolve([t0,tlo,thi,arb(28)])
    for t, A in zip((t0,tlo,thi,arb(28)),fixed,strict=True):
        print("fixed",t.str(10),*[a.str(12) for a in A],
              "D12",(A[0]-A[1]).str(10),"D23",(A[1]-A[2]).str(10))
    d12 = fixed[0][0] - fixed[0][1]
    d23 = fixed[0][1] - fixed[0][2]
    require(ball("0.45660") < d12 < ball("0.45662")
            and ball("-0.64999") < d23 < ball("-0.64997"), "original scale mismatch")
    # At t0 the two-loop P is positive; locate its only possible zero.
    require(fixed[1][3]>0 and fixed[2][3]<0, "P root bracket")
    require(fixed[1][1] - fixed[1][2] < ball("-0.75"), "D23 at left")
    # Bound D23 throughout the bracket by its derivative on a broad tube.
    local = tuple(a+arb(0,"1") for a in fixed[1][:3])
    speed = model_fixed.jets(tlo.union(thi), local, 0)[0]
    require(all((thi-tlo)*(abs(v)+tail) < 1 for v in speed[:3]),
            "bracket first-exit tube")
    require(speed[1]-speed[2]+2*tail<0, "D23 decreases in P bracket")

    finish_to_kk(fixed[-1],betas,matrices,trace_five,model)

    t_left,t_right = ball("24.772333"), ball("24.772337")
    m_left,m_right = ball("430290"), ball("430335")
    floors = (27, 27, 11)
    all_m = Flow(betas, matrices, m_left.union(m_right), tail, floors)
    a_left,a_right = all_m.evolve([t_left,t_right])
    print("retune P faces",a_left[3].str(10),a_right[3].str(10))
    require(a_left[3]>0 and a_right[3]<0,"opposite P face signs")
    for mass, sign in ((m_left,-1),(m_right,1)):
        flow = Flow(betas, matrices, mass, tail, floors)
        A = flow.evolve([t_left.union(t_right)])[0]
        residual = A[1]-A[2]
        print("retune D23 face",mass.str(10),residual.str(10))
        require(sign*residual>0,"opposite D23 face signs")
    retuned = all_m.evolve([t_left.union(t_right)])[0]
    common = retuned[2]
    require(ball("28.181545") < common < ball("28.181547"), "retuned common inverse coupling")
    print("closed-box existence: t in [24.772333,24.772337], mass in [430290,430335] GeV")
    mu = 1000*t_left.union(t_right).exp()
    require(ball("5.73439e13") < mu < ball("5.73442e13"), "retuned scale")
    print("retuned scale (GeV)", mu.str(13), "common inverse coupling", common.str(10))


if __name__ == "__main__":
    main()
