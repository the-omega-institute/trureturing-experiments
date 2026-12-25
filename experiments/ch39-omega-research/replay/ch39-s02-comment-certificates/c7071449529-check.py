# Independent replay for note 7071449529 (three-position neutral current, finite total spectral weight).
# A_j = sum_gamma m_gamma x_gamma^j, x_gamma = (gamma_1/gamma)^2.
# Taylor: log xi(1/2+z) = const + sum m log(1+z^2/gamma^2)  =>  [z^{2j}] = (-1)^{j+1}/j * sum m gamma^{-2j}.
from flint import arb, arb_series, acb, ctx
import mpmath as mp

ctx.prec = 320
ctx.cap = 14

s = arb_series([arb(1) / 2, 1], 12)
# log xi built from lgamma and log(-zeta) (different route from the note's product-then-log)
lx = (s.log() + (1 - s).log() - arb(2).log() - s * arb.pi().log() / 2 + (s / 2).lgamma() + (-s.zeta()).log())
c = lx.coeffs()
for k in range(1, 12, 2):
    assert abs(c[k]) < arb('1e-80'), k          # log xi is even about 1/2
print("odd Taylor coefficients of log xi at 1/2 vanish (evenness check)")

g1 = acb.zeta_zeros(1, 1)[0].imag
mp.mp.dps = 50
g1_mp = mp.zetazero(1).imag
g2_mp = mp.zetazero(2).imag
assert abs(mp.mpf(g1.mid().str(45, radius=False)) - g1_mp) < mp.mpf('1e-40')
# simplicity of first two zeros: zeta'(rho) != 0
for k in (1, 2):
    dz = abs(mp.zeta(mp.zetazero(k), derivative=1))
    print(f"|zeta'(rho_{k})| = {mp.nstr(dz, 10)}")
    assert dz > 0.1

def S(j):  # sum m gamma^{-2j}
    return (-1) ** (j + 1) * j * c[2 * j]
def A(j):
    return S(j) * g1 ** (2 * j)

# cross-check A_3..A_5 by summing zeros directly (first 300 zeros + crude tail bound)
gs = [mp.zetazero(k).imag for k in range(1, 301)]
for j in (3, 4, 5):
    part = sum((g1_mp / g) ** (2 * j) for g in gs)
    T = gs[-1]
    tail = mp.quad(lambda t: mp.log(t / (2 * mp.pi)) / (2 * mp.pi) * (g1_mp / t) ** (2 * j), [T, mp.inf])
    Aj = mp.mpf(A(j).mid().str(45, radius=False))
    print(f"A_{j} = {A(j).str(20)}   zero-sum(300)={mp.nstr(part, 15)}  diff={mp.nstr(Aj-part, 3)}  tail est={mp.nstr(tail, 3)}")
    assert 0 <= Aj - part <= 3 * tail + mp.mpf('1e-30')

A3, A4, A5 = A(3), A(4), A(5)
assert arb('1.149769934141965') < A3 < arb('1.149769934141975')
print("two positions: P(x)=x, R=A_3 =", A3.str(18))
c1 = arb('-0.501410666')
print("  A_3 * (-0.501410666) =", (c1 * A3).str(12))
assert abs(c1 * A3 - arb('-0.576507')) < arb('0.0000005')

# R(c) expansion check symbolically
import sympy as sp
x, cc = sp.symbols('x c')
P = x * (1 + cc * (x - 1))
expr = sp.expand(x * P ** 2)
a3, a4, a5 = sp.symbols('A3 A4 A5')
Rsym = sum(expr.coeff(x, k) * {3: a3, 4: a4, 5: a5}[k] for k in (3, 4, 5))
U_, V_ = a3 - a4, a3 - 2 * a4 + a5
assert sp.simplify(Rsym - (a3 - 2 * cc * U_ + cc ** 2 * V_)) == 0
assert sp.expand(P.subs(x, 1)) == 1 and P.subs(x, 0) == 0
print("R(c) = A3 - 2cU + c^2 V verified symbolically; P(0)=0, P(1)=1")

U = A3 - A4
V = A3 - 2 * A4 + A5
assert V > 0
cs = U / V
Rmin = A3 - U * U / V
print("U =", U.str(18), " V =", V.str(18))
print("c* =", cs.str(18))
print("R_min =", Rmin.str(18))
assert abs(cs - arb('1.55744984096934')) < arb('1e-14')
assert abs(Rmin - arb('1.00436924195316')) < arb('1e-14')
low = c1 * Rmin
print("low-energy axial coefficient =", low.str(12))
assert abs(low - arb('-0.50360145')) < arb('0.000000005')
assert arb('-0.520') < low < arb('-0.486')      # CHARM II -0.503 +- 0.017
ratio_center = arb('-0.503') / c1
print("amplification for CHARM II central value =", ratio_center.str(10))
assert abs(ratio_center - arb('1.00317')) < arb('0.000005') and ratio_center < Rmin

g2 = acb.zeta_zeros(2, 1)[0].imag
x2 = (g1 / g2) ** 2
w2 = (x2 * (1 + cs * (x2 - 1))) ** 2
print("gamma2/gamma1 =", (g2 / g1).str(12), "  P(x2)^2 =", w2.str(12))
assert abs(g2 / g1 - arb('1.4873')) < arb('0.00005')
assert arb('0.00439603') < w2 < arb('0.00439604')
mass2 = arb('91.1876') * g2 / g1
print("second pole mass (M_Z * gamma2/gamma1) =", mass2.str(10), "GeV")
assert abs(mass2 - arb('135.62')) < arb('0.005')

# finiteness claim: sum m gamma^{-4} < infinity, while sum m diverges (N(T) ~ T log T)
print("sum m gamma^-4 =", S(2).str(15), "(finite); sum m diverges since zeros counted to height T ~ T log T/(2pi)")
print("ALL CHECKS PASSED")
