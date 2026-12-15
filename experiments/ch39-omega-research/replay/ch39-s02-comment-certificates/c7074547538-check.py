# Independent replay for note 7074547538 (two-distance inversion for P(t)=1+ct, x1=0.05, x2=0.10).
from flint import arb, acb, arb_series, ctx
import sympy as sp
ctx.prec = 200
# symbolic: S_i = F_c - F_0 = -2 c U_i - c^2 V_i ; inversion formula and error constant
c, U1, V1, U2, V2, e1, e2 = sp.symbols('c U1 V1 U2 V2 e1 e2', real=True)
S1 = -2*c*U1 - c**2*V1; S2 = -2*c*U2 - c**2*V2
r1, r2 = U1/V1, U2/V2
chat = (S1/V1 - S2/V2)/(2*(r2 - r1))
assert sp.simplify(chat - c) == 0
err = sp.simplify(((S1+e1)/V1 - (S2+e2)/V2)/(2*(r2-r1)) - c)
assert sp.simplify(err - (e1/V1 - e2/V2)/(2*(r2-r1))) == 0
print('OK exact inversion c=(S1/V1-S2/V2)/(2(r2-r1)); error = (e1/V1-e2/V2)/(2(r2-r1)), |.|<=eps(1/V1+1/V2)/(2(r2-r1))')
cs = sp.solve(sp.Eq(S1, 0), c); print('c with same reading as c=0 at x1:', cs)
assert set(cs) == {0, -2*U1/V1}

sser = arb_series([arb(1)/2, 1], 3)
xi = sser*(sser-1)/2*(-sser*arb.pi().log()/2).exp()*(sser/2).gamma()*sser.zeta()
S = xi[2]/xi[0]
N = 1500
H = [z.imag for z in acb.zeta_zeros(1, N)]
P = [1/(S*h*h) for h in H]
tail = 1 - sum(P)
def q(t): return (1 + t + t*t/3)*(-t).exp()
def moment(x, k):
    # sum_g p g^{2k} q(x g) over full spectrum; g^{2k} q(xg) decreasing in g once x g >= 6 (k<=2)
    assert x*H[-1] >= 6 and k <= 2
    vals = [h**(2*k)*q(x*h) for h in H]
    mid = sum(p*v for p, v in zip(P, vals))
    return mid + arb(0, 1)*0 + (tail*vals[-1])*arb('0.5') + arb(0, 1)*(tail*vals[-1])*arb('0.5')  # [mid, mid+tail*v_N]
x1, x2 = arb('0.05'), arb('0.1')
F0x1 = 1 - moment(x1, 0); F0x2 = 1 - moment(x2, 0)
U1n, V1n, U2n, V2n = moment(x1, 1), moment(x1, 2), moment(x2, 1), moment(x2, 2)
r1n, r2n = U1n/V1n, U2n/V2n
cst = -2*r1n
gap = -2*cst*U2n - cst*cst*V2n
K = (1/V1n + 1/V2n)/(2*(r2n - r1n))
print('F_0(x1) =', F0x1.str(15)); print('F_0(x2) =', F0x2.str(15))
print('c* = -2 r1 =', cst.str(15)); print('gap at x2 =', gap.str(15)); print('F_c*(x2) =', (F0x2+gap).str(15))
print('K =', K.str(15)); print('r1 =', r1n.str(12), ' r2 =', r2n.str(12))
assert arb('0.49352296135') < F0x1 < arb('0.49352296145')
assert arb('0.70031382735') < F0x2 < arb('0.70031382745')
assert arb('-0.000478442408450') < cst < arb('-0.000478442408430')
assert arb('0.102813450245') < gap < arb('0.102813450255')
assert arb('0.80312727760') < F0x2 + gap < arb('0.80312727770')
assert K < arb('0.00507370') and K > arb('0.005073')
assert r2n > r1n > 0
print('eps=0.001 -> |chat-c| <', (K*arb('0.001')).str(10)); assert K*arb('0.001') < arb('0.000005074')
print('ALL CHECKS PASSED')
