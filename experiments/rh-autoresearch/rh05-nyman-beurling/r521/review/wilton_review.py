"""Independent finite algebra and complete-remainder budget checks.

These checks do not prove the literal source's analytic suppliers, physical
root existence, uniqueness, or any Lean statement.
"""
from fractions import Fraction as F
from pathlib import Path
import json

from flint import arb, ctx
import sympy as sp

ctx.prec = 256
checks = 0


def check(value):
    global checks
    assert value
    checks += 1


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


zlo = F("0.543237739407233572")
zhi = F("0.543237739407233574")
gauss = lambda z: 1 / z - 1
h = lambda s: (1 + s) / (2 + s)
w = lambda s: 1 / (1 + s)
p = lambda s: 1 / (2 + s)
slo, shi = gauss(gauss(zlo)), gauss(gauss(zhi))
check(0 < slo < shi < 1)
check(h(slo) == zlo)
check(h(shi) == zhi)
check(gauss(zlo) < 1)
check(gauss(zhi) > 0)

# Exact kernel masses after the rescaling v = t*u in the full J integral.
v = sp.symbols("v", positive=True)
kernel = 2 / v**3 - 6 / v**4
positive = sp.integrate(kernel, (v, 3, sp.oo))
negative = -sp.integrate(kernel, (v, 1, 3))
check(positive == sp.Rational(1, 27))
check(negative == sp.Rational(28, 27))
check(positive + negative == sp.Rational(29, 27))
check(positive - negative == -1)

# Generic chain-rule identities; no source differentiability is assumed.
s = sp.symbols("s", positive=True)
J = sp.Function("J")
hz, wz = (1 + s) / (2 + s), 1 / (1 + s)
bj = J(hz) + hz**3 * J(wz)
rhs = (
    sp.Subs(sp.Derivative(J(v), v), v, hz)
    + 3 * hz**2 * J(wz)
    - hz * sp.Subs(sp.Derivative(J(v), v), v, wz)
) / (2 + s)**2
check(sp.simplify(sp.diff(bj, s) - rhs) == 0)
Q = 2 + s
G, C = sp.Function("G"), sp.Function("C")
c0 = sp.symbols("c0")
g2 = c0 + Q**3 * (G(hz) - c0 - C(s))
expected = Q * sp.Subs(sp.Derivative(G(v), v), v, hz) + 3*Q**2*(G(hz)-c0) - sp.diff(Q**3*C(s), s)
check(sp.simplify(sp.diff(g2, s)-expected) == 0)

# The original delta is common before scaling, and has a nonzero varying
# coefficient after scaling. The new coordinate origin is a different point.
qa, qb, fa, fb, ca, cb, ga, gb, delta, be = sp.symbols("qa qb fa fb ca cb ga gb delta be", nonzero=True)
fa_expr = qa**3*(delta+be+ga-ca)
fb_expr = qb**3*(delta+be+gb-cb)
check(sp.diff(fb_expr-fa_expr, delta) == qb**3-qa**3)
check(h(F(0)) == F(1,2))

# Exact pullback of the original complete physical Green identity.
S0, S1, ell = sp.symbols("S0 S1 ell")
S = S0 + S1*hz
Snew = Q*S
check(sp.simplify(Snew-((2*S0+S1)+(S0+S1)*s)) == 0)
check(sp.simplify(3*sp.diff(Snew,s)/Snew-ell/Snew**2-(3/Q+(3*S1/S-ell/S**2)/Q**2)) == 0)

# Correlated exact endpoint fixtures check secant orientation, weighted cubic
# transport and one shared anchor. They are not physical-root examples.
for i in range(1, 23):
    s0 = slo + (shi - slo) * F(i, 80)
    s1 = slo + (shi - slo) * F(i + 20, 80)
    z0, z1 = h(s0), h(s1)
    p0, p1 = p(s0), p(s1)
    ds, dz = s1 - s0, z1 - z0
    check(dz == p0 * p1 * ds)
    check(p0 - p1 == p0 * p1 * ds)
    check(z0 * w(s0) == p0)
    check(z1 * w(s1) == p1)
    for j in range(-3, 4):
        f0, f1 = F(j, 23), F(j + 1, 29)
        b0, b1 = F(i, 37), F(i + 1, 41)
        src0, src1 = b0 + p0**3 * f0, b1 + p1**3 * f1
        ps = (f0 - f1) / ds
        pz = (src0 - src1) / dz
        bs = (b1 - b0) / ds
        tsum = p0**2 + p0 * p1 + p1**2
        check(pz == p1**2 / p0 * ps + tsum * f0 - bs / (p0*p1))
        check(pz == p0**2 / p1 * ps + tsum * f1 - bs / (p0*p1))
        delta = F(17, 43)
        gamma0, gamma1 = src0, src1
        h0 = gamma0 - delta - b0
        h1 = gamma1 - delta - b1
        check(delta == p0**3 * f0 - h0)
        check(delta == p1**3 * f1 - h1)
        check(h1 - h0 == p1**3 * f1 - p0**3 * f0)
        # C^-1 graph reconstruction is invertible, so two zero equations
        # remain exactly the same two equations after this substitution.
        check((gamma0 - b0) / p0**3 == f0)
        check((gamma1 - b1) / p1**3 == f1)

# Directed interval evaluation covers the full measured box, not just samples.
sb = ball(slo).union(ball(shi))
zb, wb = (1 + sb) / (2 + sb), 1 / (1 + sb)
beta = arb.pi()**2 / 48
kappa = (2 * arb.pi()).log() - arb.const_euler()
D = lambda x: beta - x * ((1/x).log() + 1 - kappa) - x*x/2
Dp = lambda x: kappa + x.log() - x
bd_prime = (Dp(zb) + 3 * zb**2 * D(wb) - zb * Dp(wb)) / (2 + sb)**2
bj_budget = beta * (5*zb**2 + arb(29)/9*zb**2*wb**3 + 5*zb*wb**2) / (2 + sb)**2
check(bj_budget < ball(F(17,100)))
check(bd_prime > -ball(F(1,50)))
check(bd_prime < -ball(F(19,1000)))
check(-bd_prime + bj_budget < ball(F(19,100)))
check(bd_prime + bj_budget < ball(F(19,100)))
pmin, pmax = 1-zhi, 1-zlo
secant_debit = 3*beta*ball(pmax)**2 + ball(F(19,100))/ball(pmin)**2
check(secant_debit < ball(F(26,25)))
weighted_D_prime = 3*(2+sb)**2*(D(zb)+zb**3*D(wb)) + (2+sb)*(Dp(zb)+3*zb**2*D(wb)-zb*Dp(wb))
weighted_J_budget = beta * (arb(29)/9*(2+sb)**2*zb**3 + 5*(2+sb)*zb**2 + arb(29)/9*(1+sb)**2*wb**3 + 5*(1+sb)*wb**2)
check(abs(weighted_D_prime)+weighted_J_budget < ball(F(973,200)))
check(abs(weighted_D_prime)+weighted_J_budget+3*(2+sb)**2*beta < 8)

# A rational interior cusp exists on the unchanged terminal box. Its two
# canonical finite-CF presentations have opposite determinant orientations.
cusp = F(1388436926,7333704279)
check(slo < cusp < shi)
check(cusp-slo == F(1339217596,279146612082907019122595451))
check(shi-cusp == F(8020539908,1674879672497442107401868427))
cf, x = [], cusp
while x:
    d = x.numerator//x.denominator
    cf.append(d)
    x -= d
    if x:
        x = 1/x
check(cf[0] == 0 and cf[-1] >= 2)
opposite = cf[:-1]+[cf[-1]-1,1]
def convergent(digits):
    p0,p1,q0,q1=0,1,1,0
    for digit in digits:
        p0,p1=p1,digit*p1+p0
        q0,q1=q1,digit*q1+q0
    return p1,q1,p0,q0
for digits in (cf,opposite):
    pn,qn,pp,qp=convergent(digits)
    check(F(pn,qn) == cusp)
    check(abs(pp*qn-pn*qp) == 1)
check((len(cf)-len(opposite)) % 2 == 1)

# A specified endpoint-amplitude enclosure has no uniform secant radius.
# This is a limitation of the enclosure, not a bound on actual signed tails.
center = (slo + shi)/2
last_radius = None
for n in range(4, 101):
    ds = (shi-slo)/2**n
    t0, t1 = center-ds/2, center+ds/2
    rad = (p(t0)**3 + p(t1)**3) / (h(t1)-h(t0))
    check(rad > 2*p(t1)**3 / (p(t0)*p(t1)*ds))
    if last_radius is not None:
        check(rad > last_radius)
    last_radius = rad

result = {
    "supporting_assertions": checks,
    "s_box_exact": [str(slo), str(shi)],
    "s_box_ball": str(sb),
    "kernel_negative_mass": str(negative),
    "kernel_positive_mass": str(positive),
    "kernel_total_variation": str(positive+negative),
    "smooth_correction_derivative": str(bd_prime),
    "complete_J_derivative_budget": str(bj_budget),
    "full_B_derivative_absolute_cap": "19/100",
    "endpoint_source_secant_debit": str(secant_debit),
    "weighted_smooth_derivative": str(weighted_D_prime),
    "weighted_complete_J_derivative_budget": str(weighted_J_budget),
    "weighted_full_C_derivative_cap": "973/200",
    "two_root_force_debit_cap": "8",
    "terminal_interior_rational_cusp": str(cusp),
    "cusp_canonical_cf": cf,
    "limitations": [
        "Conditional on inherited literal-source and complete reciprocity suppliers.",
        "Rational fixtures check exact algebra and do not realize original roots.",
        "Finite C1 corrections supply no independent signed terminal-source estimate.",
        "No Lean/kernel verification or uniqueness result is claimed."
    ]
}
Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2)+"\n")
print(json.dumps(result, indent=2))
