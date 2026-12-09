"""Independent exact/ball checks of the surviving odd-chart root-pair force.

Conditional written analysis; no Lean or inherited analytic supplier proof.
Run with Python >=3.12, SymPy 1.14 and python-flint 0.8.
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import sympy as sy
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 20000
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
counts = {}


def check(value, label):
    assert value, label
    counts[label] = counts.get(label, 0) + 1


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


inp = read(ROOT / 'r519/input.json')
sig = read(ROOT / 'r519/review/signed.json')
sm = read(ROOT / 'r519/smooth.json')
geom = read(ROOT / 'r514/transport_cell.json')
check((inp['b'], inp['d'], inp['sigma']) == (1000, 2001, 1), 'original_parent')
p, pp, q, r = map(int, sig['appended_odd_prefix_matrix'])
qc, rc = int(inp['chart_q']), int(inp['chart_r'])
Pc, PPc = int(inp['chart_P']), int(inp['chart_Pprev'])
check(pp*q-p*r == -1, 'odd_determinant')
check(PPc*qc-Pc*rc == 1, 'original_even_determinant')
check(sig['appended_odd_prefix_length'] == 201, 'prefix_length')
check(sig['appended_odd_prefix_Cj'] == 1764, 'actual_prefix_cap')
a = F(543237739407233572, 10**18)
b = F(543237739407233574, 10**18)
zball = arb(sig['necessary_appended_odd_root_parameter'])
check(ball(a) < zball and zball < ball(b), 'acquired_root_box_contained')
check(0 < a < b < 1, 'box_domain')
check(1 < 1/b < 1/a < 2, 'reciprocal_digit_one')


def h(x):
    return (p+pp*x)/(q+r*x)


lo, hi = [F(*(int(x) for x in v)) for v in geom['certificates'][1]['corridor']]
check(lo < h(b) < h(a) < hi, 'same_original_corridor')
S0, S1 = qc*q+rc*p, qc*r+rc*pp
check(S0 == int(sig['appended_odd_complete_physical_S0']), 'physical_S0')
check(S1 == int(sig['appended_odd_complete_physical_S1']), 'physical_S1')
check(0 < S1 < S0, 'physical_factors_positive')
for n in range(1, 61):
    u = a+(b-a)*F(n, 123)
    v = a+(b-a)*F(n+61, 123)
    check(a < u < v < b, 'ordered_test_pair')
    check(h(v)-h(u) == -(v-u)/((q+r*u)*(q+r*v)), 'parent_oriented_distance')
    def y(z):
        return F(Pc+PPc*h(z), qc+rc*h(z))
    check(y(v)-y(u) == -(v-u)/((S0+S1*u)*(S0+S1*v)), 'physical_oriented_distance')
    check((v-u)/(u*v) == (1/u-1)-(1/v-1), 'reciprocal_gap')
    check(u*v < b*b, 'stronger_reciprocal_gap_transport')

Y = (arb(sm['log10_Y'])*arb(10).log()).exp()
W, beta = arb.pi()**2/24, arb.pi()**2/48
B0, Cj = arb(97)/32, arb(1764)
Astar = 3*Y*qc/4
Ql, Qh = q+r*ball(a), q+r*ball(b)
range_debit = W*(B0*Qh+3*r*Qh**2)
K = Ql*(Astar-Cj)-range_debit
kappa = (2*arb.pi()).log()-arb.const_euler()
smooth_upper = (1/ball(a)).log()-kappa+ball(b)
Krec = (K-8*beta*ball(b)**2)/ball(b)
check(K > 0, 'strict_negative_root_segment_force')
check(K > arb(59)*10**4044, 'direct_force_rational_lower')
check(smooth_upper < 0, 'reciprocal_smooth_term_negative')
check(Krec > arb(109)*10**4044, 'reciprocal_force_rational_lower')
K0, Kw0 = arb(5)*10**4045, arb(10)**4046
check(K > K0 and Krec > Kw0, 'simple_certified_force_constants')
check(range_debit < K/10**3000, 'range_debit_preserved_small')
check(arb(sig['appended_anchor_delta']) > 0, 'same_positive_delta')

# The physical integrating factor preserves a complete paired error debit.
Smax = S0+S1*ball(b)
green = Smax/Y**2
check(4*Smax/(5*(Y-1)**2) < green, 'original_Green_constant_preserved')
check(green > 0 and green/K < arb(2)/10**7895, 'positive_Green_debit_relative')

# Derive child Green covariance with the actual variable coefficient.
z, e, ep, ell, Q, S, R, rcvar, qcv = sy.symbols('z e ep ell Q S R rc qc', nonzero=True)
# S'=S1 and y'=-S^-2. The child coefficient is 3*S1/S-ell/S².
slope = sy.symbols('S1')
derivative = 3*S**2*slope*e-S*ep-(3*slope/S-ell/S**2)*S**3*e
check(sy.expand(derivative+S*(ep-ell*e)) == 0, 'full_weighted_Green_identity')

# Both endpoint equations use the same delta and both complete J tails.
# Rational fixtures test the algebra only, without creating physical roots.
for n in range(1, 181):
    u, v = F(n+2, 2*n+7), F(n+3, 2*n+7)
    fp, fm, Ju, Jv, Hu = F(2*n-7, 11*n+3), F(5-n, 7*n+2), F(n, 37), F(n+1, 29), F(3*n, 19)
    delta = u**3*fp+Ju-Hu
    Hv = v**3*fm+Jv-delta
    d = (v-u)/(u*v)
    sec = (fm-fp)/d
    Hsec, Jsec, S2 = (Hv-Hu)/(v-u), (Jv-Ju)/(v-u), u*u+u*v+v*v
    check(delta == v**3*fm+Jv-Hv, 'same_anchor_both_roots')
    check(sec == v/u**2*(Hsec-Jsec-S2*fm), 'reciprocal_secant_first_split')
    check(sec == u/v**2*(Hsec-Jsec-S2*fp), 'reciprocal_secant_second_split')
    check(sec == u/v**2*(Hsec-Jsec-S2*(delta+Hu-Ju)/u**3), 'anchor_eliminated_exactly')

# Fourier head caps remain finite. Fixed-cutoff complete tail error is positive
# and diverges as separation decreases; no derivative of Phi is asserted.
head_caps = {}
for exponent in (1, 8, 64, 367, 704, 4096):
    L = exponent*arb(2).log()
    cap = (L**2+4*L+2)/arb.pi()
    check(cap < K/2, 'direct_signed_tail_required')
    check(cap < Krec/2, 'reciprocal_negative_tail_required')
    head_caps[str(exponent)] = cap.str(70)

# Independent audit of the selected absolute-tail-radius cost. This is a
# restriction on that sufficient certificate, never on algorithms or the
# actual signed tail. No exponentially large cutoff is materialized.
divisor = [0]*129
for j in range(1, 129):
    for k in range(j, 129, j):
        divisor[k] += 1
prefix = arb(0)
for M in range(1, 129):
    prefix += arb(divisor[M])/M**2
    RM = arb.pi()**4/36-prefix
    check(RM > arb(1)/(M+1), 'complete_positive_mass_tail_lower_bound')
for n in range(1, 121):
    d, Ktest, Mtest, p2 = F(1, n+7), F(n+3, 5), n*n+13, F(10)
    condition = 2/(p2*(Mtest+1)*d) < Ktest/2
    transformed = (Mtest+1)*d > 4/(p2*Ktest)
    check(condition == transformed, 'chosen_radius_cost_algebra')
cost = K0-arb(3)/2-(arb.pi()**2*K0/4).log()
check(cost > K0/2, 'chosen_radius_cost_logarithmic_loss_only')

out = {
    'scope': 'conditional written mathematics and supporting arithmetic; not Lean',
    'assumptions': ['original fixed-height graph and Green reconstruction', 'original complete Bernoulli/AC cubic source supplier', 'both original root equations and root-range barrier'],
    'input_bindings': {str(v.relative_to(ROOT)): sha(v) for v in [ROOT/'r519/input.json', ROOT/'r519/smooth.json', ROOT/'r519/review/signed.json', ROOT/'r514/transport_cell.json']},
    'root_box': [str(a), str(b)],
    'reciprocal_root_box': [(1/ball(b)-1).str(100), (1/ball(a)-1).str(100)],
    'K_direct_root_conditioned': K.str(100),
    'log10_K_direct': (K.log()/arb(10).log()).str(100),
    'root_range_correction': range_debit.str(90),
    'H_smooth_upper': smooth_upper.str(100),
    'K_reciprocal_negative': Krec.str(100),
    'simple_K0': '5*10^4045',
    'simple_Kw0': '10^4046',
    'same_delta': sig['appended_anchor_delta'],
    'Smax': Smax.str(90),
    'paired_Green_child_debit': green.str(100),
    'paired_Green_relative_to_K': (green/K).str(100),
    'head_cap_for_M_2_to_power': head_caps,
    'chosen_absolute_tail_radius_cost_log_M_plus_one_lower': cost.str(100),
    'chosen_radius_cost_exact_expression': '5*10^4045-3/2-log(pi^2*(5*10^4045)/4)',
    'chosen_radius_cost_subtracted_loss': (arb(3)/2+(arb.pi()**2*K0/4).log()).str(100),
    'conclusions': ['Gamma prime < -K on a segment bounded by two original roots', 'direct complete oriented source secant > K', 'H prime < -K on that same root segment', 'reciprocal complete oriented source secant < -Krec, retaining J3 and J4', 'reciprocal gap < exp(3/2-Krec) and direct gap < b² exp(3/2-Krec); no uniqueness', 'demanding complete absolute-tail radius <=K0/2 forces log(M+1)>K0-3/2-log(pi² K0/4) on a direct root pair'],
    'unresolved': ['all inherited analytic supplier proofs', 'signed complete tail bounds uniformly to the diagonal', 'no separation lower bound or actual second root'],
    'counts': counts,
    'assertions': sum(counts.values()),
    'Lean_verified': False,
    'uniqueness_claimed': False,
}
(HERE/'surviving_force_review.json').write_text(json.dumps(out, indent=2)+'\n')
print(json.dumps(out, indent=2))
