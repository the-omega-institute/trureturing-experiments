"""Conditional same-height odd-chart root secants; exact algebra and Arb bounds.

No inherited analytic supplier is proved by this program. No Lean verification.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx
import sympy as s

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
BASE = Path(__file__).resolve().parent
ROOT = BASE.parent
ctx.prec = 20000
checks = 0

def check(p):
    global checks
    assert p
    checks += 1

def read(p):
    return json.loads(p.read_text())

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator

inp = read(ROOT/'r519/input.json')
sm = read(ROOT/'r519/smooth.json')
acq = read(ROOT/'r519/anchor_exclusion.json')
check(acq['input_sha256'] == digest(ROOT/'r519/input.json') == sm['input_sha256'])
check(acq['source_sha256'] == digest(ROOT/'r519/source704.json'))
check(len(acq['all_four_source_errors']) == 4)
check(all(arb(x) > 0 for x in acq['all_four_source_errors'].values()))
chart = acq['surviving_root_candidate_odd_chart']
p, pp, q, r = map(int, chart['matrix'])
qc, rc, pn, ppn, mint = (int(inp[k]) for k in ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
check(pp*q-p*r == -1)
check(ppn*qc-pn*rc == 1)
check(chart['prefix_length'] == 201 and chart['finite_prefix_U_cap'] == 1764)
check((inp['b'], inp['d'], inp['sigma']) == (1000,2001,1))
lo, hi = F('0.543237739407233572'), F('0.543237739407233574')
zbox = arb(ball((lo+hi)/2), ball((hi-lo)/2).upper())
check(zbox.contains(arb(chart['necessary_root_child_parameter'])))
check(0 < lo < hi < 1)
Qlo, Qhi = q+r*lo, q+r*hi
S0, S1 = qc*q+rc*p, qc*r+rc*pp
check(S0 == int(chart['physical_denominator']))
check(S1 == int(chart['physical_affine_slope']))
check(0 < S1 < S0)
# Recompute finite CF prefix independently from the reduced anchor.
num, den, digits = p,q,[]
while num:
    a, rem = divmod(den,num)
    digits.append(a)
    den,num = num,rem
check(len(digits)==200 and digits[-1]==9)
# The surviving chart is the odd terminal-1 presentation, rather than the
# canonical even presentation obtained by merging that terminal 1.
digits=digits[:-1]+[digits[-1]-1,1]
check(len(digits)==201 and sum(a+3 for a in digits)==1764)

Y = (arb(sm['log10_Y'])*arb(10).log()).exp()
Astar = 3*Y*qc/4
Amax = arb(qc+rc)*(arb(17)*(mint+2)/16+8)
W, beta = arb.pi()**2/24, arb.pi()**2/48
B0 = arb(97)/32
Cj = 1764
loss = W*(B0*ball(Qhi)+3*r*ball(Qhi)**2)
K = ball(Qlo)*(Astar-Cj)-loss
Kupper = ball(Qhi)*(Amax+Cj)+loss
K0 = arb(5)*arb(10)**4045
Kw0 = arb(10)**4046
check(K > K0 and Kupper > K)
kappa = (2*arb.pi()).log()-arb.const_euler()
# log(1/z)-kappa+z is decreasing in (0,1); this relaxed bound keeps
# endpoint dependence honest and is already strictly negative.
smooth_upper = -ball(lo).log()-kappa+ball(hi)
check(smooth_upper < 0)
Kw = (K-8*beta*ball(hi)**2)/ball(hi)
check(Kw > Kw0)
wlo, whi = 1/hi-1, 1/lo-1
check(0 < wlo < whi < 1)
Smax = ball(S0+S1*hi)
paired_green = Smax/Y**2
check(paired_green > 0 and paired_green < K)

# Exact reciprocal algebra with TWO root equations and ONE delta.
a,b,fa,fb,Ha,Hb,Ja,Jb,delta = s.symbols('a b fa fb Ha Hb Ja Jb delta', nonzero=True)
D = b-a
S2 = a*a+a*b+b*b
dw = D/(a*b)
# fa=f(w_lo), fb=f(w_hi), where root a sees w_hi and root b sees w_lo.
P = (fa-fb)/dw
Hsec = (Hb-Ha)/D
Jsec = (Jb-Ja)/D
root_sub = {Ha:a**3*fb+Ja-delta, Hb:b**3*fa+Jb-delta}
check(s.cancel((P-b/a**2*(Hsec-Jsec-S2*fa)).subs(root_sub)) == 0)
check(s.cancel((P-a/b**2*(Hsec-Jsec-S2*fb)).subs(root_sub)) == 0)
# Original direct signed secant has no independent anchor error.
Ga,Gb,Pa,Pb = s.symbols('Ga Gb Pa Pb')
check(s.cancel(((Ga-Pa)-(Gb-Pb)).subs({Ga:Pa,Gb:Pb})) == 0)
# Physical cubic and integrating factor: y'=-1/S², Bchild=-ell/S²+3S'/S.
SS, Sd, ee, ed, ell, mm = s.symbols('S Sd e ed ell m')
Bc = -ell/SS**2+3*Sd/SS
lhs = (-Bc*mm)*SS**3*ee+mm*(3*SS**2*Sd*ee-SS*ed)
check(s.expand(lhs+mm*SS*(ed-ell*ee)) == 0)
# Standalone algebra fixtures over rational pairs, without asserting roots.
for i in range(1,33):
    aa = F(2*i+1,4*i+7)
    bb = aa+F(1,100*(i+1))
    dd = bb-aa
    check(F(1,1)/aa-F(1,1)/bb == dd/(aa*bb))
    for j in range(1,17):
        ff,gg,jj,kk,de = map(F,(j,-j-1,2*j,3*j,i))
        hh_a,hh_b = aa**3*gg+jj-de,bb**3*ff+kk-de
        sec = (ff-gg)/(dd/(aa*bb))
        check(sec == bb/aa**2*((hh_b-hh_a)/dd-(kk-jj)/dd-(aa*aa+aa*bb+bb*bb)*ff))
        check(sec == aa/bb**2*((hh_b-hh_a)/dd-(kk-jj)/dd-(aa*aa+aa*bb+bb*bb)*gg))
# Necessary absolute tail-radius cost, not a cost for all possible methods.
# R_M>1/(M+1); epsilon=2R_M/(pi²d). With epsilon<=K0/2 and
# d<exp(3/2-K0), log(M+1)>K0-3/2-log(pi²K0/4).
log_cutoff_lower = K0-arb(3)/2-(arb.pi()**2*K0/4).log()
log_cutoff_subtracted_loss = arb(3)/2+(arb.pi()**2*K0/4).log()
check(log_cutoff_lower > K0/2)
reciprocal_cutoff_lower = Kw0-arb(3)/2-(arb.pi()**2*Kw0/4).log()
check(reciprocal_cutoff_lower > Kw0/2)
for M in range(1,401):
    # Strict finite lower bound integral_{M+1}^{2M+1} x^-2 dx;
    # continuation from 2M+1 has another positive complete integral.
    finite=sum((F(1,n*n) for n in range(M+1,2*M+2)),F(0))
    check(finite > F(1,M+1)-F(1,2*M+2))

# Scope of already acquired anchor precision in the SAME physical units.
scale = arb(S0)**3
unit_delta_source_tolerance = 1/scale
current_source = arb(acq['analytic_radius_used'])
extra_decimal_places = (scale*current_source).log()/arb(10).log()
check(extra_decimal_places > 4026)
check(arb(chart['common_delta_from_complete_transport']) > 0)
check(arb(chart['common_delta_from_complete_transport']).rad() > 1)

out = {
    'scope':'conditional written mathematics and supporting arithmetic; not Lean/kernel acceptance',
    'input_sha256':digest(ROOT/'r519/input.json'),
    'anchor_result_sha256':digest(ROOT/'r519/anchor_exclusion.json'),
    'same_height':True, 'same_anchor_delta_retained':True,
    'box':[str(lo),str(hi)], 'prefix_length':len(digits), 'Cj':Cj,
    'K':K.str(90), 'Kupper':Kupper.str(90), 'log10_K':(K.log()/arb(10).log()).str(80),
    'certified_direct_K0':'5*10^4045',
    'smooth_H_correction_upper':smooth_upper.str(80),
    'reciprocal_w_box':[str(wlo),str(whi)],
    'K_reciprocal':Kw.str(90), 'certified_reciprocal_K0':'10^4046',
    'direct_gap_bound':'d_z < exp(3/2-5*10^4045)',
    'reciprocal_gap_bound':'d_w < exp(3/2-10^4046), d_z < box_upper^2*exp(3/2-10^4046)',
    'paired_child_Green':paired_green.str(90),
    'paired_Green_over_K':(paired_green/K).str(80),
    'selected_absolute_tail_log_cutoff_lower':log_cutoff_lower.str(70),
    'selected_absolute_tail_cost_exact_expression':'5*10^4045-3/2-log(pi^2*(5*10^4045)/4)',
    'selected_absolute_tail_cost_subtracted_loss':log_cutoff_subtracted_loss.str(80),
    'unit_delta_source_tolerance':unit_delta_source_tolerance.str(90),
    'additional_source_decimal_places_for_unit_delta':extra_decimal_places.str(80),
    'source_discretization_and_left_right_grid_and_tail_errors_retained':True,
    'both_reciprocal_integrals_retained':True,
    'uniqueness_claimed':False, 'analytic_supplier_proof_claimed':False,
    'Lean_verification_claimed':False, 'verified_metric_delta':0,
    'assertions':checks,
}
(BASE/'surviving_force.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
