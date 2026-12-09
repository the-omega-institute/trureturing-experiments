"""Independent exact checks of conditional root-pair Gauss force transport.

No original physical root or analytic supplier is asserted or acquired.
"""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
import json
from flint import arb, ctx
import sympy as sp

ROOT=Path(__file__).resolve().parent
COUNTS=Counter()
def ck(x,k):
    assert x,k
    COUNTS[k]+=1

def frac(x):
    return f'{x.numerator}/{x.denominator}'

def b(x):
    return arb(x.numerator)/x.denominator

# Symbolic chain rule with independent functions; no source differentiation.
u,k=sp.symbols('u k',positive=True)
H=sp.Function('H'); C=sp.Function('C'); t=1/(k+u)
c0=sp.symbols('c0')
new=c0+(k+u)**3*(H(t)-c0-C(t))
expected=-(k+u)*sp.Subs(sp.diff(H(sp.Symbol('v')),sp.Symbol('v')),sp.Symbol('v'),t)+3*(k+u)**2*(H(t)-c0-C(t))+(k+u)*sp.Subs(sp.diff(C(sp.Symbol('v')),sp.Symbol('v')),sp.Symbol('v'),t)
ck(sp.simplify(sp.diff(new,u)-expected)==0,'independent_chain_rule')

# Exact interval transport, independently compose inverse Mobius matrices.
L=F(21618869703616786,114190565148191607)
U=F(43237739407233574,228381130296383213)
initial=(L,U)
# Map original t=(A*s+B)/(C*s+D).
A,B,Cc,D=1,0,0,1
amp=F(1);loss=F(0); digits=[]; stages=[]
cusp=F(1388436926,7333704279); orig_cusp=cusp
sigma=-1
while (1/L).__floor__()==(1/U).__floor__():
    a=(1/L).__floor__()
    ck(a>=1,'legal_gauss_digit')
    dl,du=1/U,1/L
    stages.append({'interval':[frac(L),frac(U)],'digit':a,'dmin':frac(dl),'dmax':frac(du)})
    # Updated matrices by right multiply [[0,1],[1,a]].
    A,B,Cc,D=B,A+a*B,D,Cc+a*D
    amp*=dl
    loss=dl*loss+14*du**2+5*du
    L,U=1/U-a,1/L-a
    cusp=1/cusp-a
    digits.append(a); sigma=-sigma
    ck(0<L<U<1,'common_full_cylinder')
    ck(L<cusp<U,'same_rational_cusp_retained')
    ck(A*D-B*Cc==(-1)**len(digits),'orientation_determinant')
    for i in range(17):
        s=L+(U-L)*F(i,16)
        old=(A*s+B)/(Cc*s+D)
        ck(initial[0]<=old<=initial[1],'full_box_pullback')
        for j in range(i+1,17):
            r=L+(U-L)*F(j,16)
            old2=(A*r+B)/(Cc*r+D)
            ck(abs(old2-old)==(r-s)/((Cc*s+D)*(Cc*r+D)),'exact_gap_transport')
    ck(loss>0,'complete_debit_retained')
ck(len(digits)==14,'maximal_common_depth')
ck(digits==[5,3,1,1,4,1,9,4,4,2,2,2,98,1],'common_digits')
ck((L,U)==(F(37007960,2438471647),F(175021640,4776953573)),'terminal_exact_interval')
ck((1/U).__floor__()==27 and (1/L).__floor__()==65,'next_digit_split')
ck(sigma==-1,'even_descent_retains_negative_force')
ck(F(A*cusp+B,Cc*cusp+D)==orig_cusp,'exact_original_cusp_reconstruction')
ck(cusp==F(4,155),'terminal_cusp')
ck(amp>46819086,'rational_amplification_lower')
ck(amp<46819087,'rational_amplification_upper')
ck(loss<F(4405363346),'rational_complete_debit_upper')
ck(amp*13*10**4045-loss>6086*10**4050,'strict_force_threshold')
qmin=Cc*L+D
ck(qmin>0,'mobius_denominator_positive')
# Independent worst-case signed coefficient check. Both root equations supply
# the interior H-c0 bound; the samples check both possible force orientations.
for sig in (-1,1):
  for dd in [F(1)+F(j,7) for j in range(1,140)]:
    for hh in (-F(1,4),F(0),F(1,4)):
      for cc in (-F(4),F(4)):
        for cp in (-(dd+5),dd+5):
          # H'=sig*K, K arbitrary; isolate exact signed derivative debit.
          debit=3*dd**2*hh-3*dd**2*cc+dd*cp
          ck((-sig)*debit>=-(14*dd**2+5*dd),'two_orientation_worst_case_debit')

# Independent backward modulus propagation. All coefficients stay rational.
AA=F(1);BB=F(3,2)
for st in reversed(stages):
    aa,bb=map(F,st['interval'])
    AA,BB=bb*AA,1/aa+5+F(3,4)*bb**2+bb*BB
ck(AA==1/amp,'local_log_coefficient_exact_reciprocal')
ck(AA<F(214,10**10),'local_log_coefficient_upper')
ck(BB>0,'local_linear_coefficient_positive')
# Root G2 decrement greater than K0*d and uniform absolute Phi modulus
# imply log(1/d)>(K0-BB)/AA. This exact check certifies a safe displayed exponent.
ck((13*10**4045-BB)/AA>6*10**4053,'local_modulus_strict_exponent')
# Every simplification in one recurrence has the correct sign. In particular
# transformed distance is <=1, hence its complete-source logarithmic bound
# is nonnegative before multiplying by x^2/z<=b.
for st in stages:
    aa,bb=map(F,st['interval']); digit=st['digit']
    for i in range(13):
      x=aa+(bb-aa)*F(i,13)
      for j in range(i+1,14):
        z=aa+(bb-aa)*F(j,13);dt=z-x; dn=dt/(x*z)
        ck(0<dn<1,'whole_transformed_pair_distance')
        ck(x*x/z<=bb,'minimal_cubic_weight_coefficient')
        ck((z**3-x**3)/dt<=3*bb**2,'cubic_weight_drift_bound')
        ck(dn>=dt,'logarithm_direction')

# One final inverse WITHOUT subtracting any integer; complete Phi is periodic.
# Only its pair distance, not the entire inverse interval width, must be <=1.
AA15=F(1);BB15=F(3,2)
all_intervals=[tuple(map(F,st['interval'])) for st in stages]+[(L,U)]
tau=F(1)
for aa,bb in all_intervals:
    tau*=aa**2
for aa,bb in reversed(all_intervals):
    AA15,BB15=bb*AA15,1/aa+5+F(3,4)*bb**2+bb*BB15
ck(AA15==AA*U,'digit_free_final_coefficient')
ck(tau>F(1,10**20),'digit_free_gap_cutoff')
ck((13*10**4045-BB15)/AA15>166*10**4053,'digit_free_stronger_exponent')
# A direct close pair is not an actual physical root pair; it verifies all
# exact inverse distances while crossing arbitrary terminal integer seams.
for i in range(1,250):
    x=initial[0]+(initial[1]-initial[0])*F(i,250)
    z=x+min(tau/100,(initial[1]-x)/2)
    dd=z-x;xx,zz=x,z
    for st in stages:
        aa=st['digit'];xx,zz=1/xx-aa,1/zz-aa
    terminal_distance=abs(1/xx-1/zz)
    ck(terminal_distance<=dd/tau<1,'digit_free_exact_pair_control')
# Minimal denominator in starting interval, not merely a convenient cusp.
# t=p/r in terminal interval has 0<t<U<1/27, hence r>=28 for p>=1.
# Its reduced original denominator is Cc*p+D*r; det=1 prevents cancellation.
ck(L<F(1,28)<U<F(1,27),'minimal_terminal_rational')
shortc=F(A+B*28,Cc+D*28)
qshort=Cc+D*28
ck(shortc.denominator==qshort,'minimal_cusp_reduced_denominator')
ck(initial[0]<shortc<initial[1],'minimal_cusp_inside_same_box')
ck(AA15*qshort<F(21,20),'near_optimal_log_coefficient')
for rr in range(1,301):
  for pp in range(1,rr):
    tt=F(pp,rr)
    if L<=tt<=U:
      yy=F(A*tt+B,Cc*tt+D)
      ck(yy.denominator>=qshort,'bounded_minimum_denominator_control')

ctx.prec=256
beta=arb.pi()**2/48
kappa=(2*arb.pi()).log()-arb.const_euler()
ck(beta<arb(1)/4,'literal_beta_majorant')
ck(1<kappa<2,'literal_kappa_range')
# Uniform constant controls use t log(1/t)<=1/e, |1-kappa|<1,
# and |log t|<=1/t for 0<t<1; these inequalities are not inferred
# from sampling. Their resulting global rational bounds are exact below.
Cabs=F(1,4)+F(1,2)+1+F(1,2)+F(29,108)
ck(Cabs<4,'complete_C_absolute_majorant')
ck(3*(F(1,4)+4)+1<F(14),'complete_quadratic_debit_majorant')
report={
 'scope':'conditional written mathematics, no Lean/kernel verification',
 'common_digits':digits,
 'terminal_interval':[frac(L),frac(U)],
 'inverse_prefix_matrix':[[A,B],[Cc,D]],
 'terminal_cusp':frac(cusp),
 'terminal_cusp_margins':[frac(cusp-L),frac(U-cusp)],
 'force_amplification_interval':[b(amp).lower().str(55),b(amp).upper().str(55)],
 'complete_force_debit_interval':[b(loss).lower().str(55),b(loss).upper().str(55)],
 'force_lower_sci':(b(amp)*13-b(loss)/arb(10)**4045).str(55)+' * 10^4045',
 'inverse_prefix_denominator_min':frac(qmin),
 'local_log_coefficient_interval':[b(AA).lower().str(55),b(AA).upper().str(55)],
 'local_linear_coefficient_interval':[b(BB).lower().str(55),b(BB).upper().str(55)],
 'local_log_coefficient_exact':frac(AA),
 'local_linear_coefficient_exact':frac(BB),
 'digit_free_local_log_coefficient':b(AA15).str(55),
 'digit_free_local_linear_coefficient':b(BB15).str(55),
 'digit_free_gap_cutoff':b(tau).str(55),
 'minimal_denominator_cusp':frac(shortc),
 'minimal_denominator':qshort,
 'log_coefficient_ratio_to_necessary_minimum':b(AA15*qshort).str(55),
 'D_sign':'D=beta-t*(log(1/t)+1-kappa)-t^2/2',
 'acceptance':'force recurrence and complete local logarithmic modulus accepted under original suppliers; stronger necessary separation, no uniqueness or uniform Lipschitz claim',
 'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())
}
(ROOT/'force_descent_review.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
