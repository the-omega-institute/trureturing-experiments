#!/usr/bin/env python3
"""Independent exact algebra and interval diagnostics for the complete atom.

Requires Python >=3.12, sympy and python-flint. Install dependencies with
python3 -m pip install sympy python-flint. Runs from any working directory;
--output overrides the compact result file adjacent to this program.
The finite source samples are not physical-root samples. Symbolic root
checks substitute both exact root equations and the same anchor delta.
No fixture supplies or changes the original physical graph.
"""
from __future__ import annotations
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import sys
import sympy as s
from flint import arb, ctx

if sys.version_info < (3, 12):
    raise SystemExit('Python >=3.12 is required')
ctx.prec = 192
counts = {}
def check(category, claim):
    if not bool(claim):
        raise AssertionError(category)
    counts[category] = counts.get(category, 0) + 1

def aa(x):
    if isinstance(x, F):
        return arb(x.numerator) / x.denominator
    return arb(x)

def divisors(n):
    ds = [0] * (n + 1)
    for a in range(1, n + 1):
        for m in range(a, n + 1, a):
            ds[m] += 1
    return ds

def b2(x):
    t = x - x.numerator // x.denominator
    return t*t - t + F(1, 6)

def cosine_rational(r, q):
    r %= q
    lookup = {
        1: [F(1)], 2: [F(1), F(-1)],
        3: [F(1), F(-1,2), F(-1,2)],
        4: [F(1),F(0),F(-1),F(0)],
        6: [F(1),F(1,2),F(-1,2),F(-1),F(-1,2),F(1,2)]}
    return lookup[q][r]

def symbolic_checks():
    u,v,delta,kappa,lu,lv,tu,tv,ju,jv,fp,fm,c = s.symbols(
        'u v delta kappa lu lv tu tv ju jv fp fm c', real=True)
    du = -u*(lu+1-kappa)-u*u/2+tu-delta
    dv = -v*(lv+1-kappa)-v*v/2+tv-delta
    delta0 = -u*v*(lu-lv)/(v-u)+u*v/2
    dg = (u*dv-v*du)/(v-u)
    dt = (v*tu-u*tv)/(v-u)
    check('symbolic_common_anchor', s.cancel(delta0+dg+dt-delta)==0)
    # H(t) = Gamma(t)-Gamma(0) + t(log(1/t)+1-kappa)+t^2/2.
    hu = du+u*(lu+1-kappa)+u*u/2
    hv = dv+v*(lv+1-kappa)+v*v/2
    check('symbolic_root_sign', s.expand(hu-(tu-delta))==0)
    check('symbolic_root_sign', s.expand(hv-(tv-delta))==0)
    check('symbolic_paired_root', s.expand(hv-hu-tv+tu)==0)
    d = (v-u)/(u*v)
    dj = (v*ju-u*jv)/(v-u)
    check('symbolic_weighted_atom',
          s.cancel(dt.subs({tu:u**3*fp+ju,tv:v**3*fm+jv})
                   -dj-(u*u*fp-v*v*fm)/d)==0)
    # c=pi^2/144: centering contributes PLUS c(v^2-u^2)/d.
    pp,pm = s.symbols('pp pm')
    check('symbolic_centering',
          s.expand(u*u*(pp-c)-v*v*(pm-c)
                   -(u*u*pp-v*v*pm+c*(v*v-u*u)))==0)
    hd = v**3*fm-u**3*fp+jv-ju
    sigma = hd/(v-u)
    sec = (fm-fp)/d
    formula = v/u**2*(sigma-(u*u+u*v+v*v)*fm-(jv-ju)/(v-u))
    check('symbolic_signed_secant',s.cancel(sec-formula)==0)
    alternate = u/v**2*(sigma-(u*u+u*v+v*v)*fp-(jv-ju)/(v-u))
    check('symbolic_other_endpoint_secant',s.cancel(sec-alternate)==0)
    anchor_fp=(delta+(u**3*fp+ju-delta)-ju)/u**3
    check('symbolic_anchor_endpoint_substitution',s.cancel(anchor_fp-fp)==0)
    beta = s.symbols('beta')
    check('symbolic_complete_tail_charge',
          s.expand(beta*(u*u+u*v+v*v)+5*beta*(u*u+u*v+v*v)/3
                   -8*beta*(u*u+u*v+v*v)/3)==0)


def exact_finite_checks(ds):
    for M in range(1, 81):
        DM = sum(ds[1:M+1])
        HM = sum((F(1,n) for n in range(1,M+1)),F(0))
        check('exact_divisor_count',DM==sum(M//n for n in range(1,M+1)))
        check('exact_count_bound',DM<=M*HM)
        weighted = sum((F(ds[n],n) for n in range(1,M+1)),F(0))
        check('exact_head_envelope',weighted<=HM*HM)
        logm = arb(M).log()
        # For M=1 equality is exact and the interval comparison may be undecidable.
        if M > 1:
            check('interval_sharp_head_abel',aa(weighted)<1+2*logm+logm*logm/2)
        tail_mass = arb.pi()**4/36-sum((aa(F(ds[n],n*n)) for n in range(1,M+1)),arb(0))
        cap_abel = 2*(logm+2)/M-aa(F(DM,M*M))
        check('interval_exact_tail_positive',tail_mass>0)
        check('interval_exact_tail_below_abel',tail_mass<cap_abel)
        # Finite hyperbola regrouping at all rational cosine carriers.
        for q in (1,2,3,4,6):
            for r in range(q):
                lhs = sum((F(cosine_rational((a*b*r)%q,q),a*a*b*b)
                           for a in range(1,M+1)
                           for b in range(1,M//a+1)),F(0))
                rhs = sum((F(ds[m]*cosine_rational(m*r,q),m*m)
                           for m in range(1,M+1)),F(0))
                check('exact_hyperbola_regrouping',lhs==rhs)
        K = 2*M+7
        DK = sum(ds[1:K+1])
        tail = sum((F(ds[m],m*m) for m in range(M+1,K+1)),F(0))
        partial_sum = F(DK,K*K)-F(DM,M*M)
        partial_sum += sum((sum(ds[1:m+1])*(F(1,m*m)-F(1,(m+1)**2))
                            for m in range(M,K)),F(0))
        check('exact_discrete_abel',tail==partial_sum)
        # H_M >= log M, so this is a rational upper version of the analytic cap.
        cap = 2*(HM+2)/M-F(DM,M*M)
        check('exact_partial_tail_cap',tail<=cap)
    for b in (13,17,100,1000):
        zs = sorted({F(k,q) for q in range(2,13) for k in range(q+1)})
        for left,right in zip(zs,zs[1:]):
            u,v = 1/(b+right),1/(b+left)
            d=right-left
            check('exact_child_orientation',u<v)
            check('exact_child_gap',(v-u)/(u*v)==d)
            check('exact_force_multiplier',v/(u*u)>=b)


def interval_diagnostics(ds):
    pi=arb.pi()
    M=2048
    N=1024
    DM=sum(ds[1:M+1])
    cap=2*(arb(M).log()+2)/M-aa(F(DM,M*M))
    check('positive_analytic_tail_cap',cap>0)
    cases=[]
    for q in (5,7,11,17,29):
        for r in range(1,min(q,8)):
            x=F(r,q)
            src=sum((aa(b2(n*x))/ (n*n) for n in range(1,N+1)),arb(0))
            fr=sum((aa(F(ds[m],m*m))*(2*pi*m*aa(x)).cos()
                    for m in range(1,M+1)),arb(0))/(pi*pi)
            allowance=aa(F(1,6*N))+cap/(pi*pi)
            check('interval_complete_source_consistency',abs(src-fr)<allowance)
            cases.append({'x':str(x),'difference_bound':str(allowance)})
    # Trigonometric signed increment identity, retaining the correct orientation.
    for k in range(1,11):
        left,right=F(2,7),F(2,7)+F(1,10**k)
        d=right-left
        cosdiff=sum((aa(F(ds[m],m*m))*((2*pi*m*aa(left)).cos()
                      -(2*pi*m*aa(right)).cos()) for m in range(1,513)),arb(0))/(pi*pi)
        sins=2*sum((aa(F(ds[m],m*m))*(pi*m*aa(left+right)).sin()
                   *(pi*m*aa(d)).sin() for m in range(1,513)),arb(0))/(pi*pi)
        check('interval_signed_increment_identity',(cosdiff-sins).contains(0))
        error=2*cap/(pi*pi*aa(d))
        check('interval_fixed_cutoff_error_growth',error>0)
    exact_mass=pi**4/36-sum((aa(F(ds[m],m*m)) for m in range(1,M+1)),arb(0))
    check('interval_exact_tail_positive',exact_mass>0)
    check('interval_exact_tail_below_abel',exact_mass<cap)
    return {'source_cases':len(cases),'N':N,'M':M,
            'exact_mass':str(exact_mass),
            'cap_formula':'2(log M+2)/M-D(M)/M^2',
            'last_source_allowance':cases[-1]['difference_bound']}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path(__file__).with_suffix('.json'))
    args=parser.parse_args()
    ds=divisors(4096)
    symbolic_checks()
    exact_finite_checks(ds)
    diag=interval_diagnostics(ds)
    result={'kind':'independent mathematical supporting checks; not Lean acceptance',
      'root_sign':'delta=T-H',
      'secant_orientation':'(Phi(z_minus)-Phi(z_plus))/(z_plus-z_minus)',
      'common_anchor_centering':'plus c*(v^2-u^2)/d',
      'single_root_interval':'delta in t^3*f_M(z)+J(t)-H(t) +/- t^3*R_M/pi^2',
      'exact_tail_mass':'R_M=pi^4/36-sum_{m<=M}tau(m)/m^2',
      'counts':counts,'total_assertions':sum(counts.values()),'diagnostics':diag,
      'limitations':['No actual physical root pair is acquired or generated.',
      'Fixed-cutoff absolute Fourier remainder diverges as d tends to zero.',
      'This does not disprove a signed root-conditioned tail estimate.',
      'Same model family as producer; independent implementation, no producer code read.']}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'assertions':result['total_assertions'],'output':str(args.output)}))
if __name__=='__main__':
    main()
