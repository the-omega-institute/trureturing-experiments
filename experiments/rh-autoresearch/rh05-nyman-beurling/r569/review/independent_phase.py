#!/usr/bin/env python3
"""Independent exact retained-head and directed resonance controls.

Geometry fixtures are not original physical roots. The finite reciprocity
error allowance 8 and inherited original-root suppliers are premises, not
verified here. No sampled quadrature or producer source is used.

Requires Python >=3.12 and python-flint >=0.8.
Install the dependency with: python3 -m pip install 'python-flint>=0.8'
"""
from __future__ import annotations
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import sys

assert sys.version_info >= (3, 12), sys.version

from flint import arb, ctx

counts = {'assertions': 0, 'exact_phase_cells': 0, 'frequency_integrals': 0,
          'moving_heads': 0, 'resonance_certificates': 0,
          'orbit_controls': 0, 'generic_resonance_controls': 0,
          'ceiling_free_acquisition_controls': 0}


def check(v):
    assert v
    counts['assertions'] += 1


def floor(x): return x.numerator // x.denominator

def ceil(x): return -floor(-x)

def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def b2(x):
    x -= floor(x)
    return x*x-x+Q(1, 6)


def mass(V, W, u):
    return ((V+u)**-2-(Q(0) if W is None else (W+u)**-2))/2


def a(v, u): return Q(0) if v is None else (v+u)**-3


def integral(h, V, U, u):
    """Exact independent integration on every phase cell."""
    pts = [V]+[Q(n, h) for n in range(floor(h*V)+1, ceil(h*U))]+[U]
    ans = Q(0)
    for l, r in zip(pts, pts[1:]):
        n = floor(h*(l+r)/2)
        def primitive(t):
            return -2*h/(t+u)+(2*h*u+2*n+1)/(2*(t+u)**2)
        ans += primitive(r)-primitive(l)
        counts['exact_phase_cells'] += 1
    counts['frequency_integrals'] += 1
    return ans


def endpoint_controls():
    for V in (Q(16), Q(169,10), Q(17), Q(513,32)):
      for L in (Q(1,64), Q(1,3), Q(2)):
       for u in (Q(1,32), Q(3,7)):
        W = V+L
        B, av, aw = mass(V,W,u), a(V,u), a(W,u)
        for h in range(1,25):
         for U in (W, min(W,V+Q(1,2*h))):
            I = integral(h,V,U,u)/h
            e = (a(U,u)*b2(h*U)-av*b2(h*V))/(h*h)
            d = (av-a(U,u))/(h*h)
            check(e-d/12 <= I <= e+d/6)
            check(abs(I-(e+d/24)) <= d/8)
            check(abs(I) <= av/(4*h*h))
            check(abs(I) <= mass(V,U,u)/h)
         S = (b2(h*W)-b2(h*V))/(h*h*L)
         I = integral(h,V,W,u)/h/B
         check(abs(I-S) <= (av-aw)/(4*B*h*h))
        check((av-aw)/B <= 3/(V+u))
    # Zero/small active range, cutoff endpoints and W=infinity use finite U_h.
    for V in (Q(16),Q(163,10),Q(17)):
     for W in (V+Q(1,100),V+Q(7,3),None):
      for q in (32,35):
       u = Q(1,q)
       for N in (1,q*16,q*17,q*30,q*113):
        B,av,aw = mass(V,W,u),a(V,u),a(W,u)
        k = floor(Q(N,q)/(V+u))
        for K in (1,3,8):
         E,D,J,H2 = Q(0),Q(0),Q(0),Q(0)
         for h in range(1,min(K,k)+1):
            U = Q(N,q*h)-u
            if W is not None: U=min(W,U)
            check(U>=V)
            if U==V: continue
            E += (a(U,u)*b2(h*U)-av*b2(h*V))/(h*h)
            D += (av-a(U,u))/(h*h)
            J += integral(h,V,U,u)/h
            H2 += Q(1,h*h)
         E,D,J = E/B,D/B,J/B
         check(E-D/12 <= J <= E+D/6)
         check(abs(J-(E+D/24)) <= D/8)
         check(D <= (av-aw)*H2/B)
         check(D <= 3*H2/(V+u))
         counts['moving_heads'] += 1


def resonances():
    ctx.prec = 192
    K,q,u,V0 = 16384,32,Q(1,32),Q(17)
    H,H2 = arb(0),arb(0)
    for h in range(1,K+1):
        H += arb(1)/h
        H2 += arb(1)/(h*h)
    out=[]
    for side in ('right','left'):
        V,W=(V0,V0+Q(1,K)) if side=='right' else (V0-Q(1,K),V0)
        L=W-V;B=mass(V,W,u);av=a(V,u);aw=a(W,u)
        delta=(1/(V+u)-1/(W+u))/(q*q)
        N=ceil(1/(2*delta));C=B/(q**3*delta);R=av/B
        check(floor(Q(N,q)/(W+u)) >= K)
        E=arb(0)
        S=arb(0)
        for h in range(1,K+1):
            E += ball((aw*b2(h*W)-av*b2(h*V))/(B*h*h))
            S += ball((b2(h*W)-b2(h*V))/(L*h*h))
        target = 1-H if side=='right' else H-1
        check((S-target).contains(0))
        D=ball((av-aw)/B)*H2
        Z=E+D/24
        cut=ball((1+4/V)/(N*C))
        tail=ball(R/(4*K))
        radius=8+D/8+tail+cut
        margin = -Z-radius if side=='right' else Z-radius
        check(margin>0)
        shortcut_error=ball(3/(4*(V+u)))*H2
        shortcut_margin=H-9-shortcut_error-tail-cut
        check(shortcut_margin>0)
        counts['resonance_certificates'] += 1
        out.append(dict(side=side,V=str(V),W=str(W),q=q,u=str(u),N=N,
                        K=K,H=str(H),endpoint_center=str(Z),normalized_radius=str(radius),
                        directed_margin=str(margin),shortcut_margin=str(shortcut_margin),
                        transfer_allowance=8,actual_cutoff_debit_over_C=str(cut),
                        tail_over_C=str(tail),physical_roots=False))
    return out


def orbit_controls():
    """Exact orbit counterexamples; no physical-root assertion."""
    for q in range(4,129,4):
        for shift in (0,q//4,3*q//4):
            vals=[b2(Q(shift-h*(q-1),q)) for h in range(1,q+1)]
            M=sum((h*x for h,x in enumerate(vals,1)),Q(0))
            check(sum(vals,Q(0))==Q(1,6*q))
            expected=(Q(q+1,12) if shift==0 else
                      (Q(q*q,64) if shift==q//4 else -Q(q*q,64))
                      -Q(q,96)+Q(1,12))
            check(M==expected)
            general=Q(q+1,12)+Q(shift*(q*q-3*q*(shift+1)
                                                +shift*(2*shift+3)),6*q)
            check(M==general)
            counts['orbit_controls']+=1
    # Check the general unwrapped-minus-wrap identity at all small shifts.
    for q in range(4,21,4):
        for shift in range(q+1):
            direct=sum((h*b2(Q(shift+h,q)) for h in range(1,q+1)),Q(0))
            general=Q(q+1,12)+Q(shift*(q*q-3*q*(shift+1)
                                                +shift*(2*shift+3)),6*q)
            check(direct==general)
            counts['orbit_controls']+=1


def generic_resonance_controls():
    K=16384
    # H2_K <= sum_(h<=5) h^-2 + integral_5^infinity x^-2 dx < 5/3.
    check(sum((Q(1,h*h) for h in range(1,6)),Q(0))+Q(1,5)<Q(5,3))
    check(arb(K+1).log()>ball(Q(97,10)))
    margin=Q(97,10)-9-Q(5,64)-Q(1,4)-Q(1,32*K)-Q(5,1024*K)
    check(margin>Q(1,3))
    for q in (32,64,128):
      u=Q(1,q)
      for V0 in (Q(17),Q(33),Q(129)):
       for side in ('right','left'):
        V,W=(V0,V0+Q(1,K)) if side=='right' else (V0-Q(1,K),V0)
        A,D=V+u,W+u
        delta=(1/A-1/D)/(q*q)
        N=ceil(1/(2*delta));C=(1/A+1/D)/(2*q)
        R=a(V,u)/mass(V,W,u)
        check(V>=16 and A>=16)
        check(floor(Q(N,q)/D)>=floor(q*A*K/2)>=256*K)
        check(R/(4*K)<Q(1,4)+1/(2*K*A))
        check((1+4/V)/(N*C)<=Q(5,1024*K))
        check(Q(5,4)/A<=Q(5,64))
        counts['generic_resonance_controls']+=1
    return dict(K=K,lower_margin=str(margin),strictly_above='1/3',
                scope='Uniform written conditional geometry estimate; no actual-root claim.')


def ceiling_free_acquisition_controls():
    """Full-head sufficient condition and debit retain the literal N.

These estimates remove N from the descendant shortcut's majorants. They
do not remove N from the stopped prefix average in the root consumer.
"""
    for q in (32,35,128):
     for u in (Q(1,q),Q(q-1,q)):
      for V in (Q(16),Q(169,10)):
       for L in (Q(1,64),Q(1,3),Q(2)):
        W=V+L;A,D=V+u,W+u
        delta=(1/A-1/D)/(q*q)
        N=ceil(1/(2*delta))
        sufficient=q*A/(2*L)
        check(delta==L/(q*q*A*D))
        check(Q(N,q)/D>=sufficient)
        check((1+4/V)/N<=2*delta*(1+4/V))
        for K in (1,max(1,floor(sufficient)//2),floor(sufficient)):
            # Choose integer head sizes, including the maximal certified one.
            K=floor(Q(K))
            check(K>=1 and K<=sufficient)
            check(K<=floor(Q(N,q)/D))
            counts['ceiling_free_acquisition_controls']+=1


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,default=Path(__file__).with_suffix('.json'))
    args=parser.parse_args()
    endpoint_controls()
    orbit_controls()
    certificates=resonances()
    generic=generic_resonance_controls()
    ceiling_free_acquisition_controls()
    result=dict(scope='Independent finite supporting checks; written analytic estimates and inherited physical suppliers are not Lean-verified.',
                source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                counts=counts,certificates=certificates,generic_resonance=generic)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps(result,sort_keys=True))

if __name__=='__main__': main()
