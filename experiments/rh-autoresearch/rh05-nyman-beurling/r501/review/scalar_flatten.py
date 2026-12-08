"""Independent finite scalar-derivative Bernoulli evaluator.

Python>=3.12, python-flint==0.8.0. Input/output paths are explicit.
"""
from fractions import Fraction as F
import argparse
import hashlib
import json
import sys
import time
from pathlib import Path
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(40000)


def levels(A, S, N):
    n, a, b, m, C, D, E, H, Q, V = N, A, 0, S, 1, 0, A, -S, 0, 0
    out = []
    while True:
        L = (a*(n-1)+b)//m if a else 0
        out.append((n, a, b, m, C, D, E, H, L, Q, V))
        if not a or not L:
            return out
        qa, an = divmod(m, a)
        qb, bn = divmod(m+a-1-b, a)
        Q, V = Q+qb*C, V+qb*E
        n, a, b, m, C, D, E, H = L, an, bn, a, D+qa*C, C, H+qa*E, E


def scalar(A, S, N, aa, power, convert, minus_one=None):
    """power(c)=exp(-c*t); derivatives are with respect to xi,epsilon."""
    one = convert(1)
    s = convert(S)
    val = convert(0)
    for i, (n,a,b,m,C,D,En,Hn,L,Q,Vn) in enumerate(levels(A,S,N)):
        E,H,V = convert(En)/s, convert(Hn)/s, convert(Vn)/s
        z = power(C)
        den = -minus_one(C) if minus_one else one-z
        q = z/den
        le, lx = E*q, C*q
        kee, kex = E*E*q/den, E*C*q/den
        ree, rex = E**3*q*(one+2*q)/den, E*E*C*q*(one+2*q)/den
        denom = den
        if i:
            z = power(D)
            den = -minus_one(D) if minus_one else one-z
            q = z/den
            le += H*q
            lx += D*q
            kee += H*H*q/den
            kex += H*D*q/den
            denom *= den
        B,W = C*n+D*L, E*n+H*L
        for j, (P,U) in enumerate(((Q,V),(Q+B,V+W))):
            ex = power(P)/denom
            l,x = U+le,P+lx
            eps, eps2, mix, xi = ex*l, ex*(l*l+kee), ex*(l*x+kex), ex*x
            if not i:
                eps3 = ex*(l*l*l+3*l*kee+ree)
                eex = ex*((l*l+kee)*x+2*l*kex+rex)
                term = eex-mix+xi/6-aa*(eps3-convert(3)*eps2/2+eps/2)/3
            else:
                term = 2*(mix-xi)-aa*(eps2-2*eps+ex)
            val += (-1 if (i+j)%2 else 1)*term
    return val


def exact_tests():
    checks = 0
    for S in range(1,16):
        for A in range(S):
            for N in (1,2,3,5,8,13,24,37):
                for q in (F(1,2), F(2,3)):
                    for aa in (F(-1), F(0), F(1)):
                        got=scalar(A,S,N,aa,lambda c:q**c,F)
                        want=F(0)
                        for k in range(1,N):
                            r=F((k*A)%S,S)
                            B2=r*r-r+F(1,6)
                            B3=r**3-F(3,2)*r*r+r/2
                            want+=(k*B2-aa*B3/3)*q**k
                        assert got==want,(A,S,N,q,aa,got,want)
                        checks+=1
    return checks


def cf_digits(A,S):
    out=[]
    while A:
        q,r=divmod(S,A)
        out.append(q)
        S,A=A,r
    return out


def validate_input(path):
    d=json.loads(Path(path).read_text())
    y=F(int(d['y_num']),int(d['y_den']))
    aa=F(int(d['a_num']),int(d['a_den']))
    v=1/y
    assert y-y.numerator//y.denominator==F(int(d['A']),int(d['S']))
    assert aa==-2*v*(1999/(1999+2*v)+1000/(1000+v))
    assert -1<aa<0
    return {'literal_input_assertions':3,'shared_input_sha256':hashlib.sha256(Path(path).read_bytes()).hexdigest()}


def discrepancy_tests():
    checks=0
    for S in range(1,51):
        for A in range(S):
            from math import gcd
            if gcd(A,S)!=1:
                continue
            ds=cf_digits(A,S)
            C2,C3=2*sum(ds)+F(1,6),sum(ds)
            mu=F(1,6*S*S)
            s2=s3=F(0)
            for n in range(1,4*S+1):
                u=F((n*A)%S,S)
                s2+=u*u-u+F(1,6)-mu
                s3+=u**3-F(3,2)*u*u+u/2
                assert abs(s2)<=C2,(A,S,n,s2,C2)
                assert abs(s3)<=C3,(A,S,n,s3,C3)
                checks+=2
    return checks


def bounds(A,S,p):
    h=arb(8)/(p+16)
    ln2=arb(2).log()
    C2=2*sum(cf_digits(A,S))+arb(1)/6
    C3=arb(sum(cf_digits(A,S)))
    mu=arb(1)/(6*arb(S)**2)
    # Split an absolute 2^(-p-12) left-tail budget into three equal parts.
    q=(p+12)*ln2
    candidates=[arb(0),(q+(3*C2/(2*arb(1).exp())).log())/2,
                q+(3*mu/2).log()]
    if C3>0:
        candidates.append((q+(C3/6).log())/3)
    L=max(candidates)
    lm=int((L/h).ceil().unique_fmpz())
    left=mu*(-lm*h).exp()/2+C2*(-2*lm*h).exp()/(2*arb(1).exp())+C3*(-3*lm*h).exp()/18
    target=(p+16)*ln2+2*arb(p+16).log()
    rn=int((target.log()/h).ceil().unique_fmpz())
    T=(rn*h).exp()
    k_candidates=[arb(0),(q+(3*mu).log())/ln2,(q+(6*C2).log())/(2*ln2)]
    if C3>0:
        k_candidates.append((q+(2*C3).log())/(3*ln2))
    kbits=int(max(k_candidates).upper().ceil().unique_fmpz())
    cut=2**kbits
    source=mu/cut+2*C2/(arb(cut)+1)**2+2*C3/(3*(arb(cut)+1)**3)
    errors={'discretization':5/((2*arb.pi()**2/(3*h)).exp()-1),
            'left':left,
            'right':(-T).exp()*(T*T+2*T+2)/(12*(1-(-T).exp())**2),
            'source':source}
    assert left<arb(2)**(-p-12)
    assert source<arb(2)**(-p-12)
    assert sum(errors.values(),arb(0))<arb(2)**(-p-9)
    return lm,rn,cut,errors


def run(input_path,output_path,p,bits):
    ctx.prec=bits
    d=json.loads(Path(input_path).read_text())
    A,S=int(d['A']),int(d['S'])
    aa=arb(int(d['a_num']))/arb(int(d['a_den']))
    h=arb(8)/(p+16)
    ln2=arb(2).log()
    lm,rn,cut,errors=bounds(A,S,p)
    N=cut+1
    start=time.perf_counter()
    acc=arb(0)
    for j in range(-lm,rn+1):
        t=(j*h).exp()
        value=scalar(A,S,N,aa,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
        acc+=h*t**3*value/2
    T=(rn*h).exp()
    error=sum(errors.values(),arb(0))
    out={'p':p,'bits':bits,'nodes':lm+rn+1,'levels':len(levels(A,S,N)),
         'cut_bits':cut.bit_length()-1,
         'seconds':time.perf_counter()-start,'finite_approx':acc.str(100),
         'arithmetic_radius':acc.rad().str(20),'analytic_radius':error.str(20),
         'debits':{k:v.str(20) for k,v in errors.items()},
         'certified_target':bool(acc.rad()+error<arb(2)**(-p))}
    assert out['certified_target']
    Path(output_path).write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out),flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['test','run','bound'])
    ap.add_argument('--input')
    ap.add_argument('--output',required=True)
    ap.add_argument('--p',type=int,default=128)
    ap.add_argument('--bits',type=int,default=1536)
    args=ap.parse_args()
    if args.mode=='test':
        start=time.perf_counter()
        out={'exact_comparisons':exact_tests(),'discrepancy_assertions':discrepancy_tests(),
             'seconds':time.perf_counter()-start}
        if args.input:
            out.update(validate_input(args.input))
        Path(args.output).write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps(out))
    elif args.mode=='run':
        run(args.input,args.output,args.p,args.bits)
    else:
        ctx.prec=args.bits
        d=json.loads(Path(args.input).read_text())
        A,S=int(d['A']),int(d['S'])
        lm,rn,cut,errors=bounds(A,S,args.p)
        ds=cf_digits(A,S)
        out={'p':args.p,'CF_length':len(ds),'CF_digit_sum':sum(ds),
             'left':lm,'right':rn,'nodes':lm+rn+1,'cut_bits':cut.bit_length()-1,
             'levels':len(levels(A,S,cut+1)),
             'complete_analytic_radius':sum(errors.values(),arb(0)).str(20),
             'debits':{k:v.str(20) for k,v in errors.items()}}
        Path(args.output).write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps(out))
