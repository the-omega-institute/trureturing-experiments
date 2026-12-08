"""Round 500 rational Bernoulli-source experiment.

Requires Python >=3.12 and python-flint==0.8.0.
All input and output locations are explicit command-line arguments.
"""
import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path

from flint import arb, arb_series, ctx, fmpq

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.cap = 4


def exact_int(x):
    z = x.unique_fmpz()
    assert z is not None, x
    return int(z)


def acquire(path):
    ctx.prec = 36000
    b, d, sigma = 1000, 1999, -1
    pi = arb.pi()
    kap = (2*pi).log() - arb.const_euler()

    def V(a, q):
        return sum((arb(2*(a*j % q))/q-1)*(pi*j/q).cot()
                   for j in range(1, (q-1)//2+1))

    st = time.perf_counter()
    vb, vd = V(d, b), V(b, d)
    p = arb(d)/b
    T = ((1-p)*p.log()/2+(p+1)*kap/2-pi*(vb+vd)/(2*b))/p.sqrt()
    lam = -1+(1-sigma*b)*kap/2+sigma*(b+d)*p.log()/2-sigma*pi*(vb-vd)/2
    Y = lam.exp()
    alpha = arb(1)/b+arb(3)/(2*d)-T/(4*arb(b*d).sqrt())
    beta = -arb(30*b*b+17*sigma*b+3)/(6*b*b*d*d)+T*(4*b+sigma)/(8*arb(b*d)**(arb(3)/2))
    c0 = beta+alpha*alpha/2
    z0 = Y-alpha
    integer = exact_int(z0.floor())
    hlo = arb('-0.065344182792074609724000')
    hhi = arb('-0.065344182792074602330770')
    hband = arb((hlo+hhi)/2, (hhi-hlo)/2)
    x = z0-integer+(hband-c0)/Y+arb(0, (lam+8)/Y**2)
    P, Pprev, q, qprev = 0, 1, 1, 0
    digits = []
    for _ in range(2154):
        x = 1/x
        ai = exact_int(x.floor())
        digits.append(ai)
        P, Pprev = ai*P+Pprev, P
        q, qprev = ai*q+qprev, q
        x -= ai
    digest = hashlib.sha256(','.join(map(str, digits)).encode()).hexdigest()
    assert digest == 'af8346306e4b532aa46ecb6a5a20007722911d6dd4580590457544f15744a55f'
    assert Pprev*q-P*qprev == 1
    s = fmpq(156236169154426616173826106, 1553708051589459147811047149)
    y = integer+(P+Pprev*s)/(q+qprev*s)
    v = 1/y
    a = -2*v*(d/(d+2*v)+b/(b+v))
    phase = y-y.floor()
    data = {'A':str(phase.numerator),'S':str(phase.denominator),
            'a_num':str(a.numerator),'a_den':str(a.denominator),
            'y_num':str(y.numerator),'y_den':str(y.denominator),
            'cf_hash':digest,'seconds':time.perf_counter()-st}
    Path(path).write_text(json.dumps(data))
    print(json.dumps({k:data[k] for k in ['cf_hash','seconds']}), flush=True)
    print('y_digits',len(str(y.numerator)),len(str(y.denominator)),flush=True)


class JetEvaluator:
    def __init__(self, t):
        self.t = t
        self.calls = 0
        self.max_depth = 0

    def ex(self, c, d, minus_one=False):
        e = (-self.t*c).exp()
        u = arb(d)
        ordinary = arb_series([e,e*u,e*u*u/2,e*u*u*u/6],4)
        value = arb_series([(-self.t*c).expm1() if minus_one else e,
                            e*u,e*u*u/2,e*u*u*u/6],4)
        return DualJet(value,c*ordinary)

    def rec(self, n, alpha, beta, m, cu, du, cv, dv, depth=0):
        self.calls += 1
        self.max_depth = max(self.max_depth, depth)
        if n == 0:
            return DualJet(arb_series([],4),arb_series([],4))
        qa, alpha = divmod(alpha, m)
        qb, beta = divmod(beta, m)
        factor = self.ex(cv*qb, dv*qb)
        cu, du = cu+qa*cv, du+qa*dv
        assert cu >= 1
        denom = -self.ex(cu, du, minus_one=True)
        if alpha == 0:
            return factor*(-self.ex(n*cu, n*du, minus_one=True))/denom
        top = (alpha*(n-1)+beta)//m
        numerator = -self.ex(n*cu+top*cv, n*du+top*dv, minus_one=True)
        if top:
            child = self.rec(top, m, m+alpha-1-beta, alpha,
                             cv, dv, cu, du, depth+1)
            numerator += self.ex(cv, dv, minus_one=True)*child
        return factor*numerator/denom

    def bernoulli(self, n, A, S):
        g = self.rec(n,A,0,S,1,fmpq(A,S),0,fmpq(-1))
        U2 = 2*g.deriv[2]-g.deriv[1]+g.deriv[0]/6
        U3 = 6*g.value[3]-3*g.value[2]+g.value[1]/2
        return U2,U3


class DualJet:
    def __init__(self,value,deriv):
        self.value,self.deriv=value,deriv
    def __neg__(self):
        return DualJet(-self.value,-self.deriv)
    def __add__(self,other):
        return DualJet(self.value+other.value,self.deriv+other.deriv)
    def __mul__(self,other):
        return DualJet(self.value*other.value,
                       self.deriv*other.value+self.value*other.deriv)
    def __truediv__(self,other):
        value=self.value/other.value
        return DualJet(value,(self.deriv-value*other.deriv)/other.value)


def run(path, p, bits):
    data = json.loads(Path(path).read_text())
    A,S = int(data['A']),int(data['S'])
    a = fmpq(int(data['a_num']),int(data['a_den']))
    ctx.prec = bits
    h = arb(8)/(p+16)
    M = exact_int((((p+8)*arb(2).log())/h).ceil())
    Rtarget = 2*(p+16)*arb(2).log()
    nr = exact_int((Rtarget.log()/h).ceil())
    n = 2**(p+8)+1
    value = arb(0)
    st = time.perf_counter()
    calls,maxdepth = 0,0
    for k in range(-M,nr+1):
        t = (k*h).exp()
        ev = JetEvaluator(t)
        U2,U3 = ev.bernoulli(n,A,S)
        value += h*t*t*t/2*(U2-arb(a)*U3/3)
        calls += ev.calls
        maxdepth = max(maxdepth,ev.max_depth)
    sec = time.perf_counter()-st
    R = (nr*h).exp()
    disc = 5/((2*arb.pi()**2/(3*h)).exp()-1)
    left = (-M*h).exp()/12
    right = (-R).exp()/(1-(-R).exp())**2*(R*R+2*R+2)/12
    source = arb(1)/(6*(n-1))
    error = disc+left+right+source
    result={'p':p,'bits':bits,'nodes':M+nr+1,'calls':calls,'depth':maxdepth,
            'seconds':sec,'value':value.str(65),'analytic_error':error.str(12),
            'scaled_analytic':(error*2**p).str(12),'scaled_rounding':(value.rad()*2**p).str(12),
            'passes':bool(error+value.rad()<arb(2)**(-p))}
    print(json.dumps(result),flush=True)
    return value,error


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['acquire','run'])
    ap.add_argument('input')
    ap.add_argument('--p',type=int,default=16)
    ap.add_argument('--bits',type=int,default=1024)
    args=ap.parse_args()
    if args.mode=='acquire': acquire(args.input)
    else: run(args.input,args.p,args.bits)
