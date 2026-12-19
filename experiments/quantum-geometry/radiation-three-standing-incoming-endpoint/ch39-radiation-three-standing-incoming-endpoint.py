"""Actual mixed stationary chart and anisotropic endpoint symbol replay."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import comb, factorial
from pathlib import Path
from runpy import run_path
import mpmath as mp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "three": ("radiation-three-standing-threshold-obstruction", "c41ee8757f3dff6fe377a5d0f889e8456ee3de73d1805123ff141fa9387ad274"),
    "endpoint": ("radiation-two-standing-incoming-endpoint", "2dfe24af77ef563191e68073e2adafadf56d656d2793fcb7ab7dd7c2798b6ffe"),
}

def exact_ordering(endpoint):
    endpoint["check_quadratic_commutator"]()
    heat=endpoint["heat"]
    count=0
    # Generate all six-variable monomials of degree at most eight.
    def powers(degree,remaining):
        if remaining==1:
            yield (degree,)
        else:
            for i in range(degree+1):
                for tail in powers(degree-i,remaining-1):
                    yield (i,)+tail
    for degree in range(9):
        for exponents in powers(degree,6):
            mono={exponents:Q(1)}
            assert heat(heat(mono,-1),1)==mono
            count+=1
    assert count==3003
    print("exact six-variable inverse heat round trips",count)
    count=0
    for n1,n2,n3,m in product(range(5),range(5),range(5),range(5)):
        total=Q(0)
        for i in range(m+1):
            for j in range(m-i+1):
                k=m-i-j
                total+=comb(m,i)*comb(m-i,j)*Q(factorial(n1+i),factorial(n1))*Q(factorial(n2+j),factorial(n2))*Q(factorial(n3+k),factorial(n3))
        assert total==Q(factorial(n1+n2+n3+m+2),factorial(n1+n2+n3+2))
        count+=1
    print("exact three-oscillator radial Gamma readouts",count)

def real(value):
    if isinstance(value,Q):
        return mp.mpf(value.numerator)/value.denominator
    return mp.mpf(value)

def coefficients(table,X):
    return {m:sum(real(c)*X**i for i,c in enumerate(row)) for m,row in table.items()}

def value(table,z):
    return sum(c*mp.fprod(v**k for v,k in zip(z,m)) for m,c in table.items())

def inverse_amplitudes(A,W,d,b):
    return -(A+W/3)/(d*b),-(A+2*W/3)/d

def multiply(p,q):
    out=defaultdict(mp.mpf)
    for m,a in p.items():
        for n,b in q.items():
            out[tuple(i+j for i,j in zip(m,n))]+=a*b
    return out

def substitute(table,rows):
    linear=[]
    for row in rows:
        out={}
        for j,c in enumerate(row):
            if c:
                m=[0]*6;m[j]=1
                out[tuple(m)]=c
        linear.append(out)
    zero=(0,)*6
    result=defaultdict(mp.mpf)
    for m,c in table.items():
        p={zero:c}
        for l,n in zip(linear,m):
            for _ in range(n):
                p=multiply(p,l)
        for k,v in p.items():
            result[k]+=v
    return result

def physical_fixture(cubic,quartic,X,guess):
    t=mp.sqrt(X)
    c=1/mp.sqrt(3)
    alpha=mp.sqrt(2/(2*mp.pi)**3)/(3*c)
    factor=[alpha*mp.sqrt(c*n) for n in range(1,4)]
    b=[1/(c*n*t) for n in range(1,4)]
    F=coefficients(quartic,X)
    F3=coefficients(cubic,X)

    def amplitude(v):
        return [mp.mpf(1),v[0],mp.mpf(0),mp.mpf(0),v[1],v[2]]

    def physical(v):
        amplitudes=amplitude(v)
        out=[]
        for n in range(3):
            out.extend(inverse_amplitudes(amplitudes[2*n],amplitudes[2*n+1],factor[n],b[n]))
        return out

    def spherical(*v):
        a=amplitude(v)
        coords=physical(v)
        return value(F,a)/(sum(x*x for x in coords)**2)

    def stationary(*v):
        return tuple(mp.diff(lambda w:spherical(*(v[:i]+(w,)+v[i+1:])),v[i])
                     for i in range(3))
    v=mp.findroot(stationary,guess,tol=mp.mpf("1e-65"))
    raw=physical(tuple(v))
    norm=mp.sqrt(sum(x*x for x in raw))
    raw=[x/norm for x in raw]
    z1=mp.mpc(raw[0],raw[1]);z3=mp.mpc(raw[4],raw[5])
    # New real coordinate order: stationary pair, remaining odd pair, even pair.
    U=mp.matrix([[z1,-mp.conj(z3)],[z3,mp.conj(z1)]])
    assert mp.norm(U.H*U-mp.eye(2))<mp.mpf("1e-70")
    physical_rows=[[mp.mpf(0) for _ in range(6)] for _ in range(6)]
    for i,n in enumerate((0,2)):
        for j in range(2):
            z=U[i,j]
            physical_rows[2*n][2*j]=z.real
            physical_rows[2*n][2*j+1]=-z.imag
            physical_rows[2*n+1][2*j]=z.imag
            physical_rows[2*n+1][2*j+1]=z.real
    physical_rows[2][4]=1;physical_rows[3][5]=1
    Arows=[]
    for n in range(3):
        Arows.append([factor[n]*(physical_rows[2*n+1][i]-2*b[n]*physical_rows[2*n][i]) for i in range(6)])
        Arows.append([-3*factor[n]*(physical_rows[2*n+1][i]-b[n]*physical_rows[2*n][i]) for i in range(6)])
    rotated=substitute(F,Arows)
    rotated_cubic=substitute(F3,Arows)
    eps=-rotated[(4,0,0,0,0,0)]
    assert eps>0
    for j in range(1,6):
        powers=[0]*6;powers[0]=3;powers[j]=1
        assert abs(rotated.get(tuple(powers),0))<mp.mpf("1e-62")
    B=mp.matrix(5,5)
    for i,j in product(range(5),repeat=2):
        powers=[2,0,0,0,0,0]
        powers[i+1]+=1;powers[j+1]+=1
        B[i,j]=rotated.get(tuple(powers),0)/(1 if i==j else 2)
    eig=mp.eigsy(B,eigvals_only=True)
    assert max(eig)<0
    assert abs(rotated_cubic.get((3,0,0,0,0,0),0))<mp.mpf("1e-70")
    x2even=[]
    for i in range(1,6):
        powers=[2,0,0,0,0,0];powers[i]=1
        coef=rotated_cubic.get(tuple(powers),mp.mpf(0))
        if i<4:
            assert abs(coef)<mp.mpf("1e-70")
        else:
            x2even.append(coef)
    assert max(map(abs,x2even))>mp.mpf("1e-12")
    # At the physical stationary vector, take the exact fixed physical
    # derivative of F, with the original amplitude chart at nearby times.
    def stationary_value(time):
        newfactor=factor
        newb=[1/(c*n*time) for n in range(1,4)]
        z=[]
        for n in range(3):
            q,xi=raw[2*n],raw[2*n+1]
            z.extend((newfactor[n]*(xi-2*newb[n]*q),-3*newfactor[n]*(xi-newb[n]*q)))
        return value(coefficients(quartic,time*time),z)
    opening=mp.diff(stationary_value,t)
    assert opening>0
    print("X",mp.nstr(X,14),"deficit",mp.nstr(eps,12),
          "opening",mp.nstr(opening,12),
          "largest transverse eigenvalue",mp.nstr(max(eig),12),
          "x²-even coefficients",[mp.nstr(z,12) for z in x2even])
    return tuple(v),eps

def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    evidence={}
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    args=parser.parse_args()
    for key,(_,digest) in PINS.items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(path))
    exact_ordering(evidence["endpoint"])
    cubic,quartic=evidence["three"]["tables"](evidence["two"]["FourierPolynomial"],evidence["two"]["interpolate"])
    mp.mp.dps=85
    guess=tuple(map(mp.mpf,(".076211976","-.102051469",".573310962")))
    previous=mp.inf
    for X in map(mp.mpf,(".0076670",".0076676",".0076676590")):
        guess,eps=physical_fixture(cubic,quartic,X,guess)
        assert eps<previous
        previous=eps

if __name__=="__main__":
    main()
