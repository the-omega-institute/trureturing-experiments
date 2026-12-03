"""The Chair44 address tests at the registered octant path sites."""
from collections import Counter
from itertools import product
from fractions import Fraction
from flint import acb, arb, ctx

a,b=(1,0,0),(0,1,0)
floor,pole=(1,1,0),(0,0,1)
reference=(1,1,2)

def at(site,phase,depth):
    d=0
    while d<depth and all(((n-u)&(1<<d))==0 for n,u in zip(site,phase)):
        d+=1
    return None if d==depth else d%2

def residue(height,logs,depth):
    out=[]
    for log in logs:
        bits=0
        for j in range(depth):
            c=(height*log*(1<<j)).cos()
            assert c>0 or c<0
            bits|=int(c<0)<<j
        out.append(bits)
    return tuple(out)

def counts(prec,limit):
    ctx.prec=prec
    logs=[arb(p).log() for p in (2,3,5)]
    result=[]
    previous=0
    for start in range(1,limit+1,128):
        for i,zero in enumerate(acb.zeta_zeros(start,min(128,limit-start+1)),start):
            assert zero.real==arb(1)/2 and zero.imag>previous
            previous=zero.imag
            phase=residue(zero.imag,logs,4)
            cylinder=all((n-u)%8==0 for n,u in zip(floor,phase))
            if cylinder:
                assert tuple((n-u)%8 for n,u in zip(reference,phase))==(0,0,2)
                assert at(pole,phase,4)==0
            result.append((phase,cylinder,at(floor,phase,4)))
    return result

if __name__=="__main__":
    rows=[Counter(),Counter()]
    separated=[0,0]
    for phase in product(range(16),repeat=3):
        for i,pivot in enumerate((floor,pole)):
            rows[i][tuple(at(site,phase,4) for site in (a,pivot,b))]+=1
            c=all((n-u)%8==0 for n,u in zip(floor,phase))
            if c and at(pivot,phase,4)==1:separated[i]+=1
    assert rows[0]==rows[1] and separated==[7,0]
    assert Fraction(1,512)*Fraction(8,9)==Fraction(1,576)
    measured=counts(140,2048)
    assert measured==counts(200,2048)
    selected=[i for i,(_,c,bit) in enumerate(measured,1) if c and bit==1]
    unresolved=[i for i,(_,c,bit) in enumerate(measured,1) if c and bit is None]
    assert selected==[235,1086,1675,1803] and not unresolved
    print("4096 exact address residues: matched triple laws and finite marked counts",separated)
    print("first 2048 positive ordinates, indices of finite separating cylinder",selected)
    print("same level-three mark with unresolved fourth digit",unresolved)
