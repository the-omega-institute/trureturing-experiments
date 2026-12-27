# Checks the output of anchor-completion-orthogonality.gp (Python 3 standard library).
# Run: gp -q anchor-completion-orthogonality.gp > models.log; python3 anchor-completion-orthogonality.py models.log
from fractions import Fraction
from pathlib import Path
from math import gcd,lcm
import re,ast
from functools import reduce
def val(n,p):
    if not n: return 10000
    v=0
    while n%p==0:n//=p;v+=1
    return v
def integ(co,p,m,square):
    den=lcm(*(c.denominator for c in co)); num=[int(c*den) for c in co]
    v=val(reduce(gcd,num),p)-val(den,p)
    e=2*(v//2) if square else v
    fac=Fraction(1,p**e) if e>=0 else Fraction(p**(-e))
    def red(c):
        f=c*fac
        return (f.numerator*pow(f.denominator,-1,m))%m
    return tuple(red(c) for c in co)
def good(z,p,n,m):
    z%=m
    if not z:return True
    e=val(z,p)
    if e%2:return False
    unit=z//p**e
    if p==2:return unit%min(8,2**(n-e))==1
    return pow(unit%p,(p-1)//2,p)==1
def subst2(c,x,y,m):
    i0=c[0]+x*(c[1]+x*c[2]);i1=c[3]+x*(c[4]+x*c[5]);i2=c[6]+x*(c[7]+x*c[8])
    return (i0+y*(i1+y*i2))%m
def flip(c,fx,fy):
    return tuple(c[(2-i if fx else i)+3*(2-j if fy else j)] for j in range(3) for i in range(3))
def test(k,b,d,p,nmax=8,cap=4000,otherb=None):
    v=data[k-1]; m=p**nmax
    F=integ(v[5],p,m,False); G=integ([d*t for t in v[6]],p,m,True)
    ff,aa,bb=[integ([c*t for t in D],p,m,True) for c,D in [(b*d,v[7]),(b,v[8]),(b,v[9])]]
    v2=data[(k-1)^2]
    other=[] if otherb is None else [integ([otherb*t for t in D],p,m,True) for D in v2[8:10]]
    layouts={}
    for h in range(4):
        fx,fy=h%2,h//2
        layouts[h]=(flip(F,fx,fy),flip(G,fx,fy),tuple(t[::-1] if fy else t for t in (ff,aa,bb)))
    cells=[(h,0,0) for h in range(4)];mod=1
    for n in range(1,nmax+1):
        m1=p*mod; new=[]
        for h,rx,ry in cells:
            f,g,qs=layouts[h]
            for j in range(1 if n==1 and h//2 else p):
                y=ry+j*mod
                if any(not good(c[0]+y*(c[1]+y*c[2]),p,n,m1) for c in qs):continue
                for i in range(1 if n==1 and h%2 else p):
                    x=rx+i*mod
                    if any(not good((c[2]+x*(c[1]+x*c[0])) if h%2 else (c[0]+x*(c[1]+x*c[2])),p,n,m1) for c in other):continue
                    if subst2(f,x,y,m1) or not good(subst2(g,x,y,m1),p,n,m1):continue
                    new.append((h,x,y))
                    if len(new)>cap:return None
        if not new:return n
        cells=new; mod=m1
    return None

import sys
records=[ast.literal_eval(l) for l in Path(sys.argv[1]).read_text().splitlines() if l.strip()]
assert records[-1]==["end",52]
data=[[None]*5+[[Fraction(*pair) for pair in col] for col in rec[2]] for rec in records if rec[0]=="model"]
classes={rec[1]:rec[2] for rec in records if rec[0]=="classes"}
candidates={(k,b,d) for tag,k,b,d in (r for r in records if r[0]=="candidate")}
assert len(data)==96 and len(classes)==52
tests={(13, 112235850925009741581, 2702): (2, 5), (14, 112235850925009741581, 73): (2, 4), (14, 112235850925009741581, 6755): (2, 5), (49, 203863464837557, 2): (2, 2), (49, 203863464837557, 21): (2, 4), (49, 203863464837557, 462): (2, 2), (49, 203863464837557, 1326): (2, 2), (49, 203863464837557, 7293): (2, 4), (57, 190482168211142961, 1387): (2, 4), (57, 49080905342404502951, 3216453): (13, 3), (60, 6071945279826433839, 949): (5, 1), (60, 1564537900435277785849, 211029): (5, 1), (66, 219, 2): (2, 8)}
last=(88,218447095591,237)
assert candidates==set(tests)|{last}
checks=0
for (k,b,d),(p,n) in tests.items():
    assert test(k,b,d,p,n,100000)==n
    print("no point of marking",k,"with classes",(b,d),"modulo",p,"^",n)
    checks+=1
for b2 in classes[86]:
    passed=False
    for p,n in [(2,2),(3,8)]:
        if test(*last,p,n,100000,b2) is not None:
            passed=True
            print("no point of marking",last[0],"with classes",last[1:],"and",b2,"modulo",p,"^",n)
            break
    assert passed
    checks+=1
assert len(classes[86])==8
print("checked",len(data),"models,",len(classes),"candidate indices,",len(candidates),"surviving squareclass triples,",len(tests),"single-axis exclusions and eight final double-axis exclusions")
print("PASS",checks,"checks")
