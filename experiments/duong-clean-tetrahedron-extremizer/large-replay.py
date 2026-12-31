from fractions import Fraction as F
from math import gcd, lcm, floor, ceil
from itertools import combinations
from collections import Counter

R1=[(p,q) for p in range(1,8) for q in range(1,8) if p*q<=7 and gcd(p,q)==1 and p!=q]
R2=[(p,q) for p in range(1,13) for q in range(1,13) if p*q<=12 and gcd(p,q)==1 and p!=q]
def normalized_templates():
    # All actual negative small Farey congruences, including nonunit denominators.
    # Pair parameters p,d may share gcd; normalizing one weight to 1 is safe.
    Q1=[(p,d) for p in range(1,8) for d in range(1,8) if p*d<=7]
    Q2=[(p,d) for p in range(1,13) for d in range(1,13) if p*d<=12]
    ts=set()
    def add(D,v):
      g=D
      for a,b in v:g=gcd(g,gcd(abs(a),abs(b)))
      D//=g;v=tuple((a//g,b//g) for a,b in v)
      if any(b==0 for a,b in v):return # impossible unit for n>D
      v=tuple(sorted((a%D,b) for a,b in v))
      w=tuple(sorted((-a%D,-b) for a,b in v))
      v=min(v,w) # sign exchanges age1 and age3
      if any((v[i][0]+v[j][0])%D==0 and v[i][1]+v[j][1]==0 for i,j in combinations(range(4),2)):return
      if not any(all((a*n+b)%D==0 for a,b in v) for n in range(D)):return
      ts.add((D,v))
    for p,d in Q1:
      for P,E in Q2:
        D=lcm(d,E)
        for k in range(1,d+1):
          for j in range(1,E+1):
            v=[(0,D),(k*(D//d),-p*(D//d)),(j*(D//E),-P*(D//E))]
            v.append((-sum(a for a,b in v),-sum(b for a,b in v)))
            add(D,tuple(v))
    for p,d in Q1:
      for P,E in Q2:
        if E<=P:continue # swap second pair; equal cases use shared edges
        H=E-P;D=d*H
        for k in range(1,d+1):
          for j in range(1,E+H+1):
            v=[(0,D),(k*H,-p*H),(j*d-E*k,-E*(d-p))]
            v.append((-sum(a for a,b in v),-sum(b for a,b in v)))
            add(D,tuple(v))
    return ts

def panels(D,v):
    I=[]
    for r in range(D):
        cuts={F(0),F(1)}
        for a,b in v:
            if b==0:continue
            low=min(a*r,a*r+b); high=max(a*r,a*r+b)
            for j in range(low//D-1,high//D+2):
                z=F(j*D-a*r,b)
                if 0<z<1:cuts.add(z)
        cuts=sorted(cuts)
        for lo,hi in zip(cuts,cuts[1:]):
            x=(lo+hi)/2
            a=sum((z:=F(a*r,D)+F(b,D)*x)-floor(z) for a,b in v)
            assert a.denominator==1, (D,v,r,lo,hi,a)
            if a==1:I.append((r,lo,hi))
    return I

def valid(D,v,n):
    if any((a*n+b)%D for a,b in v):return False
    w=[((a*n+b)//D)%n for a,b in v]
    if any(gcd(x,n)!=1 for x in w):return False
    return not any((w[i]+w[j])%n==0 for i,j in combinations(range(4),2))
def count(D,I,n):
    return sum(ceil((n*hi-r)/D)-floor((n*lo-r)/D)-1 for r,lo,hi in I)

if __name__=="__main__":
    ts=normalized_templates()
    assert len(ts)==2900 and sum(D==1 for D,v in ts)==53
    edge=0; nperiod=0; nvalid=0; ninterval=0; eqs={}
    for D,v in sorted(ts):
        assert D<5000 and sum(b for a,b in v)==0 and sum(a for a,b in v)%D==0
        assert all(abs(v[i][1]+v[j][1])<5000 for i,j in combinations(range(4),2))
        I=panels(D,v); ninterval+=len(I); m=sum((hi-lo)/D for r,lo,hi in I)
        assert m>=F(1,12)
        if m>F(1,12):
            assert 5000*(m-F(1,12))>len(I)-F(2,3)
            continue
        edge+=1
        M=lcm(D,*(D*abs(b) for a,b in v),*(D*z.denominator for _,lo,hi in I for z in (lo,hi)))
        assert M%12==0
        for z in range(M):
            n=5000+(z-5000)%M; nperiod+=1
            if not valid(D,v,n):continue
            nvalid+=1; k=count(D,I,n)
            assert k>0 and n<=12*k+8
            assert count(D,I,n+M)==k+M//12
            if n==12*k+8:eqs.setdefault((D,v,M),[]).append(z)
    assert edge==16
    assert eqs=={
        (2,((0,-6),(0,2),(1,-2),(1,6)),12):[8],
        (6,((0,-6),(1,-2),(2,2),(3,6)),36):[8,20,32]}
    print("templates",len(ts),"intervals",ninterval,"density-equality",edge,"period residues",nperiod,"valid residues",nvalid)
    print("PASS exact all-n symbolic Duong bound and two canonical equality templates")
