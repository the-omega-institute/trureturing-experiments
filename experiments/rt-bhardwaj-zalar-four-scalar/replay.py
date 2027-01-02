#!/usr/bin/env python3
"""Exact four-scalar refinement controls: rational moment calculation, exact radicals
only in independently evaluated word traces. No optimizer, numerical roots or floats."""
from fractions import Fraction as F
from itertools import product
import sympy as S

def moments(mu): return [sum((m*x**k for m,x in mu),F(0)) for k in range(5)]
def plus_point(mu,w,x): return mu+([(w,x)] if w else [])
def Srat(x): return S.Rational(x.numerator,x.denominator)
def minimal(h):
    m0,m1,m2,m3=h[:4]
    if not m0:
        assert h[:4]==[F(0)]*4
        return F(0),[],0
    v=m0*m2-m1*m1
    assert v>=0
    if not v:
        x=m1/m0
        assert h[:4]==[m0*x**k for k in range(4)]
        return m0*x**4,[(Srat(m0),Srat(x))],1
    a=(m2*m2-m1*m3)/v
    b=(m0*m3-m1*m2)/v
    assert a*m0+b*m1==m2 and a*m1+b*m2==m3
    L=a*m2+b*m3
    D=b*b+4*a
    mu=m1/m0
    assert D>0 and mu*mu-b*mu-a<0 and L>=0
    lo=(Srat(b)-S.sqrt(Srat(D)))/2
    hi=(Srat(b)+S.sqrt(Srat(D)))/2
    wlo=Srat(m0)*(hi-Srat(mu))/(hi-lo)
    whi=Srat(m0)*(Srat(mu)-lo)/(hi-lo)
    for k in range(5):
        assert S.simplify(wlo*lo**k+whi*hi**k-Srat(h[k] if k<4 else L))==0
    return L,[(wlo,lo),(whi,hi)],2

def atom_words(w,a,c,g):
    # Similarity of symmetric [[a,b],[b,c]] to [[a,1],[b²,c]] with b²=g/w.
    X=S.Matrix([[Srat(a),1],[g/Srat(w),Srat(c)]])
    Y=S.diag(1,-1)
    out={}
    for n in range(5):
        for word in product((0,1),repeat=n):
            P=S.eye(2)
            for i in word:P=P*(X if i==0 else Y)
            out[word]=Srat(w)*S.trace(P)
    return out

def words_of(w,a,c,g,plus,minus):
    d=atom_words(w,a,c,g)
    for word in d:
        for sign,arr in [(1,plus),(-1,minus)]:
            for m,x in arr:
                d[word]+=m*x**word.count(0)*sign**word.count(1)
    return d

def fm(m):return [(F(v),F(x)) for v,x in m]
def sm(m):return [(Srat(v),Srat(x)) for v,x in m]
# Every input is an actual normalized one-pair + scalar representation.
panels=[
 ('both-pd',F(1,8),F(1,16),F(0),F(0),fm([('1/8',-1),('1/8',0),('1/8',1)]),fm([('1/8',-1),('1/8',0),('1/8',1)])),
 ('deterministic-switch',F(1,8),F(1,16),F(2),F(-1),fm([('3/8',0)]),fm([('1/8',-2),('1/8',0),('1/8',3)])),
 ('deterministic-stays',F(1,8),F(1,16),F(2),F(0),fm([('3/8',2)]),fm([('1/8',-1),('1/8',0),('1/8',1)])),
 ('zero-to-point',F(1,4),F(1,8),F(3),F(1),[],fm([('1/6',-2),('1/6',0),('1/6',2)])),
 ('two-point-endpoint',F(1,8),F(1,8),F(1),F(-1),fm([('1/8',-3),('1/4',2)]),fm([('1/8',-1),('1/4',1)])),
 ('pure-endpoint',F(1,2),F(1,2),F(0),F(0),[],[])
]
count=0
for name,ws,w0,a,c,mp,mm in panels:
    hp,hm=moments(mp),moments(mm)
    assert hp[0]+hm[0]+2*ws==1
    Hp,Hm=moments(plus_point(mp,ws-w0,a)),moments(plus_point(mm,ws-w0,c))
    Lp,pp,np=minimal(Hp);Lm,pm,nm=minimal(Hm)
    slack=Hp[4]+Hm[4]-Lp-Lm
    if w0<ws:
        assert slack>0
        g2=slack/(2*(1/w0-1/ws));assert g2>0
    else:
        assert slack==0
        g2=F(1,7)
    g=S.sqrt(Srat(g2))
    # Full fourth budget equals chosen minima exactly; g terms cancel on moving w.
    R=hp[4]+hm[4]+(ws-w0)*(a**4+c**4)+2*g2*(1/ws-1/w0)
    assert R==Lp+Lm
    beg=words_of(ws,a,c,g,sm(mp),sm(mm))
    end=words_of(w0,a,c,g,pp,pm)
    assert S.simplify(end[()]-1)==0
    for w in beg:
        assert S.simplify(beg[w]-end[w])==0,(name,w,beg[w],end[w])
        count+=1
    # Singular endpoint continuity: literal added mass is already a minimum of rank≤2.
    for mu,x in ((mp,a),(mm,c)):
        if len({v for m,v in mu if m})<=1:
            h=moments(mu)
            assert minimal(h)[0]==h[4]
            for delta in (F(1,100),F(1,10000),F(1,1000000)):
                hd=moments(plus_point(mu,delta,x))
                assert minimal(hd)[0]==hd[4]==h[4]+delta*x**4
    print(name,'w*',ws,'w0',w0,'g²',g2,'scalar supports',np,nm)
print('PASS exact all-word identities',count,'including zero/deterministic/PD residuals and endpoint continuity')
