"""Locate the real boundary for six-bit Spectre child-slot encodings."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import log2

def coefficients(s_mystic,m_mystic,missing):
    def child(t,slot):
        if t==1 and slot==missing:
            return None
        return int(slot==(m_mystic if t==1 else s_mystic))
    A=[[[0]*4 for _ in range(2)] for _ in range(2)]
    for t,u,v in product(range(2),range(8),range(8)):
        mid=child(t,u)
        if mid is None:
            continue
        end=child(mid,v)
        if end is not None:
            A[end][t][(u&v).bit_count()]+=1
    return tuple(tuple(tuple(poly) for poly in row) for row in A)

def value(poly,x):
    return poly[0]+x*(poly[1]+x*(poly[2]+x*poly[3]))

def inside(matrix,x):
    (a,b),(c,d)=[[value(poly,x) for poly in row] for row in matrix]
    return a<64 and d<64 and (64-a)*(64-d)>b*c

def first_root(m):
    lo,hi=Fraction(1),Fraction(2)
    assert inside(m,lo) and not inside(m,hi)
    for _ in range(49):
        mid=(lo+hi)/2
        if inside(m,mid): lo=mid
        else: hi=mid
    return lo,hi

if __name__=='__main__':
    from flint import arb,acb,ctx
    ctx.prec=160
    classes={}
    for s,m,d in product(range(8),repeat=3):
        if m!=d:
            classes.setdefault(coefficients(s,m,d),[]).append((s,m,d))
    print('encodings',sum(map(len,classes.values())),'distinct weighted matrices',len(classes))
    assert all([[sum(p) for p in row] for row in M]==[[55,48],[8,7]] for M in classes)
    intervals=sorted((first_root(M),M) for M in classes)
    for entry in (intervals[0],intervals[-1]):
        (lo,hi),M=entry
        peers=[C for (u,v),C in intervals if max(u,lo)<=min(v,hi)]
        print('boundary',float(lo),float(hi),'s',-log2(float(lo)),'maps',[classes[C] for C in peers],'M',M)
    q=(-acb(0,acb.zeta_zero(1).imag)*arb(2).log()).exp()
    for calibration in ((7,6,7),(0,1,0)):
        M=coefficients(*calibration)
        lo,hi=first_root(M)
        def total(z):
            (a,b),(c,d)=[[value(poly,z) for poly in row] for row in M]
            return 64*(64-d+c)/((64-a)*(64-d)-b*c)
        assert total(Fraction(1))==Fraction(4160,129)
        print('calibration',calibration,'q',float(lo),float(hi),'first ordinate',total(q).str(18))
