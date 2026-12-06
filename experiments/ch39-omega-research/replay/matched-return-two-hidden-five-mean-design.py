"""Independent exact replay: E/G rank-bound audit and improved pentagon.

Print the result after checking all algebraic and finite row identities.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import sympy as S

Q = lambda a=0, b=0: (F(a), F(b))  # a+b sqrt(41)
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def neg(x): return (-x[0],-x[1])
def sub(x,y): return add(x,neg(y))
def mul(x,y): return (x[0]*y[0]+41*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def scale(c,x): return (c*x[0],c*x[1])
def sign(x):
    a,b=x
    if not b: return (a>0)-(a<0)
    if not a: return (b>0)-(b<0)
    if a*b>0: return (a>0)-(a<0)
    d=(a*a>41*b*b)-(a*a<41*b*b)
    return d if a>0 else -d
def le(x,y): return sign(sub(x,y))<=0

def hmul(p,q):
    a,x,y,z=p; b,u,v,w=q
    return (a*b-x*u-y*v-z*w,a*u+b*x+y*w-z*v,
            a*v+b*y+z*u-x*w,a*w+b*z+x*v-y*u)
def numerator(word):
    a,b,c,d=[(1,*word[k:k+3]) for k in (0,3,6,9)]
    l,r=hmul(c,a),hmul(d,b)
    return tuple(-(l[0]*r[j]+r[0]*l[j]) for j in (1,2,3))

SIGNS=list(product((-1,1),repeat=2))
CORNERS=[(F(x,2),F(3*y,4)) for x,y in SIGNS]
def group(row):
    x,y,z=row
    if z!=1: return None
    if (x,y) in CORNERS: return CORNERS.index((x,y))
    if abs(x)==1: return 4 if x==-1 else 5
    return None

def interval_add(x,y): return (x[0]+y[0],x[1]+y[1])
def interval_mul(x,y):
    v=[a*b for a in x for b in y]
    return (min(v),max(v))
def interval_poly(poly,iv):
    out=(F(0),F(0))
    for c in S.Poly(poly,t).all_coeffs():
        c=F(int(S.numer(c)),int(S.denom(c)))
        out=interval_add(interval_mul(out,iv),(c,c))
    return out

t=S.symbols('t')
f=100*t**5-213*t**4+208*t**3+8*t**2-128*t+48
D=11*t**2-16*t+4
N=-10*t**3+22*t**2-24*t+8
alpha=N/D
beta=2-2*t
lo,hi=F(7306995,10**7),F(7306996,10**7)
assert f.subs(t,S.Rational(lo.numerator,lo.denominator))<0
assert f.subs(t,S.Rational(hi.numerator,hi.denominator))>0
assert interval_poly(S.diff(f,t),(lo,hi))[0]>0
di=interval_poly(D,(lo,hi)); ni=interval_poly(N,(lo,hi))
assert di[1]<0 and ni[1]<0
ai=interval_mul(ni,(1/di[1],1/di[0]))
assert F(93,100)<ai[0]<ai[1]<F(94,100)
assert F(53,100)<2-2*hi<2-2*lo<F(54,100)
E=20*alpha**2*t**2-9*alpha**2-4*alpha*t**2+t**2
assert S.cancel(E-f*(20*t**3-41*t**2+40*t-12)/D**2)==0
y=1-alpha/2; v=-1+beta/2
side=(alpha*v-y*beta)**2-t**2*((alpha-beta)**2+(y-v)**2)
assert S.cancel(side)==0  # side tangency holds identically for alpha=N/D
assert lo**2>F(9,17)
q=Q(F(1,10),F(1,10)); k=Q(-F(1,5),F(1,5))
a=Q(-F(4,15),F(1,15)); b=Q(F(2,15),F(2,15))
weights=[Q(1)]*4+[k]*2
normals=[(scale(x,a),scale(y,b)) for x,y in SIGNS]+[(Q(-1),Q()),(Q(1),Q())]
assert add(mul(a,a),mul(b,b))==Q(1)
assert le(Q(hi),q)
assert 1-F(405317,30313442)>F(2491,2509)**2
assert 8*F(3,50)**2<F(1,4)**2

expected={(F(0),F(y,2),F(1)) for y in (-1,0,1)}
expected|={(F(x),F(y,2),F(1)) for x,y in SIGNS}
expected|={(F(x,2),F(y,4),F(1)) for x in (-1,1) for y in (-3,-1,1,3)}
pair_receipts=[]; inequalities=0
for h,j,family in [(0,8,'E'),(2,6,'E'),(3,11,'E'),(5,9,'E'),
                    (1,8,'G'),(2,7,'G'),(4,11,'G'),(5,10,'G')]:
    visible=[i for i in range(12) if i not in (h,j)]
    classes=defaultdict(list)
    for signs in product((-1,1),repeat=10):
        word=[0]*12
        for i,s in zip(visible,signs): word[i]=s
        sums=[0,0,0]
        for sh,sj in SIGNS:
            completed=word[:]; completed[h]=sh; completed[j]=sj
            for i,c in enumerate(numerator(completed)): sums[i]+=c
        row=tuple(F(c,32) for c in sums)
        assert row==tuple(F(c,8) for c in numerator(word))
        orientation=-1 if row[2]<0 else 1
        row=tuple(orientation*c for c in row)
        if family=='G': row=(row[1],row[0],row[2])
        classes[row].append({'word':word,'orientation':orientation})
    assert {r for r in classes if r[2]==1}==expected
    assert all(abs(x)<=2 and abs(y)<=2 and 0<=z<=1 and
               (z==1 or z<=F(3,4)) for x,y,z in classes)
    for i,(nx,ny) in enumerate(normals):
        own={add(scale(x,nx),scale(y,ny)) for x,y,z in classes if group((x,y,z))==i}
        assert len(own)==1
        H=own.pop(); assert sign(sub(H,q))>0
        for row in classes:
            x,y,z=row; g=group(row)
            if g==i: continue
            if z==1:
                hv=add(scale(x,nx),scale(y,ny))
                if g is None: assert le(hv,q)
                else:
                    lhs=add(mul(weights[g],H),mul(weights[i],hv))
                    rhs=mul(add(weights[g],weights[i]),q)
                    assert le(lhs,rhs)
            else:
                # All these coordinates are ungrouped, |row.v|<d.
                assert g is None
            inequalities+=1
    # Exact disjoint supports. Apex uses a spare copy of each upper corner.
    needed=[(F(x,2),F(3,4),F(1)) for x in (-1,1)]
    needed += [(F(x),F(1,2),F(1)) for x in (-1,1)]
    needed += [(F(x,2),-F(3,4),F(1)) for x in (-1,1)]
    needed += [(F(x),-F(1,2),F(1)) for x in (-1,1)]
    assert all(len(classes[r]) >= (2 if r[1]==F(3,4) else 1) for r in needed)
    reps=[]
    for r in needed:
        n=2 if r[1]==F(3,4) else 1
        reps.append({'row':[str(c) for c in r],'multiplicity':len(classes[r]),
                     'distinct_class_representatives':classes[r][:n]})
    pair_receipts.append({'hidden_positions_one_based':[h+1,j+1],
                          'family':family,'rows':len(classes),'supports':reps})

# A simple entirely rational fallback also has exact bottom-edge radius.
ar,br=F(232649,250000),F(269301,500000)
tr=F(730699,1000000); yr=1-ar/2; vr=-1+br/2
assert -vr==tr
top2=F(9,16)*ar**2/(ar**2+(F(3,4)-yr)**2)
side2=(ar*vr-yr*br)**2/((ar-br)**2+(yr-vr)**2)
assert min(top2,side2,tr**2)==tr**2>F(9,17)

print('PASS: all 8192 classes; weighted rank inequalities; disjoint-support multiplicities; exact tangency identities.')
print('Improved coefficient: root t in (0.7306995,0.7306996); rational fallback exactly 0.730699.')
