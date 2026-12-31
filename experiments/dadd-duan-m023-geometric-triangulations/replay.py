import itertools,math
from collections import Counter
P=list(itertools.permutations(range(4)))
def parity(p): return sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))%2
EP=[p for p in P if parity(p)==0]
def inv(p):return tuple(p.index(i) for i in range(len(p)))
def compose(p,q):return tuple(p[q[i]] for i in range(4))
def check(g):
    for a,row in enumerate(g):
        assert len(row)==4
        for i,(b,p) in enumerate(row):
            assert g[b][p[i]]==(a,inv(p)) and parity(p)==1
def det(a,b): return a[0]*b[1]-a[1]*b[0]
def std(z):return [(1,0),(0,1),(1,1),(z,1)]
def shape(v):
    d=det(v[0],v[3])*det(v[1],v[2])
    if d==0:raise ZeroDivisionError()
    z=det(v[0],v[2])*det(v[1],v[3])/d
    if z==0 or z==1:raise ZeroDivisionError()
    return z
def point(p0,p1,p2,w):
    a=-w*det(p1,p2);b=det(p0,p2)
    return (a*p0[0]+b*p1[0],a*p0[1]+b*p1[1])
def move23(g,z,A,i):
    B,p=g[A][i]
    if A==B:return None
    j=p[i]; eq=[k for k in range(4) if k!=i]
    a=tuple(range(4)); b=[None]*4
    for k in eq:b[p[k]]=k
    b[j]=4;b=tuple(b)
    # 5 developed points
    v=std(z[A]); vv=std(z[B])
    try:w=shape([vv[p[k]] for k in eq]+[vv[j]])
    except ZeroDivisionError:return None
    v.append(point(*(v[k] for k in eq),w))
    symbols=[]; zz=[]
    for k in eq:
        L=[q for q in range(5) if q!=k]
        # A old face opposite k, new face opposite 4 (last); orientation
        if (k+3)%2:L[0],L[1]=L[1],L[0]
        try:zz.append(shape([v[q] for q in L]))
        except ZeroDivisionError:return None
        symbols.append(tuple(L))
        # Independent Dadd--Duan local equatorial parameter product check.
        ee=[j for j in eq if j!=k]
        def edge_value(w,ii):
            aa,bb=sorted(ii)
            return [w,1/(1-w),(w-1)/w][eparam(aa,bb)]
        assert edge_value(zz[-1],[L.index(q) for q in ee]) == edge_value(z[A],ee)*edge_value(z[B],[p[q] for q in ee])
    oldnew={q:n for n,q in enumerate(t for t in range(len(g)) if t not in [A,B])}
    N=len(g)-2; ng=[[None]*4 for _ in range(len(g)+1)]
    sym={A:a,B:b}
    def attach(t,f):
        if t not in sym:return oldnew[t],f,tuple(range(4))
        S=set(sym[t][k] for k in range(4) if k!=f)
        C=next(c for c,L in enumerate(symbols) if S.issubset(L))
        L=symbols[C];perm=tuple(L.index(sym[t][k]) if sym[t][k] in S else next(q for q in range(4) if L[q] not in S) for k in range(4))
        return N+C,perm[f],perm
    for t,row in enumerate(g):
        for f,(u,q) in enumerate(row):
            if (t,f) in [(A,i),(B,j)]:continue
            t2,f2,a2=attach(t,f);u2,_,b2=attach(u,q[f])
            ng[t2][f2]=(u2,compose(b2,compose(q,inv(a2))))
    for c,L in enumerate(symbols):
        for k in range(4):
            if ng[N+c][k] is not None:continue
            S=set(L)-{L[k]}
            d=next(d for d,K in enumerate(symbols) if d!=c and S.issubset(K));K=symbols[d]
            q=tuple(K.index(s) if s in S else next(j for j in range(4) if K[j] not in S) for s in L)
            ng[N+c][k]=(N+d,q)
    ng=tuple(tuple(row) for row in ng)
    check(ng)
    nz=tuple(z[t] for t in range(len(g)) if t not in [A,B])+tuple(zz)
    return ng,nz
def monodromy(word):
    n=len(word);g=[[None]*4 for _ in range(n)]
    for t,ltr in enumerate(word):
        u=(t+1)%n
        table=[((0,1,2),(0,1,3)),((0,2,3),(1,2,3))] if ltr=='R' else [((0,1,2),(3,1,2)),((0,2,3),(0,1,3))]
        for face,im in table:
            f=next(k for k in range(4) if k not in face);j=next(k for k in range(4) if k not in im)
            a=[None]*4
            for k,w in zip(face,im):a[k]=w
            a[f]=j;p=tuple(a)
            assert g[t][f] is None and g[u][j] is None
            g[t][f]=(u,p);g[u][j]=(t,inv(p))
    g=tuple(tuple(row) for row in g);check(g);return g
def edge_orbits(g):
    allE=set((t,a,b) for t in range(len(g)) for a,b in itertools.combinations(range(4),2));result=[]
    while allE:
        st=next(iter(allE));todo=[st];orb={st}
        for t,a,b in todo:
            for f in range(4):
                if f in [a,b]:continue
                u,p=g[t][f];E=(u,*sorted((p[a],p[b])))
                if E not in orb:orb.add(E);todo.append(E)
        result.append(todo);allE-=orb
    return result
def eparam(a,b):return 0 if (a,b) in [(0,1),(2,3)] else 1 if (a,b) in [(0,2),(1,3)] else 2

import sympy as S
from fractions import Fraction as F
Y=S.symbols('y')
POL=S.Poly(Y**4+2*Y**3-Y**2-3*Y+2,Y,domain=S.QQ)
assert POL.is_irreducible
class K:
    def __init__(self,a):
        self.p=a.p if isinstance(a,K) else S.rem(S.Poly(a,Y,domain=S.QQ),POL)
    def __add__(self,b):return K(self.p+K(b).p)
    __radd__=__add__
    def __neg__(self):return K(-self.p)
    def __sub__(self,b):return self+-K(b)
    def __rsub__(self,b):return K(b)+-self
    def __mul__(self,b):return K(self.p*K(b).p)
    __rmul__=__mul__
    def __truediv__(self,b):
        b=K(b)
        if not b.p:raise ZeroDivisionError()
        return K(self.p*S.invert(b.p,POL))
    def __rtruediv__(self,b):return K(b)/self
    def __eq__(self,b):return self.p==K(b).p
    def __repr__(self):return str(self.p.as_expr())
    def __pow__(self,n):
        if n<0:return (1/self)**(-n)
        return K(self.p**n)
    def coeff(self):return [F(self.p.nth(i)) for i in range(4)]
# Rational complex arithmetic for Rouche certificates.
def ca(a,b):return (a[0]+b[0],a[1]+b[1])
def cn(a):return (-a[0],-a[1])
def cm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cp(a,n):
    r=(F(1),F(0))
    for _ in range(n):r=cm(r,a)
    return r
def cs(a,s):return (a[0]*s,a[1]*s)
def cabsupper(a):return abs(a[0])+abs(a[1])
def cabslower(a):return max(abs(a[0]),abs(a[1]))
coeff=[F(2),F(-3),F(-1),F(2),F(1)]
def taylor(c,k):
    res=(F(0),F(0))
    for j in range(k,5):res=ca(res,cs(cp(c,j-k),coeff[j]*math.comb(j,k)))
    return res
centers=[(F(727154869,10**9),F(228442123,10**9)),(F(-1727154869,10**9),F(677961901,10**9))]
centers=centers+[ (a,-b) for a,b in centers]
rad=F(1,10**7)
for i,c in enumerate(centers):
    lhs=cabsupper(taylor(c,0))+sum(cabsupper(taylor(c,k))*rad**k for k in range(2,5))
    rhs=cabslower(taylor(c,1))*rad
    assert lhs<rhs
    for d in centers[:i]:assert cabslower(ca(c,cn(d)))>2*rad
    assert rhs-lhs>F(2,10**7)
    print('Rouche',i,'margin > 2/10000000 (exact)')
def cubic(t):return t**3+2*t**2-t-1
for a,b in [(-3,-2),(-1,0),(0,1)]:assert cubic(a)*cubic(b)<0
# Exact rational interval rectangles.
class I:
    def __init__(self,a,b=None):self.lo,self.hi=(F(a),F(b if b is not None else a))
    def __add__(self,b):b=box(b);return I(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__
    def __neg__(self):return I(-self.hi,-self.lo)
    def __sub__(self,b):return self+-box(b)
    def __mul__(self,b):
        b=box(b);l=[a*c for a in (self.lo,self.hi) for c in (b.lo,b.hi)]
        return I(min(l),max(l))
    __rmul__=__mul__
    def __repr__(self):return str((float(self.lo),float(self.hi)))
def box(a):return a if isinstance(a,I) else I(a)
def cbmul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def evalK(k,c):
    z=(I(c[0]-rad,c[0]+rad),I(c[1]-rad,c[1]+rad));r=(I(0),I(0))
    for a in reversed(K(k).coeff()):
        re,im=cbmul(r,z);r=(re+a,im)
    return r
y=K(Y);x=1+(y-1)/y**2
assert y*y*(x-1)==y-1
assert x*x*y*y-x+1==0
assert evalK(x,centers[0])[1].lo>0
assert evalK(x,centers[1])[1].hi<0
assert evalK(x,centers[0])[1].lo>F(591,1000)
assert evalK(x,centers[1])[1].hi<-F(394,1000)
print('selected positive upper root; x Im > 591/1000; alternate x Im < -394/1000')
g=monodromy('RRRL');z=(x,y,y,x)
a=(1,0,3,2)
for t,row in enumerate(g):
    for f,(u,p) in enumerate(row):
        v,q=g[3-t][a[f]]
        assert v==3-u and compose(q,a)==compose(a,p)
    assert parity(a)==0 and shape([std(z[t])[k] for k in a])==z[t]
assert len(edge_orbits(g))==4
XX,YY=S.symbols('XX YY')
zs=[XX,YY,YY,XX];products=[]
for E in edge_orbits(g):
    q=1
    for t,a,b in E:
        w=zs[t];q*=[w,1/(1-w),(w-1)/w][eparam(a,b)]
    products.append(S.factor(q))
assert sorted(map(str,products)) == sorted(map(str,[S.factor((XX-1)**4/(XX**4*(YY-1)**2)),S.factor(XX**4*YY**4/(XX-1)**2),S.factor((YY-1)/(YY**2*(XX-1))),S.factor((YY-1)/(YY**2*(XX-1)))]))
assert S.factor(XX**4*YY**4-(XX-1)**2)==(XX**2*YY**2-XX+1)*(XX**2*YY**2+XX-1)
sub=1+(YY-1)/YY**2
assert S.factor((XX**2*YY**2-XX+1).subs(XX,sub))== (YY**4+2*YY**3-YY**2-3*YY+2)/YY**2
assert S.factor((XX**2*YY**2+XX-1).subs(XX,sub))== (YY**3+2*YY**2-YY-1)/YY
for E in edge_orbits(g):
    product=K(1)
    for t,a,b in E:
        z0=z[t];product*= [z0,1/(1-z0),(z0-1)/z0][eparam(a,b)]
    assert product==1
def certify(z,k):
    for j,a in enumerate(z):
        re,im=evalK(a,centers[0])
        assert im.lo>0,(k,j,a,re,im)
    assert all(isinstance(a,K) for a in z)
    bound=[F(228,1000),F(136,1000),F(75,1000),F(30,1000),F(30,1000)][k]
    assert min(evalK(a,centers[0])[1].lo for a in z)>bound
    print('move',k,'tets',len(z),'min Im >',bound,'(exact)')
    print('shape polynomials',z)
certify(z,0)
for k,(A,f) in enumerate([(0,0),(0,1),(2,0),(2,0)],1):
    g,z=move23(g,z,A,f);certify(z,k)
A,B=4,7
a=(0,1,2,3);b=(1,0,3,2)
assert parity(a)==parity(b)==0
for f,matching in [(0,[(1,2),(2,3),(3,0),(0,1)]),(3,[(0,0),(1,1),(2,3),(3,2)])]:
    U,p=g[A][a[f]];assert U==B
    assert all(p[a[i]]==b[j] for i,j in matching)
u=shape([std(z[A])[i] for i in a]);v=shape([std(z[B])[i] for i in b])
assert u==v
re,im=evalK(u,centers[0]);assert re.hi<1 and im.lo>0
assert u==(y**3-y+3)/4
assert F(635,1000)<re.lo and re.hi<F(637,1000) and F(30,1000)<im.lo and im.hi<F(31,1000)
print('exact common shape',u,'635/1000 < Re < 637/1000; 30/1000 < Im < 31/1000')
print('final literal face pair table',g)
print('PASS four literal 2-3 moves, all positive, exact repeating Dadd-Duan seed')
