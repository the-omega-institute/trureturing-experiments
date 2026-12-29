"""Exact determinant conductor controls on integer columns and group observers."""
from itertools import combinations, product
from math import lcm
from collections import deque
import random
from sympy import Matrix, Rational, zeros, floor, ceiling
from sympy.matrices.normalforms import hermite_normal_form

def tabulate(E,mul):
    ix={a:i for i,a in enumerate(E)}
    return [[ix[mul(a,b)]for b in E]for a in E]

def cyclic(n):return [[(a+b)%n for b in range(n)]for a in range(n)]

def dihedral(n):
    E=list(product(range(2),range(n)))
    return tabulate(E,lambda x,y:(x[0]^y[0],(x[1]+(-1)**x[0]*y[1])%n))

def quaternion(n):
    E=list(product(range(2),range(2*n)))
    return tabulate(E,lambda x,y:(x[0]^y[0],(x[1]+(-1)**x[0]*y[1]+n*x[0]*y[0])%(2*n)))

def observer(M,cells):
    n=len(M)
    return Matrix([[int(k==s)for k in [x,y,M[x][y],M[y][x]]for s in range(n)]for x,y in cells]).T

def is_integral(v):return all(x.q==1 for x in v)

def mod1(v):return tuple(x-floor(x)for x in v)

class Panel:
    def __init__(self,full):
        self.full=full;self.n=full.cols
        self.rows=tuple(full.T.rref()[1]);self.r=len(self.rows)
        A=self.A=full[list(self.rows),:];r=self.r
        self.bases=[];D=0
        for idx in combinations(range(self.n),r):
            X=A[:,list(idx)];d=abs(int(X.det()))
            if not d:continue
            inv=X.inv();self.bases.append((idx,inv))
            if d>D:D=d;self.B=X;self.idx=idx;self.inv=inv
        assert D>0
        self.D=D
        H=hermite_normal_form(A);self.Hinv=H.inv();J=abs(int(H.det()));assert D%J==0
        self.I=I=D//J;self.J=J;self.K=K=r+I-2
        self.coords=self.inv*A
        assert all(abs(v)<=1 for v in self.coords)
        self.residue=mod1
        zero=(0,)*r;self.words={zero:()};queue=deque([zero])
        res=[mod1(self.coords[:,j])for j in range(self.n)]
        while queue:
            u=queue.popleft()
            for j,v in enumerate(res):
                z=mod1([a+b for a,b in zip(u,v)])
                if z not in self.words:
                    self.words[z]=self.words[u]+(j,);queue.append(z)
        assert len(self.words)==I and max(map(len,self.words.values()))<=I-1
        self.c=self.B*Matrix([K]*r)
        self.Cfull=full[:,list(self.idx)]*Matrix([K]*r)
        self.facets=set()
        for ix in combinations(range(self.n),r-1):
            X=A[:,list(ix)]
            if X.rank()!=r-1:continue
            v=Matrix([(-1)**(j+r-1)*X[[k for k in range(r)if k!=j],:].det()for j in range(r)])
            z=list(v.T*A)
            if min(z)<0 and max(z)>0:continue
            if max(z)==0:v=-v;z=[-a for a in z]
            if not any(z):continue
            assert min(z)>=0 and max(z)<=D
            self.facets.add(tuple(v))
        assert self.facets
        for v in self.facets:
            assert (Matrix(v).T*self.c)[0]<=K*r*D
        self.counts=[0]*5
    def cone_rep(self,x):
        for ix,inv in self.bases:
            z=inv*x
            if min(z)>=0:return ix,z
        return None
    def in_cone(self,x):return all((Matrix(v).T*x)[0]>=0 for v in self.facets)
    def q(self,x):
        z=self.Hinv*x
        return lcm(*(int(v.q)for v in z))
    def shift(self,x):
        rep=self.cone_rep(x)
        assert rep is not None and self.in_cone(x) and is_integral(self.Hinv*x)
        ix,z=rep;m=zeros(self.n,1)
        for j,a in zip(ix,z):m[j]=floor(a)
        y=x-self.A*m;v=self.inv*y
        assert all(a>-self.r for a in v)
        word=self.words[mod1(v)]
        for j in word:m[j]+=1
        w=self.inv*(x-self.A*m)
        assert is_integral(w) and min(w)>=-self.K
        for j,a in zip(self.idx,w):m[j]+=a+self.K
        assert is_integral(m) and min(m)>=0 and self.A*m==x+self.c
        # Projection is injective on span: compare in all original coordinates.
        xfull=self.full[:,list(ix)]*z
        assert self.full*m==xfull+self.Cfull
        self.counts[0]+=1
        return m
    def radial(self,t):
        assert is_integral(t)
        facets=[((Matrix(v).T*self.c)[0],(Matrix(v).T*t)[0])for v in self.facets]
        assert min(b for a,b in facets)>0
        Q=self.q(t);assert self.J%Q==0
        bound=self.r*self.D*self.K
        rat=max(int(ceiling(a/b))for a,b in facets)
        assert rat<=bound
        first=Q*((rat+Q-1)//Q)
        for k in sorted({first,first+Q,Q*((bound+Q-1)//Q)}):
            assert self.in_cone(k*t-self.c)
            m=self.shift(k*t-self.c)
            assert self.A*m==k*t
            self.counts[1]+=1
        for k in range(min(2*Q,10)+1):
            assert is_integral(self.Hinv*(k*t))==(k%Q==0)
            self.counts[2]+=1
        self.counts[3]+=1
        return Q,rat,bound
    def exercise(self,seed=0,extra=None,random_count=20):
        rng=random.Random(seed);r=self.r
        # Exercise every quotient residue with its literal positive word.
        for word in self.words.values():
            x=zeros(r,1)
            for j in word:x+=self.A[:,j]
            self.shift(x)
        # Test all independent-cone fractional residuals generated from random
        # rational weights; filter by the independently computed integer lattice.
        for _ in range(random_count):
            ix,inv=rng.choice(self.bases)
            z=Matrix([Rational(rng.randrange(0,13),rng.choice((1,2,3)))for j in ix])
            x=self.A[:,list(ix)]*z
            if is_integral(x) and is_integral(self.Hinv*x):self.shift(x)
        # Ordinary positive interior target and selected sparse rational perturbations.
        t=self.A*Matrix([1]*self.n)
        self.radial(t)
        for _ in range(5):
            ix,inv=rng.choice(self.bases)
            z=Matrix([Rational(rng.randrange(0,5),rng.choice((1,2,3)))for j in ix])
            x=self.A[:,list(ix)]*z+t
            if is_integral(x):self.radial(x)
        if extra is not None:
            p=extra[list(self.rows),:];assert self.cone_rep(p)
            Q,rat,bound=self.radial(p)
            print('extra target exact period',Q,'facet threshold',rat,'uniform',bound,flush=True)
            if Q==1:self.shift(p)
        self.counts[4]=len(self.bases)
        return self.counts

def main():
    panels=[]
    # Generic primitive/nonprimitive integer-column systems.
    panels.append(('rank1 nonnormal semigroup',Matrix([[2,3]]),Matrix([1])))
    panels.append(('rank1 nonprimitive',Matrix([[4,6]]),Matrix([1])))
    panels.append(('rank2 nonnormal',Matrix([[2,0,1],[0,2,3]]),Matrix([1,1])))
    panels.append(('rank3 skew',Matrix([[1,0,0,1],[0,2,0,1],[0,0,3,1]]),None))
    # Actual full small groups and arbitrary literal column submenus.
    for n in (1,2,3):
        M=cyclic(n);panels.append(('C'+str(n)+' full',observer(M,list(product(range(n),repeat=2))),None))
    # Actual exposed half-law faces (zero margins imply exactly these columns).
    for name,M,h in [('C2',cyclic(2),1),('D8',dihedral(4),2),('Q8',quaternion(2),2)]:
        cells=list(product((0,h),repeat=2));A=observer(M,cells)
        t=A*Matrix([Rational(1,2)]*4)
        panels.append((name+' degree2 face',A,t))
    for n in (6,8,10,12):
        M=cyclic(n);g=n//2;h=1;X=(0,g,h,g+h);Z=(0,g,2,(g+2)%n)
        cells=[(x,y)for x,y in product(X,repeat=2)if M[x][y] in Z]
        assert len(cells)==8
        A=observer(M,cells);t=A*Matrix([Rational(1,2)]*8)
        panels.append(('C'+str(n)+' degree4 face',A,t))
    # 12 literal small submenus in nonabelian/abelian groups; theorem applies
    # to their own generated cones, no assumption they are full group faces.
    rng=random.Random(4001)
    for name,M in [('C4',cyclic(4)),('S3',dihedral(3)),('D8',dihedral(4))]:
        n=len(M)
        for k in (4,6,8,10):
            cells=rng.sample(list(product(range(n),repeat=2)),k)
            panels.append((name+' submenu'+str(k),observer(M,cells),None))
    cells=[(2,3),(1,0),(0,1),(3,3),(0,3),(3,2),(0,0),(3,0),(2,1),(0,2),(1,3),(1,1)]
    panels.append(('C4 nontrivial quotient submenu',observer(cyclic(4),cells),None))
    totals=[0]*5
    for i,(name,A,t) in enumerate(panels):
        P=Panel(A);out=P.exercise(i,t)
        totals=[a+b for a,b in zip(totals,out)]
        print(name,'rank',P.r,'D',P.D,'I',P.I,'J',P.J,'facets',len(P.facets),'counts',out,flush=True)
    print('totals',totals,'panels',len(panels),flush=True)

if __name__=='__main__':main()
