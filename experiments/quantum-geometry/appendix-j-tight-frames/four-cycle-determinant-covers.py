"""Square-class lists of the determinant class d on the four remaining four-cycle branches.

Python 3 standard library, exact arithmetic. Prints, for each branch and anchor class b, the classes d
that survive the 7-adic condition and the local lifting conditions, then the four list sizes.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
import ast, os

V = [(4,32,10),(24,-12,30),(25,14,29),(88,2,-4)]
def dot(i,j):
    a,b=V[i-1],V[j-1]
    return Q(a[0]*b[0]+7*a[1]*b[1]+7*a[2]*b[2],7884)
def core(n):
    out,p=1,2
    while p*p<=n:
        while n%(p*p)==0: n//=p*p
        if n%p==0: out*=p; n//=p
        p+=1
    return out*n
def vp(x,p):
    if not x: return 10000
    e=0
    while x%p==0:
        e+=1
        x//=p
    return e
def primitive(coeff,p,m,squared):
    cs=list(map(Q,coeff))
    v=min(vp(t.numerator,p)-vp(t.denominator,p) for t in cs if t)
    if squared: v-=v%2
    return [t.numerator*pow(t.denominator,-1,m)%m for t in (z/(Q(p)**v) for z in cs)]
def good(z,p,m):
    z%=m
    if not z: return True
    e=vp(z,p)
    if e%2: return False
    u=z//p**e
    if p==2: return u%min(8,m//p**e)==1
    return pow(u,(p-1)//2,p)==1
def local_class(t,p):
    v=vp(t,p)
    u=t//p**v
    if p==2: return (2**(v%2))*(u%8)
    n=next(z for z in range(2,p) if pow(z,(p-1)//2,p)!=1)
    return (p**(v%2))*(1 if pow(u%p,(p-1)//2,p)==1 else n)

def setup(j,r):
    global F,G,minors
    k,l=sorted({2,3,4}-{j})
    a,b,c,d=dot(1,k),dot(1,l),dot(j,k),dot(j,l)
    N,A,B,C=r*(a*a+b*b+c*c+d*d),r*(a*c+b*d),r*(a*b+c*d),r*(a*d+b*c)
    F=[1-N+(r*(a*d-b*c))**2,2*A,-1,2*B,-2*C,0,-1,0,1]
    G=[Q(25,27)-N/3,-2*A,Q(-1,3),-2*B,0,0,Q(-1,3),0,0]
    minor=lambda u,v:[1-r*(u*u+v*v),2*r*u*v,-1]
    minors=[minor(a,c),minor(b,d),minor(a,b),minor(c,d)]
def obstruct(p,height,bx,by,delta):
    mod=p**height
    f=primitive(F,p,mod,False)
    g=primitive([delta*t for t in G],p,mod,True)
    ds=[primitive([z*t for t in m],p,mod,True) for z,m in zip([bx,bx,by,by],minors)]
    cells=[(u,v,0,0) for u,v in product(range(2),repeat=2)]
    prev=1
    for n in range(1,height+1):
        m=prev*p
        lifted=[]
        for u,v,x0,y0 in cells:
            for i in range(1 if u and n==1 else p):
                x=x0+prev*i
                X=(x*x,x,1) if u else (1,x,x*x)
                if any(not good(sum(a*b for a,b in zip(X,h)),p,m) for h in ds[:2]): continue
                for j in range(1 if v and n==1 else p):
                    y=y0+prev*j
                    Y=(y*y,y,1) if v else (1,y,y*y)
                    if any(not good(sum(a*b for a,b in zip(Y,h)),p,m) for h in ds[2:]): continue
                    mon=[z*w for w in Y for z in X]
                    if sum(a*b for a,b in zip(f,mon))%m: continue
                    if not good(sum(a*b for a,b in zip(g,mon)),p,m): continue
                    lifted.append((u,v,x,y))
                    if len(lifted)>650: return 0
        if not lifted:return n
        cells,prev=lifted,m
    return 0

def odd_prime_of_b(p,bx,ds):
    """p divides b: every minor has odd valuation, so x, y are integral and reduce to common zeros."""
    z=lambda t: t.numerator*pow(t.denominator,-1,p)%p
    roots=lambda ms:[u for u in range(p) if all(sum(z(t)*u**i for i,t in enumerate(m))%p==0 for m in ms)]
    allowed=[]
    for X,Y in product(roots(minors[:2]),roots(minors[2:])):
        mon=[X**i*Y**k for k in range(3) for i in range(3)]
        if sum(z(t)*v for t,v in zip(F,mon))%p: continue
        allowed.append(sum(z(t)*v for t,v in zip(G,mon))%p)
    return [v for v in ds if any(t==0 or (v%p and good(v*t,p,p)) for t in allowed)]

HEIGHTS=[(2,10),(3,8),(5,5),(7,5),(11,3),(13,3),(17,2),(19,2),(23,2),(29,2),(31,2),(37,2),(41,2),(43,2),(47,2),
         (53,1),(59,1),(61,1),(67,1),(71,1),(73,2),(79,1),(83,1),(89,1),(97,2)]
# prime supports of d printed by four-cycle-determinant-covers.gp
BRANCHES=[
 (2,Q(1),{219:[2,3,7,13,17,31,73,990923,304672296151241,67948812117168899730865225963]}),
 (3,Q(1),{219:[2,3,7,73,175146367001],80439:[2,3,7,73,360596852636933477585744585620168113917349885279149899051083443]}),
 (4,Q(1),{219:[2,3,7,73,1232848081,41458284322289092669851612263108167020231468572163301859561]}),
 (3,Q(773,507),{39:[2,3,7,13,19,73,773,20717,242634547,2521815125611439647729487007001865193472417655590365645091295513],
                10049:[2,3,7,13,19,73,773,2521815125611439647729487007001865193472417655590365645091295513]}),
]
sizes=[]
LISTS=[]
PASS=0
def check(c,msg):
    global PASS
    if not c: raise SystemExit('FAIL '+msg)
    PASS+=1
for j,r,supp in BRANCHES:
    setup(j,r)
    union=set()
    for bx,ps in supp.items():
        by=core(bx*r.numerator*r.denominator)
        ds=sorted(prod(s) for s in product(*[(1,p) for p in ps]))
        ds=[d for d in ds if local_class(d,7)==local_class(bx*r.numerator*r.denominator,7)]
        bad=2*3*7*73*r.numerator*r.denominator
        for q in range(5,bx+1):
            if bx%q==0 and bad%q and all(q%t for t in range(2,int(q**.5)+1)): ds=odd_prime_of_b(q,bx,ds)
        for p,h in HEIGHTS:
            ds=[v for v in ds if not obstruct(p,h,local_class(bx,p),local_class(by,p),local_class(v,p))]
        print(j,r,bx,by,len(ds),ds,flush=True)
        union|=set(ds)
    sizes.append(len(union))
    LISTS.append(sorted(union))
print("sizes",sizes)
check(sizes==[128,2,4,40],"list sizes")

# the lists used by the witness program four-cycle-determinant-covers.gp
txt=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'four-cycle-determinant-covers.gp')).read()
line=txt[txt.index('rows=')+5:txt.index('\n',txt.index('rows='))].rstrip(';')
rows=ast.literal_eval(line)
for row,lst in zip(rows,LISTS): check(sorted(row[2])==lst,"lists equal those of the witness program")

def obstruct_dg(p,height,delta):
    """Lift F=0 with delta*g a square on the four charts; return the first empty level."""
    mod=p**height
    f=primitive(F,p,mod,False)
    g=primitive([delta*t for t in G],p,mod,True)
    cells=[(u,v,0,0) for u,v in product(range(2),repeat=2)]
    prev=1
    for n in range(1,height+1):
        m=prev*p
        lifted=[]
        for u,v,x0,y0 in cells:
            for i in range(1 if u and n==1 else p):
                x=x0+prev*i
                X=(x*x,x,1) if u else (1,x,x*x)
                for k in range(1 if v and n==1 else p):
                    y=y0+prev*k
                    Y=(y*y,y,1) if v else (1,y,y*y)
                    mon=[z*w for w in Y for z in X]
                    if sum(a*b for a,b in zip(f,mon))%m: continue
                    if not good(sum(a*b for a,b in zip(g,mon)),p,m): continue
                    lifted.append((u,v,x,y))
        print("level",p,n,len(lifted),flush=True)
        if not lifted: return n
        cells,prev=lifted,m
    return 0

soluble=[]
for (j,r,_),lst,(p,h,delta) in zip(BRANCHES,LISTS,[(17,3,17),(0,0,0),(0,0,0),(2,11,6)]):
    if p:
        setup(j,r)
        check(obstruct_dg(p,h,delta)==h,"obstruction at %d"%p)
        lst=[d for d in lst if local_class(d,p)!=local_class(delta,p)]
    soluble.append(len(lst))
print("everywhere locally soluble",soluble,sum(soluble))
check(soluble==[96,2,4,36],"locally soluble counts")
print("PASS",PASS)
