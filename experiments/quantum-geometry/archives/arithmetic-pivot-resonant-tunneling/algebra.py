from collections import Counter
from functools import cache
from itertools import product
from math import gcd,lcm
from pathlib import Path
from time import perf_counter
import json
import sys

from flint import acb, acb_mat, arb, arb_mat, ctx, fmpz

ROOT=Path(__file__).parent

def top(xs):
    result=next(iter(xs)) if isinstance(xs,list) else next(xs)
    for x in xs[1:] if isinstance(xs,list) else xs:
        result=result.max(x)
    return result

def matrix(v,w,entry):
    return arb_mat([[entry(m,n) for n in w] for m in v])

def maxabs(a):
    return top([abs(v) for v in a.entries()])

def sym(a):
    return matrix(range(a.nrows()),range(a.ncols()),lambda i,j:
                  a[i,j] if i==j else a[i,j].intersection(a[j,i]) if hasattr(arb,'intersection') else (a[i,j]+a[j,i])/2)

def eigs(a):
    balls=a.eig(multiple=True)
    assert all(z.imag.contains(0) for z in balls)
    return [z.real for z in balls]

def norm_symmetric(a):
    scale=maxabs(a).upper()
    if scale.is_zero():
        return scale
    return scale*top([abs(e) for e in eigs(a/scale)])

def schur(entry,A,B,I):
    return matrix(A,B,entry)-matrix(A,I,entry)*matrix(I,I,entry).solve(matrix(I,B,entry))

def cholesky(A):
    n=A.nrows()
    L=arb_mat(n,n)
    for i in range(n):
        for j in range(i+1):
            v=A[i,j]-sum((L[i,k]*L[j,k] for k in range(j)),arb(0))
            if i==j:
                assert v>0
                L[i,j]=v.sqrt()
            else:
                L[i,j]=v/L[j,j]
    return L

def correlation(entry,A,B,I):
    aa,bb=schur(entry,A,A,I),schur(entry,B,B,I)
    cross=schur(entry,A,B,I)
    if len(A)==len(B)==1:
        return abs(cross[0,0])/(aa[0,0]*bb[0,0]).sqrt()
    la,lb=cholesky(aa),cholesky(bb)
    c=lb.solve(la.solve(cross).transpose()).transpose()
    scale=maxabs(c).upper()
    if scale.is_zero():
        return scale
    c=c/scale
    c=c.transpose() if len(A)>len(B) else c
    eig=top(eigs(c*c.transpose()))
    return eig.sqrt()*scale

def bracket(func,l,u):
    # Dyadic bounds. Stop when the evaluation itself overlaps zero.
    left,right=func(l),func(u)
    assert (left<0 and right>0) or (left>0 and right<0), (l,u,left,right)
    for _ in range(ctx.prec-6):
        m=(l+u)/2
        if not l<m or not m<u:
            break
        v=func(m)
        if not v>0 and not v<0:
            break
        if (v>0)==(left>0):
            l=m
        else:
            u=m
    return l.union(u)

def roots(R):
    a=R/2
    x=a/2
    Q=(2*x).sinh()/(2*x)
    A=((1+Q)/(2*x.cosh()**2))
    B=((Q-1)/(2*x.sinh()**2))
    even=lambda t: t*t.sin()-(A*(t*t+x*x)-x*x.tanh())*t.cos()
    odd=lambda t: (x/x.tanh()-B*(t*t+x*x))*t.sin()-t*t.cos()
    p=arb.pi()
    l,r=(p/2).lower(),(3*p/2).upper()
    e=bracket(even,l,r)
    o=bracket(odd,p.lower(),(2*p).upper())
    assert o>e
    return e,o

def moments(R,theta,odd):
    a=R/2
    omega=theta/a
    if odd:
        phi=lambda u:(acb(a/2).sinh()*(u*omega).sin()-acb(theta).sin()*(u/2).sinh())
        der=lambda u:(omega*acb(a/2).sinh()*(u*omega).cos()-acb(theta).sin()*(u/2).cosh()/2)
        weight=lambda u:(u/2).sinh()
    else:
        phi=lambda u:(acb(a/2).cosh()*(u*omega).cos()-acb(theta).cos()*(u/2).cosh())
        der=lambda u:(-omega*acb(a/2).cosh()*(u*omega).sin()-acb(theta).cos()*(u/2).sinh()/2)
        weight=lambda u:(u/2).cosh()
    integrate=lambda f:acb.integral(lambda u,_:2*f(u),0,a).real
    endpoints=phi(acb(a)).real
    ortho=integrate(lambda u:phi(u)*weight(u))
    mass=integrate(lambda u:phi(u)**2)
    energy=integrate(lambda u:der(u)**2)
    difference=energy/mass-omega**2
    assert all(r.contains(0) for r in (endpoints,ortho,difference)), (R,theta,odd,endpoints,ortho,difference)
    return endpoints,ortho,mass,energy,energy/mass,difference

def towers(p,q,a,b):
    return [p**i for i in range(1,a+1)],[q**j for j in range(1,b+1)]

def block1(add):
    pi=arb.pi()
    t1=bracket(lambda t:t.sin()-t*t.cos(),arb(4),arb(5))
    t2=bracket(lambda t:(3-t*t)*t.sin()-3*t*t.cos(),arb(5),arb(6))
    add("theta1",t1); add("theta2",t2); add("limitRatio",4*t1*t1/pi**2)
    for s in ['0.001','0.01','0.1','0.5','1','2','4','8','20','50']:
        R=arb(s)
        for parity,theta in zip(('even','odd'),roots(R)):
            add(f'{s}/{parity}/theta',theta)
            add(f'{s}/{parity}/variance',(2*theta/R)**2)
            add(f'{s}/{parity}/ratio',4*theta**2/pi**2)
            for label,r in zip(('boundary','orthogonality','mass','energy','Rayleigh','RayleighResidual'),
                               moments(R,theta,parity=='odd')):
                add(f'{s}/{parity}/{label}',r)
    for lattice,A,B in [('L6',*towers(3,2,5,8)),('L9',*towers(3,2,12,19))]:
        m,n=min(product(A,B),key=lambda mn:abs(float((arb(mn[0])/mn[1]).log())))
        gap=abs((arb(m)/n).log())
        assert all(abs((arb(x)/y).log())>gap for x,y in product(A,B) if (x,y)!=(m,n))
        add(f'{lattice}/gap',gap)
        add(f'{lattice}/threshold-epsilon-0.01',arb('0.1')/gap)
        for s in ('1','0.25','0.1','0.05','0.02','0.01','0.005'):
            R=arb(s)
            for profile in ('rescaled','cancelled'):
                a=arb(1)/4 if profile=='rescaled' else R*R/4
                D=arb(3)/4+a+a*a
                @cache
                def k(m,n):
                    x=((arb(m)/n).log()/R)**2
                    return (1-(arb(3)/4+a/2)*x/D+x*x/(16*D))*(-x/4).exp()
                pref=f'{lattice}/{s}/{profile}'
                la=norm_symmetric(matrix(A,A,k)-arb_mat(len(A),len(A),[int(i==j) for i in A for j in A]))
                lb=norm_symmetric(matrix(B,B,k)-arb_mat(len(B),len(B),[int(i==j) for i in B for j in B]))
                add(pref+'/intra',la.max(lb))
                add(pref+'/correlation',correlation(k,A,B,[1]))
                survival=((1-k(m,1)**2)*(1-k(n,1)**2)).sqrt()
                add(pref+'/B1A',1-(1-k(m,n))/survival)
                add(pref+'/threshold-postSchur', (arb('0.01')*survival).sqrt()/gap)

def smooth(p,q,cut):
    return sorted({p**a*q**b for a in range(cut.bit_length()) for b in range(cut.bit_length()) if 1<p**a*q**b<=cut})

def lattices():
    uv=[2**a*3**b*5**c for a,b,c in product(range(3),repeat=3)]
    a4=[2**a*3**b for a in range(3) for b in (1,2)]
    b4=[2**a*5**b for a in range(3) for b in (1,2)]
    a7,b7=smooth(2,3,256),smooth(5,7,256)
    a6,b6=towers(3,2,5,8)
    a9,b9=towers(3,2,12,19)
    return [
      ('L1',[1],[3],[2],[1,2,3]),('L2',[2],[3],[1],[1,2,3]),
      ('L3',sorted({2**a*3**b for a,b in product(range(3),repeat=2)}-{1}),
            sorted({5**a*7**b for a,b in product(range(3),repeat=2)}-{1}),[1],None),
      ('L4',a4,b4,[1,2,4],uv),('L5',[3],[m for m in uv if m>4],[1,2,4],uv),
      ('L6',a6,b6,[1],None),('L7a',a7,b7,[1],None),
      ('L7b',[m for m in a7 if m>9],[m for m in b7 if m>9],list(range(1,10)),None),
      ('L8',smooth(3,5,130),smooth(7,11,130),[1],None),('L9',a9,b9,[1],None)]

@cache
def factor(n):
    return dict(fmpz(n).factor())

def reciprocal_normalized(s):
    @cache
    def c(p):
        q=arb(p)**s
        return 1/(q+1/q)
    @cache
    def h(m,n):
        m,n=m//gcd(m,n),n//gcd(m,n)
        primes=factor(m*n)
        if any(e>1 for e in primes.values()):
            return arb(0)
        return LocalProduct([-c(p) for p in primes])
    return h,c

def LocalProduct(values):
    result=arb(1)
    for v in values:
        result*=v
    return result

def ap(s,m,n,reciprocal):
    z=(2*s).zeta()
    if not reciprocal:
        return z*arb(lcm(m,n))**(-2*s)
    a,b=m//gcd(m,n),n//gcd(m,n)
    factors=factor(a*b)
    if any(e>1 for e in factors.values()):
        return arb(0)
    return z/(4*s).zeta()*arb(lcm(m,n))**(-2*s)*LocalProduct([-1/(1+arb(p)**(-2*s)) for p in factors])

def mobius_sieve(n):
    mu=[1]*(n+1)
    seen=[False]*(n+1)
    for p in range(2,n+1):
        if not seen[p]:
            for k in range(p,n+1,p):
                seen[k]=True
                mu[k]*=-1
            for k in range(p*p,n+1,p*p):
                mu[k]=0
    return mu

def block2(add):
    for ss in ('1.25','0.75','0.5'):
        sigma=arb(ss)
        h,c=reciprocal_normalized(sigma)
        for name,A,B,I,V in lattices():
            V=V or sorted(set(A+B+I))
            cross=schur(h,A,B,I)
            for i,x in enumerate(A):
                for j,y in enumerate(B):
                    add(f'{ss}/{name}/S{x},{y}',cross[i,j])
            if name in ('L1','L5'):
                corr=correlation(h,A,B,I)
            else:
                assert all(v.contains(0) for v in cross.entries())
                corr=arb(0)
            if name=='L1':
                assert (cross[0,0]+c(3)*(1-c(2)**2)).contains(0)
                assert (corr-c(3)*((1-c(2)**2)/(1-(c(2)*c(3))**2)).sqrt()).contains(0)
            eigen=eigs(matrix(V,V,h))
            smallest=-top([-e for e in eigen])
            assert smallest>0
            add(f'{ss}/{name}/correlation',corr)
            add(f'{ss}/{name}/condition',top(eigen)/smallest)
            add(f'{ss}/{name}/maxSAB',maxabs(cross))
    N=2048
    nodes=[1,2,3,4,6,8,9,12,18,30]
    mu=mobius_sieve(N*max(nodes))
    for ss in ('2','1.5','1.25','0.75'):
        s=arb(ss)
        h,_=reciprocal_normalized(s)
        for m,n in product(nodes,nodes):
            if m>n:
                continue
            exact=ap(s,m,n,True)
            tensor=h(m,n)*arb(m*n)**(-s)*ap(s,1,1,True)
            assert exact.overlaps(tensor), (ss,m,n)
            add(f'{ss}/closedAP/{m},{n}',exact)
            if ss in ('2','1.5'):
                g=gcd(m,n)
                l=lcm(m,n)
                a,b=m//g,n//g
                if ss=='2':
                    terms=[arb(mu[b*r]*mu[a*r])/r**4 for r in range(1,N+1) if mu[b*r]*mu[a*r]]
                else:
                    terms=[arb(mu[b*r]*mu[a*r])/r**3 for r in range(1,N+1) if mu[b*r]*mu[a*r]]
                truncated=sum(terms,arb(0))*arb(l)**(-2*s)
                tail=arb(l)**(-2*s)*arb(N)**(1-2*s)/(2*s-1)
                error=exact-truncated
                assert abs(error) < tail
                add(f'{ss}/truncResidual/{m},{n}',error)
                add(f'{ss}/truncBound/{m},{n}',tail)

if __name__=='__main__':
    block=int(sys.argv[1])
    for p in (256,320):
        ctx.prec=p
        started=perf_counter()
        records={}
        def add(label,value):
            assert label not in records
            assert value.is_finite(), (label,value)
            records[label]=value.str(ctx.dps+8,more=True)
        (block1 if block==1 else block2)(add)
        (ROOT/f'block{block}-{p}.json').write_text(json.dumps(records,indent=2))
        print(block,p,len(records),perf_counter()-started,flush=True)
