"""Exact finite replay. Run from any directory; dependency root is the
protected experiment designolle-farkas-uniform-triple-sos directory.
No floating point, no optimizer, no symbolic matrix package required.
"""
import argparse, collections, hashlib, json
from fractions import Fraction as F
from pathlib import Path

def check_donor(path):
    def load(name,sha):
        b=(path/name).read_bytes()
        assert hashlib.sha256(b).hexdigest()==sha,(name,hashlib.sha256(b).hexdigest())
        return json.loads(b)
    a=load('amplitudes.json','f2f0bf57025c9c9d73f11a8e4f77076e74084c3f00fa7e56a807e20674cff2e4')
    c=load('congruence.json','aeb7d65428439362af807e33e60ea5a9b8c16ac6f49d638380ee5e59e564d3b5')
    # Strictly positive arithmetic variable v; unique matching in each T.
    determinants=[]
    for entry in c:
        M=entry['T']; d=len(M)
        edges={i:{j for j,((num),(den)) in enumerate(row) if num} for i,row in enumerate(M)}
        p={}
        while edges:
            forced=next((i for i,s in edges.items() if len(s)==1),None)
            if forced is None:
                # Also a column of degree one forces its incident row.
                by_col=collections.defaultdict(list)
                for i,js in edges.items():
                    for j in js: by_col[j].append(i)
                forced_col=next((j for j,is_ in by_col.items() if len(is_)==1),None)
                assert forced_col is not None
                forced=by_col[forced_col][0]
                j=forced_col
            else: j=next(iter(edges[forced]))
            p[forced]=j
            del edges[forced]
            for js in edges.values(): js.discard(j)
            assert all(edges.values())
        assert sorted(p)==list(range(d)) and sorted(p.values())==list(range(d))
        e=0; q=F(1)
        for i,j in p.items():
            num,den=M[i][j];assert len(num)==len(den)==1
            e+=num[0][0]-den[0][0];q*=F(num[0][1])/F(den[0][1])
        perm=[p[i] for i in range(d)]
        q*=(-1)**sum(perm[i]>perm[j] for i in range(d) for j in range(i+1,d))
        assert q
        determinants.append((d,str(q),e))
    # These exact template contacts suffice; no approximate rank.
    def poly(x): return {tuple(w):{(pn,pc):F(q) for pn,pc,q in coeff} for w,coeff in x}
    assert len(a['PB'])==27 and len(a['B'])==38
    for i in range(3):
        j,k=[j for j in range(3) if i!=j]
        assert poly(a['PB'][i])=={(i,):{(-1,0):F(-1),(0,2):F(1)},(i,j):{(0,1):F(1)},(i,k):{(0,1):F(1)},(i,j,k):{(0,0):F(1)},(i,k,j):{(0,0):F(1)}}
    assert poly(a['B'][0])=={():{(2,0):F(-1)},(0,):{(2,0):F(1)}} and 0 in a['bi'][0]
    assert poly(a['B'][5])=={():{(1,0):F(-1)},(0,1,0):{(2,0):F(1)}} and 5 in a['bi'][2]
    assert poly(a['B'][6])=={():{(1,0):F(-1)},(0,2,0):{(2,0):F(1)}} and 6 in a['bi'][1]
    print('all five congruence determinants (size, coefficient, exponent):',determinants)
    print('three parent contact templates and three marginal contact templates checked')

def check_algebra():
    def reduce_word(w):
        out=[]
        for e in w:
            if out and out[-1]==e: continue
            out.append(e)
        return tuple(out)
    def mul(a,b):
        c=collections.defaultdict(F)
        for u,x in a.items():
            for v,y in b.items(): c[reduce_word(u+v)]+=x*y
        return {w:c for w,c in c.items() if c}
    def add(*a):
        d=collections.defaultdict(F)
        for b in a:
            for w,c in b.items(): d[w]+=c
        return {w:c for w,c in d.items() if c}
    def scale(a,c):return {w:c*v for w,v in a.items() if c*v}
    S={(0,):F(1),(1,):F(1)}
    for n in (2,3,4,5,6,7,16,111):
        t=F(1,n);S2=mul(S,S);S3=mul(S2,S)
        assert add(S3,scale(S2,-2),scale(S,1-t))=={(0,1,0):F(1),(1,0,1):F(1),(0,): -t,(1,):-t}
        # Newton sums of roots for the pair, triple selected polynomials.
        pair_sq=2**2-2*(1-t); triple_sq=3**2-2*(3-3*t)
        assert pair_sq==2+2*t and triple_sq==3+6*t
        assert 1+(3*n*n*(2+pair_sq)+n**3*(3+triple_sq))/2==1+3*n+9*n*n+3*n**3
    walks=0
    for i in range(3):
        for j in range(3):
            paths=[(i,a,b,j) for a in range(3) for b in range(3) if i!=a and a!=b and b!=j]
            walks+=len(paths)
            if i==j:
                assert len(paths)==2 and all(len(set(p))==3 for p in paths)
            else:
                assert len(paths)==3
                for p in paths:
                    assert p[0]==p[2] or p[1]==p[3]
    # General coefficient identity 2 a1 = c a0 mod c^3=3tc+2t^2.
    # c^j univariate with n rational here; exact check treats n values as controls;
    # analytic formula in proof holds identically in n.
    for n in range(2,200):
        t=F(1,n)
        a0=(F(2)-n,F(2*n),F(n*n))
        a1=(F(1),F(n+1),F(n))
        ca0=(a0[2]*2*t*t,a0[0]+a0[2]*3*t,a0[1])
        assert ca0==tuple(2*x for x in a1)
    # Bell polarization and strict Cauchy margin for rational test panels.
    import random
    rng=random.Random(20270102); panels=0
    for _ in range(200):
        r=[F(rng.randrange(-9,10),rng.randrange(1,9)) for _ in range(12)]
        x=[[F(rng.randrange(-9,10),rng.randrange(1,9)) for _ in range(3)] for _ in r]
        y=[[F(rng.randrange(-9,10),rng.randrange(1,9)) for _ in range(3)] for _ in r]
        norm=lambda v:sum(a*a for a in v)
        dot=lambda a,b:sum(u*v for u,v in zip(a,b))
        rx=[sum(q*v[j] for q,v in zip(r,x)) for j in range(3)]
        ry=[sum(q*v[j] for q,v in zip(r,y)) for j in range(3)]
        d=sum(norm([a-b for a,b in zip(u,v)]) for u,v in zip(x,y));C=1+norm(r)/2
        assert C*d+dot(rx,ry)>=d+(norm(rx)+norm(ry))/2
        assert 2*dot(rx,ry)==norm(rx)+norm(ry)-norm([a-b for a,b in zip(rx,ry)])
        panels+=1
    print('pair polynomial controls=8, exact three-block walks=',walks,'cubic contact controls=198, Bell exact rational panels=',panels)

def check_pauli():
    # Gaussian integer exact 2x2 matrices; no use of complex float.
    from itertools import product, combinations
    z=(0,0); one=(1,0); ii=(0,1)
    I=((one,z),(z,one))
    X=((z,one),(one,z)); Y=((z,(0,-1)),(ii,z)); Z=((one,z),(z,(-1,0)))
    operators=[X,Y,Z]
    def addc(a,b):return (a[0]+b[0],a[1]+b[1])
    def mulc(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
    def madd(A,B):return tuple(tuple(addc(a,b) for a,b in zip(u,v)) for u,v in zip(A,B))
    def mscale(A,k):return tuple(tuple((k*a,k*b) for a,b in u) for u in A)
    def mm(A,B):
        return tuple(tuple(addc(mulc(A[u][0],B[0][v]),mulc(A[u][1],B[1][v])) for v in range(2)) for u in range(2))
    ZERO=mscale(I,0); count=0
    P={(j,sign):madd(I,mscale(A,sign)) for j,A in enumerate(operators) for sign in (-1,1)}
    for j in range(3):
        a=P[j,-1];b=P[j,1]
        assert mm(a,a)==mscale(a,2) and mm(b,b)==mscale(b,2)
        assert mm(a,b)==ZERO and madd(a,b)==mscale(I,2)
    for m in (2,3):
        for settings in combinations(range(3),m):
            for signs in product((-1,1),repeat=m):
                A=ZERO
                for j,sign in zip(settings,signs):A=madd(A,P[j,sign])
                A2=mm(A,A)
                if m==2:
                    B=madd(A,mscale(I,-2)); assert mm(A,madd(mm(B,B),mscale(I,-2)))==ZERO
                else:
                    assert mm(A,madd(madd(mm(A2,A),mscale(A2,-6)),mscale(A,6)))==ZERO
                count+=1
    # Exact binary contact constants in Q(sqrt(3)).
    r=lambda a,b=0:(F(a),F(b))
    def qa(a,b):return (a[0]+b[0],a[1]+b[1])
    def qm(a,b):return (a[0]*b[0]+3*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
    ell=r(F(3,2),F(-1,2)); lam=r(F(3,2),F(1,2))
    term=qa(r(1),qm(r(-1),ell))
    assert qm(r(4),qm(term,lam))==r(0,2)
    assert qm(r(4),qa(lam,r(-1)))==qm(r(4),qa(r(2),qm(r(-1),ell)))
    print('literal Pauli pair/triple selected spectral polynomials=',count,'binary contact constants=2')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--donor',type=Path)
    args=p.parse_args()
    check_algebra()
    check_pauli()
    if args.donor:check_donor(args.donor)
    print('PASS')
