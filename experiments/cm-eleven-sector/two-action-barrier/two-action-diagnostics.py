"""Independent exact finite checks of the two-action comparison obstruction.

Only Python integer/rational mathematics is used. No external executable,
native replay, floating eigenvalue calculation or Lean claim is involved.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations, permutations
import hashlib, importlib.util, json, random

B = Path(__file__).parent
spec = importlib.util.spec_from_file_location('dual', B/'two-action-dual.py')
dual = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dual)
checks = 0


def check(value):
    global checks
    assert value
    checks += 1


def determinant(a):
    n = len(a)
    total = F()
    for p in permutations(range(n)):
        term = F((-1)**sum(p[i] > p[j] for i in range(n) for j in range(i+1,n)))
        for i in range(n):
            term *= a[i][p[i]]
        total += term
    return total


def psd(a):
    return all(determinant([[a[i][j] for j in s] for i in s]) >= 0
               for k in range(1,len(a)+1) for s in combinations(range(len(a)),k))


def mul(m,x):
    return [sum(a*b for a,b in zip(row,x)) for row in m]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def data(m,w,h):
    n=len(w)
    return dual.moments(w,mul(m,[1]*n),mul(m,w),h)


def explicit():
    # All failure branches and exact PSD/singular boundaries are specified first.
    for g in [(-1,0,0),(0,0,-1),(1,2,1),(0,1,7),(0,-3,0)]:
        check(not dual.is_psd(g))
        x,y,energy=dual.negative_coefficients(g)
        check(g[0]*x*x+2*g[1]*x*y+g[2]*y*y==energy<0)
    for g in [(0,0,0),(0,0,3),(4,-2,1),(2,-1,2)]:
        check(dual.is_psd(g))
    m=[[2,0],[0,8]];w=[1,2];h=[0,0];d=data(m,w,h)
    check(not dual.admitted(1,1,d,scale=1))
    check(dual.admitted(2,1,d,scale=1))
    # At the exact scalar equality r=1, M=2I gives the zero form.
    eq=data([[2,0],[0,2]],w,h)
    check(dual.compression(1,1,eq,scale=1)==(0,0,0))
    check(dual.admitted(1,1,eq,scale=1))
    sign=data([[0,0],[0,0]],w,[2,2])
    check(dual.is_psd(dual.compression(0,1,sign,scale=1)))
    check(not dual.admitted(0,1,sign,scale=1))
    # Identical complete actions, different native-form comparison feasibility.
    w=[1,2,3];q=[1,-2,1];h=[2,4,2]
    m0=[[4]*3 for _ in range(3)]
    m1=[[4+2*q[i]*q[j] for j in range(3)] for i in range(3)]
    check(all(min(row)>=0 for row in m1))
    check(mul(m0,[1]*3)==mul(m1,[1]*3)==[12]*3)
    check(mul(m0,w)==mul(m1,w)==[24]*3)
    d0,d1=data(m0,w,h),data(m1,w,h)
    check(d0==d1)
    check(dual.compression(2,1,d0,scale=1)==(16,32,136))
    check(dual.admitted(2,1,d0,scale=1))
    theta=[18,8,18]
    l0=[[F(theta[i] if i==j else 0)-m0[i][j] for j in range(3)] for i in range(3)]
    l1=[[F(theta[i] if i==j else 0)-m1[i][j] for j in range(3)] for i in range(3)]
    check(psd(l0) and determinant(l0)>0)
    check(not psd(l1) and l1[1][1]==-4)
    check(4*sum((F(1,t) for t in theta),F())==F(17,18))


def random_cases():
    rng=random.Random(282)
    counts=dict(matrices=0,full_psd=0,compression_psd=0,negative_witnesses=0,
                compression_only_false_positives=0,two_dimensional_equivalences=0)
    for case in range(1800):
        n=1+case%4
        m=[[0]*n for _ in range(n)]
        for i in range(n):
            for j in range(i,n):
                m[i][j]=m[j][i]=rng.randrange(5)
        w=[rng.randrange(1,6) for _ in range(n)]
        h=[rng.randrange(7) for _ in range(n)]
        scale=rng.randrange(1,4)
        numerator,denominator=rng.randrange(25),rng.randrange(1,5)
        d=data(m,w,h)
        g=dual.compression(numerator,denominator,d,scale)
        theta=[F((2*numerator*numerator-t*denominator**2)**2,
                 2*scale*scale*denominator**4) for t in h]
        l=[[theta[i]*(i==j)-m[i][j] for j in range(n)] for i in range(n)]
        u=[1]*n;vectors=[u,w]
        direct=[[2*scale*scale*denominator**4*dot(x,mul(l,y))
                 for y in vectors] for x in vectors]
        check(g==(direct[0][0],direct[0][1],direct[1][1]))
        check(direct[0][1]==direct[1][0])
        full,small=psd(l),dual.is_psd(g)
        counts['matrices']+=1;counts['full_psd']+=full;counts['compression_psd']+=small
        counts['compression_only_false_positives']+=small and not full
        check(not full or small)
        if n==2 and w[0]!=w[1]:
            counts['two_dimensional_equivalences']+=1
            check(full==small)
        if not small:
            a,b,energy=dual.negative_coefficients(g)
            x=[a+b*t for t in w]
            check(2*scale*scale*denominator**4*dot(x,mul(l,x))==energy<0)
            check(not full and any(x))
            counts['negative_witnesses']+=1
        # Coarser independent quarter-grid confirms monotonicity above the sign guard.
        previous=False
        for k in range(33):
            gate=dual.admitted(k,4,d,scale=scale)
            check(not previous or gate)
            previous=gate
        roots={mode:dual.least(d,10,e=8,mode=mode,scale=scale)
               for mode in ['unit','diagonal','two']}
        check(roots['two']>=max(roots['unit'],roots['diagonal']))
    return counts


explicit()
counts=random_cases()
report=dict(status='pass',**counts,exact_assertions=checks,
            seed=282,external_executables_called=False,Lean_verified=False,
            independent_full_native_replay=False,
            algorithm_sha256=hashlib.sha256((B/'two-action-dual.py').read_bytes()).hexdigest(),
            source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(B/'two-action-diagnostics.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
