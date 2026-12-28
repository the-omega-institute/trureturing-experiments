#!/usr/bin/env python3
"""Second reader (note tribonacci-periodic-limit-gaps.md, Section 7.5): Lemma 6 recomputed independently, one-term weight.

  I_n(P) = int_{T^3} |A_n(w)^{-1}|_F^2 prod_{t<n} |P(S^t w)|^2 dw,   J_n = int prod_{t<n} v(S^t w) dw.

Different route from tribonacci-periodic-limit-gaps-density-cert.py: expand the row vectors e_i^T M(w)^{-1} P(w) M(Sw)^{-1} P(Sw) ... from the LEFT as
Fourier series; by Parseval I_n is a sum over pairs of paths with the same total frequency.  Only the pulled back difference D of the two frequencies matters:
      D -> (S^T)^{-1} (D + d - d'),   column pair (k,l) -> (k',l'),
so I_n = (sum over k of state (0,k,k) after n steps, started from sum_i (0,i,i)).  D has bounded component along the expanding covector direction from the
start, and must have bounded component in the contracting plane to come back to 0: finite set of states.
Spectral radius: T/rho is raised to the power 2^k in ball arithmetic (arb_mat); a power with row-sum norm < 1 proves spectral radius < rho and
|T^n| <= C rho^n.  No eigenvalue routine and no H-certificate is used.
Scalar weight: T is entrywise non-negative; an explicit positive test vector (Collatz-Wielandt).
Checked against the definition by exact rational evaluation for small n.
No arguments; reads and writes no file; needs numpy and python-flint.  tribonacci-periodic-limit-gaps-second-reader-wider-margin.py imports it."""
import sys, math, itertools
sys.dont_write_bytecode = True
from fractions import Fraction as Q
import numpy as np
from flint import arb, arb_mat, ctx, fmpq
ctx.prec=256
def ST(q): return (q[0]+q[1]+q[2],q[0],q[1])
def STi(q): return (q[1],q[2],q[0]-q[1]-q[2])
assert all(STi(ST(q))==q for q in itertools.product(range(-2,3),repeat=3))
beta=1.8392867552141612
al=complex((1-beta)/2,math.sqrt(1/beta-((1-beta)/2)**2)); assert abs(al**3-al**2-al-1)<1e-12
gv=(1.0,beta-1,1/beta); rv=(1.0,al-1,1/al)      # q.g -> beta q.g and q.r -> al q.r under S^T
dot=lambda q,w:q[0]*w[0]+q[1]*w[1]+q[2]*w[2]
q0=(3,-5,7); assert abs(dot(ST(q0),gv)-beta*dot(q0,gv))<1e-12 and abs(dot(ST(q0),rv)-al*dot(q0,rv))<1e-12
add=lambda a,b:(a[0]+b[0],a[1]+b[1],a[2]+b[2]); sub=lambda a,b:(a[0]-b[0],a[1]-b[1],a[2]-b[2])
mA=(-1,0,0); O=(0,0,0)
MINV=[[(2,O,1)],[(0,mA,1),(2,mA,-1)],[(1,mA,1),(2,mA,-1)]]      # row k of M(w)^{-1}: (column, frequency, coefficient)
def check_minv():
    r=np.random.default_rng(3)
    for _ in range(5):
        w=r.random(3); u=np.exp(2j*np.pi*w[0]); X=np.linalg.inv(np.array([[1,u,0],[1,0,u],[1,0,0]])); Y=np.zeros((3,3),complex)
        for k in range(3):
            for (c,f,x) in MINV[k]: Y[k,c]+=x*np.exp(2j*np.pi*np.dot(f,w))
        assert abs(X-Y).max()<1e-12
check_minv()
def pair_matrix(P):
    """P = {frequency: Fraction}.  returns states, exact sparse matrix, start vector, end vector"""
    row=[[(c,add(f,d),x*p) for (c,f,x) in MINV[k] for d,p in P.items()] for k in range(3)]
    diffs={sub(a[1],b[1]) for k in range(3) for l in range(3) for a in row[k] for b in row[l]}
    mg=max(abs(dot(d,gv)) for d in diffs); mr=max(abs(dot(d,rv)) for d in diffs)
    cg=mg/(beta-1)+1e-6; cr=mr/(1-beta**-0.5)+1e-6
    start=[(O,i,i) for i in range(3)]; seen=set(start); todo=list(start); suc={}
    while todo:
        s=todo.pop(); D,k,l=s; out={}
        for (a,fa,xa) in row[k]:
            for (b,fb,xb) in row[l]:
                E=STi(add(D,sub(fa,fb)))
                if abs(dot(E,gv))<=cg and abs(dot(E,rv))<=cr:
                    t=(E,a,b); out[t]=out.get(t,0)+xa*xb
        suc[s]=out
        for t in out:
            if t not in seen: seen.add(t); todo.append(t)
    pre={}
    for s,o in suc.items():
        for t in o: pre.setdefault(t,[]).append(s)
    co=set(start); todo=list(start)
    while todo:
        for s in pre.get(todo.pop(),[]):
            if s not in co: co.add(s); todo.append(s)
    st=sorted(x for x in seen if x in co); ix={s:i for i,s in enumerate(st)}
    T={(ix[s],ix[t]):c for s in st for t,c in suc[s].items() if t in ix and c!=0}
    return st,T,[ix[s] for s in start]
def exact_integral(P,n):
    """definition: Laurent polynomials, Parseval; used only as a check"""
    def pw(q,t):
        for _ in range(t): q=ST(q)
        return q
    tot=Q(0)
    for i in range(3):
        vec=[{} for _ in range(3)]; vec[i]={O:Q(1)}
        for t in range(n):
            new=[{} for _ in range(3)]
            for k in range(3):
                for q,x in vec[k].items():
                    for (c,f,y) in MINV[k]:
                        for d,p in P.items():
                            h=add(q,pw(add(f,d),t)); new[c][h]=new[c].get(h,0)+x*y*p
            vec=new
        tot+=sum(x*x for v in vec for x in v.values())
    return tot
def sparse_power_values(T,start,N,n):
    """I_m for m <= n, exact"""
    v=[Q(0)]*N; res=[]
    for i in start: v[i]=Q(1)
    for _ in range(n):
        w=[Q(0)]*N
        for (i,j),c in T.items():
            if v[i]: w[j]+=v[i]*c
        v=w; res.append(sum(v[i] for i in start))
    return res
def prove_radius(T,N,rho,label,kmax=18):
    A=arb_mat(N,N,[0]*(N*N)); r=arb(fmpq(rho.numerator,rho.denominator))
    tab=[[arb(0)]*N for _ in range(N)]
    for (i,j),c in T.items():
        c=c if isinstance(c,arb) else arb(fmpq(c.numerator,c.denominator)); tab[i][j]=tab[i][j]+c/r
    A=arb_mat(tab)
    for k in range(1,kmax+1):
        A=A*A; tb=A.tolist(); nm=max((sum((abs(x) for x in rw),arb(0)).upper() for rw in tb))
        if arb(nm)<1:
            print(f"   {label}: |(T/{float(rho)})^(2^{k})|_inf <= {float(nm):.3e} < 1, so the growth rate is < {float(rho)} (proved)",flush=True); return True
    print(f"   {label}: no power up to 2^{kmax} below 1 (last norm {float(nm):.3e})"); return False
def fradius(T,N):
    M=np.zeros((N,N))
    for (i,j),c in T.items(): M[i,j]=float(c)
    return max(abs(np.linalg.eigvals(M)))
def scalar_matrix(P,p0,NN=6,kt=60):
    """v >= |P|^{-2s}, s = p0/(2-p0), for P = 1 - sum_d a_d e(d.w), a_d > 0: truncated expansion plus tail added to the constant term"""
    s=arb(fmpq(p0.numerator,p0.denominator)); s=s/(2-s)
    ds=[(d,-x) for d,x in P.items() if d!=O]; assert P[O]==1 and all(x>0 for _,x in ds)
    a=sum(x for _,x in ds); assert a<1
    # H = (1-Q)^{-s} = sum_m poch_m Q^m, Q = sum a_d e(d.w)
    poch=[arb(1)]
    for m in range(NN): poch.append(poch[-1]*(s+m)/(m+1))
    cur={O:arb(1)}; H={O:arb(1)}
    for m in range(1,NN+1):
        nx={}
        for q,x in cur.items():
            for d,y in ds: h=add(q,d); nx[h]=nx.get(h,arb(0))+x*arb(fmpq(y.numerator,y.denominator))
        cur=nx
        for q,x in cur.items(): H[q]=H.get(q,arb(0))+poch[m]*x
    V={}
    for q,x in H.items():
        for r_,y in H.items(): h=sub(q,r_); V[h]=V.get(h,arb(0))+x*y
    # full function at w=0: (1-a)^{-2s}; all coefficients of the full expansion are >= the truncated ones, so the tail is bounded by the difference of the values at 0
    A=1-arb(fmpq(a.numerator,a.denominator)); tail=(-2*s*A.log()).exp()-sum(V.values(),arb(0)); assert tail>0
    c0=V[O]; V[O]=V[O]+tail
    return V,c0,tail
def scalar_growth(V):
    mg=max(abs(dot(d,gv)) for d in V); mr=max(abs(dot(d,rv)) for d in V); cg=mg/(beta-1)+1e-6; cr=mr/(1-beta**-0.5)+1e-6
    seen={O}; todo=[O]; suc={}
    while todo:
        q=todo.pop(); L=[]
        for d,x in V.items():
            E=STi(add(q,d))
            if abs(dot(E,gv))<=cg and abs(dot(E,rv))<=cr:
                L.append((E,x))
                if E not in seen: seen.add(E); todo.append(E)
        suc[q]=L
    return seen,suc
def collatz(seen,suc,it=80):
    """sup over states of (T x)_q / x_q for a positive vector x: upper bound for the growth of T^n 1 (T >= 0).  x is a dyadic vector, quotient in balls"""
    w={q:[(E,float(x)) for E,x in L] for q,L in suc.items()}; x={q:1.0 for q in seen}
    for _ in range(it):
        y={q:sum(c*x[E] for E,c in w[q])+1e-4 for q in seen}; m=max(y.values()); x={q:t/m for q,t in y.items()}
    k=None
    for q in seen:
        r=(sum((c*arb(x[E]) for E,c in suc[q]),arb(0))/arb(x[q])).upper()
        if k is None or r>k: k=r
    return arb(k)
if __name__=="__main__":
    eC=(0,0,1); ok=True
    lb=arb(0)
    third=arb(1)/3; s33=arb(33).sqrt(); BETA=(1+(19+3*s33).root(3)+(19-3*s33).root(3))/3
    assert abs((BETA**3-BETA**2-BETA-1).mid())<arb(2)**-200
    thr=BETA.log()/4
    print("threshold (1/4) log beta =",thr.str(12,radius=False))
    # (1) no weight
    P0={O:Q(1)}; st,T,s0=pair_matrix(P0); N=len(st)
    vals=sparse_power_values(T,s0,N,40); assert vals[:7]==[exact_integral(P0,n) for n in range(1,8)]
    print(f"(1) P = 1: {N} states; exact I_n for n<=7 agree with the definition; I_40^(1/40) = {float(vals[-1])**(1/40):.6f}, I_40/I_39 = {float(vals[-1]/vals[-2]):.8f}; float radius {fradius(T,N):.8f}")
    ok&=prove_radius(T,N,Q(14,10),"(1)")
    # (2) the one-term weight
    c=Q(4,25); P1={O:Q(1),eC:-c}; st,T,s0=pair_matrix(P1); N=len(st)
    vals=sparse_power_values(T,s0,N,30); assert vals[:5]==[exact_integral(P1,n) for n in range(1,6)]
    print(f"(2) P = 1 - (4/25) e(w_C): {N} states; exact I_n for n<=5 agree with the definition; I_30/I_29 = {float(vals[-1]/vals[-2]):.8f}; float radius {fradius(T,N):.8f}",flush=True)
    ok&=prove_radius(T,N,Q(1352,1000),"(2)")
    # (3) scalar weight, p0 = 1/16
    p0=Q(1,16)
    for NN in (6,8):
        V,c0,tail=scalar_matrix(P1,p0,NN); seen,suc=scalar_growth(V); k=collatz(seen,suc)
        lhs=arb(fmpq(1352,1000)).log()/2+(2-arb(fmpq(1,16)))/(2*arb(fmpq(1,16)))*k.log()
        print(f"(3) p0 = 1/16, degree {NN}: {len(seen)} frequencies, constant term {c0.str(12,radius=False)}, tail {float(tail.mid()):.2e}, growth <= {k.str(14,radius=False)}; "
              f"(1/2) log 1.352 + ((2-p0)/(2 p0)) log kappa = {lhs.str(12,radius=False)}; margin {(thr-lhs).str(6,radius=False)}",flush=True)
        ok&=bool(lhs<thr)
    print("RESULT:","as stated" if ok else "FAILED"); sys.exit(0 if ok else 1)
