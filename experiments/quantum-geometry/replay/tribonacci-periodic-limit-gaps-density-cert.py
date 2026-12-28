#!/usr/bin/env python3
"""Lemma 6 (note tribonacci-periodic-limit-gaps.md, Section 7.5): the finite certificates behind "zero labels have natural density zero".

Cocycle on T^3: M(w) = [[1,u,0],[1,0,u],[1,0,0]], u = e(w_A);  A_n(w) = M(S^{n-1}w)...M(w);  N_n(w) = |A_n(w)^{-1}| (Frobenius).
For a trigonometric polynomial P(w) = 1 - sum_d c_d e(d.w), c_d > 0, sum c_d < 1, and 0 < p < 2, s = p/(2-p), the program proves
 (1) int N_n^2 dw                              <= C 1.40^n          (1.40 < beta; the weight P = 1)
 (2) int N_n^2 prod_{t<n} |P(S^t w)|^2 dw      <= C rho^n
 (3) int prod_{t<n} v(S^t w) dw                <= C kappa^n,        v >= |P|^(-2s) a trigonometric polynomial with coefficients >= 0
 (4) (1/2) log rho + ((2-p)/(2p)) log kappa    <  (1/4) log beta,   hence  int N_n^p dw <= C theta^n with theta < beta^(p/4)
for  narrow:  P = 1 - (4/25) e(w_C),                          rho = 1.352, p = 1/16;
     wide:    P = 1 - (17/100) e(w_C) - (1/10) e(w_A+w_C),    rho = 1.343, p = 1/64.
Method: G_n(w) = weight * A_n^{-1} A_n^{-*} satisfies G_n(w) = |P(w)|^2 M(w)^{-1} G_{n-1}(Sw) M(w)^{-*}.  Fourier coefficients: the frequency q goes to
S^T q + (bounded shift).  Every path of frequencies from 0 to 0 stays in a finite set, so int tr G_n = e^T T^n e with a finite matrix T.
If H > 0 and rho^2 H - T^T H T > 0 (checked by an LDL^T decomposition in ball arithmetic on exact dyadic H), then |T^n| <= C rho^n.
Everything that is proved uses exact rationals or ball arithmetic (python-flint); floating point only guesses H and the test vector.
usage: tribonacci-periodic-limit-gaps-density-cert.py [narrow|wide]      (default: both, narrow first); reads and writes no file; needs numpy too"""
import sys, itertools, math, time
from fractions import Fraction as Q
import numpy as np
from flint import arb, ctx, fmpq
ctx.prec=160
A3=("A","B","C")
def ST(q): return (q[0]+q[1]+q[2],q[0],q[1])             # S^T acting on frequencies
beta=1.8392867552141612; al=complex(-0.41964337760708056,0.6062907292071993)
g=(1.0,beta-1,1/beta); ra=(1.0,al-1,1/al)                 # g.(S^T q) = beta g.q,  ra.(S^T q) = al ra.q
dot=lambda q,w: q[0]*w[0]+q[1]*w[1]+q[2]*w[2]
E,M_,O=(1,0,0),(-1,0,0),(0,0,0)
RULE=[((0,0),O,[(2,2,1)]),((0,1),E,[(2,0,1),(2,2,-1)]),((0,2),E,[(2,1,1),(2,2,-1)]),
      ((1,0),M_,[(0,2,1),(2,2,-1)]),((2,0),M_,[(1,2,1),(2,2,-1)]),
      ((1,1),O,[(0,0,1),(0,2,-1),(2,0,-1),(2,2,1)]),((1,2),O,[(0,1,1),(0,2,-1),(2,1,-1),(2,2,1)]),
      ((2,1),O,[(1,0,1),(1,2,-1),(2,0,-1),(2,2,1)]),((2,2),O,[(1,1,1),(1,2,-1),(2,1,-1),(2,2,1)])]
# M^{-1} = [[0,0,1],[u',0,-u'],[0,u',-u']], u' = conj u; RULE lists the entries of M^{-1} G M^{-*} with their frequency shift
def matrix_check():
    """RULE against a direct numerical evaluation of M^{-1} G M^{-*}."""
    r=np.random.default_rng(1); w=0.2371; u=np.exp(2j*np.pi*w); Mi=np.linalg.inv(np.array([[1,u,0],[1,0,u],[1,0,0]]))
    G=r.normal(size=(3,3))+1j*r.normal(size=(3,3)); D=Mi@G@Mi.conj().T; mx=0
    for (a,b),t,src in RULE: mx=max(mx,abs(D[a,b]-np.exp(2j*np.pi*w*t[0])*sum(c*G[k,l] for k,l,c in src)))
    assert mx<1e-12; return mx
def build(W):
    """exact transfer matrix on the finite set of (q,i,j), reduced by the symmetry (q,i,j) <-> (-q,j,i); W = {shift of |P|^2: rational}"""
    ds=[tuple(t[i]+d[i] for i in range(3)) for t in (O,E,M_) for d in W]
    cu=max(abs(dot(d,g)) for d in ds)/(beta-1)+1e-6; cs=max(abs(dot(d,ra)) for d in ds)/(1-abs(al))+1e-6
    # a path 0 -> ... -> 0: |ra.q| <= cs forward from 0, |g.q| <= cu backward from 0
    succ={}; start=[(O,i,i) for i in range(3)]; todo=list(start); seen=set(start)
    while todo:
        x=todo.pop(); q0,k,l=x; q=ST(q0); out={}
        for (a,b),t,src in RULE:
            for kk,ll,c in src:
                if (kk,ll)!=(k,l): continue
                for d,w in W.items():
                    p=tuple(q[i]+t[i]+d[i] for i in range(3))
                    if abs(dot(p,g))<=cu and abs(dot(p,ra))<=cs: y=(p,a,b); out[y]=out.get(y,0)+c*w
        succ[x]=out
        for y in out:
            if y not in seen: seen.add(y); todo.append(y)
    pred={}
    for x,o in succ.items():
        for y in o: pred.setdefault(y,[]).append(x)
    co=set(start); todo=list(start)                       # states from which 0 can be reached again
    while todo:
        for x in pred.get(todo.pop(),[]):
            if x not in co: co.add(x); todo.append(x)
    st=[x for x in seen if x in co]; J=lambda x:(tuple(-t for t in x[0]),x[2],x[1])
    assert all(J(x) in co for x in st)
    rep=sorted({min(x,J(x)) for x in st}); idx={r:i for i,r in enumerate(rep)}; n=len(rep); T={}
    for x in st:
        for y,c in succ[x].items():
            if y in co and y==min(y,J(y)): k=(idx[y],idx[min(x,J(x))]); T[k]=T.get(k,0)+c   # value at representative y; both x and J(x) contribute
    e=[idx[(O,i,i)] for i in range(3)]
    return n,{k:c for k,c in T.items() if c!=0},e,len(st)
def direct(P,n):
    """int tr G_n computed from the definition with exact Laurent polynomials (check of the transfer matrix)"""
    def mul(P,R):
        out={}
        for a,x in P.items():
            for b,y in R.items(): k=tuple(a[i]+b[i] for i in range(3)); out[k]=out.get(k,0)+x*y
        return out
    Sq=lambda q,t: q if t==0 else Sq(ST(q),t-1)
    X=[[{O:Q(1)} if i==j else {} for j in range(3)] for i in range(3)]             # A_t^{-1} * prod P
    for t in range(n):
        m=Sq((-1,0,0),t); z={Sq(d,t):x for d,x in P.items()}
        Mi=[[{},{},{O:Q(1)}],[{m:Q(1)},{},{m:Q(-1)}],[{},{m:Q(1)},{m:Q(-1)}]]       # M(S^t w)^{-1}
        Y=[[{} for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                acc={}
                for k in range(3):
                    if X[i][k] and Mi[k][j]:
                        for q,v in mul(X[i][k],Mi[k][j]).items(): acc[q]=acc.get(q,0)+v
                Y[i][j]=mul(acc,z) if acc else {}
        X=Y
    return sum(v*v for r in X for x in r for v in x.values())                       # A_n^{-1} = M(w)^{-1} M(Sw)^{-1} ... ; Parseval
def growth(P,rho,label,depth):
    W={}
    for d,x in P.items():
        for d2,y in P.items(): k=tuple(d[i]-d2[i] for i in range(3)); W[k]=W.get(k,0)+x*y     # |P|^2
    n,T,e,ns=build(W)
    # check against the definition
    for m in range(1,depth+1):
        v=[Q(0)]*n
        for i in e: v[i]=Q(1)
        for _ in range(m):
            w=[Q(0)]*n
            for (i,j),x in T.items(): w[i]+=x*v[j]
            v=w
        assert sum(v[i] for i in e)==direct(P,m),(label,m)
    F=np.zeros((n,n))
    for (i,j),x in T.items(): F[i,j]=float(x)
    r=max(abs(np.linalg.eigvals(F)))
    B=F/float(rho)*(1-1e-7); H=np.eye(n); X=B.copy()                                 # H = sum (B^T)^k B^k by doubling
    for _ in range(40):
        H2=H+X.T@H@X; X=X@X
        if np.abs(H2-H).max()<1e-13*np.abs(H2).max(): H=H2; break
        H=H2
    s=2.0**(-math.floor(math.log2(np.abs(H).max()))); D=2**60
    Hi=[[int(round((H[i,j]+H[j,i])/2*s*D)) for j in range(n)] for i in range(n)]     # exact dyadic symmetric H (common factor dropped)
    Hi=[[Hi[max(i,j)][min(i,j)] for j in range(n)] for i in range(n)]
    den=1
    for x in T.values(): den=den*x.denominator//math.gcd(den,x.denominator)
    cols=[[] for _ in range(n)]
    for (i,j),x in T.items(): cols[j].append((i,int(x*den)))
    HT=[[sum(Hi[i][k]*x for k,x in cols[j]) for j in range(n)] for i in range(n)]     # den * H T, exact integers
    R=rho*rho*den*den; rn,rd=R.numerator,R.denominator
    Mx=[[rn*Hi[i][j]-rd*sum(x*HT[k][j] for k,x in cols[i]) for j in range(i+1)] for i in range(n)]   # den^2 rd (rho^2 H - T^T H T)
    def posdef(Z):
        L=[[None]*n for _ in range(n)]; piv=[]
        for j in range(n):
            dj=arb(Z[j][j])
            for k in range(j): dj-=L[j][k]*L[j][k]*piv[k]
            if not dj>0: return None
            piv.append(dj)
            for i in range(j+1,n):
                t=arb(Z[i][j]); Li,Lj=L[i],L[j]
                for k in range(j): t-=Li[k]*Lj[k]*piv[k]
                L[i][j]=t/dj
        return min(float((p/arb(Z[i][i])).mid()) for i,p in enumerate(piv))
    a,b=posdef([r_[:i+1] for i,r_ in enumerate(Hi)]),posdef(Mx); assert a and b,(label,"certificate failed")
    print(f"{label}: P = {show(P)}: {ns} states (q,i,j), matrix of size {n} after the symmetry, agrees with the definition for n <= {depth};")
    print(f"   spectral radius (float) {r:.8f}; H > 0 and rho^2 H - T^T H T > 0 for rho = {rho} proved (smallest relative pivots, float: {a:.1e}, {b:.1e})",flush=True)
def show(P): return " ".join(f"{'+' if x>0 else '-'} {abs(x)} e{d}" if d!=O else str(x) for d,x in P.items())
def ball(q): return arb(q.numerator)/q.denominator
def scalar(P,p,N):
    """v = sum_{|n_i|<=N} C_n e(n.freq) + tail >= |P|^{-2s}, s = p/(2-p), P = 1 - z, z = sum c_d e(d.w); growth of int prod v by a positive test vector.
    (1-z)^{-s} = sum_k poch_k z^k has coefficients a_i = poch_{|i|} (multinomial) c^i >= 0; C_n = sum_i a_{i+n} a_i >= 0; the sum of all C_n is (1-sum c)^{-2s}"""
    s=ball(p/(2-p)); D=[(d,-x) for d,x in P.items() if d!=O]; assert all(x>0 for _,x in D) and P[O]==1 and len(D) in (1,2)
    ca=[ball(x) for _,x in D]; tot=sum(ca,arb(0)); assert tot<1
    K=90 if len(D)==1 else 60; poch=[arb(1)]
    for k in range(2*K+2*N+2): poch.append(poch[-1]*(s+k)/(k+1))                   # (1-x)^{-s} = sum poch_k x^k, all > 0
    if len(D)==1: a={(i,):poch[i]*ca[0]**i for i in range(K+N+1)}
    else:
        a={}
        for i in range(K+N+1):
            for j in range(K+N+1-i): a[i,j]=poch[i+j]*math.comb(i+j,i)*ca[0]**i*ca[1]**j
    C={}                                                                            # lower bounds would do: every omitted product is >= 0 and goes into the tail
    for n in itertools.product(range(-N,N+1),repeat=len(D)):
        if n<tuple(-t for t in n): continue
        x=arb(0)
        for i,t in a.items():
            j=tuple(u+v for u,v in zip(i,n))
            if j in a: x+=a[j]*t
        C[n]=x; C[tuple(-t for t in n)]=x
    tail=(1-tot)**(-2*s)-sum(C.values(),arb(0)); assert tail>0                       # v - |P|^{-2s} = sum over the rest of C_n (1 - cos) >= 0
    w={}
    for n,x in C.items():
        q=tuple(sum(t*d[i] for t,(d,_) in zip(n,D)) for i in range(3)); w[q]=w.get(q,arb(0))+x
    w[O]=w[O]+tail
    cu=max(abs(dot(q,g)) for q in w)/(beta-1)+1e-6; cs=max(abs(dot(q,ra)) for q in w)/(1-abs(al))+1e-6
    seen={O:0}; todo=[O]; I=[]; Jc=[]; X=[]; wl=list(w); succ={}
    while todo:
        q0=todo.pop(); q=ST(q0); succ[q0]=[]
        for k,d in enumerate(wl):
            y=(q[0]+d[0],q[1]+d[1],q[2]+d[2])
            if abs(dot(y,g))<=cu and abs(dot(y,ra))<=cs:
                succ[q0].append((y,k))
                if y not in seen: seen[y]=len(seen); todo.append(y)
    wf=[float(w[d].mid()) for d in wl]; wb=[w[d] for d in wl]
    row=np.concatenate([np.full(len(o),seen[q]) for q,o in succ.items()]); col=np.array([seen[y] for o in succ.values() for y,_ in o]); val=np.array([wf[k] for o in succ.values() for _,k in o])
    x=np.ones(len(seen))                                                            # positive test vector (any positive vector gives a valid bound)
    for _ in range(100): x=np.bincount(row,weights=val*x[col],minlength=len(seen))+1e-4; x/=x.max()
    xb=[arb(float(t)) for t in x]; assert (x>0).all()
    k=arb(0)
    for q,o in succ.items():
        r=(sum((wb[kk]*xb[seen[y]] for y,kk in o),arb(0))/xb[seen[q]]).upper()
        if r>k: k=arb(r)
    print(f"(3): p = {p}, N = {N}, {len(seen)} frequencies, C_0 = {C[(0,)*len(D)].str(12,radius=False)}, tail = {float(tail.mid()):.1e}, growth of int prod v <= {up(k,11)}",flush=True)
    return k
def up(x,d):
    """decimal string with d places after the point, not smaller than the ball x > 0 (exact integer arithmetic)"""
    m,e=arb(x.upper()).man_exp(); m,e=int(m),int(e); assert m>=0
    n=m*10**d; n=n<<e if e>=0 else -((-n)>>(-e)); return f"{n//10**d}.{n%10**d:0{d}d}"
def root():
    """ball around the real root of x^3 = x^2 + x + 1 (bisection with exact rationals)"""
    f=lambda t:((t-1)*t-1)*t-1; lo,hi=Q(9,5),Q(19,10); assert f(lo)<0<f(hi)
    for _ in range(170):
        m=(lo+hi)/2
        if f(m)<0: lo=m
        else: hi=m
    return arb(fmpq(lo.numerator,lo.denominator)).union(arb(fmpq(hi.numerator,hi.denominator)))
b=root()
def combine(rho,p,k):
    lhs=ball(rho).log()/2+ball((2-p)/(2*p))*k.log(); rhs=b.log()/4; assert lhs<rhs and ball(Q(140,100))<b
    print(f"(4): (1/2) log rho + ((2-p)/(2p)) log kappa <= {up(lhs,8)} < (1/4) log beta = {rhs.str(10,radius=False)}; margin >= {float((rhs-lhs).lower())*(1-1e-3):.3e}",flush=True)
CERT={"narrow":({O:Q(1),(0,0,1):-Q(4,25)},Q(1352,1000),Q(1,16),6,5),"wide":({O:Q(1),(0,0,1):-Q(17,100),(1,0,1):-Q(1,10)},Q(1343,1000),Q(1,64),5,4)}
if __name__=="__main__":
    t0=time.time(); print("entries of M^-1 G M^-* checked numerically, largest error %.1e"%matrix_check())
    growth({O:Q(1)},Q(140,100),"(1)",8)
    for name in sys.argv[1:] or ["narrow","wide"]:
        P,rho,p,N,depth=CERT[name]; print(f"--- {name} certificate"); growth(P,rho,"(2)",depth); combine(rho,p,scalar(P,p,N)); print(f"    ({time.time()-t0:.0f} s)",flush=True)
    print("RESULT: PASS")
