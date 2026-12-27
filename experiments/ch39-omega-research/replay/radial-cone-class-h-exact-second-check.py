#!/usr/bin/env python3
"""Second check of the cubic certificate for class H, written separately from radial-cone-class-h-exact-certificate.py.

A  all 203^3 cubic coefficients in double precision, no symmetry reduction
B  the vanishing coefficients again, exactly, modulo three primes: the decimal multipliers are taken from the
   file, the marked ones solved for modulo the prime, and all 364 monomials on the support are evaluated
C  random graphs of class H: weights p(P) from all open-edge sets, terminal law from all rays,
   the correlation inequalities used, and the certificate identity itself
usage: radial-cone-class-h-exact-second-check.py [--break=ineq|cert|root]
"""
import itertools, json, os, random, sys, time
import numpy as np
T0=time.time();HERE=os.path.dirname(os.path.abspath(__file__));OK=True
OPT=dict(a[2:].split('=') for a in sys.argv[1:] if a.startswith('--'));BREAK=OPT.get('break')
def check(n,c):
    global OK;OK=OK and bool(c);print(('[ok]   ' if c else '[FAIL] ')+n,flush=True)
M6='abcxyz'
# partitions as restricted growth strings, generated recursively
P=[(0,)]
for _ in range(5): P=[p+(v,) for p in P for v in range(max(p)+2)]
ix={p:i for i,p in enumerate(P)};N=len(P);A=np.array(P)
def grow(l):
    s={};return tuple(s.setdefault(v,len(s)) for v in l)
def parse(t):
    d={ch:k for k,b in enumerate(t.split('|')) for ch in b};return ix[grow([d[c] for c in M6])]
# laws by contraction of 12x12 matrices
co=np.arange(12)//4;I=np.eye(12);C=(co[:,None]==co[None,:]).astype(float);D=1-C;S=C-I;K=2*I+D
def law(p):
    s=np.zeros(8);e='abc';blocks=max(p)+1
    # sum over the rays of the blocks with einsum
    let='ijklmn';ops=[];sub=[]
    for t in range(3): ops.append(K);sub.append(let[p[t]]+let[p[3+t]])
    for b in range(blocks): ops.append(np.ones(12));sub.append(let[b])
    a,b,c=(let[p[t]] for t in range(3))
    def total(extra):
        o=list(ops);q=list(sub)
        for M,x in extra:o.append(M);q.append(x)
        q=[x if x[0]!=x[1:] else x for x in q]
        return np.einsum(','.join(q)+'->',*o,optimize='greedy')
    s[0]=total([]);s[1]=total([(S,a+b),(S,a+c),(S,b+c)])
    for k,x in enumerate((a+b,a+c,b+c)): s[2+k]=total([(I,x)]);s[5+k]=total([(S,x)])
    return s
L=np.array([law(p) for p in P]);mass=L[:,0]
q=L[:,1]/mass;lam=[(L[:,2+k]-L[:,5+k]/3)/mass for k in range(3)];mu=[1.5*(L[:,2+k]+L[:,5+k])/mass-.5 for k in range(3)]
J=json.load(open(os.path.join(HERE,'radial-cone-class-h-exact-certificate.json')))
def relabel(p,g):   # move the content of position i to position g[i]
    l=[0]*6
    for i in range(6): l[g[i]]=p[i]
    return ix[grow(l)]
G6=[g+tuple(3+i for i in g) for g in itertools.permutations(range(3))]
PM=np.array([[relabel(p,g) for p in P] for g in G6])
def orbit(i): return {int(PM[h][i]) for h in range(6)}
def spread(d,gs):
    v=np.full(N,np.nan)
    for nm,s in d.items():
        for h in gs: v[PM[h][parse(nm)]]=float(s.strip('~'))
    assert not np.isnan(v).any();return v
swap=[h for h,g in enumerate(G6) if g[2]==2]
fac=np.full(N,-1)
for g,names in enumerate(J['factors']):
    for nm in names:
        if nm=='rest': fac[fac==-1]=g+100
        else:
            for i in orbit(parse(nm)): fac[i]=g
fac=np.where(fac>=100,fac-100,fac)
def wired(r):
    """labels of all partitions after joining the blocks of partition r"""
    out=[]
    for p in P:
        par=list(range(6))
        def f(i):
            while par[i]!=i:i=par[i]
            return i
        for lab in (p,P[r]):
            for i in range(6): par[f(i)]=f(lab.index(lab[i]))
        out.append([f(i) for i in range(6)])
    return np.array(out)
def events(t):
    W=wired(parse(t['wiring']));k=np.array([len(set(r)) for r in W])
    con=lambda e:W[:,M6.index(e[0])]==W[:,M6.index(e[1])]
    E,F=con(t['events'][0]),con(t['events'][1]);base=np.ones(N,bool) if t['apart'] is None else ~con(t['apart'])
    return k,E,F,base
def quad(t):
    k,E,F,b=events(t);z=12.0**k/mass
    both,none,e,f=[z*(b&m) for m in (E&F,~E&~F,E&~F,~E&F)]
    M=np.outer(both,none)-np.outer(e,f)
    if t['kind']=='neg': M=-M
    M=(M+M.T)/2
    return sum(M[np.ix_(PM[h],PM[h])] for h in range(6))
qs=np.roots([266119500000000,-30120889000000,1135087723625,-14242857588]);qs=float(qs[np.abs(qs.imag)<1e-9].real[0])
print('       q_s = %.16f'%qs)
forms=[];LEAD=[];BET=[];GAM=[]
for f in J['forms']:
    l=spread(f['l'],range(6));bab=spread(f['beta_ab'],swap);gab=spread(f['gamma_ab'],swap);LEAD.append(l)
    Q=np.outer(l,qs-q);bb=[];gg=[]
    for k,pr in enumerate(((0,1),(0,2),(1,2))):
        h=next(h for h,g in enumerate(G6) if {g[0],g[1]}==set(pr));b=np.empty(N);c=np.empty(N);b[PM[h]]=bab;c[PM[h]]=gab
        Q=Q+np.outer(b,lam[k]-.04)+np.outer(c,mu[k]-.01);bb.append(b);gg.append(c)
    Q=(Q+Q.T)/2
    for t in f['inequalities']: Q=Q-float(t['multiplier'].strip('~'))*quad(t)
    if BREAK=='cert' and not forms: Q=Q-1e-3*np.outer(l,np.ones(N))/2-1e-3*np.outer(np.ones(N),l)/2
    forms.append(Q);BET.append(bb);GAM.append(gg)
H=np.stack([forms[fac[i]] for i in range(N)])          # H[i][j,k]
T=H+H.transpose(1,0,2)+H.transpose(1,2,0)              # symmetric coefficient array, w^T w w
size=np.abs(H)+np.abs(H.transpose(1,0,2))+np.abs(H.transpose(1,2,0))
sup=np.array(sorted(set().union(*[orbit(parse(n)) for n in ('abcxyz','abxyz|c','axyz|b|c','a|bxz|c|y','a|b|c|xyz','a|b|c|x|y|z')])))
inside=np.zeros((N,N,N),bool);inside[np.ix_(sup,sup,sup)]=True
check('A: %d ordered coefficients on the 12 support partitions vanish to %.1e of the size of the forms'%(inside.sum(),np.abs(T[inside]).max()/np.abs(H).max()),np.abs(T[inside]).max()<1e-9*np.abs(H).max())
rest=T[~inside];check('A: the other %d ordered coefficients are positive, smallest %.3e'%(rest.size,rest.min()),rest.min()>0)
lead=np.stack([LEAD[fac[i]] for i in range(N)]);lead=(lead+lead.T)/2
check('A: the leading form has nonnegative coefficients and a positive diagonal (smallest %.3e)'%np.diag(lead).min(),lead.min()>=0 and np.diag(lead).min()>0)
# approximate tables: smallest c with c*leading -+ (sum_g L_g beta_g) copositive by scaled diagonal dominance
def smallest_c(tab):
    B=[np.stack([tab[fac[i]][k] for i in range(N)]) for k in range(3)];B=[(x+x.T)/2 for x in B]
    def works(c):
        for x in B:
            for sg in (1,-1):
                m=c*lead+sg*x;d=np.diag(m).copy()
                if d.min()<=0: return False
                n=np.maximum(-m,0);np.fill_diagonal(n,0);t=n/d[:,None];v=np.ones(N)
                for _ in range(400): v=t@v+1e-9;v/=v.max()
                if ((t@v)>=v*(1-1e-9)).any(): return False
        return True
    lo,hi=1.,2.
    while not works(hi): lo,hi=hi,2*hi
    while hi/lo>1.02:
        m=(lo*hi)**.5
        if works(m): hi=m
        else: lo=m
    return hi
print('       approximate tables: |sum_g L_g beta_g| <= %.4g * leading, |sum_g L_g gamma_g| <= %.4g * leading'%(smallest_c(BET),smallest_c(GAM)))
# ---- B: the support coefficients modulo primes
from fractions import Fraction
def is_prime(n):
    if n%2==0: return n==2
    d=n-1;r=0
    while d%2==0:d//=2;r+=1
    for a in (2,3,5,7,11,13,17):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(r-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def root_mod(p):
    """a root of 288t^3-2255t^2+7625t-2250 modulo p, or None: gcd with t^p-t, then a random split"""
    f=[v%p for v in (-2250,7625,-2255,288)];iv=pow(f[3],-1,p);f=[v*iv%p for v in f]
    def red(a,m):
        a=a[:]
        while len(a)>=len(m):
            c=a[-1]
            if c:
                for i in range(len(m)): a[len(a)-len(m)+i]=(a[len(a)-len(m)+i]-c*m[i])%p
            a.pop()
        while a and a[-1]==0:a.pop()
        return a
    def mul(a,b,m):
        o=[0]*(len(a)+len(b)-1 if a and b else 0)
        for i,x in enumerate(a):
            for j,y in enumerate(b):o[i+j]=(o[i+j]+x*y)%p
        return red(o,m)
    def power(a,e,m):
        r=[1]
        while e:
            if e&1:r=mul(r,a,m)
            a=mul(a,a,m);e>>=1
        return r
    def gcd(a,b):
        while b:
            iv=pow(b[-1],-1,p);b=[v*iv%p for v in b];a,b=b,red(a,b)
        return a
    h=power([0,1],p,f);h=h+[0]*(2-len(h));h[1]=(h[1]-1)%p
    while h and h[-1]==0:h.pop()
    g=gcd(f,h) if h else f
    while len(g)>2:
        a=random.Random(len(g)).randrange(p);w=power([a,1],(p-1)//2,g);w=w or [0];w[0]=(w[0]-1)%p
        while w and w[-1]==0:w.pop()
        d=gcd(g,w) if w else g
        if 1<len(d)<len(g):g=d
        else: return None
    return (-g[0])*pow(g[1],-1,p)%p if len(g)==2 else None
def support_mod(p,t):
    IL=np.rint(L).astype(np.int64);assert np.abs(IL-L).max()<1e-6
    inv=lambda v:pow(int(v)%p,-1,p);S_=[int(i) for i in sup];iq={}
    qsm=(14457173*inv(354826000)-141839*inv(106447800)*t+91932*inv(554415625)*t*t)%p
    im=[inv(IL[i][0]) for i in range(N)]
    dq=[(qsm-int(IL[i][1])*im[i])%p for i in range(N)]
    dl=[[((3*int(IL[i][2+k])-int(IL[i][5+k]))*inv(3)*im[i]-inv(25))%p for i in range(N)] for k in range(3)]
    dm=[[(3*int(IL[i][2+k]+IL[i][5+k])*inv(2)*im[i]-inv(2)-inv(100))%p for i in range(N)] for k in range(3)]
    carry=[next(h for h,g in enumerate(G6) if {g[0],g[1]}==set(pr)) for pr in ((0,1),(0,2),(1,2))]
    slot=[]                                   # (form, matrix on support x support, value or None, name)
    n=len(S_)
    def out(u,v): return [[(u[a]*v[b]+u[b]*v[a])%p for b in S_] for a in S_]      # twice the symmetric form
    for g,f in enumerate(J['forms']):
        for nm,s in f['l'].items():
            u=[0]*N
            for h in range(6):u[PM[h][parse(nm)]]=1
            slot.append((g,out(u,dq),s))
        for key,T_ in (('beta_ab',dl),('gamma_ab',dm)):
            for nm,s in f[key].items():
                tot=[[0]*n for _ in S_]
                for k in range(3):
                    u=[0]*N
                    for h in swap:u[PM[carry[k]][PM[h][parse(nm)]]]=1
                    m=out(u,T_[k]);tot=[[(x+y)%p for x,y in zip(r1,r2)] for r1,r2 in zip(tot,m)]
                slot.append((g,tot,s))
        for r in f['inequalities']:
            k,E,F,b=events(r);z=[pow(12,int(k[i]),p)*im[i]%p for i in range(N)];sg=1 if r['kind']=='neg' else -1
            vec=[[z[i] if (b[i] and c[i]) else 0 for i in range(N)] for c in (E&F,~E&~F,E&~F,~E&F)];tot=[[0]*n for _ in S_]
            for h in range(6):
                w=[[0]*N for _ in range(4)]
                for a in range(4):
                    for i in range(N):w[a][PM[h][i]]=vec[a][i]
                m1,m2=out(w[0],w[1]),out(w[2],w[3])
                tot=[[(x+sg*(y-y2))%p for x,y,y2 in zip(r0,r1,r2)] for r0,r1,r2 in zip(tot,m1,m2)]
            slot.append((g,tot,r['multiplier']))
    mono=list(itertools.combinations_with_replacement(range(n),3));place={i:a for a,i in enumerate(S_)}
    def entry(sl,m):
        g,M,_=sl;i,j,k=m;s=0
        for a,b,c in ((i,j,k),(j,i,k),(k,i,j)):
            if fac[S_[a]]==g:s+=M[b][c]
        return s%p
    unk=[a for a,sl in enumerate(slot) if sl[2].startswith('~')];val=[None if sl[2].startswith('~') else Fraction(sl[2]) for sl in slot]
    val=[None if v is None else v.numerator%p*inv(v.denominator)%p for v in val]
    rows=[tuple(sorted(place[parse(x)] for x in m)) for m in J['rows']]
    aug=[[entry(slot[a],m) for a in unk]+[-sum(entry(sl,m)*v for sl,v in zip(slot,val) if v is not None)%p] for m in rows]
    d=len(unk);assert len(aug)==d
    for c in range(d):
        r=next((r for r in range(c,d) if aug[r][c]),None)
        if r is None: return d,len(mono),-1
        aug[c],aug[r]=aug[r],aug[c];iv=inv(aug[c][c]);aug[c]=[v*iv%p for v in aug[c]]
        for r in range(d):
            if r!=c and aug[r][c]:
                x=aug[r][c];aug[r]=[(v-x*y)%p for v,y in zip(aug[r],aug[c])]
    for a,r in zip(unk,aug):val[a]=r[-1]
    return d,len(mono),sum(1 for m in mono if sum(entry(sl,m)*v for sl,v in zip(slot,val))%p)
got=[];c_=2**61
while len(got)<3:
    c_-=1
    if is_prime(c_):
        t_=root_mod(c_)
        if t_ is not None:
            assert (((288*t_-2255)*t_+7625)*t_-2250)%c_==0
            got.append((c_,)+support_mod(c_,(t_+1)%c_ if BREAK=='root' else t_))
for p_,d_,m_,b_ in got: check('B: modulo %d: %d marked multipliers solved for, %d of %d support monomials nonzero'%(p_,d_,b_,m_),b_==0)
# ---- C: random graphs
random.seed(174);rng=random.Random(174)
def graph_weights(nv,edges):
    """p(P) from all open sets; vertices 0..5 are a,b,c,x,y,z"""
    p=np.zeros(N)
    for on in itertools.product((0,1),repeat=len(edges)):
        par=list(range(nv));w=1.
        def f(i):
            while par[i]!=i:i=par[i]
            return i
        for o,(u,v,x) in zip(on,edges):
            if o:w*=x;par[f(u)]=f(v)
        r=[f(i) for i in range(6)];free=len({f(i) for i in range(nv)}-set(r))
        p[ix[grow(r)]]+=w*12**free
    return p
def ray_law(nv,edges):
    let='abcdefgh';W=[(K,'ad'),(K,'be'),(K,'cf')]+[(1+x*I,let[u]+let[v]) for u,v,x in edges]
    def tot(ex): 
        o=[m for m,_ in W+ex]+[np.ones(12)]*nv;s=[t for _,t in W+ex]+[let[i] for i in range(nv)]
        return np.einsum(','.join(s)+'->',*o,optimize='greedy')
    return np.array([tot([]),tot([(S,'ab'),(S,'ac'),(S,'bc')])]+[tot([(I,x)]) for x in ('ab','ac','bc')]+[tot([(S,x)]) for x in ('ab','ac','bc')])
worst=1e9;dev=0;ident=0;nin=0;bad=0
for tr in range(60):
    nv=rng.choice((6,7,8));al=[e for e in itertools.combinations(range(nv),2)];ne=rng.randint(4,9)
    ed=[(u,v,10**rng.uniform(-1.5,2.5)) for u,v in rng.sample(al,ne)]
    p=graph_weights(nv,ed);w=p*mass
    d=ray_law(nv,ed);e=np.array([p@L[:,k] for k in range(8)]);dev=max(dev,np.abs(d/e-1)[e>0].max())
    Z=w.sum();x=w/Z
    lhs=0;rhs=0
    for g,f in enumerate(J['forms']):
        Lg=x[fac==g].sum()
        lhs+=Lg*((LEAD[g]@x)*(qs-q@x)+sum((BET[g][k]@x)*(lam[k]@x-.04)+(GAM[g][k]@x)*(mu[k]@x-.01) for k in range(3)))
        for t in f['inequalities']:
            for h in range(6):
                k_,E,F,b=events(t) if h==0 else (k_,E,F,b)
                pp=(p[PM[h]]/p.sum())*12.0**k_
                bo,no,ee,ff=[(pp*(b&m)).sum() for m in (E&F,~E&~F,E&~F,~E&F)]
                val=bo*no-ee*ff
                if t['kind']=='neg':val=-val
                if BREAK=='ineq' and t['kind']=='neg':val=-val
                sc=bo*no+ee*ff;nin+=1
                if sc>0:
                    worst=min(worst,val/sc);bad+=val<-1e-9*sc
                rhs+=Lg*float(t['multiplier'].strip('~'))*val*(p.sum()/Z)**2
    phi=np.einsum('ijk,i,j,k->',H,x,x,x,optimize=True)
    ident=max(ident,abs(lhs-phi-rhs)/(abs(lhs)+abs(phi)+abs(rhs)))
check('C: 60 random graphs, law from partitions against all rays: largest relative difference %.1e'%dev,dev<1e-9)
check('C: %d correlation inequalities on them, smallest normalised value %.2e, violated %d'%(nin,worst,bad),bad==0)
check('C: identity  leading*(q_s-q)+tables = Phi + sum mu B : largest relative error %.1e'%ident,ident<1e-9)
print('       time %.0f s'%(time.time()-T0));print('RESULT: as stated' if OK else 'RESULT: FAILED');sys.exit(0 if OK else 1)
