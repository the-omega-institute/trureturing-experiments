from collections import defaultdict, Counter
from fractions import Fraction as Q
from math import prod
def sphere(F):
    if F==4:return [(0,2,1),(0,1,3),(1,2,3),(2,0,3)]
    m=F//2
    return [(m,i,(i+1)%m) for i in range(m)]+[(m+1,(i+1)%m,i) for i in range(m)]
def factor(n):
    out=Counter()
    j=2
    while j*j<=n:
        while n%j==0:out[j]+=1;n//=j
        j+=1
    if n>1:out[n]+=1
    return out
def clean(d):return {p:Q(c) for p,c in d.items() if c}
def logvec(x):
    x=Q(x);assert x>0
    d=Counter(factor(x.numerator));d.subtract(factor(x.denominator))
    return clean(d)
def add(*vecs):
    d=defaultdict(Q)
    for v in vecs:
        for p,c in v.items():d[p]+=c
    return clean(d)
def scale(k,v):return clean({p:Q(k)*c for p,c in v.items()})
def neg(v):return scale(-1,v)
def sub(a,b):return add(a,neg(b))
def entropy(weights,M):
    weights=list(weights);assert sum(weights)==M and min(weights,default=0)>=0
    return add(*(scale(-Q(x,M),logvec(Q(x,M))) for x in weights if x))
def rel(p,q,M):
    assert set(p)==set(q)
    assert sum(p.values())==sum(q.values())==M
    return add(*(scale(Q(v,M),logvec(v/q[h])) for h,v in p.items() if v))
def ptrace(mat,keep):
    out=defaultdict(Q)
    for (x,y),v in mat.items():
        if all(x[i]==y[i] for i in range(4) if i not in keep):
            out[tuple(x[i] for i in keep),tuple(y[i] for i in keep)]+=v
    return {k:v for k,v in out.items() if v}
def diagonal(mat):
    assert all(a==b for a,b in mat)
    return list(mat.values())
def mulvec(mat,v):
    u=defaultdict(Q)
    for (a,b),c in mat.items():u[a]+=c*v.get(b,Q(0))
    return {a:b for a,b in u.items() if b}
def panel(F,dim):
    flags={};rows=defaultdict(list)
    for f,vs in enumerate(sphere(F)):
        for j in range(3):
            v,w=vs[j],vs[(j+1)%3];e=tuple(sorted((v,w)))
            for u,s in [(v,1),(w,-1)]:
                h=(u,e,f);flags[h]=s
                for tag,key in [(0,(u,e)),(1,(u,f)),(2,(e,f))]:rows[tag,key].append(h)
    assert all(len(hs)==2 and sum(flags[h] for h in hs)==0 for hs in rows.values())
    special=next(h for h,s in flags.items() if s==-1)
    plus=next(h for h,s in flags.items() if s==1)
    minus=next(h for h,s in flags.items() if s==-1 and h!=special and all(a!=b for a,b in zip(h,plus)))
    assert all(a!=b for a,b in zip(plus,minus))
    sigma=[Q(1,2),Q(1,2)]+[Q(0)]*(dim-2)
    p={h:Q(3 if h==special else 1) for h in flags}
    M=sum(p.values());assert M==6*F+2
    delta={}
    for h,s in flags.items():
        a,b=(1,0) if s==1 else (0,1)
        if h==special:a+=1;b+=1
        assert a+b==p[h]
        for z,w in enumerate([a,b]+[0]*(dim-2)):
            if w:delta[(h+(z,),h+(z,))]=Q(w)
    u=plus+(0,);v=minus+(1,);lam=Q(1,2)
    assert delta[u,u]==delta[v,v]==1
    rho=dict(delta);rho[u,v]=rho[v,u]=lam
    # Exact PSD block eigenvalues, all other diagonal entries nonnegative.
    eig=list(delta.values());eig.remove(Q(1));eig.remove(Q(1));eig += [1+lam,1-lam]
    assert min(eig)>0 and sum(eig)==M
    expected_pairs={}
    for tag,keep in [(0,(0,1,3)),(1,(0,2,3)),(2,(1,2,3))]:
        expected={}
        for (typ,key),hs in rows.items():
            if typ==tag:
                b=sum(p[h] for h in hs)
                assert b in [2,4]
                for q,s in enumerate(sigma):
                    if s:expected[key+(q,),key+(q,)]=b*s
        actual=ptrace(rho,keep)
        assert actual==expected==ptrace(delta,keep)
        expected_pairs[tag]=actual
    E_q=ptrace(rho,(1,3));assert E_q==ptrace(delta,(1,3))
    E_counts=defaultdict(Q)
    for h,vv in p.items():E_counts[h[1]]+=vv
    for e,x in E_counts.items():
        assert x in [4,6]
        for q,s in enumerate(sigma):
            if s:assert E_q[(e,q),(e,q)]==x*s
    qstate=ptrace(rho,(3,));assert sum(diagonal(qstate))==M
    assert qstate=={((q,),(q,)):M*s for q,s in enumerate(sigma) if s}
    # Partial transpose on Q: the two moved basis vectors had zero diagonal.
    pt={(a[:3]+(b[3],),b[:3]+(a[3],)):x for (a,b),x in rho.items()}
    pu=plus+(1,);pv=minus+(0,)
    assert pt.get((pu,pu),0)==pt.get((pv,pv),0)==0
    eigvec={pu:Q(1),pv:Q(-1)}
    assert mulvec(pt,eigvec)=={a:-lam*x for a,x in eigvec.items()}
    # Exact entropy vector: coefficient of log(prime), in nats.
    S_rho=entropy(eig,M);S_delta=entropy(delta.values(),M)
    Hp=entropy(p.values(),M);Ss=entropy(sigma,Q(1))
    Hve=entropy([sum(p[h] for h in hs) for (tag,key),hs in rows.items() if tag==0],M)
    Het=entropy([sum(p[h] for h in hs) for (tag,key),hs in rows.items() if tag==2],M)
    He=entropy(E_counts.values(),M)
    Iclass=add(Hve,Het,neg(He),neg(Hp))
    Iquant=add(entropy(diagonal(expected_pairs[0]),M),entropy(diagonal(expected_pairs[2]),M),
               neg(entropy(diagonal(E_q),M)),neg(S_rho))
    coh=sub(S_delta,S_rho);chi=add(Hp,Ss,neg(S_delta))
    assert Iquant==add(Iclass,coh,chi)
    # Direct relative entropy to a DIFFERENT feasible scalar product reference,
    # chosen a=3/2, b=1/2; this tests the three-way relative-entropy decomposition.
    pref={h:Q(3,2) if s==1 else (Q(5,2) if h==special else Q(1,2)) for h,s in flags.items()}
    assert sum(pref.values())==M
    assert all(sum(pref[h] for h in hs)==sum(p[h] for h in hs) for hs in rows.values())
    ref={(h+(q,),h+(q,)):v*s for h,v in pref.items() for q,s in enumerate(sigma) if s}
    cross=add(*(scale(-Q(v,M),logvec(Q(ref[k],M))) for k,v in delta.items()))
    direct=add(neg(S_rho),cross)
    assert direct==add(coh,chi,rel(p,pref,M))
    print("F",F,"Qdim",dim,"flags",len(flags),"NPT eigenvalue",Q(-1,2*M),
          "nonzero rho entries",len(rho),"exact log components",len(Iquant))
for F in [4,6,8,12,32,64,128,256]:
    for dim in [2,3]:panel(F,dim)
print("PASS actual coherent full marginal masks, all three pair-Q traces, singular sigma, exact PSD and NPT eigenvector, formal-log conditional entropy and relative entropy decomposition.")
