# Exact rational supplementary controls for finite additive learning requests.
# These are small cyclic-group fixtures, not the general group proof.
from fractions import Fraction as F
from itertools import product
from random import Random
rng=Random(20261228)
stats=dict(panels=0,mask_rows=0,marginals=0,encoding_rows=0,
           receiver_cells=0,uniform_checks=0,decision_panels=0,decision_rows=0)
def law(q,n,p):
    W=list(product(range(q),repeat=n))
    e=F(q-1,q); a=min(p)/e
    r=[F(0) if a==1 else (v-min(p))/(1-a) for v in p]
    def prodv(xs):
        z=F(1)
        for x in xs:z*=x
        return z
    U={w:F(1,len(W)) for w in W}
    R={w:prodv([(1-r[i]) if x==0 else r[i]/(q-1) for i,x in enumerate(w)]) for w in W}
    L={w:a*U[w]+(1-a)*R[w] for w in W}
    assert sum(U.values())==sum(R.values())==sum(L.values())==1
    assert min(L.values())>=0
    stats['mask_rows']+=len(W)
    for i in range(n):
        assert sum(v for w,v in L.items() if w[i]!=0)==p[i]
        stats['marginals']+=1
    return W,U,R,L,a
for q in range(2,6):
  for n in range(1,5):
    for j in range(12):
      p=[F(q-1,q)*F(rng.randrange(9),8) for _ in range(n)]
      if j==0:p=[F(q-1,q)]*n
      if j==1:p[0]=0
      W,U,R,L,a=law(q,n,p)
      stats['panels']+=1
      for trial in range(8):
        # Exact best decoder over this arbitrary request->packet map.
        C=[rng.choice(W) for _ in range(q)]
        success=F(0)
        for y in W:
          z=[tuple((y[i]-x[i])%q for i in range(n)) for x in C]
          success+=max(L[u] for u in z)/q
          assert all(U[u]==F(1,len(W)) for u in z)
          stats['receiver_cells']+=q
          stats['uniform_checks']+=q
        assert success<=1-min(p)
        stats['encoding_rows']+=q
      # Best-coordinate direct recovery all message accuracies.
      i=p.index(min(p))
      assert sum(mu for z,mu in L.items() if z[i]==0)==1-min(p)
# Fixed-context lesson-value checks against exact clean/fixed optimization.
for trial in range(180):
    q=rng.choice([2,3,4]); n=rng.choice([1,2,3]); p=[F(q-1,q)*F(rng.randrange(5),4) for _ in range(n)]
    W,U,R,L,a=law(q,n,p)
    H,E,J,O,A=2,3,3,2,2
    counts={(h,e):rng.randrange(1,7) for h in range(H) for e in range(E)}
    prior={k:F(v,sum(counts.values())) for k,v in counts.items()}
    exp={}
    for h in range(H):
      for l in range(J):
        r=rng.randrange(9)
        exp[h,l,0]=F(r,8);exp[h,l,1]=1-F(r,8)
    utility={(h,b):F(rng.randrange(-3,8),4) for h in range(H) for b in range(A)}
    gain={(e,l):sum(max(sum(prior[h,e]*exp[h,l,o]*utility[h,b] for h in range(H)) for b in range(A)) for o in range(O)) for e in range(E) for l in range(J)}
    clean=sum(max(gain[e,l] for l in range(J)) for e in range(E))
    fixed=max(sum(gain[e,l] for e in range(E)) for l in range(J))
    C=[rng.choice(W) for e in range(E)]
    S={w:rng.randrange(J) for w in W}
    def value(mu):
        return sum(wt*gain[e,S[tuple((C[e][i]+w[i])%q for i in range(n))]]
                   for e in range(E) for w,wt in mu.items())
    vu,vr,vl=value(U),value(R),value(L)
    assert vu<=fixed and vr<=clean
    assert vl==a*vu+(1-a)*vr<=a*fixed+(1-a)*clean
    stats['decision_panels']+=1
    stats['decision_rows']+=E*len(W)
print(stats)
