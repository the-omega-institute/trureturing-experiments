"""Uniform three-ray geometric bounds on the RH-selected energy window."""
from flint import acb, arb, acb_mat, ctx
from itertools import combinations, permutations, product
ctx.prec = 128
points = [p for p in product(range(5),repeat=3) if sum(a*a for a in p)==17]
I = acb_mat([[int(i==j) for j in range(9)] for i in range(9)])
triv = acb_mat(9,9)
sign = acb_mat(9,9)
action = []
for perm in permutations(range(3)):
    sigma = [points.index(tuple(p[i] for i in perm)) for p in points]
    action.append(sigma)
    parity = (-1)**sum(perm[i]>perm[j] for i,j in combinations(range(3),2))
    for i,j in enumerate(sigma):
        triv[j,i] += arb(1)/6
        sign[j,i] += arb(parity)/6
standard = I-triv-sign

def representatives(size):
    picks = []
    for word in combinations(range(9),size):
        if word==min(tuple(sorted(g[i] for i in word)) for g in action):
            picks.append(word)
    return picks
pair_reps,triple_reps = representatives(2),representatives(3)

def cosine(s):
    return (-s*s+2*s+3-3/(s+1))/2

def projector(s,x):
    z = acb(x,(1-x*x).sqrt())
    H = acb_mat(9,9)
    for i,j in combinations(range(9),2):
        p,q = points[i],points[j]
        d = sum((a-b)**2 for a,b in zip(p,q))
        if d>12: continue
        v = acb(-1 if d==2 and sum(p)==7 else 1)
        if d==12: v = z if sum(p)<sum(q) else z.conjugate()
        H[i,j],H[j,i] = v,v.conjugate()
    r = (-1+(25+16*x).sqrt())/2
    gap = ((1-s)**2+8*x/s).sqrt()
    l,m = (1-s-gap)/2,(1-s+gap)/2
    assert m<1<r<s and l<m and -1-r<1 and -1<1
    return ((H+(1+r)*I)*triv/(1+2*r)
            +(H-l*I)*(H-m*I)*standard/((s-l)*(s-m)))

def check(lo,hi):
    # x(s) decreases on this parameter interval.
    F = projector(lo.union(hi),cosine(hi).union(cosine(lo)))
    eta = min((1-F[i,j].abs_upper()**2/(F[i,i].real*F[j,j].real)).lower()
              for i,j in pair_reps)
    if eta<=arb('.18'): return None
    threshold,dual_max = arb(1),arb(0)
    for triple in triple_reps:
        G = acb_mat([[F[i,j] for j in triple] for i in triple])
        diag = [G[i,i].real for i in range(3)]
        minors = []
        for k in range(3):
            i,j = [v for v in range(3) if v!=k]
            mag = G[i,j].abs_lower().union(G[i,j].abs_upper())
            minors.append(diag[i]*diag[j]-mag*mag)
        det = G.det().real
        if not det>0 or not all(m>0 for m in minors): return None
        for k in range(3):
            i,j = [v for v in range(3) if v!=k]
            one = (det/(diag[k]*minors[k])).lower()
            two = (1-det*diag[k]/(minors[i]*minors[j])).upper()
            threshold = min(threshold,one)
            dual_max = max(dual_max,two)
    if threshold>arb('.035') and dual_max<arb('.975'): return eta,threshold,dual_max
    return None

lo,hi = arb('3.084'),arb('3.103')
assert cosine(hi)<arb('-.574502')<arb('-.541975')<cosine(lo)
stack=[(lo,hi,0)]
count=0
mins=[arb(1),arb(1)]
greatest=arb(0)
while stack:
    l,r,n=stack.pop()
    bounds=check(l,r)
    if bounds is not None:
        count+=1
        mins=[min(a,b) for a,b in zip(mins,bounds[:2])]
        greatest=max(greatest,bounds[2])
        continue
    assert n<20,(l,r)
    mid=(l+r)/2
    stack.extend([(l,mid,n+1),(mid,r,n+1)])
print('orbits',len(pair_reps),len(triple_reps),'leaf intervals',count)
print('eta, single-pair lower, two-pair upper',*[v.str(12) for v in mins+[greatest]])
