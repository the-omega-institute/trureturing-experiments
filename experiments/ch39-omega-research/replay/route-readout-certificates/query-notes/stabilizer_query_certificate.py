"""Compute sharp restricted optima from stabilizer supports using Arb intervals."""
from itertools import combinations, product
from flint import arb
from landau_quantum_advantage import spectrum

a, b = spectrum(2), spectrum(3)

weights=[(x+y)/16 for x,y in product(a,b)]

def commute(h,k):
    return sum(((h>>i)&1)*((k>>(i^1))&1) for i in range(4))%2==0

def blocks(group):
    _,u,v,_=group
    seen=set()
    for c in range(16):
        if c in seen: continue
        coset=[c^i for i in (0,u,v,u^v)]
        seen.update(coset)
        walsh=[sum(weights[k]*(-1)**((s&j).bit_count()) for j,k in enumerate(coset)) for s in range(4)]
        yield [[walsh[i^j] for j in (1,2,3)] for i in (1,2,3)]

def eig3(m):
    a,b,c=m[0];_,d,e=m[1];_,_,f=m[2]
    t=(a+d+f)/3
    a,d,f=a-t,d-t,f-t
    s=((a*a+d*d+f*f+2*(b*b+c*c+e*e))/6).sqrt()
    r=(a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b)/(2*s**3)
    angle=r.acos()/3
    roots=[t+2*s*(angle+k*2*arb.pi()/3).cos() for k in range(3)]
    assert all(x.is_finite() for x in roots)
    return roots

def certify(group,nums):
    p=[arb(v)/10**8 for v in (*nums,10**8-sum(nums))]
    low=arb(0);dual=[arb(0) for _ in range(3)]
    for h in blocks(group):
        m=[[h[i][j]*(p[i]*p[j]).sqrt() for j in range(3)] for i in range(3)]
        roots=eig3(m)
        low+=sum(abs(v) for v in roots)/4
        for j,v in enumerate(roots):
            l,r=[x for i,x in enumerate(roots) if i!=j]
            for i in range(3):
                e=(sum(x*x for x in m[i])-(l+r)*m[i][i]+l*r)/((v-l)*(v-r))
                dual[i]+=abs(v)*e/(4*p[i])
    return low,max(x.upper() for x in dual)

# The two integers per support specify probabilities divided by 10^8.
witnesses=[(17508077,35123372),(35675653,20386644),(33726850,21549323),
           (8281392,44609689),(16198976,35255311),(14592054,37602540),
           (4898050,46332757),(22607593,31363616),(18663392,34335080),
           (44830583,15635377),(40422239,16297223),(25678907,35449878),
           (39704843,35462198),(24413476,32750715),(44650441,32513444)]
groups=sorted({tuple(sorted({0,h,k,h^k})) for h,k in combinations(range(1,16),2) if commute(h,k)})
assert len(groups)==len(witnesses)==15
pairs={h:sum(abs(weights[i]+weights[i^h]) for i in range(16) if i<(i^h))/4 for h in range(1,16)}
assert pairs[4]>arb('0.02784147550007779')
assert pairs[4]<arb('0.02784147550007781')
assert all(v<arb('.026168') for h,v in pairs.items() if h!=4)
for group,probabilities in zip(groups,witnesses):
    low,high=certify(group,probabilities)
    if group==(0,1,4,5):
        assert low>arb('0.02866521633') and high<arb('0.02866521802')
        print('top three-dimensional code',low,high)
    else:
        assert high<arb('.0284280')
print('verified all 15 Pauli eigenspaces and 15 types of missing stabilizer state')

simple,_=certify((0,1,4,5),(17500000,35000000))
assert simple>arb('0.02866518894')
print('simple witness 7:14:19',simple)
