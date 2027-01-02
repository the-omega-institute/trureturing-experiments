"""Exact noncommutative frequency/support and normalized profile checks."""
from itertools import permutations
from collections import Counter,defaultdict

# Four-frequency K = z P - z^-1 P* + z^2 Q - z^-2 Q*.
# Reduce only *adjacent inverse* word pairs P P*, etc.; never commute.
terms=[(1,'P',1),(-1,'p',-1),(2,'Q',1),(-2,'q',-1)]
inv={'P':'p','p':'P','Q':'q','q':'Q'}
freq=defaultdict(Counter)
for a,x,s in terms:
    for b,y,t in terms:
        word='' if inv[x]==y else x+y
        freq[(a+b)%5][word]+=s*t
for d in range(5):freq[d]={k:v for k,v in freq[d].items() if v}
assert freq[0]=={'':-4}
assert freq[1]=={'qq':1,'pQ':-1,'Qp':-1}
assert freq[2]=={'PP':1,'pq':1,'qp':1}
assert freq[3]=={'pp':1,'PQ':1,'QP':1}
assert freq[4]=={'QQ':1,'Pq':-1,'qP':-1}

# Support relations q^-2=p^-1 q and p^2=p^-1 q^-1 => p=q^3, q^10=id.
# Enumerate divisor orbits, using all five rowwise distinct support sites.
allowed=[]
for n in (1,2,5,10):
    if len({x%n for x in (0,1,-1,3,-3)})!=5:continue
    assert (3*3+1)%n==0
    allowed.append(n)
    G=[{(i+x)%n for x in (1,-1,3,-3)} for i in range(n)]
    assert all(len(N)==4 for N in G)
    if n==5:assert all(N==set(range(n))-{i} for i,N in enumerate(G))
    else:
        assert n==10
        assert all(G[i]=={j for j in range(10) if (i-j)%2==1 and (i-j)%10!=5} for i in range(10))
assert allowed==[5,10]
assert not any(all(p[i]!=i and p[p[i]]==i for i in range(5))
               for p in permutations(range(5)))

# Every normalized same-parity relative permutation is in A4 on {1,...,4}.
def even(p):
    return sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))%2==0

def cycles(h):
    remaining={(a,t) for a in range(5) for t in range(5) if a!=t}
    result=[]
    while remaining:
        x=min(remaining);first=x;C=[]
        while True:
            remaining.remove(x);C.append(x);a,t=x
            x=((a+h[a]-h[t])%5,a)
            if x==first:break
            assert x in remaining
        result.append(C)
    assert sum(map(len,result))==20
    return result

identity=tuple(range(5));opposite=tuple((-x)%5 for x in range(5))
table=[];parity=Counter()
for p in permutations(range(1,5)):
    h=(0,)+p
    if not even(h):continue
    C=cycles(h);EC=[c for c in C if len(c)%2==0]
    parity[tuple(sorted(map(len,EC)))]+=1
    if h==identity:
        assert not EC and sorted(map(len,C))==[5]*4
    elif h==opposite:
        assert sorted(map(len,EC))==[2]*10
    else:
        assert sorted(map(len,EC))==[2,2]
        used=set()
        for cyc in EC:
            (a,t),(b,u)=cyc
            assert (b,u)==(t,a) and a!=t and a not in used and t not in used
            used|={a,t}
        omitted=set(range(5))-used
        assert len(omitted)==1
        x=next(iter(omitted))
        assert all(not any((x,t) in c for c in EC) for t in range(5) if t!=x)
        table.append((h,x))
assert len(table)==10
assert parity==Counter({():1,(2,2):10,(2,)*10:1})
print('PASS noncommutative square frequencies',len(freq),'support orbit divisors',allowed,
      'odd perfect matching exclusion')
print('PASS all 12 even relative profiles, 10 sparse:',table)
