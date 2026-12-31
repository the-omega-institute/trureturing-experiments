#!/usr/bin/env python3
from collections import deque
from math import gcd
def prime(a):
    return a>=2 and all(a%i for i in range(2,int(a**.5)+1))
def orbit_has_minus_one(a,p):
    x=1; seen=set()
    while x not in seen:
        seen.add(x); x=x*p%a
    return a-1 in seen, len(seen)
def lucas_nonzero(n,k,p):
    if not 0<=k<=n:return False
    while n or k:
        if k%p>n%p:return False
        n//=p;k//=p
    return True
def original(a,b,p,c,d):
    seen={(c,d)}; todo=deque(seen)
    while todo:
        u,v=todo.popleft()
        if lucas_nonzero(u,v,p):return True
        for e in range(p):
            up,r=divmod(a*e+u,p); vp,s=divmod(b*e+v,p)
            if s<=r and (up,vp) not in seen:
                seen.add((up,vp));todo.append((up,vp))
    return False
def digit_core(a,b,p):
    A=a-b; D={A*S-b*R for S in range(p) for R in range(p-S)}
    # Build forward-reachability of zero under inverse edges restricted to the exact core.
    G={0};todo=deque(G)
    while todo:
        x=todo.popleft()
        for d in D:
            y=x*p+d
            if -A<=y<=b and y not in G:
                G.add(y);todo.append(y)
    return G
cores=0; propercores=0; states=0; shifted=0; special=0; oddexamples=0
for a in range(3,120):
    for p in [2,3,5,7,11,13,17,19]:
        if gcd(a,p)!=1:continue
        ok,order=orbit_has_minus_one(a,p)
        if not ok:continue
        for b in range(1,a):
            if gcd(a,b)!=1:continue
            G=digit_core(a,b,p)
            expected=set(range(b-a,b+1))
            if (a-b)%p==0:expected.remove(b)
            if b%p==0:expected.remove(b-a)
            assert G==expected,(a,b,p,G,expected)
            cores+=1;states+=a+1
            if prime(a) and order<a-1:propercores+=1
            if a<32:
                for c in range(-5,6):
                    for d in range(-5,6):
                        x=a*d-b*c
                        bad=(x==b and (a-b)%p==0) or (x==b-a and b%p==0)
                        assert original(a,b,p,c,d)==(not bad),(a,b,p,c,d)
                        shifted+=1
# Full original offset automaton, both signs and all representative residues, for odd-order example.
for delta in range(-400,401):
    # 7d-3c=delta gives d=delta mod 3, then c integral.
    d=delta%3;c=(7*d-delta)//3
    def power2(v):return v>0 and v&(v-1)==0
    predicted=(delta==3 or power2(3-delta) or ((delta-3)%3==0 and power2((delta-3)//3)))
    assert original(7,3,2,c,d)==(not predicted),(delta,c,d)
    special+=1
# Show odd-order condition alone cannot replace the even-order result.
for a,b,p,delta in [(7,3,2,1),(7,3,2,-1),(7,3,2,2),(7,3,2,6),(7,3,2,9)]:
    d=delta%3;c=(7*d-delta)//3
    assert not original(a,b,p,c,d)
    oddexamples+=1
print(dict(cores=cores,proper_prime_cores=propercores,states=states,shifted_original=shifted,exact_odd_example= special,odd_extra=oddexamples))
print("RESULT PASS")
