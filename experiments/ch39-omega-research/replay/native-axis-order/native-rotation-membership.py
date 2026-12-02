"""Factor the accepted rational rotations into Gaussian legs. Internal Hurwitz coordinates are doubled."""
from collections import deque
from functools import cache
from itertools import product
from math import gcd, isqrt

ONE=(2,0,0,0)
I=(0,2,0,0)
J=(0,0,2,0)
U=(2,2,0,0)
V=(2,0,2,0)
W=(2,4,0,0)
GENERATORS=(U,V,W)


def norm(x):
    return sum(c*c for c in x)//4


def conj(x):
    return (x[0],*(-c for c in x[1:]))


def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    v=(a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
    assert all(k%2==0 for k in v)
    return tuple(k//2 for k in v)


def divide(x,p):
    assert all(c%p==0 for c in x)
    y=tuple(c//p for c in x)
    assert all((c-y[0])%2==0 for c in y)
    return y


def ray(x):
    if not any(x):
        raise ValueError("zero spinor")
    g=gcd(*x)*(1 if next(c for c in x if c)>0 else -1)
    return tuple(c//g for c in x)


def factors(n):
    out=[]
    p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:
                n//=p
        p=3 if p==2 else p+2
    if n>1:
        out.append(n)
    return out


def leg(x,y,z,t):
    return (2*x,2*y,2*z,2*t)


@cache
def prime_data(p):
    u=next(b for b in range(1,isqrt(p)+1) if isqrt(p-b*b)**2==p-b*b)
    v=isqrt(p-u*u)
    root=u*pow(v,-1,p)%p
    return leg(u,v,0,0),root


def matrix(q,p,root):
    # Doubled coordinates give twice the reduction, with the same projective action at odd p.
    a,b,c,d=q
    return ((a+b*root)%p,(c+d*root)%p,(-c+d*root)%p,(a-b*root)%p)


def line(x,y,p):
    return p if y%p==0 else x*pow(y,-1,p)%p


def image(q,p,root):
    a,b,c,d=matrix(q,p,root)
    return line(a,c,p) if a or c else line(b,d,p)


def action(m,r,p):
    a,b,c,d=m
    return line(a,c,p) if r==p else line(a*r+b,c*r+d,p)


@cache
def orbit(p):
    gaussian,root=prime_data(p)
    first=image(gaussian,p,root)
    tree={first:None}
    frontier=deque([first])
    mats=[matrix(g,p,root) for g in GENERATORS]
    while frontier:
        src=frontier.popleft()
        for g,m in zip(GENERATORS,mats):
            dest=action(m,src,p)
            if dest not in tree:
                tree[dest]=(g,src)
                frontier.append(dest)
    assert len(tree)==p+1
    return tree


def transport_path(p,dest):
    tree=orbit(p)
    result=[]
    while tree[dest] is not None:
        g,dest=tree[dest]
        result.append(g)
    return result


def compose(word):
    out=ONE
    for g in word:
        out=mul(out,g)
    return out


def k_leg(t):
    return [U,leg(1,0,t,0),conj(U)]


FIVES=tuple([leg(1,t,0,0)] for t in (2,-2))+tuple([leg(1,0,t,0)] for t in (2,-2))+tuple(k_leg(t) for t in (2,-2))


@cache
def unit_reps():
    # Finite projective octahedral group contains all Hurwitz units.
    todo=deque([(ONE,[])])
    words={}
    while todo:
        q,word=todo.popleft()
        key=ray(q)
        if key in words:
            continue
        words[key]=word
        for g in (U,V):
            todo.append((mul(q,g),word+[g]))
    assert len(words)==24
    return words


def factor_rotation(coords):
    original=ray(coords)
    q=tuple(2*c for c in original)
    primes=factors(norm(q))
    if any(p%4==3 for p in primes):
        return None
    word=[]
    for p in (p for p in primes if p>5):
        gaussian,root=prime_data(p)
        while norm(q)%p==0:
            if all(c%p==0 for c in q):
                q=divide(q,p)
                continue
            route=transport_path(p,image(q,p,root))
            z=compose(route)
            q=divide(mul(conj(gaussian),mul(conj(z),q)),p)
            word.extend(route)
            word.append(gaussian)
    while norm(q)%5==0:
        for five_word in FIVES:
            raw=compose(five_word)
            atom=tuple(2*c for c in ray(raw))
            if norm(atom)!=5:
                raise AssertionError(atom)
            v=mul(conj(atom),q)
            if all(c%5==0 for c in v):
                q=divide(v,5)
                word.extend(five_word)
                break
        else:
            raise AssertionError("no norm-five divisor")
    while norm(q)%2==0:
        q=divide(mul(conj(U),q),2)
        word.append(U)
    assert norm(q)==1
    word.extend(unit_reps()[ray(q)])
    assert ray(compose(word))==original
    return word


if __name__=="__main__":
    bound=4
    tested=accepted=longest=0
    for q in product(range(-bound,bound+1),repeat=4):
        if not any(q) or gcd(*q)!=1 or ray(q)!=q:
            continue
        word=factor_rotation(q)
        tested+=1
        if word is not None:
            accepted+=1
            longest=max(len(word),longest)
    print("primitive spins through coordinate",bound,"tested",tested,"factored",accepted,"longest word",longest)
    ps=[p for p in range(13,1000,4) if factors(p)==[p]]
    print("split primes, total residue lines",len(ps),sum(len(orbit(p)) for p in ps))
