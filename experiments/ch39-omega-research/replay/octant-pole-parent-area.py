from fractions import Fraction as F
from itertools import product
from math import isqrt
root = ((1,0,0),(0,1,0),(0,0,1))

def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))

def children(cols):
    a,b,c = cols
    ab,bc,ca = plus(a,b),plus(b,c),plus(c,a)
    return ((a,ab,ca),(ab,b,bc),(ca,bc,c),(bc,ca,ab))

def cell(word):
    cols = root
    for digit in word:
        cols = children(cols)[int(digit)]
    return cols

def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def sqrt_interval(n, bits=72):
    q = 1 << bits
    p = isqrt(n*q*q)
    return F(p,q), F(p+1,q)

def atan_interval(x, terms=10):
    assert 0 <= x <= F(1,2) and terms%2==0
    # Bound the alternating series by two consecutive partial sums.
    r = sum((-1)**j * x**(2*j+1)/(2*j+1) for j in range(terms))
    return r,r+x**(2*terms+1)/(2*terms+1)

def half_area(cols):
    a,b,c = cols
    norm = [dot(q,q) for q in cols]
    roots = [sqrt_interval(n) for n in norm]
    first = sqrt_interval(norm[0]*norm[1]*norm[2])
    det = dot(a,cross(b,c))
    coefs = (dot(b,c),dot(c,a),dot(a,b))
    den = [first[i]+sum(v*t[i] for v,t in zip(coefs,roots)) for i in (0,1)]
    return atan_interval(F(det)/den[1])[0], atan_interval(F(det)/den[0])[1]

def integral_probe(cols):
    a,b,c = cols
    det = dot(a,cross(b,c))
    v = (0,1,0)
    return all(dot(v,h)%det==0 for h in (cross(b,c),cross(c,a),cross(a,b)))

def run():
    win=[F(0),F(0)]
    total=[F(0),F(0)]
    accepted=0
    for word in product(range(4),repeat=3):
        cols=cell(word)
        bounds=half_area(cols)
        good=integral_probe(cols)
        accepted+=good
        for i in (0,1):
            total[i]+=bounds[i]
            if good: win[i]+=bounds[i]
    lower,upper=win[0]/total[1],win[1]/total[0]
    assert accepted==39
    assert F(5238231804,10**10)<lower<=upper<F(5238231805,10**10)
    # Ratio of sums of half-areas equals the area probability.
    scale=10**10
    print(accepted, lower*scale//1, -((-upper*scale)//1))
    return lower,upper
if __name__=='__main__':
    run()
