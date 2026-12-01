"""Check right-undo coincidence indices and the primitive denominator of exchanged native legs."""
from itertools import product
from math import gcd


def multiply(a, b):
    w, x, y, z = a
    h, i, j, k = b
    return (w*h-x*i-y*j-z*k, w*i+x*h+y*k-z*j,
            w*j-x*k+y*h+z*i, w*k+x*j-y*i+z*h)


def conjugate(q):
    return (q[0], -q[1], -q[2], -q[3])


def least_denominator(q, d):
    return d // gcd(d, *q)


def relative(m, n):
    g = gcd(m+n, m-n)
    r, s = (m+n)//g, (m-n)//g
    d = (m*m+n*n)//g
    a, b = (m,n,0,0), (r,0,s,0)
    p, q = multiply(a,b), multiply(b,a)
    v = multiply(p,conjugate(q))
    norm = sum(entry*entry for entry in q)
    assert norm == 2*d*d
    assert least_denominator(v,norm) == d*d
    assert all(x % 2 == 0 for x in v)
    w = tuple(x//2 for x in v)
    assert gcd(*w) == 1
    assert sum(x*x for x in w) == d**4
    return w, d*d


def count_modular_kernel(w, d):
    return sum(all(t % d == 0 for t in multiply(x,w))
               for x in product(range(d), repeat=4))


if __name__ == "__main__":
    checked = 0
    for m in range(2,101):
        for n in range(1,m):
            if gcd(m,n) == 1:
                relative(m,n)
                checked += 1
    print("Primitive native denominators checked", checked)
    w, d = relative(2,1)
    accepted = count_modular_kernel(w,d)
    assert accepted == d*d == 625
    print("Shared acceptance among representatives of the first word",accepted,"/",d**4)
    for w, d in [((1,1,1,1),2), ((1,2,2,4),5), ((1,1,7,7),10)]:
        assert sum(x*x for x in w) == d*d
        predicted_index = d*d//gcd(2,d)
        assert d**4 == predicted_index * count_modular_kernel(w,d)
