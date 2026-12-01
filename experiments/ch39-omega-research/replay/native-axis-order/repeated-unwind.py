"""Exact minimal dilations for both primitive native orders under repeated right undo."""
from math import gcd


def multiply_by_conjugate(q, r, s):
    w, x, y, z = q
    return (r*w+s*y, r*x+s*z, r*y-s*w, r*z-s*x)


def verify(limit=100, steps=10):
    pairs = 0
    for m in range(2, limit+1):
        for n in range(1, m):
            if gcd(m,n) != 1:
                continue
            g = gcd(m+n,m-n)
            r, s = (m+n)//g, (m-n)//g
            d = (m*m+n*n)//g
            denominator = r*r+s*s
            for order in (1,-1):
                state = (m*r, n*r, m*s, order*n*s)
                power = 1
                for k in range(1,steps+1):
                    state = multiply_by_conjugate(state,r,s)
                    power *= denominator
                    actual = power // gcd(power,*state)
                    wanted = d**(k-1 if order==1 else k)
                    if g==1:
                        wanted *= 2**(k//2)
                    assert actual == wanted
            pairs += 1
    print("primitive slopes",pairs,"exact order-prefix denominators",2*steps*pairs)


if __name__ == "__main__":
    verify()
