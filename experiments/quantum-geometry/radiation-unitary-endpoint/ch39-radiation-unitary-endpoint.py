"""Exact Gaussian moment and finite-band swap replay for the endpoint proof."""
from fractions import Fraction as Q
from math import comb, factorial, pi


def add(p,q):
    result=[0j]*max(len(p),len(q))
    for i,x in enumerate(p):
        result[i]+=x
    for i,x in enumerate(q):
        result[i]+=x
    return result


def mul(p,q):
    result=[0j]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            result[i+j]+=x*y
    return result


def scale(p,value):
    return [value*x for x in p]


def qmul(p,n):
    return [0j]*n+p


def momentum(p,k=1):
    # P exp(-q²/2+ikq); D=-i d/dq.
    derivative=[i*p[i] for i in range(1,len(p))] or [0j]
    return add(scale(add(derivative,scale(qmul(p,1),-1)),-1j),scale(p,k))


def iterate_momentum(p,n,k=1):
    for _ in range(n):
        p=momentum(p,k)
    return p


def weyl(p,j,m,k=1):
    result=[0j]
    for ell in range(m+1):
        term=iterate_momentum(qmul(iterate_momentum(p,m-ell,k),j),ell,k)
        result=add(result,scale(term,comb(m,ell)))
    return scale(result,1/(2**m))


def rational_component(value):
    # All coefficients above are small Gaussian dyadic rationals.
    exact=Q(value)
    assert exact.denominator<=16
    return exact


def inner(p,q):
    """Integral / sqrt(pi) of conjugate(p) q exp(-x²)."""
    poly=mul([x.conjugate() for x in p],q)
    real=Q(0)
    imaginary=Q(0)
    for n,value in enumerate(poly):
        if n%2==0:
            j=n//2
            moment=Q(factorial(2*j),4**j*factorial(j))
            real+=rational_component(value.real)*moment
            imaginary+=rational_component(value.imag)*moment
    return real,imaginary


def replay_weyl():
    for p in ([1+0j,2+1j,-1+1j],[2+1j,-1j,1+0j]):
        d=momentum(p)
        dd=momentum(d)
        qd=qmul(d,1)
        norm=inner(p,p)[0]
        assert inner(p,weyl(p,2,2))==(inner(qd,qd)[0]-norm/2,0)
        assert inner(p,weyl(p,1,3))==(inner(qd,dd)[0],0)
        assert inner(p,weyl(p,3,1))==(inner(qmul(p,2),qd)[0],0)
        assert inner(p,weyl(p,1,1))==(inner(qmul(p,1),d)[0],0)

        # Representative smooth Weyl polynomial, with critical mixed sign.
        terms={(4,0):-1,(2,2):-3,(1,3):2,(0,4):-2,
               (2,0):4,(1,1):-1,(0,2):3,(0,0):1}
        hp=[0j]
        hq2=[0j]
        comm_symbol=[0j]
        for (j,m),c in terms.items():
            hp=add(hp,scale(weyl(p,j,m),c))
            hq2=add(hq2,scale(weyl(qmul(p,2),j,m),c))
            if m:
                comm_symbol=add(comm_symbol,scale(weyl(p,j+1,m-1),2*m*c))
        actual=inner(p,scale(add(hq2,scale(qmul(hp,2),-1)),1j))
        assert actual==inner(p,comm_symbol)
    print("Gaussian Weyl and exact quadratic commutator forms passed")


def replay_swaps():
    for length in (4,16,64):
        image=[(j,1+0j) for j in range(length+1)]
        for n in range(length):
            for j,(index,phase) in enumerate(image):
                if index==n:
                    image[j]=(n+1,-1j*phase)
                elif index==n+1:
                    image[j]=(n,-1j*phase)
        assert image[0]==(length,(-1j)**length)
        assert image[1:]==[(j-1,-1j) for j in range(1,length+1)]
        inverse={index:(j,phase.conjugate()) for j,(index,phase) in enumerate(image)}
        assert all(inverse[j]==(j+1,1j) for j in range(length))
    # Tail bound for the finite positive sum of intervals.
    n=1000
    partial=pi/2*sum(1/j**2 for j in range(1,n+1))
    assert 0 < pi**3/12-partial < pi/(2*n)
    print("swap permutations, phases and accumulating time passed")


if __name__=='__main__':
    replay_weyl()
    replay_swaps()
