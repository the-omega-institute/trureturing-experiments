"""Exact Hermite energy identities and compact turning-phase replay."""

from fractions import Fraction as Q
from math import cos, factorial, sin


def multiply(a, b):
    result = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            result[i+j] += x*y
    return result


def add(a,b):
    result = [0]*max(len(a),len(b))
    for i,x in enumerate(a):
        result[i] += x
    for i,x in enumerate(b):
        result[i] += x
    while len(result)>1 and result[-1]==0:
        result.pop()
    return result


def derivative(a):
    return [i*a[i] for i in range(1,len(a))] or [0]


def hermite(n):
    if n==0:
        return [1]
    prev,current = [1],[0,2]
    for k in range(1,n):
        prev,current = current,add([0]+[2*x for x in current],
                                   [-2*k*x for x in prev])
    return current


def exact_checks():
    for n in range(17):
        p = hermite(n)
        # H_n'' - 2x H_n' + 2n H_n = 0.
        residual = add(add(derivative(derivative(p)),[0]+[-2*x for x in derivative(p)]),
                       [2*n*x for x in p])
        assert residual == [0]
        beta2 = Q(1,2*n+1)
        epsilon = beta2**2
        energy = p[0]**2+beta2*derivative(p)[0]**2
        square = multiply(p,p)
        assert all(square[k]==0 for k in range(1,len(square),2))
        weighted = sum(square[2*k]*factorial(k) for k in range(len(p)))/(2*beta2)
        assert weighted == energy/(2*epsilon)
        if n%2:
            assert p[0]==0 and derivative(p)[0]!=0
        else:
            assert p[0]!=0 and derivative(p)[0]==0
    print("17 exact tuned polynomial and weighted energy checks passed")


def compact_error(n, steps=6000):
    epsilon = 1/(2*n+1)**2
    value,slope = (0.,1.) if n%2 else (1.,0.)
    target = sin if n%2 else cos
    h = 6/steps
    error = 0.
    for k in range(steps):
        q = k*h
        def accel(t,v):
            return -(1-epsilon*t*t)*v
        p1, a1 = slope, accel(q,value)
        p2, a2 = slope+h*a1/2, accel(q+h/2,value+h*p1/2)
        p3, a3 = slope+h*a2/2, accel(q+h/2,value+h*p2/2)
        p4, a4 = slope+h*a3, accel(q+h,value+h*p3)
        value += h*(p1+2*p2+2*p3+p4)/6
        slope += h*(a1+2*a2+2*a3+a4)/6
        error = max(error,abs(value-target(q+h)))
    return error


def main():
    exact_checks()
    for parity in (0,1):
        errors = [compact_error(n+parity) for n in (20,100,400)]
        assert errors[2] < errors[1] < errors[0]
        assert errors[2] < 0.0002
        print(f"parity={parity}: compact errors {errors}")
    print("even and odd normalized phases converge to distinct sinusoids")


if __name__ == "__main__":
    main()
