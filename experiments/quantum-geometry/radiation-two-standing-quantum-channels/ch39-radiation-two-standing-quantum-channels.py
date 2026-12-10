"""Replay the actual frozen two-mode Weyl tail cancellations."""
from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from math import comb
from pathlib import Path
from runpy import run_path

import mpmath as mp

TWO_SHA = "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"
ONE = (0,0,0,0)


def real(value):
    value = Q(value)
    return mp.mpf(value.numerator)/value.denominator


def add(left,right):
    result = defaultdict(lambda: mp.mpf(0),left)
    for powers,value in right.items():
        result[powers] += value
    return dict(result)


def scale(poly,factor):
    return {powers:factor*value for powers,value in poly.items()}


def product(left,right):
    result = defaultdict(lambda: mp.mpf(0))
    for a,c in left.items():
        for b,d in right.items():
            result[tuple(x+y for x,y in zip(a,b))] += c*d
    return dict(result)


def derivative(poly,axis):
    result = {}
    for powers,value in poly.items():
        if powers[axis]:
            term = list(powers)
            term[axis] -= 1
            result[tuple(term)] = value*powers[axis]
    return result


def laplacian(poly):
    result = {}
    for axis in range(4):
        result = add(result,derivative(derivative(poly,axis),axis))
    return result


def linear_form(vector):
    result = {}
    for axis,value in enumerate(vector):
        if value:
            powers = list(ONE)
            powers[axis] = 1
            result[tuple(powers)] = value
    return result


def substitute(poly,rows):
    forms = [linear_form(row) for row in rows]
    result = {}
    for powers,value in poly.items():
        term = {ONE:value}
        for axis,exponent in enumerate(powers):
            for _ in range(exponent):
                term = product(term,forms[axis])
        result = add(result,term)
    return result


def identity_rows():
    return [[int(i==j) for j in range(4)] for i in range(4)]


def pure_slope(poly,slope):
    return sum(value*slope**powers[3] for powers,value in poly.items()
               if powers[0]==powers[1]==0 and powers[2]+powers[3]==4)


def pure_derivative(poly,slope):
    return sum(value*powers[3]*slope**(powers[3]-1)
               for powers,value in poly.items() if powers[0]==powers[1]==0
               and powers[2]+powers[3]==4 and powers[3])


def frozen_symbol(two, X):
    """Construct Wick in original quadratures before the canonical substitution."""
    with redirect_stdout(StringIO()):
        quartic = two["tables"]()
        cubic_at_X,_ = two["trace_coefficients"](X)
    raw4 = defaultdict(Q)
    for powers,value in quartic.items():
        raw4[powers[:4]] += value*X**powers[4]

    # Unit M,a_rad,coupling; use the stated 2π-torus volume and free frequencies.
    cs = 1/mp.sqrt(3)
    volume = (2*mp.pi)**3
    time = mp.sqrt(real(X))
    alpha = mp.sqrt(2/volume)/(3*cs)
    gamma = 3*alpha**2/time
    rows = [[mp.mpf(0) for _ in range(4)] for _ in range(4)]
    inverse = [[mp.mpf(0) for _ in range(4)] for _ in range(4)]
    free = {}
    for mode in range(2):
        omega = cs*(mode+1)
        d = alpha*mp.sqrt(omega)
        b = 1/(omega*time)
        axis = 2*mode
        rows[axis][axis] = -2*d*b
        rows[axis][axis+1] = d
        rows[axis+1][axis] = 3*d*b
        rows[axis+1][axis+1] = -3*d
        inverse[axis][axis] = -mp.sqrt(gamma)/(d*b)
        inverse[axis][axis+1] = -mp.sqrt(gamma)/(3*d*b)
        inverse[axis+1][axis] = -mp.sqrt(gamma)/d
        inverse[axis+1][axis+1] = -2*mp.sqrt(gamma)/(3*d)
        for variable in (axis,axis+1):
            term = list(ONE)
            term[variable] = 2
            free[tuple(term)] = omega/2
        assert abs(3*d*d*b-gamma) < mp.mpf("1e-70")
    raw4 = {powers:real(value)*volume for powers,value in raw4.items()}
    raw3 = {powers:real(value)*volume for powers,value in cubic_at_X.items()}
    old4 = substitute(raw4,rows)
    old3 = substitute(raw3,rows)
    # Weyl symbols of the original normally ordered polynomials.
    full = add(old4,old3)
    full = add(full,scale(laplacian(old4),-mp.mpf(1)/4))
    full = add(full,scale(laplacian(laplacian(old4)),mp.mpf(1)/32))
    full = add(full,scale(laplacian(old3),-mp.mpf(1)/4))
    full = add(full,free)
    canon = substitute(full,inverse)
    # Cross-check high terms against the independent direct amplitude scaling.
    for powers,value in raw4.items():
        assert abs(canon.get(powers,0)-gamma**2*value) < mp.mpf("1e-70")
    for powers,value in raw3.items():
        assert abs(canon.get(powers,0)-gamma**mp.mpf("1.5")*value) < mp.mpf("1e-70")
    return canon


def diagonalized_tail(poly,y):
    rows = identity_rows()
    rows[3][2] = y
    sheared = substitute(poly,rows)
    a = sheared.get((2,0,2,0),0)
    b = sheared.get((1,1,2,0),0)/2
    d = sheared.get((0,2,2,0),0)
    det = a*d-b*b
    assert a < 0 and d < 0 and det > 0
    beta = mp.sqrt(det)
    ell = (d/(a-b*b/d))**mp.mpf("0.25")
    rows = identity_rows()
    rows[0][0] = ell
    rows[1][0] = -b*ell/d
    rows[1][1] = 1/ell
    tail = substitute(sheared,rows)
    tol = mp.mpf("1e-65")
    assert abs(tail.get((2,0,2,0),0)+beta) < tol
    assert abs(tail.get((0,2,2,0),0)+beta) < tol
    assert abs(tail.get((1,1,2,0),0)) < tol
    assert abs(tail.get((0,0,4,0),0)) < tol
    return tail,beta


def falling(value,order):
    result = mp.mpc(1)
    for j in range(order):
        result *= value-j
    return result


def vector_add(left,right,factor=1):
    result = defaultdict(lambda: mp.mpc(0),left)
    for index,value in right.items():
        result[index] += factor*value
    return dict(result)


def apply_letter(vector,position):
    result = defaultdict(lambda: mp.mpc(0))
    for index,value in vector.items():
        up = mp.sqrt(mp.mpf(index+1)/2)
        result[index+1] += value*up*(1 if position else 1j)
        if index:
            down = mp.sqrt(mp.mpf(index)/2)
            result[index-1] += value*down*(1 if position else -1j)
    return dict(result)


def transverse_weyl(vector,a,b):
    result = {}
    for j in range(min(a,b)+1):
        term = vector
        for _ in range(b-j):
            term = apply_letter(term,False)
        for _ in range(a-j):
            term = apply_letter(term,True)
        factor = comb(b,j)*falling(a,j)*(-mp.j/2)**j
        result = vector_add(result,term,factor)
    return result


def long_factor(a,b,rho,sign):
    return sign**(a+b)*sum(comb(b,j)*falling(a,j)*(-mp.j/2)**j
                          *(-mp.j)**(b-j)*falling(rho,b-j)
                          for j in range(min(a,b)+1))


def residual(tail,vector,rho,sign,correction_order=0):
    terms = defaultdict(dict)
    for powers,value in tail.items():
        a,b,c,d = powers
        e = c-d-correction_order
        acted = transverse_weyl(vector,a,b)
        factor = value*long_factor(c,d,rho,sign)
        terms[e] = vector_add(terms[e],acted,factor)
    return terms


def norm(vector):
    return mp.sqrt(sum(abs(value)**2 for value in vector.values()))


def check_channel(tail,beta,g,n,sign):
    # Extract R independently from the full Weyl symbol's longitudinal power 1.
    rphi = {}
    for powers,value in tail.items():
        if powers[2:]==(1,0):
            rphi = vector_add(rphi,transverse_weyl({n:1},powers[0],powers[1]),value)
    c2 = tail.get((0,0,2,0),0)
    c1 = tail.get((0,0,1,0),0)
    eig = c2-beta*(2*n+1)
    rho = -mp.mpf("1.5")-mp.j*eig/g
    correction = {j:-sign*value/(-2*beta*(j-n)+mp.j*g) for j,value in rphi.items()}
    assert norm(rphi)>mp.mpf("1e-8")
    assert all(abs(j-n)<=2 for j in correction)
    leading = residual(tail,{n:1},rho,sign)
    corrected = residual(tail,correction,rho-1,sign,1)
    assert abs(norm(leading[1])-norm(rphi)) < mp.mpf("1e-60")
    full = {}
    for k in set(leading)|set(corrected):
        full[k] = vector_add(leading.get(k,{}),corrected.get(k,{}))
    positive = max((norm(v) for k,v in full.items() if k>0),default=mp.mpf(0))
    negative = max((norm(v) for k,v in full.items() if k<=0),default=mp.mpf(0))
    assert positive < mp.mpf("1e-55")*max(1,negative)
    assert negative > 0
    print(" n",n,"end",sign,"log exponent",mp.nstr(rho.imag,11),
          "||uncorrected||",mp.nstr(norm(rphi),8),
          "||positive-power residual||",mp.nstr(positive,4),
          "c1",mp.nstr(c1,8))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--two",type=Path,default=Path(__file__).resolve().parent.parent/
        "radiation-two-standing-drift/ch39-radiation-two-standing-drift.py")
    args = parser.parse_args()
    assert sha256(args.two.read_bytes()).hexdigest()==TWO_SHA
    two = run_path(str(args.two))
    mp.mp.dps=85
    poly = frozen_symbol(two,Q("0.02746"))
    roots = [mp.findroot(lambda y:pure_slope(poly,y),tuple(map(mp.mpf,bracket)))
             for bracket in (("1.3494","1.3495"),("1.3642","1.3644"))]
    gradients = [pure_derivative(poly,y) for y in roots]
    assert gradients[0]>0>gradients[1]
    for y,g in zip(roots,gradients):
        tail,beta = diagonalized_tail(poly,y)
        print("root",mp.nstr(y,16),"g",mp.nstr(g,11),
              "frequency",mp.nstr(2*beta/abs(g),11))
        for n in (0,1,4,9):
            for sign in (-1,1):
                check_channel(tail,beta,g,n,sign)
    for i,y in enumerate(roots):
        for j,z in enumerate(roots):
            green = sum(value*sum(y**h*z**(powers[3]-1-h) for h in range(powers[3]))
                        for powers,value in poly.items()
                        if powers[0]==powers[1]==0 and powers[2]+powers[3]==4)
            expected = gradients[i] if i==j else 0
            assert abs(green-expected)<mp.mpf("1e-65")
    print("Frozen Weyl cancellation, nonzero cubic correction, divided difference and both signs passed.")


if __name__=="__main__":
    main()
