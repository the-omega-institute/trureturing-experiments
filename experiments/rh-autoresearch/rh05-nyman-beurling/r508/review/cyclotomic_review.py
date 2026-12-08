"""Exact cyclotomic denominator identities and conjugate bound samples.

Finite checks support the general arithmetic proof; no minimal coefficient
field degree, full anchor value, transcendence estimate or Lean proof is claimed.
"""
import json
import math
from pathlib import Path

import sympy as S
from flint import arb, ctx

COUNT = 0
X = S.symbols('X')


def check(value):
    global COUNT
    assert value
    COUNT += 1


def cyclotomic_identities():
    for q in range(2, 25):
        for j in range(1, q):
            order = q//math.gcd(q, j)
            phi = S.Poly(S.cyclotomic_poly(order, X), X, domain=S.ZZ)
            polynomial = -S.Integer(q//order)*sum(k*X**k for k in range(1, order))
            residue = S.Poly((1-X)*polynomial-q, X, domain=S.ZZ).rem(phi)
            check(residue.is_zero)
            M = math.lcm(4, q)
            phiM = S.Poly(S.cyclotomic_poly(M, X), X, domain=S.ZZ)
            z, imaginary = X**(M*j//q), X**(M//4)
            # This integer polynomial represents q*cot(pi*j/q).
            cot = (q//order)*imaginary*(z+1)*sum(k*z**k for k in range(1, order))
            cot = S.Poly(cot, X, domain=S.ZZ).rem(phiM)
            identity = S.Poly((z-1)*cot.as_expr()-q*imaginary*(z+1), X, domain=S.ZZ).rem(phiM)
            check(identity.is_zero)
    for n in range(1, 513):
        phi = int(S.totient(n))
        check(2*phi*phi >= n)


def conjugate_samples():
    for p, q in ((1, 1), (1, 2), (1, 5), (2, 3), (3, 5), (4, 7), (5, 8), (7, 11)):
        M = math.lcm(4, p, q)
        for a in range(1, M):
            if math.gcd(a, M) != 1:
                continue
            w = arb(0)
            # The image of i gives an overall +/- factor, irrelevant to |W|.
            for m, n in ((p, q), (q, p)):
                for j in range(1, n):
                    angle = arb.pi()*((a*j) % n)/n
                    w += arb((m*j) % n)/n*angle.cos()/angle.sin()
            check(abs(w) < p*p+q*q)
    # Empty sums at p=q=1 have W=0 and height zero.
    check(math.lcm(4, 1, 1) == 4)


def main():
    ctx.prec = 192
    cyclotomic_identities()
    conjugate_samples()
    result = {
        'scope': 'supporting exact cyclotomic arithmetic and directed samples, not Lean/kernel verification',
        'assertions': COUNT,
        'denominator_identity': 'q/(1-z)=-(q/order(z))*sum(k*z^k,k=1,...,order(z)-1)',
        'algebraic_integer_multiplier_for_W': '(p*q)^2',
        'all_conjugates_general_proof_bound': 'abs(W)<p^2+q^2',
        'height_upper_bound_general_proof': '2*log(p)+2*log(q)+log(p^2+q^2)',
        'ambient_field_degree_general_proof': 'phi(M)<=degree(K)<=4*phi(M), M=lcm(4,p,q,b,d)',
        'minimal_coefficient_field_degree_established': False,
    }
    Path(__file__).with_name('cyclotomic_review.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
