"""Exact finite third-turn examples and the quadratic amplification lower bound."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod


def defect(k):
    uniform = (F(1,3),)*3
    shift = (F(1,3), -F(1,3), F(0))
    laws = [[p+s*v for p, v in zip(uniform, shift)] for s in (1,-1)]
    def mass(z):
        return sum(prod(law[j] for j in z) for law in laws)/2
    return sum(abs(mass(z)-mass(tuple((j-1)%3 for j in z)))
               for z in product(range(3), repeat=k))/2


def verify():
    defects = [defect(k) for k in range(8)]
    assert defects[0] == defects[1] == 0 and defects[2] > 0
    for n in (2, 4, 7):
        p = F(1, 100*n)
        local = p**2*defects[2]
        joint = sum(comb(n,k)*p**k*(1-p)**(n-k)*defects[k] for k in range(n+1))
        ratio = joint/local
        lower = comb(n,2)*(1-p)**(n-2)
        assert ratio >= lower
        print(n, "joint/marginal", float(ratio), "two-mark lower bound", float(lower))
    print("two certain marks have discrepancy", defects[2])


if __name__ == "__main__":
    verify()
