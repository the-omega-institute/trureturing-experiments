"""Formula (1.1): the Haar sextic moments are the mean over the 24 rays of O (all
84 monomials); control: the mean over the 12 rays of T does not suffice."""
from tk import *


def mism(rays):
    bad = 0
    for i, m in enumerate(MON84):
        s = sum(Fr(ev(r, [m])[0], nrm(r) ** 3) for r in rays) / len(rays)
        bad += s != HAAR84[i]
    return bad


a, b = mism(O24), mism(T12)
print("monomials", len(MON84), "mismatches over O:", a, " over T:", b)
print("RESULT:", "as stated" if a == 0 and b > 0 else "FAILED")
