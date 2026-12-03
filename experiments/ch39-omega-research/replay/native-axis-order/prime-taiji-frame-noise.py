"""Exact group and interval calculations for an orthonormal-frame-valued report."""

from fractions import Fraction
from itertools import product
from pathlib import Path
import runpy

exposures = runpy.run_path(str(Path(__file__).with_name("prime-taiji-real-exposures.py")))
classifier = exposures["classifier"]


def dot(u,v):
    return sum(a*b for a,b in zip(u,v))


def data(gates,regs,cutoff):
    groups = {"identity":[], "cycle":[], "one flip":[], "two flips":[]}
    signs = {"identity":(1,1),"two flips":(-1,-1),"one flip":(-1,1)}
    diagonals = {tuple(sorted(pair)):kind for kind,pair in signs.items()}
    for g,h in product(gates,repeat=2):
        u = exposures["axes"](classifier["ray"](g,classifier["OUTER"]))
        v = exposures["axes"](classifier["ray"](h,classifier["S_ARC"]))
        diagonal = tuple(sorted((dot(u[:3],v[:3]),dot(u[3:],v[3:]))))
        off = [abs(dot(u[:3],v[3:])),abs(dot(u[3:],v[:3]))]
        if diagonal == (0,0):
            assert sorted(off)==[0,1]
            kind = "cycle"
        else:
            assert off==[0,0]
            kind = diagonals[diagonal]
        groups[kind].append((g,h))
    assert any(g==h for g,h in groups["one flip"])
    result = {}
    for kind in ("identity","cycle"):
        pairs = groups[kind]
        if any(all(g[i]==h[i] for i,p in enumerate(regs) if 2<p<cutoff) for g,h in pairs):
            result[kind] = (Fraction(),Fraction())
        else:
            result[kind] = classifier["margin"](pairs,regs,cutoff)
    return {k:len(v) for k,v in groups.items()},result


def main():
    all_gates = list(product((-1,1),repeat=6))
    trials = [
        (classifier["REGISTERS"],[g for g in all_gates if g[0]==1],8,
         ("0.03474839551884","0.03474839551885"),None),
        (classifier["REGISTERS"],[g for g in all_gates if g[0]==1],14,
         ("0.00712877561159","0.00712877561160"),("0.00261585012691","0.00261585012692")),
        (classifier["EXTENDED"],all_gates,14,("0.00261585012691","0.00261585012692"),None),
        (classifier["EXTENDED"],all_gates,18,
         ("0.00281949310729","0.00281949310730"),("0.00281949310729","0.00281949310730")),
    ]
    for regs,gates,cutoff,identity,cyclic in trials:
        counts,estimates = data(gates,regs,cutoff)
        factor = 1 if len(gates)==32 else 4
        assert counts == {k:factor*c for k,c in (
            ("identity",96),("cycle",640),("one flip",192),("two flips",96))}
        for letter, pair in (("identity",identity),("cycle",cyclic)):
            lo,hi = estimates[letter]
            if pair is None:
                assert lo==hi==0
            else:
                assert Fraction(pair[0]) < lo <= hi < Fraction(pair[1])
        print(len(gates),cutoff,identity,cyclic)


if __name__ == "__main__":
    main()
