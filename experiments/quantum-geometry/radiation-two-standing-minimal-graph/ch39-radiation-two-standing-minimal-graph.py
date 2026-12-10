"""Exact quadratic escape multiplier and contractive completion checks."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from pathlib import Path
from runpy import run_path

PINS = {
    "two": "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f",
    "single": "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526",
    "critical": "9b01465e8178c362242cc8c0a07143402d19ffc42fc4709e4d2ff64a0cc7265b",
    "ray": "cab754d1cb68a3ba0505715a625eca25b877d3c48edfd353b8b2f7f5a7fc520d",
}


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    for name, dirname in (
        ("two", "radiation-two-standing-drift"),
        ("single", "radiation-single-standing-quartic"),
        ("critical", "radiation-standing-critical"),
        ("ray", "radiation-two-standing-ray-flow"),
    ):
        filename = "ch39-" + dirname + ".py"
        parser.add_argument("--" + name, type=Path, default=sibling/dirname/filename)
    modules = {}
    for name, path in vars(parser.parse_args()).items():
        assert sha256(path.read_bytes()).hexdigest() == PINS[name]
        modules[name] = run_path(str(path))
    two,single,critical,ray = (modules[name] for name in PINS)
    X=Q("0.02746")
    with redirect_stdout(StringIO()):
        quartic=two["tables"]()
        single["check_sturm"]()
    ray["certify_global_mixed_disjunction"](two,quartic,X)
    interval=critical["Interval"]
    point,horner=interval.point,critical["horner"]
    deriv=single["derivative"]
    pure=single["quartic_at"](4*X)
    chain=single["sturm"](pure)
    variations=single["variations_at_infinity"]
    assert variations(chain,plus=False)-variations(chain,plus=True)==2
    first=single["quartic_at"](X)
    chain_first=single["sturm"](first)
    assert first[0]>0 and first[-1]>0
    assert variations(chain_first,plus=False)==variations(chain_first,plus=True)
    f=tuple(-value/Q(746496) for value in pure)
    enclosing=interval(Q("1.349"),Q("1.365"))
    outgoing=critical["bisect"](pure,("1.349","1.350"),single["evaluate"])
    incoming=critical["bisect"](pure,("1.364","1.365"),single["evaluate"])
    assert horner(deriv(f),outgoing).lower>0>horner(deriv(f),incoming).upper
    d=incoming-outgoing
    assert d.lower>Q("0.014") and d.upper<Q("0.016")
    d1,d2=Q("0.044"),Q("0.046")
    fdd=horner(deriv(deriv(f)),enclosing)
    assert -d2<fdd.lower<=fdd.upper<-d1

    rows=[]
    for power in range(3):
        row=[Q(0)]*3
        for monomial,coefficient in quartic.items():
            if monomial[0]+monomial[1]==2 and monomial[1]==power:
                row[monomial[3]]+=coefficient*X**monomial[4]
        rows.append([value/(2 if power==1 else 1) for value in row])
    M11,M12,M22=[horner(row,enclosing) for row in rows]
    kappa=Q("0.002")
    shift=point(kappa)
    assert (M11+shift).upper<0
    assert ((M11+shift)*(M22+shift)-M12*M12).lower>0
    D11,D12,D22=[horner(deriv(row),enclosing) for row in rows]
    bound=lambda value:max(abs(value.lower),abs(value.upper))
    C=Q("0.05")
    assert max(bound(D11)+bound(D12),bound(D12)+bound(D22))<C
    bracket_lower=Q("0.014")**2/8*(2*d1-C*d2*Q("0.016")/kappa)
    assert bracket_lower==Q(4263,2500000000)>0
    print("Exact characteristic bracket coefficient >", bracket_lower)

    # A saturated row and column require the nonzero fourth block.
    A,B,C=Q(3,5),Q(4,5),Q(4,5)
    DA=Q(4,5)
    assert DA**2==1-A**2 and A*A+B*B==1 and A*A+C*C==1
    B1,C1=B/DA,C/DA
    D=-C1*A*B1
    assert D==-A and A*A+C*C==B*B+D*D==1 and A*B+C*D==0
    assert -(A*B)**2<0  # determinant of I-K*K if the missing block is zero
    print("Contractive completion including both prescribed blocks passed.")


if __name__=="__main__":
    main()
