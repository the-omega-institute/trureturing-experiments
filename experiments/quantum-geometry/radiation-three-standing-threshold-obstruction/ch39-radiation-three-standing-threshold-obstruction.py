"""Exact three-standing radiation threshold obstruction."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import prod
from pathlib import Path
from runpy import run_path

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "jet": ("marked-radiation-quartic-jet", "b9d29af85a2245c662c3763185a30299c507f0bef191d4ebb9c100fa8d86215c"),
    "single": ("radiation-single-standing-quartic", "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526"),
}

def cosine(amplitude,frequency, FourierPolynomial):
    powers=[0]*6
    powers[amplitude]=1
    return FourierPolynomial({tuple(powers+[frequency]):Q(1,2),tuple(powers+[-frequency]):Q(1,2)})

def trace(X, FourierPolynomial):
    u=cosine(0,1,FourierPolynomial)+cosine(2,2,FourierPolynomial)+cosine(4,3,FourierPolynomial)
    w=cosine(1,1,FourierPolynomial)+cosine(3,2,FourierPolynomial)+cosine(5,3,FourierPolynomial)
    du,ddu=u.d(),u.d().d()
    T1=-X/2*ddu
    p=w-T1
    C1=-Q(2,3)*w.d()
    R2=X*(4*u*ddu+Q(7,2)*du*du)
    B2=Q(1,3)*(p*p-T1*T1)-Q(1,2)*R2-X*Q(1,8)*C1*C1
    T2=-Q(1,2)*B2
    C2=p*du-Q(2,3)*T2.d()
    R3=X*(-4*u*u*ddu-7*u*du*du)
    B3=-Q(2,3)*T1*T2-Q(1,2)*R3-X*Q(1,8)*(2*C1*C2-2*u*C1*C1)
    T3=-Q(1,2)*B3
    C3=-Q(2,3)*T3.d()
    R4=X*(Q(8,3)*u*u*u*ddu+7*u*u*du*du)
    B4=-Q(1,3)*(2*T1*T3+T2*T2)-Q(1,2)*R4
    B4=B4-X*Q(1,8)*(2*C1*C3+C2*C2-4*u*C1*C2+2*u*u*C1*C1)
    B4=B4-X*X*Q(1,768)*C1*C1*C1*C1
    return B3.mean(),B4.mean()

def tables(FourierPolynomial, interpolate):
    samples=[trace(Q(i), FourierPolynomial) for i in range(5)]
    output=[]
    for d in (0,1):
        result={}
        monomials=set().union(*(s[d] for s in samples))
        for m in sorted(monomials):
            c=interpolate([s[d].get(m,Q(0)) for s in samples[:4]])
            assert sum(x*4**i for i,x in enumerate(c))==samples[4][d].get(m,Q(0))
            if any(c):result[m]=c
        output.append(result)
    return output

def evaluate(table, X, direction):
    return sum(sum(c*X**i for i,c in enumerate(row))*
               prod(a**n for a,n in zip(direction,m))
               for m,row in table.items())


def check_sources(cubic, quartic, evidence):
    two, jet, single = evidence["two"], evidence["jet"], evidence["single"]
    # Every two-mode restriction to modes (1,2) gives exactly the pinned
    # recurrence for the same X. Pure modes use n^2 X.
    for X in map(Q, range(5)):
        expected = two["trace_coefficients"](X)
        for table, reference in zip((cubic,quartic),expected):
            restricted = {m[:4]:sum(c*X**i for i,c in enumerate(row))
                          for m,row in table.items() if not (m[4] or m[5])}
            assert {m:v for m,v in restricted.items() if v} == reference
    for n in range(1,4):
        for j,row in enumerate(single["ROWS"]):
            key=[0]*6
            key[2*(n-1)]=4-j
            key[2*(n-1)+1]=j
            assert quartic[tuple(key)]==tuple(-Q(c,746496)*n**(2*i) for i,c in enumerate(row))

    # Independent physical trace-jet check on every actual witness, including
    # all three modes and independent interpolation times.
    directions=((12,1,0,0,-1,7),(1,2,3,-1,-2,1),(0,1,3,1,2,-1),
                (1,0,0,0,1,0),(2,-1,-1,2,1,3))
    for time in map(Q,(1,2,3,4,5,Q(1,12))):
        X=time*time
        background=jet["Slice"](1/time,Q(1))
        momentum_scale=background.mass_volume*background.h
        for direction in directions:
            shape=jet["cosine"]({n:Q(direction[2*(n-1)]) for n in range(1,4)})
            momentum=jet["cosine"]({
                n:momentum_scale*(direction[2*n-1]+X*n*n*Q(direction[2*n-2],2))
                for n in range(1,4)})
            trace_jet=jet["solve_trace_jet"](background,shape,momentum)
            for degree,table in ((3,cubic),(4,quartic)):
                assert -2*trace_jet[degree].mean()/momentum_scale==evaluate(table,X,direction)
    single["check_sturm"]()
    print("Independent physical trace checks",len(directions)*6)


def check_early_sign(quartic):
    # Scale X=s^4, A_i=a_i/s. The exact constant terms split into
    # configuration and momentum polynomials and are negative definite.
    constant={}
    remainder=defaultdict(Q)
    for m,row in quartic.items():
        for j,v in enumerate(row):
            if not v: continue
            power=4*j-m[0]-m[2]-m[4]
            assert power>=0
            if power==0: constant[m]=-v
            else: remainder[power]+=abs(v)
    def key(*m): return tuple(m)
    expected={
       key(4,0,0,0,0,0):Q(1,16),key(0,0,4,0,0,0):Q(1,4),
       key(0,0,0,0,4,0):Q(9,16),key(2,0,2,0,0,0):Q(5,8),
       key(2,0,0,0,2,0):Q(5,4),key(0,0,2,0,2,0):Q(13,8),
       key(1,0,2,0,1,0):Q(9,8),key(3,0,0,0,1,0):Q(1,4),
       key(0,4,0,0,0,0):Q(1,288),key(0,0,0,4,0,0):Q(1,288),
       key(0,0,0,0,0,4):Q(1,288),key(0,2,0,2,0,0):Q(1,72),
       key(0,2,0,0,0,2):Q(1,72),key(0,0,0,2,0,2):Q(1,72),
       key(0,1,0,2,0,1):Q(1,72),key(0,3,0,0,0,1):Q(1,216)}
    assert constant==expected
    # Weighted squares absorb the a1^3 a3 and w1^3 w3 terms exactly.
    assert 4*Q(1,32)*Q(1,2)==Q(1,4)**2
    assert 4*Q(1,576)*Q(1,324)==Q(1,216)**2
    # The other signed terms use |uv| <= (u^2+v^2)/2.
    assert Q(5,8)-Q(9,16)>0 and Q(13,8)-Q(9,16)>0
    assert Q(5,4)-Q(1,2)>0
    assert Q(1,72)-Q(1,324)>0 and Q(1,72)-Q(1,144)>0
    # Thus -F_0 >= sum(z_i^4)/576; on a max-normalized chart this
    # is at least 1/576. The entire remainder is bounded by its
    # absolute coefficient sum at s<=1/100.
    s=Q(1,100)
    bound=sum(v*s**j for j,v in remainder.items())
    assert bound < Q(1,576)
    print("Early negative margin on max-normalized charts",Q(1,576)-bound)


def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    args=parser.parse_args()
    evidence={}
    for key,(_,digest) in PINS.items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(path))
    cubic,quartic=tables(evidence["two"]["FourierPolynomial"],evidence["two"]["interpolate"])
    assert len(cubic)==14 and len(quartic)==62
    assert all((m[0]+m[1]+m[4]+m[5])%2==0 for m in quartic)
    check_sources(cubic,quartic,evidence)
    check_early_sign(quartic)
    direction=(12,1,0,0,-1,7)
    row=tuple(sum(v[i]*prod(a**n for a,n in zip(direction,m))
                  for m,v in quartic.items()) for i in range(4))
    assert row==(Q(-3911,432),Q(3046783,2592),Q(-16458653,41472),Q(176674259,46656))
    value=evaluate(quartic,Q(1,125),direction)
    assert value==Q(238346659447,729000000000)>0
    assert 9*Q(1,125)<Q(109821495,10**9)
    # A pure-3 negative direction at X=1/125 then ensures indefiniteness.
    assert evaluate(quartic,Q(1,125),(0,0,0,0,0,1)) < 0
    print("3-mode witness F(1/125, (12,1,0,0,-1,7))",value)
    print("14 cubic and 62 quartic monomials; every pure branch stays negative")


if __name__=="__main__":
    main()
