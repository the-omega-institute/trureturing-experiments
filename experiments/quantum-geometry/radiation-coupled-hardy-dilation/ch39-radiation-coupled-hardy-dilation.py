"""Check the actual moving energy coefficient and exact Hardy identity."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "channels": ("radiation-two-standing-quantum-channels", "a4358004e9554ea772968b6143525700cc2a868d3f4c9dcf77741d023c842987"),
    "moving": ("radiation-two-standing-moving-loss", "d80764c66f4bf8b67fa242f63834fd0c13c0f2868fa03cfd803464cff729a0f1"),
    "critical": ("radiation-coupled-critical-packets", "8e536a081c459d24c80ec4cf3a3879122644e46f110816352a08c7d9a52a16be"),
    "second": ("radiation-coupled-second-moment", "23d84524b467bfd1113fe59f14bae08c666594de02078d5c8cbe9cc089744a48"),
}


def main():
    parser=ArgumentParser(description=__doc__)
    root=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=root/name/("ch39-"+name+".py"))
    args=parser.parse_args()
    source={}
    for key,(_,digest) in PINS.items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        source[key]=run_path(str(path))
    mp.mp.dps=85
    two,channels,moving,critical,second=(source[key] for key in PINS)
    add,multiply,star,bound=(second[name] for name in ("add","multiply","star","bound"))
    moment=Q("0.02746")
    t=mp.sqrt(channels["real"](moment))
    poly=moving["fixed_chart"](channels,two,moment)
    y,y_prime=moving["slope_and_speed"](channels,two,moment)
    g=channels["pure_derivative"](poly,y)
    rows=channels["identity_rows"]()
    rows[3][2]=y
    a=channels["substitute"](poly,rows)
    tol=mp.mpf("1e-60")
    assert abs(a.get((0,0,4,0),0))<tol

    # Evaluate the physical Laurent polynomial derivative at fixed quadratures
    # before shear. The term proportional to a encodes the positive-drift
    # discount at a unit-scale reading and vanishes on the homogeneous root.
    derivative=defaultdict(mp.mpf)
    for key,value in critical["actual_symbol"](two).items():
        derivative[key[:4]] += (key[4]-200)*value*t**(key[4]-1)
    derivative=channels["substitute"](derivative,rows)
    d=derivative[(0,0,4,0)]
    assert d>0
    assert abs(d+g*y_prime)<tol
    kstar=d/(2*g)
    # Check that a_t-2*kstar*x*a_eta has no pure x^4 or x^3
    # and only one x^3 times normal letter. This is (4) before dividing by x².
    xa_eta={}
    for (i,j,k,l),value in a.items():
        if l:
            xa_eta[i,j,k+1,l-1]=l*value
    remainder=add((derivative,1),(xa_eta,-2*kstar))
    assert abs(remainder.get((0,0,4,0),0))+abs(remainder.get((0,0,3,0),0))<tol
    assert all(abs(value)<tol for key,value in remainder.items()
               if key[2]>=3 and key!=(0,0,3,1))
    print("Moving root energy offset k*",mp.nstr(kstar,16),
          "remaining x^3 eta coefficient",mp.nstr(remainder[(0,0,3,1)].real,16))

    # Quadratic polynomial part of K_d and leading linear part of L.
    T={(0,0,1,1):1}
    K0={(i,j,0,l):value for (i,j,k,l),value in a.items() if k==2}
    K=add((T,g),(K0,1),({(0,0,0,0):kstar},-1))
    h2=a[(0,0,2,2)]
    L={(0,0,1,0):mp.sqrt(g),(0,0,0,1):h2/mp.sqrt(g)}
    def comm(left,right):
        return add((star(left,right),1),(star(right,left),-1))
    def anti(left,right):
        return add((star(left,right),1),(star(right,left),1))
    E=add((comm(K,L),1),(L,mp.j*g))
    assert bound({key:value for key,value in E.items() if key[2]>0})<tol
    assert bound({key:value for key,value in E.items() if sum(key)>1})<tol
    assert bound({key:value for key,value in comm(E,L).items() if sum(key)>0})<tol
    lhs=add((anti(K,anti(K,star(L,L))),-1))
    rhs=add((star(star(L,star(K,K)),L),-4),
            (star(star(L,K),E),2),(star(star(E,K),L),-2),
            (anti(K,comm(E,L)),-1))
    assert bound(add((lhs,1),(rhs,-1)))<tol
    assert bound(E)<tol
    print("Leading actual Hardy correction vanishes to",mp.nstr(tol))
    # A noncommuting matrix check exercises both extra terms when E is nonzero.
    mk=mp.matrix([[2,1],[1,3]])
    ml=mp.matrix([[1,mp.j],[-mp.j,2]])
    me=mk*ml-ml*mk+mp.j*g*ml
    mc=me*ml-ml*me
    assert mp.norm(me)>1 and mp.norm(mc)>1
    mlhs=-(mk*(mk*ml*ml+ml*ml*mk)+(mk*ml*ml+ml*ml*mk)*mk)
    mrhs=-4*ml*mk*mk*ml+2*ml*mk*me-2*me*mk*ml-mk*mc-mc*mk
    assert mp.norm(mlhs-mrhs)<tol
    # The pure dilation commutator has E=0, so the full x² term cancels exactly.
    pureK=add((T,g),({(0,0,0,0):kstar},1))
    pureL={(0,0,1,0):mp.sqrt(g)}
    pureLHS=add((anti(pureK,anti(pureK,star(pureL,pureL))),-1))
    pureRHS=add((star(star(pureL,star(pureK,pureK)),pureL),-4))
    assert bound(add((pureLHS,1),(pureRHS,-1)))<tol
    print("Exact variable-dilation Hardy identity and pure cancellation passed.")


if __name__=="__main__":
    main()
