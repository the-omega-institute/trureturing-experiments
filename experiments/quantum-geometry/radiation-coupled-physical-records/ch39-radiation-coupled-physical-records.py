"""Check reverse root signs, divided-difference pairing and record rearrangement."""

from argparse import ArgumentParser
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
}


def advance(state,incoming):
    """Exact cell translation and its outgoing record, ordered in time."""
    state=list(state)
    outgoing=[]
    for value in incoming:
        outgoing.append(state[-1])
        state=[value]+state[:-1]
    return state,outgoing


def retreat(state,outgoing):
    """Exact reverse translation and its recovered incoming record."""
    state=list(state)
    incoming=[]
    for value in reversed(outgoing):
        incoming.append(state[0])
        state=state[1:]+[value]
    return state,list(reversed(incoming))


def product(left,right):
    return sum(x.conjugate()*y for x,y in zip(left,right))


def comparison():
    for length,duration in ((5,3),(5,5),(5,12),(8,17)):
        initial=[complex(k+1,2-k) for k in range(length)]
        incoming=[complex(2*j-3,j+1) for j in range(duration)]
        terminal,outgoing=advance(initial,incoming)
        back=retreat(terminal,outgoing)
        assert back==(initial,incoming)
        input_vector=initial+incoming
        output_vector=terminal+outgoing
        assert product(input_vector,input_vector)==product(output_vector,output_vector)
        # Test the adjoint with an independently chosen terminal state and record.
        test_state=[complex(2*k-7,3*k+1) for k in range(length)]
        test_record=[complex(j-5,4-j) for j in range(duration)]
        left=product(output_vector,test_state+test_record)
        v,h=retreat(test_state,test_record)
        assert left==product(input_vector,v+h)
        split=duration//2
        intermediate,out1=advance(initial,incoming[:split])
        final,out2=advance(intermediate,incoming[split:])
        assert (final,out1+out2)==(terminal,outgoing)
        print("travel cells",length,"time cells",duration,"exact norm, adjoint and restart passed")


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
    two,channels,moving,critical=(source[key] for key in PINS)
    moment=Q("0.02746")
    t=mp.sqrt(channels["real"](moment))
    poly=moving["fixed_chart"](channels,two,moment)
    yo,_=moving["slope_and_speed"](channels,two,moment)
    b=1/((2/mp.sqrt(3))*t)
    yi=mp.findroot(lambda y:channels["pure_slope"](poly,y),
         tuple(b*(2*mp.mpf(r)+3)/(mp.mpf(r)+3) for r in ("1.3642","1.3644")))
    tol=mp.mpf("1e-60")
    for y in (yo,yi):
        assert abs(channels["pure_slope"](poly,y))<tol
    g1,g2=(channels["pure_derivative"](poly,y) for y in (yo,yi))
    assert g1>0>g2
    pure=[poly.get((0,0,4-j,j),0) for j in range(5)]
    # Finite Green divided difference without evaluating a difference of near-zero roots.
    pair=sum(pure[j]*sum(yi**k*yo**(j-1-k) for k in range(j)) for j in range(1,5))
    assert abs(pair)<tol
    derivative=[(key[3],key[4],value) for key,value in critical["actual_symbol"](two).items()
                if key[0]+key[1]==0 and key[2]+key[3]==4]
    dp=lambda y:sum((k-200)*a*t**(k-1)*y**j for j,k,a in derivative)
    d1,d2=dp(yo),dp(yi)
    assert d1>0 and d2>0
    _,beta=channels["diagonalized_tail"](poly,yi)
    assert beta>0
    print("forward outgoing g,d",mp.nstr(g1,15),mp.nstr(d1,15))
    print("reverse outgoing g,d",mp.nstr(-g2,15),mp.nstr(d2,15))
    print("absolute cross-root Green coefficient",mp.nstr(abs(pair),5))
    comparison()


if __name__=="__main__":
    main()
