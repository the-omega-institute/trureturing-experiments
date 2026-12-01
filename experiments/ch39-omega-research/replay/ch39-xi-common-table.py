"""Check rank obstructions and an exact 64-cell table with a shared zeta ordinal."""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_series, ctx


def certify(directory):
    ordinal=run_path(str(directory/"ch39-xi-common-ordinal.py"))
    clock=run_path(str(directory/"ch39-six-of-seven-arrival-times.py"))
    ctx.prec,ctx.cap=192,3
    xi=clock["xi"](arb_series([arb(1)/2,1],prec=3))
    mass=xi[2]/xi[0]
    heights=[z.imag for z in acb.zeta_zeros(1,300)]
    weights=[1/(mass*h*h) for h in heights]
    tails=[arb(1)]
    for w in weights:
        tails.append(tails[-1]-w)
    for cells,d,rate in ((83,27,arb(2)/5),(99,33,4-(arb(66)/5).sqrt())):
        bound=cells*tails[d]/(cells-d)
        assert bound<rate
        print("full table excluded at and above",cells,"cells",bound.str(17))

    # First eight masses are reserved for the two independent mean corrections.
    cells=64
    correction=8
    head=23
    other_groups=cells-head+correction
    tail_weight=tails[head]/other_groups
    # Pack the remaining ordinals into equal-mass groups. Indices >=301 are
    # covered by the monotone dyadic count proved in ch39-xi-common-ordinal.
    for i in range(head,len(weights)):
        assert tails[i] >= other_groups*weights[i]
    lm,le=ordinal["counting_terms"](arb(500))
    hm,he=ordinal["counting_terms"](arb(1000))
    assert heights[-1]>500 and hm-lm-he-le>4*other_groups
    groups=weights[correction:head]+[tail_weight]*other_groups
    reserve=[arb(0),arb(0)]
    for w in weights[:correction]:
        side=0 if float(reserve[0])<float(reserve[1]) else 1
        reserve[side]+=w
    means=[x.sqrt() for x in groups]
    spread=max(means)-sum(means)/cells
    signal=arb(".37834")/cells
    assert all(g>signal for g in groups)
    assert all(r>cells*signal.sqrt()*spread for r in reserve)
    assert arb(".37834")>4-(arb(66)/5).sqrt()
    upper=cells*tails[20]/(cells-20)
    print("64 cell lower and upper",arb(".37834"),upper.str(18))


if __name__=="__main__":
    certify(Path(__file__).resolve().parent)
