"""Bind finite rectangular readouts to two specified actual zero ordinates with Arb."""
import json
from flint import acb,arb,ctx

def cells():
    ctx.prec,ctx.threads=160,1
    result=[]
    for n,primes,ticks in ((4677296508,[2,3],[223450,223470]),(5172506638,[2,3,5],[223570,223590])):
        g=acb.zeta_zero(n).imag
        bins=[]
        bits=30
        for p in primes:
            z=acb(0,g*arb(p).log()).exp()
            ix=[]
            for v in (z.real,z.imag):
                k=(v*2**bits).floor().unique_fmpz()
                if k is None or not int(k)<v*2**bits<int(k)+1:raise ArithmeticError('bin boundary')
                ix.append(int(k))
            bins.append(ix)
        result.append(dict(ordinal=n,primes=primes,bits=bits,cells=bins,ticks=ticks,ticks_per_turn=10**14))
    return result

if __name__=='__main__':
    print(json.dumps(cells(),indent=2))
