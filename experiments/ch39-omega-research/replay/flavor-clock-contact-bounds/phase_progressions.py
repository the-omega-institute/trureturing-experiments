"""Test both reference-flavor phase progressions on the critical line with Arb."""
from itertools import combinations
from pathlib import Path
import argparse
import json
import frontier as f

def phases(flavor):
    geom=flavor['geom']
    edges={(i,j):(d,z) for i,j,d,z in geom['edges']}
    coefficients=[]
    for i,j,k in combinations(range(19),3):
        tri=[edges.get((i,j)),edges.get((j,k)),edges.get((i,k))]
        if None in tri or sorted(d for d,z in tri)!=[32,724,804]:
            continue
        exponents={d:sum(s for (r,z),s in zip(tri,(1,1,-1)) if r==d) for d in (724,804)}
        assert exponents[724] in (-1,1) and exponents[804]==-exponents[724]
        value=tri[0][1]*tri[1][1]*tri[2][1].conjugate()
        coefficients.append(value if exponents[724]==1 else value.conjugate())
    assert len(coefficients)==6
    factor=sum(coefficients)/6
    freq=geom['a']-geom['b']
    h=f.acb.zeta_zero(11661).imag
    assert abs(factor)>0 and freq<0
    for n in (8359,11661,2529893):
        t=f.acb.zeta_zero(n).imag
        assert (factor*f.acb(0,freq*t).exp()).real.overlaps(flavor['singlet'](n)[1])
    return h, -h-2*factor.arg()/freq, 2*f.arb.pi()/abs(freq)

def run(limit,prec,output):
    m=f.model()
    f.ctx.prec,f.ctx.cap,f.ctx.threads=prec,3,1
    physical=m['physical'];flavor=physical['joint']['flavor']
    h0,second,period=phases(flavor)
    stats=[]
    for name,start in [('reference',h0),('reflected',second)]:
        first=(-start/period).ceil().unique_fmpz()
        last=((limit-start)/period).floor().unique_fmpz()
        assert first is not None and last is not None
        first,last=int(first),int(last)
        assert start+(first-1)*period<0<start+first*period
        assert start+last*period<limit<start+(last+1)*period
        minimum=None; witness=None; count=0
        for k in range(first,last+1):
            if name=='reference' and k==0:
                assert ((flavor['geom']['a']-flavor['geom']['b'])*h0).is_finite()
                continue
            t=start+k*period
            value=abs(f.acb(f.arb(1)/2,t).zeta()).lower()
            assert value>0,(name,k,t)
            if minimum is None or value<minimum:
                minimum,witness=value,k
            count+=1
            if count%2048==0:
                print(name,count,'of',last-first+1,flush=True)
        stats.append({'branch':name,'index_range':[first,last],'tested':count,'min_lower_bound':minimum.str(16),'min_at':witness})
        print(stats[-1],flush=True)
    data=dict(limit=limit,precision=prec,period=period.str(19),reference_zero_height=h0.str(18),reflected_offset=second.str(19),branches=stats)
    output.write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('limit',type=int);parser.add_argument('precision',type=int)
    args=parser.parse_args()
    run(args.limit,args.precision,Path(f'progression-{args.limit}-{args.precision}.json'))
