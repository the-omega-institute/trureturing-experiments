"""Dyadic resolution needed by a single shell cosine on six finite zeta-zero prefixes."""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

# (smallest bits, affine separation slope at one bit less, feasible label mixture).
cases = {
    164: (10,"1.40",((145,218924),(164,764296),(696,16780))),
    238: (9,"1.43",((55,28260),(72,159011),(298,812729))),
    512: (9,"1.59",((34,253778),(298,719180),(348,27042))),
    1024: (9,"1.57",((289,471719),(298,485227),(348,43054))),
    1754: (10,"1.06",((161,451807),(597,505589),(696,42604))),
    2048: (10,"1.27",((161,449109),(597,509323),(777,41568))),
}


def certify(replay_dir):
    flavor = run_path(str(replay_dir / "ch39-chiral-neutral-flavor-phase.py"))
    ctx.prec = 128
    shell = flavor["geom"]
    rate = shell["b"]-shell["a"]
    evaluate = flavor["reference_readout"]()
    scale = arb(816)/arb(667443).sqrt()
    windows = [(arb(lo)**2,arb(hi)**2) for lo,hi in (
        (".003731",".003733"),(".04182",".04184"),(".22500",".22502"))]
    windows.append((arb(".00003079"),arb(".00003081")))
    u_max,j_min = windows[0][1],windows[3][0]
    rows = []
    for first in range(1,2049,64):
        zeros = acb.zeta_zeros(first,64)
        assert len(zeros) == 64
        for n,z in enumerate(zeros,first):
            h = z.imag
            label = (((shell["a"]*h).cos()+1)*512).floor().unique_fmpz()
            assert label is not None and 0<=label<1024
            x = (rate*h).cos()
            s12,s23,s13,j = evaluate(acb(0,(scale*x).acos()/3).exp())
            c13sq = 1-s13**2
            rows.append((int(label),(s13**2,s23**2*c13sq,s12**2*c13sq,j)))
            if n not in cases:
                continue
            bits,slope,weights = cases[n]
            coarse = defaultdict(list)
            fine = defaultdict(list)
            for key,row in rows:
                fine[key >> (10-bits)].append(row)
                coarse[key >> (11-bits)].append(row)
            for group in coarse.values():
                assert sum(v[3]-j_min-arb(slope)*(v[0]-u_max) for v in group)<0
            assert sum(num for _,num in weights) == 10**6
            estimates = []
            for k,(lo,hi) in enumerate(windows):
                mean = sum(arb(num)*sum(v[k] for v in fine[key])/len(fine[key])
                           for key,num in weights)/10**6
                assert lo<mean<hi
                estimates.append(mean.str(12))
            print("prefix, minimum bits, certified probability and CP means",n,bits,*estimates)


if __name__ == "__main__":
    certify(Path(__file__).parent)
