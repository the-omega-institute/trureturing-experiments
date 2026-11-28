"""在重谱 2346180 上反演书中高能窗对应的全部共同逆耦合。"""
from pathlib import Path
from runpy import run_path

from flint import arb

ROOT = Path(__file__).resolve().parent
TARGET = 2346180


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def coupling_interval():
    model = load("three-share-energy-interval")
    domain = load("three-share-global-energy")
    context = load("two-share-global-forward")["context"]((TARGET,),20)
    baseline,increments,loss = context[-3:]
    assert (baseline+sum(increments[i] for i in model["LINES"]))/20+loss<1
    point,_ = model["setup"](TARGET,batch_context=context)
    a,b = arb("1.00140"),arb("1.00185")
    high,cap = arb(10)**13,arb(10)**17

    def outside(s):
        item = point(s,physical_only=True)
        return item is model["EXCLUDED"] or (item is not None and (item[0]<high or item[0]>cap))

    domain["cover"](((arb(1)/20,a),(b,arb(1000)/7)),outside)

    def regular(s):
        values = point(s,derivatives=True)
        if values is None:
            return False
        energy,shares,floor,slopes,dl = values
        dc = point(s,derivatives=True,common_readout=True)[3]
        return (0<shares[0]<1 and shares[1]<1 and 0<shares[2]<1 and floor>0
                and energy<cap and slopes[1]>0 and dl<0 and dc>0)

    domain["cover"](((a,b),),regular)
    first = domain["isolate"](a,b,lambda s:point(s)[1][1])
    last = domain["isolate"](a,b,lambda s:high-point(s)[0])
    assert first<last

    def endpoints(s):
        e,c,dl,dc = point(s,derivatives=True,common_readout=True)
        mid = s.mid()
        e0,c0 = point(mid,common_readout=True)
        return e.intersection(e0*((s-mid)*dl).exp()),c.intersection(c0+(s-mid)*dc)

    emax,cmin = endpoints(first)
    _,cmax = endpoints(last)
    print("全高能域两端的标尺比、最高能标、共同逆耦合两端",
          *[x.str(13) for x in (first,last,emax,cmin,cmax)],flush=True)
    assert arb("36.156037")<cmin<arb("36.156039") and arb("37.039187")<cmax<arb("37.039189")
    assert arb("3.83783e14")<emax<arb("3.83785e14")
    return cmin,cmax


if __name__=="__main__":
    coupling_interval()
