"""在十二枚高能重谱上区分二次振幅平方和与可行的三次振幅。"""
from pathlib import Path
from runpy import run_path

from flint import arb,arb_mat,ctx

ROOT = Path(__file__).resolve().parent
SOURCE = 2345698
TARGETS = (2346180,2346208,2346210,2346228,2346252,2346254,2346266,
           2346284,2346306,2346310,2346312,2346314)
COEFFS = ((147073,-330069,209143,-28215),(1009398,-2257851,1091914,-907018),
          (107330,-434811,97596,-401439))


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def chebyshev(e):
    x = (e-10)/10
    t = 2*x*x-1
    return 1,x,t,2*x*t-x


def total(spectrum):
    return sum(sum(a*t for a,t in zip(COEFFS[k],chebyshev(e),strict=True))**2
               for (k,rank),e in spectrum.items())


def moments(spectrum,k):
    cols = [chebyshev(e)[:3] for (s,j),e in spectrum.items() if s==k]
    v = arb_mat(cols)
    return v.transpose()*v


def verify():
    graph = load("three-ray-chiral-boundary")
    shell = load("shell-weak-extra-states")
    model = load("three-share-energy-interval")
    domain = load("three-share-global-energy")
    source = load("three-share-common-coupling")["source_coupling"]()
    context = load("two-share-global-forward")["context"](TARGETS,20)
    baseline,increments,loss = context[-3:]
    assert (baseline+sum(increments[i] for i in model["LINES"]))/20+loss<1
    ctx.prec = 384
    spectra = {n:shell["sector_spectrum"](graph,n)[1] for n in (SOURCE,*TARGETS)}
    low,high = arb(10)**13,arb(10)**17
    cuts = dict(zip((2346180,2346284,2346306),map(arb,("36.1560","36.2335","35.9378")),strict=True))
    for n,cut in cuts.items():
        point,_ = model["setup"](n,batch_context=context)
        def outside(s):
            result = point(s,physical_only=True,common_readout=True)
            if result is model["EXCLUDED"]:
                return True
            if result is None:
                return False
            e,c = result
            return e<low or e>high or (c>cut if n==2346180 else c<cut)
        count = domain["cover"](((arb(1)/20,arb(1000)/7),),outside)
        print("约束编号与覆盖盒数",n,count,flush=True)
    for k in range(3):
        ma = moments(spectra[SOURCE],k)
        certificate = arb_mat(3,3)
        for n,signed in ((2346180,-435339),(2346284,419568),(2346306,145093)):
            certificate += signed*(source*moments(spectra[n],k)-cuts[n]*ma)/10**6
        minors = [arb_mat([[certificate[i,j] for j in range(d)] for i in range(d)]).det()
                  for d in (1,2,3)]
        assert all(t>0 for t in minors)
        print("扇区及正定对偶证书的三个顺序主子式",k,[t.str(9) for t in minors],flush=True)
    base = total(spectra[SOURCE])
    find = load("three-share-source-coupling-holdout")["roots_for_readout"]
    for n in TARGETS:
        ref = source*total(spectra[n])/base
        point,mz = model["setup"](n,batch_context=context)
        roots = find(point,mz,ref,model["EXCLUDED"],domain["isolate"])
        assert len(roots)==1 and low<roots[0][1]<high
        print("三次平方权的共同逆耦合与唯一能标",n,ref.str(11),roots[0][1].str(11),flush=True)


if __name__=="__main__":
    verify()
