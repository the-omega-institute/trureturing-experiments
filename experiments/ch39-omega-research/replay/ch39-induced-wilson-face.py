"""直接积分有限壳上的重 Wilson 旋量，核对三角面符号、几何权和轨道分裂。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

model = run_path(str(Path(__file__).with_name("ch39-weyl-trace-orbital-splitting.py")))
sites = model["spectrum"]["geo"]["sites"]
faces = model["faces"]


def geometric_weights():
    weights = {}
    for face in faces:
        sides = []
        vectors = []
        for i,j in zip(face,face[1:]+face[:1]):
            v = tuple(y-x for x,y in zip(sites[i],sites[j]))
            length = arb(sum(x*x for x in v)).sqrt()
            sides.append(length)
            vectors.append(tuple(x/length for x in v))
        dots = sum(sum(a*b for a,b in zip(x,y)) for x,y in combinations(vectors,2))
        area_scale = -1-dots
        half = sum(sides)/2
        a,b,c = sides
        heron = 4*(half-a)*(half-b)*(half-c)/(a*b*c)
        assert (area_scale-heron).contains(0)
        assert area_scale>0 and area_scale<arb("0.500000000001")
        weights[face] = area_scale
    return weights


def verify():
    with ctx.workprec(160):
        weights = geometric_weights()
        coeff = model["signed_harmonics"](weights)
        center = coeff[0,0].imag
        radius = sum(abs(z) for k,z in coeff.items() if k!=(0,0))+arb("1e-13")
        factor = 2*arb(3).sqrt()*80000/17493*8
        print("诱导外尔迹磁面在双钟全相位的有向系数包络", (center-radius)*factor,(center+radius)*factor)
        data = []
        for n in range(2346312,2346345):
            phases = model["spectrum"]["geo"]["phases"](acb.zeta_zero(n).imag)
            value = sum((z*phases[724]**a*phases[804]**b).imag for (a,b),z in coeff.items())
            data.append((value+arb(0,"1e-13"))*factor)
        print("33 枚实际零点的最小与最大",min(data),max(data))
        assert all(arb("-32.704")<v<arb("-1.664") for v in data)
        geo = model["spectrum"]["geo"]
        low,high = [acb.zeta_zero(n).imag for n in (2346312,2346344)]
        count = 2048
        step = (high-low)/count
        samples = []
        lipschitz = sum(abs(z)*abs(p*geo["a"]+q*geo["b"]) for (p,q),z in coeff.items())
        for i in range(count):
            h = low+(i+arb(1)/2)*step
            clock = geo["phases"](h)
            samples.append(sum((z*clock[724]**p*clock[804]**q).imag for (p,q),z in coeff.items()))
        remainder = lipschitz*step/2 + arb("1e-13")
        lower,upper = (min(samples)-remainder)*factor,(max(samples)+remainder)*factor
        assert lower>arb("-34") and upper<arb("-1.20")
        print("连续高度带的有向系数区间",lower,upper)
        for ix,iy,sign in ((21,75,1),(69,27,-1)):
            value = sum((z*acb(0,2*arb.pi()*(p*ix+q*iy)/96).exp()).imag for (p,q),z in coeff.items())
            assert sign*value*factor>1
        print("529 个三角面 r/R 的最小与最大",min(weights.values()),max(weights.values()))


if __name__=="__main__":
    verify()
