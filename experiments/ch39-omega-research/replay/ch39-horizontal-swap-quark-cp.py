"""一次二阶规范交换配合原汤川质量方阵时，有向总迹区分 CP 的最低质量次数。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb,ctx

ROOT = Path(__file__).resolve().parent


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def canonical(word):
    return min(word[i:]+word[:i] for i in range(len(word)))


def swapped(word):
    return tuple(1-x for x in word)


def trace_pair(word):
    return sorted((canonical(word),canonical(swapped(word))))


def verify():
    for degree in range(1,7):
        for word in product((0,1),repeat=degree):
            assert trace_pair(word)==trace_pair(word[::-1])
    witness = (0,0,0,1,1,0,1)
    assert trace_pair(witness)!=trace_pair(witness[::-1])

    model = load("two-zero-quark-window")
    at = load("quadratic-gram-source")["at_zero"]
    params = load("shell-commutator-next-zeros")
    ctx.prec = 384
    adj = model["adj"]
    for n,m in params["PAIRS"]:
        up = at(model,-4,n)*model["K"]*arb(params["UP_SCALE"])
        down = at(model,2,m)*model["K"]
        a,b = adj(up)*up,adj(down)*down
        basic = (a*a*b*b*a*b).trace().imag
        traces = (a.trace()-b.trace()).real
        oriented = 3*((a**3*b*b*a*b).trace()+(b**3*a*a*b*a).trace()).imag
        assert oriented.overlaps(3*traces*basic) and not oriented.contains(0)
        ea,ua = model["eig"](a)
        eb,ub = model["eig"](b)
        v = adj(ua)*ub
        j = (v[0,0]*v[1,1]*v[0,1].conjugate()*v[1,0].conjugate()).imag
        gaps = arb(1)
        for levels in (ea,eb):
            for i in range(3):
                for k in range(i+1,3):
                    assert levels[i]<levels[k]
                    gaps *= levels[k]-levels[i]
        decoded = basic/gaps
        print("上下重谱、总迹虚部、基本六次迹除谱差、CKM 四元积虚部",
              n,m,oriented.str(12),decoded.str(12),j.str(12),flush=True)
        assert decoded.overlaps(j) and not j.contains(0)
        bits = 84 if n==2345666 else 72
        amplitude = abs(oriented)/18
        assert arb(2)**-bits<amplitude<arb(2)**(1-bits)
        print("归一化总迹能分开共轭闭误差区间的最低小数位数（二进制）",bits,flush=True)


if __name__=="__main__":
    verify()
