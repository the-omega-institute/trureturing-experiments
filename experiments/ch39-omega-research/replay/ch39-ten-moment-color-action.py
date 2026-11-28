"""保留二至十阶矩，取消十二阶约束，在全部整数色三元组上验证两种统计的唯一制备。"""
from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, ctx, fmpq, fmpq_mat

root = Path(__file__).resolve().parent
model = run_path(str(root/"ch39-native-color-determinant.py"))
ledger = model["sharp"]["ledger"]
SCALAR = ((-4,-3,7),(-4,-2,6),(-4,2,2),(-3,-3,6),(-3,-1,4),(-1,-1,2))
FERMION = ((-7,3,4),(-6,0,6),(-6,3,3),(-5,1,4),(-2,-2,4),(0,0,0))


def features(r):
    return [1]+[sum(k**(2*j) for k in r) for j in range(1,6)]


def verify():
    ctx.prec = 256
    graph = model["graph"]
    heights = [z.imag for z in acb.zeta_zeros(1,14)]
    eye = acb_mat([[int(i==j) for j in range(19)] for i in range(19)])
    target = fmpq_mat([[1]]+[[fmpq(ledger["hyper_trace"](lambda x: x**j),4)]
                              for j in range(1,6)])

    @cache
    def logdet(q):
        total = arb(0)
        for h in heights:
            d = (eye+graph["laplacian"](q,h)).det()
            assert d.imag.contains(0) and d.real>0
            total += d.real.log()
        return total

    def score(r, sign):
        charges = Counter(abs(q+s*k) for q,s in ((1,1),(1,1),(-4,-1),(2,-1)) for k in r)
        return -sign*sum(n*logdet(q) for q,n in charges.items())

    for sign, active in ((1,SCALAR),(-1,FERMION)):
        mat = fmpq_mat([features(r) for r in active])
        weights = mat.transpose().solve(target).entries()
        assert min(weights)>0 and sum(weights)==1
        dual = (arb_mat(mat.inv())*arb_mat([[score(r,sign)] for r in active])).entries()
        # 0 ≤ L ≤ 36I，故十二个有色分量的负/正对数行列式分别有全格上界。
        ceiling = arb(0) if sign==1 else 14*19*12*arb(37).log()
        bound = 32
        assert dual[5] > 0
        assert (dual[5]*bound**10 > abs(dual[0])+ceiling
                +3*sum(abs(dual[j])*bound**(2*j) for j in range(1,5)))
        gaps = []
        for a in range(-bound+1,bound):
            for b in range(a,bound):
                c = -a-b
                r = (a,b,c)
                if not b<=c<bound or r in active:
                    continue
                gaps.append(sum(x*y for x,y in zip(dual, features(r)))-score(r,sign))
        assert min(x.lower() for x in gaps) > 0
        excess = 4*sum(w*sum(k**12 for k in r) for w,r in zip(weights,active))
        excess -= ledger["hyper_trace"](lambda x:x**6)
        assert (excess == 3048192 if sign==1 else excess > 3048192)
        print("统计符号、六个精确权、十二阶超额、有限区最小严格间隔",
              sign, [str(w) for w in weights], excess, min(gaps).str(12))

        if sign == -1:
            adj = model["sharp"]["adjacent"]
            for shift in (-1,0,1):
                ns = tuple(n+shift for n in adj["three"]["NUMBERS"])
                raw = adj["forward"](ns, [(r,) for r in active])
                readings = [(*g,h[0]+t[0],h[1]+t[1]) for g,h,t in raw]
                prediction = [sum(arb(w)*x for w,x in zip(weights,col)) for col in zip(*readings)]
                print("十阶等式费米子制备的位移、两谱曲率与两谱电磁",
                      shift, *(x.str(12) for x in prediction))


if __name__ == "__main__":
    verify()
