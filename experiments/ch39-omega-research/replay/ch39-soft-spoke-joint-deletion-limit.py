"""同一单探针边际下，两种联合删除记录的极限占据。"""
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_series, ctx

law = run_path(str(Path(__file__).with_name("ch39-soft-spoke-height-law.py")))


def paired_measurement(height, mass, identity, marked, charges, alpha):
    shell = law["shell"]
    geo, soft = shell["geo"], shell["soft"]
    pole, orbit = soft["pole"], soft["star"]["orbit"]
    edges = []
    for i,j,_,_ in geo["edges"]:
        if pole in (i,j) and (i in orbit or j in orbit):
            edge = acb_mat(19,19)
            edge[i,i] = edge[j,j] = 1
            edge[i,j] = edge[j,i] = -1
            edges.append(edge)
    assert len(edges) == 3
    delta = arb(23)/(25*2**20)/(height**2 + alpha)
    masks = list(product((0,1), repeat=3))
    removed = [sum((b*e for b,e in zip(mask,edges,strict=True)), acb_mat(19,19)) for mask in masks]
    probs = [delta**sum(mask)*(1-delta)**(3-sum(mask)) for mask in masks]
    phases = geo["phases"](height)
    r,s = (-5,1,4),(-3,0,3)

    def determinant(matrix):
        value = matrix.det()
        assert value.real > 0 and value.imag.contains(0)
        return value.real

    ratios, means = {}, {}
    for q in set(charges[r]+charges[s]):
        softened = mass*identity + shell["laplacian"](q,height,phases=phases)
        full = softened + delta*marked
        reference = determinant(full)
        ratios[q] = [determinant(full - cut)/reference for cut in removed]
        means[q] = sum(t*v for t,v in zip(probs,ratios[q],strict=True))
        assert means[q].overlaps(determinant(softened)/reference)
    a,b = [prod(means[q] for q in charges[row]) for row in (r,s)]
    both_survive = prod(sum(t*x*y for t,x,y in zip(probs,ratios[q],ratios[v],strict=True))
                        for q,v in zip(charges[r],charges[s],strict=True))
    independent = (1-a)*(1-b)
    shared = 1-a-b+both_survive
    assert 0 < independent < shared
    return shared, independent


def verify():
    ctx.prec,ctx.cap = 192,4
    identity,marked,_,charges,_ = law["configuration"]()
    assert all(len(qs) == 15 for qs in charges.values())
    assert marked.trace() == 6
    alpha = law["shell"]["soft"]["point"]["study"]["offset"]
    offset = arb_series([alpha,1])
    s = arb(1)/2 + offset.sqrt()
    xi = s*(s-1)/2*((-s/2)*arb.pi().log()).exp()*(s/2).gamma()*s.zeta()
    log_xi = xi.log()
    sums = (log_xi[1],-2*log_xi[2])
    values = [1/(z.imag**2+alpha) for z in acb.zeta_zeros(1,14)]
    first,second = [sum(v**p for v in values)/sums[p-1] for p in (1,2)]
    assert arb(".6234218523610") < first < arb(".6234218523612")
    assert arb(".9816128704796") < second < arb(".9816128704799")
    crossover = 90*arb(23)/(25*2**20)*sums[1]/sums[0]
    assert arb("1.07029e-7") < crossover < arb("1.07030e-7")
    print("一次核与平方核总和",*(s.str(15) for s in sums))
    print("共同记录和独立记录的前十四枚极限占据",first.str(15),second.str(15))
    print("两种归一化极限在混合律中等重时 M 乘共同记录概率的极限",crossover.str(15))
    eps = arb(23)/(25*2**20)
    aligned = (sum(values)+44*eps*sum(v*v for v in values))/(sums[0]+44*eps*sums[1])
    assert arb(".6234218711035") < aligned < arb(".6234218711038")
    print("逐分量同边共用标记时的前十四枚极限占据",aligned.str(15))
    expected = (("5.83008e6","5.83009e6"),("1.19624e7","1.19625e7"),("1.66133e7","1.66134e7"))
    for i,(lo,hi) in enumerate(expected,1):
        shared, independent = paired_measurement(acb.zeta_zero(i).imag,arb(3)/2,identity,marked,charges,alpha)
        assert arb(lo) < shared/independent < arb(hi)
        print("零点编号、同边共标与独立标记的双探针触发概率之比",i,(shared/independent).str(12))



if __name__ == "__main__":
    verify()
