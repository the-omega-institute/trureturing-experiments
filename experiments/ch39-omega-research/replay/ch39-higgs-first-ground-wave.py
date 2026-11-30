"""第39枚原五链上的单希格斯基态首次出现非零动量的格尺寸。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

model = run_path(str(Path(__file__).with_name("ch39-wilson-transverse-chern.py")))
words = model["words"]


def norm(v):
    return sum(x*x for x in v).nonnegative_part().sqrt()


def score(indices, trig):
    n = len(trig)
    phases = [trig[k%n] for k in (*indices,-sum(indices))]
    vector = [sum(s*w[j] for (s,c),w in zip(phases,words)) for j in range(3)]
    scalar = sum(c*w[3] for (s,c),w in zip(phases,words))
    return scalar+norm(vector),vector


def certify(n, winner):
    trig = [(2*arb.pi()*j/n).sin_cos() for j in range(n)]
    best,vector = score(winner,trig)
    # 先逐方向给其余四项以一为上界；只枚举仍能达到该试验能量的格点。
    feasible = []
    for w in words:
        feasible.append([j for j,(s,c) in enumerate(trig)
                         if not w[3]*c+abs(s)*norm(w[:3])+4 < best])
    opposite = tuple((-j)%n for j in winner)
    active = {tuple(j%n for j in winner),opposite}
    for ix in product(*feasible[:4]):
        if (-sum(ix))%n in feasible[4] and ix not in active:
            val,_ = score(ix,trig)
            assert val < best, (n,ix)
    unit = [-x/norm(vector) for x in vector]
    phases = [trig[k%n] for k in (*winner,-sum(winner))]
    links = [(w[3]*c-s*sum(x*y for x,y in zip(unit,w[:3])),
              w[3]*s+c*sum(x*y for x,y in zip(unit,w[:3]))) for w,(s,c) in zip(words,phases)]
    return best,unit,links


def texture(delta):
    # 在 U 的本征标架中，首边平移把 V 的垂直分量转过 2δ。
    u,v = words[:2]
    component = sum(a*b for a,b in zip(u[:3],v[:3]))/norm(u[:3])
    perp2 = sum(a*a for a in v[:3])-component**2
    expected = 1-2*perp2*delta.sin()**2
    eye,adj = (model["source"][key] for key in ("eye","adj"))
    pauli = [acb_mat([[0,1],[1,0]]),acb_mat([[0,-1j],[1j,0]]),acb_mat([[1,0],[0,-1]])]
    vm = v[3]*eye(2)+acb(0,1)*sum((b*m for b,m in zip(v[:3],pauli)),acb_mat(2,2))
    # h=(1,1)/√2，列顺序为 (H̃,H)。
    frame = acb_mat([[1,1],[-1,1]])/arb(2).sqrt()
    alpha = acb(0,delta).exp()
    shift = acb_mat([[alpha.conjugate(),0],[0,alpha]])
    x0 = adj(frame)*vm*frame
    x1 = adj(shift)*x0*shift
    result = (x0*adj(x1)).trace()/2
    assert abs(result-expected) < arb("1e-40")
    assert arb(".99337863") < expected < arb(".99337865")
    return expected


def verify():
    a = words[0][3].acos()
    assert arb.pi()/13 < a < arb.pi()/12 and all(0 < w[3] for w in words)
    # 最大本征角为 a，零动量在 N≤12 时同时最大化每一条链。
    assert all(w[3].acos() < arb.pi()/12 for w in words)
    for n,winner in [(13,(1,0,-1,0)),(16,(1,-1,-1,1)),(26,(1,-1,-1,1))]:
        best,unit,links = certify(n,winner)
        uniform = sum(w[3] for w in words)
        gap = (best-4)**2-(uniform-4)**2
        assert gap > 0 and all(real>0 for real,_ in links)
        print(n,"唯一一对动量",winner,"T、色轴、均匀场作用差",best.str(14),
              [v.str(10) for v in unit],gap.str(12))
        print("各边平行输运的单态内积实、虚部",[(x.str(10),y.str(10)) for x,y in links])
        if n==13:
            assert arb(".23") < links[0][1] < arb(".24")
            argument = 2*arb.pi()/13-a
            assert arb(".23543805") < argument < arb(".23543806")
            assert arb(".01059093") < gap < arb(".01059094")
            print("N=13 首边相位、第二方向相邻标架输运的半迹",
                  argument.str(14), texture(2*arb.pi()/13).str(14))
        if n==26:
            print("N=26 同一原始方向的基态边相位", (links[0][1]/links[0][0]).atan().str(14))


if __name__ == "__main__":
    verify()
