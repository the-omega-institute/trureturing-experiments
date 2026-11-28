"""固定曲率分子时，三个实际零点强制迹归一化的对数曲率取两种符号。"""
from pathlib import Path
from runpy import run_path

from flint import arb,ctx

ROOT = Path(__file__).resolve().parent


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def moments(graph, weights, number):
    w = weights(graph,number)
    a = sum(x for (k,j),x in w.items() if k==0)
    b = sum(w.values())-a
    z = w[0,7]
    return b/2+2*z, a+2*b+2*z


def verify():
    targets = load("weak-constant-controls")["POSITIVES"]
    model = load("three-share-energy-interval")
    domain = load("three-share-global-energy")
    context = load("two-share-global-forward")["context"](targets,20)
    baseline,increments,loss = context[-3:]
    assert (baseline+sum(increments[i] for i in model["LINES"]))/20+loss<1
    cmin,cmax = load("weak-high-window")["coupling_interval"]()
    center = (cmin+cmax)/2
    source = load("three-share-common-coupling")["source_coupling"]()
    ctx.prec = 320
    graph = load("three-ray-chiral-boundary")
    weights = load("shell-weak-extra-states")["weights"]
    source_n = load("shell-cycle-weak-transfer")["SOURCE"]
    u0,d0 = moments(graph,weights,source_n)
    data = {}
    nodes = [(arb(1),arb(1),source_n)]
    low,high = arb(10)**13,arb(10)**17
    find = load("three-share-source-coupling-holdout")["roots_for_readout"]
    for number in targets:
        u,d = moments(graph,weights,number)
        x,numerator = d/d0,source*u/u0
        data[number] = x.log(),numerator
        nodes.append((x,numerator/center,number))
        point,mz = model["setup"](number,batch_context=context)
        roots = find(point,mz,center,model["EXCLUDED"],domain["isolate"])
        assert len(roots)==1 and low<roots[0][1]<high
        if number in (2346208,2346266):
            def outside(s):
                v = point(s,physical_only=True,common_readout=True)
                if v is None:
                    return False
                if v is model["EXCLUDED"]:
                    return True
                e,c = v
                cut = c>arb("35.65") if number==2346208 else c<arb("37.4")
                return e<low or e>high or cut
            boxes = domain["cover"](((arb(1)/20,arb(1000)/7),),outside)
            print("重谱及全域耦合界的覆盖盒数",number,boxes,flush=True)
    nodes.sort(key=lambda row:float(row[0].mid()))
    assert all(x<z and y<w for (x,y,_),(z,w,_) in zip(nodes,nodes[1:]))
    for x,y,n in nodes:
        print("重谱、总谱权比与达到校准中点所需除数",n,x.str(11),y.str(11),flush=True)
    far,nfar = data[2346266]
    near,nnear = data[2346208]
    right,nright = data[2346180]
    assert far<near<0<right
    far_upper = (nfar/arb("37.4")).log()/far
    near_lower = (nnear/arb("35.65")).log()/near
    right_upper = (nright/cmin).log()/right
    assert far_upper<arb("1.914") and near_lower>arb("2.304") and right_upper<arb("1.117")
    pos = 2*(near_lower-far_upper)/(near-far)
    neg = 2*(right_upper-near_lower)/(right-near)
    assert pos>arb("16.62") and neg<arb("-51.18")
    print("三条割线的上、下、上界及二阶导数两个方向的界",
          *[x.str(10) for x in (far_upper,near_lower,right_upper,pos,neg)],flush=True)


if __name__=="__main__":
    verify()
