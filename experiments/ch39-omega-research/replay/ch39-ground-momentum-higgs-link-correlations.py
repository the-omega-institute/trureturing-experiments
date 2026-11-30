"""三十二对十三格背景以希格斯边半迹恢复全体已见的最低动量对。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ground = run_path(str(Path(__file__).with_name("ch39-thirteen-regge-ground-clock-control.py")))
regge = ground["regge"]
N = 13
FIRST, SECOND = (0,0,1,-1), (0,1,2,0)
AXIS = (2,0,0,1)


def band(k, v):
    q = sum(a*b for a,b in zip(k,v)) % N
    return min(q,N-q)


def adjoint(m):
    return m.transpose().conjugate()


def edge_data(height, k, trig):
    words,_ = ground["links"](height)
    index = (*k,-sum(k)%N)
    axis = [sum(row[1][i]*trig[j][0] for row,j in zip(words,index)) for i in range(3)]
    norm2 = sum(x*x for x in axis)
    assert norm2>0
    a,v = words[4]
    dot = sum(x*y for x,y in zip(v,axis))
    amplitude = sum(x*x for x in v)-dot*dot/norm2
    assert amplitude>arb(".00127074")
    # 在一个非纯叠加上以原色矩阵独立测量半迹，两角的代数推导见说明。
    x,y,z = axis
    spin = acb_mat([[z,acb(x,-y)],[acb(x,y),-z]])/norm2.sqrt()
    projector = (acb_mat([[1,0],[0,1]])-spin)/2
    col = max(range(2),key=lambda i:float(projector[i,i].real.mid()))
    ux,uy = [projector[i,col]/projector[col,col].real.sqrt() for i in range(2)]
    frame = acb_mat([[ux,-uy.conjugate()],[uy,ux.conjugate()]])
    cx,cy,cz = v
    link = acb_mat([[acb(a,cz),acb(cy,cx)],[acb(-cy,cx),acb(a,-cz)]])
    mixing = acb_mat([[1,1j],[1j,1]])/arb(2).sqrt()
    def higgs_frame(phase):
        sn,cs = trig[phase%N]
        return frame*acb_mat([[acb(cs,sn),0],[0,acb(cs,-sn)]])*mixing
    def dressed(phase):
        return adjoint(higgs_frame(phase))*link*higgs_frame(phase+index[4])
    start = dressed(3)
    data = []
    for displacement in (FIRST,SECOND,AXIS,tuple(2*x for x in AXIS)):
        phase = sum(i*j for i,j in zip(k,displacement))
        detour = 1-(start*adjoint(dressed(3+phase))).trace()/2
        expected = 2*amplitude*trig[phase%N][0]**2
        difference = detour-expected
        assert difference.contains(0) and abs(difference)<arb("1e-23"),(k,displacement,difference,detour,expected)
        data.append(detour.real)
    return amplitude,data


def verify():
    ctx.prec = 224
    low,count = regge["LOW"],regge["COUNT"]
    zeros = acb.zeta_zeros(low,count)
    assert len(zeros)==count and all(z.real==arb(1)/2 for z in zeros)
    assert all(z.imag<w.imag for z,w in zip(zeros,zeros[1:]))
    trig = [(2*arb.pi()*j/N).sin_cos() for j in range(N)]
    rows,modes = [],set()
    for n,z in enumerate(zeros,low):
        ts = z.imag,regge["smooth"](n)
        hs = [regge["load_slope"]((regge["native"]["a"]*t).cos()) for t in ts]
        assert not (hs[0]*hs[1]).contains(0)
        if hs[0]*hs[1]>0:
            continue
        pair = []
        for t in ts:
            k = ground["evaluate"](t)[0]
            amp,values = edge_data(t,k,trig)
            pair.append((k,amp,values))
            modes.add(k)
        rows.append((n,*pair))
    assert len(rows)==32 and len(modes)==14
    def signature(k):
        return tuple(trig[band(k,v)][0]**2 for v in (FIRST,SECOND))
    signatures = {k:signature(k) for k in modes}
    def det(a,b):
        return a[0]*b[1]-a[1]*b[0]
    for k,h in combinations(modes,2):
        assert abs(det(signatures[k],signatures[h]))>arb(".00636953")
    changed = []
    zeros_on_axis = 0
    for n,one,two in rows:
        classes = []
        for k,amp,data in (one,two):
            assert all(abs(det(data,signatures[h]))>arb(".00001618") for h in modes if h!=k)
            assert det(data,signatures[k]).contains(0)
            phase = band(k,AXIS)
            p1,p2 = data[2:]
            if phase==0:
                assert p1.contains(0) and p2.contains(0)
                measured = 0
                zeros_on_axis += 1
            else:
                assert p1>0 and (p2-4*trig[phase][1]**2*p1).contains(0)
                measured, = [h for h in range(1,7) if (p2-4*trig[h][1]**2*p1).contains(0)]
            classes.append(measured)
        assert (one[0]!=two[0])==(classes[0]!=classes[1])
        if classes[0]!=classes[1]:
            changed.append(n)
    # 穷举五种格边的全部一步、两步分离方向，核对单轴长度下界。
    basic = [tuple(int(i==j) for i in range(4)) for j in range(4)]+[(-1,)*4]
    steps = basic+[tuple(-a for a in v) for v in basic]
    nearby = set(steps)|{tuple(a+b for a,b in zip(v,w)) for v in steps for w in steps}
    for v in nearby:
        assert any((one[0]!=two[0]) and band(one[0],v)==band(two[0],v) for _,one,two in rows)
    assert len(changed)==11 and zeros_on_axis==5
    print("背景数、最低动量对、单轴零投影",2*len(rows),len(modes),zeros_on_axis)
    print("单轴和双位移共同识别的最低动量变化",changed)
    print("第五链最小横向振幅",min(amp for _,*pair in rows for _,amp,_ in pair).str(14))
    print("最小模板行列式",min(abs(det(signatures[k],signatures[h])) for k,h in combinations(modes,2)).str(14))


if __name__=="__main__":
    verify()
