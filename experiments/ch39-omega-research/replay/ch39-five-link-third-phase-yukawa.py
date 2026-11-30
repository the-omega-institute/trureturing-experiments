"""五链 Yukawa 桥上最短弧第三相位的共同重定相与相反单态标号。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

model = run_path(str(Path(__file__).with_name("ch39-weyl-full-clock-endpoint.py")))
eye, adj, kron = (model[k] for k in ("eye", "adj", "kron"))


def maximum_eigenvalue(matrix):
    values = matrix.eig(algorithm="rump", multiple=True)
    assert all(v.imag.contains(0) for v in values)
    return max(v.real.lower() for v in values).union(max(v.real.upper() for v in values))


def verify():
    ctx.prec = 224
    height = acb.zeta_zero(39).imag
    phi = 6*height*(1-arb(12)/1734).acos()
    z = acb(0,phi).exp()
    point = [arb(j)/16 for j in (1,2,3,4)]
    p,_ = model["evaluate"](point,model["transport"](39),axes=(),newton_steps=6,spectral_projection=True)
    ident = eye(8)
    r = ident-p
    plus = acb_mat([[int(i==j and i<4) for j in range(8)] for i in range(8)])
    minus = ident-plus
    axis = kron(eye(4),acb_mat([[1,0],[0,-1]]))
    bridge = phi.cos()*ident+acb(0,phi.sin())*axis

    def map_on_inputs(forward, backward):
        # 用 v=P v+(I-P)v 酉识别两个互补输入；普通输出也作正交直和。
        return 2*((plus+backward*minus)*p+(forward*plus+minus)*r)

    def close(a,b):
        assert model["norm"](a-b) < arb("1e-30")

    common = map_on_inputs(z*ident,z.conjugate()*ident)
    close(adj(common)*common,4*ident)
    opposite = map_on_inputs(bridge,adj(bridge))
    gram = adj(opposite)*opposite
    cross = p*axis*r
    spread = abs(phi.sin())*maximum_eigenvalue(cross*adj(cross)).sqrt()
    minimum = 2*(1-spread).sqrt()
    global_floor = 2*(1-abs(phi.sin())).sqrt()
    moment_change = 32*phi.sin()**2*(cross*adj(cross)).trace().real
    close(gram,4*(ident+acb(0,phi.sin())*(cross-adj(cross))))
    assert abs(gram.trace()-32) < arb("1e-30")
    assert abs((gram*gram).trace()-128-moment_change) < arb("1e-30")
    assert arb("1.60032769") < minimum < arb("1.60032771")
    assert arb(".93161398") < global_floor < arb(".93161400")
    assert arb("12.65573064") < moment_change < arb("12.65573066")
    print("第39枚、相反单态标号的最小奇异值、全动量下界、四阶谱矩增量",
          minimum.str(13), global_floor.str(13), moment_change.str(13))
    # 独立有向桥：只改一个方向的相位。
    directed = map_on_inputs(z*ident,ident)
    left = p*plus*r
    spread = abs(1-z)*maximum_eigenvalue(left*adj(left)).sqrt()
    asymmetric_minimum = 2*(1-spread).sqrt()
    expected = 32*abs(1-z)**2*(left*adj(left)).trace().real
    gd = adj(directed)*directed
    assert abs((gd*gd).trace()-128-expected) < arb("1e-30")
    assert arb(".83555270") < asymmetric_minimum < arb(".83555271")
    print("只给单向桥加相位的最小奇异值",asymmetric_minimum.str(13))
    # 第三 Pauli 轴垂直于第一、第二只原钟的轴。
    h = acb_mat([[z,0],[0,z.conjugate()]])
    sigma_x = acb_mat([[0,1],[1,0]])
    sigma_y = acb_mat([[0,-1j],[1j,0]])
    c = (arb(8741547)/12563572).sqrt()
    generators = (sigma_x,c*sigma_x+(1-c*c).sqrt()*sigma_y)
    for d,generator in zip((724,804),generators):
        angle = height*((1-arb(d)/1734).acos()-(1-arb(244)/1734).acos())
        link = angle.cos()*eye(2)+acb(0,angle.sin())*generator
        cycle = (link*h*adj(link)*adj(h)).trace()/2
        prediction = 1-2*angle.sin()**2*phi.sin()**2
        assert cycle.imag.contains(0) and abs(cycle-prediction)<arb("1e-40")
        assert arb(".92") < prediction < arb(".94")
        print("含桥四边环半迹",d,prediction.str(15))


def same_cells():
    point = [arb(j)/16 for j in (1,2,3,4)]
    axis = kron(eye(4),acb_mat([[1,0],[0,-1]]))
    reference = (1-arb(244)/1734).acos()
    w1,w2 = [(1-arb(d)/1734).acos()-reference for d in (724,804)]
    f = 6*(1-arb(12)/1734).acos()
    rows = []
    for index in (42983,60677):
        t = acb.zeta_zero(index).imag
        a,b,phi = t*w1,t*w2,t*f
        cells = [int((512*x/arb.pi()).floor().unique_fmpz())%1024 for x in (a,b)]
        assert cells == [781,171]
        half_fifth = 1-2*a.sin()**2*b.sin()**2*(1-arb(8741547)/12563572)
        assert a.cos()>0 and b.cos()>0 and half_fifth>0
        p,_ = model["evaluate"](point,model["transport"](index),axes=(),newton_steps=6,spectral_projection=True)
        cross = p*axis*(eye(8)-p)
        minimum = 2*(1-abs(phi.sin())*maximum_eigenvalue(cross*adj(cross)).sqrt()).sqrt()
        loop = 1-2*a.sin()**2*phi.sin()**2
        rows.append((loop,minimum))
        print(index, "同格旧双钟、724弧含桥环半迹、最小奇异值",cells,loop.str(13),minimum.str(13))
    assert rows[1][0]-rows[0][0]>arb("1.9113")
    assert rows[1][1]-rows[0][1]>arb(".8788")


if __name__ == "__main__":
    verify()
    same_cells()
