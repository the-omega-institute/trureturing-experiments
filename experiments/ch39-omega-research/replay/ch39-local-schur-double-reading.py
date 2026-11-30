"""两项静态壳读数的局部反演，以及有相同双读数的两个全局分支。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat

equal = run_path(str(Path(__file__).with_name("ch39-equal-determinant-two-loop.py")))
q = equal["q"]


def verify():
    model, schur, actual = equal["shell"]()
    def read(phases):
        s = schur(phases)
        inv = s.inv()
        values = arb_mat([[s.det().real.log()], [inv[0,0].real]])
        jac = arb_mat(2,2)
        for column, clock in enumerate((724,804)):
            ds = acb_mat(9,9)
            for i,j,d,link in model["edges"]:
                if d == clock:
                    ds[i,j] = -acb(0,arb.pi())*link*phases[d]
                    ds[j,i] = ds[i,j].conjugate()
            prod = inv*ds
            jac[0,column] = sum(prod[i,i].real for i in range(9))
            jac[1,column] = -(prod*inv)[0,0].real
        return values, jac, inv[1,1].real
    def phases(point):
        return {clock:acb(0,arb.pi()*u).exp() for clock,u in zip((724,804),point)}
    target, original_j, local = read(actual)
    assert original_j.det() < 0
    sampled = [abs(read(model["phases"](acb.zeta_zero(h).imag))[1].det())
               for h in range(35,100)]
    assert all(x > 0 for x in sampled)
    print("第35–99枚双读数雅可比行列式绝对值下界", float(min(x.lower() for x in sampled)))
    point = [q(".97809992"),q("1.00495636")]
    for _ in range(6):
        v,j,_ = read(phases(point))
        delta = j.solve(v-target).entries()
        point = [(a-b).mid() for a,b in zip(point,delta)]
    v,j,_ = read(phases(point))
    radius = q("1e-45")
    box = [u+arb(0,radius) for u in point]
    other = phases(box)
    vals, box_j, other_local = read(other)
    inv = j.inv()
    origin = inv*(v-target)
    error = inv*box_j
    for i in range(2):
        assert abs(origin[i,0])/radius+sum(abs(int(i==k)-error[i,k]) for k in range(2)) < 1
        assert (vals[i,0]-target[i,0]).contains(0)
    assert box_j.det() > 0 and not (other[724].real-actual[724].real).contains(0)
    print("第二组双钟角除以 π", [u.str(18) for u in point])
    print("两个雅可比行列式及第1站势导数之差",
          original_j.det().str(13), box_j.det().str(13), (other_local-local).str(13), flush=True)
    assert other_local-local < q("-9.32e-7")
    tables = equal["spectra"]((actual,other))
    roots = equal["root_boxes"](tables,resolution=128,rw_text="1e-14",rl_text="4e-13")
    dw,dl = [b-a for a,b in zip(*roots)]
    dq = 1000*roots[0][1].exp()*dl.expm1()
    print("双读数相同时的分裂参数差与匹配能标差 GeV",equal["flow"]["edges"](dw),equal["flow"]["edges"](dq))
    assert q("-1.165e-11") < dw < q("-1.16e-11") and 1656 < dq < 1709


if __name__ == "__main__":
    verify()
