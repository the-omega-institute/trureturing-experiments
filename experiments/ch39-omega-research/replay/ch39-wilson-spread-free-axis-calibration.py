"""消去原轴角、未知公共增益及偏置后，六个零点移窗检测局部素数幂展宽。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

here = Path(__file__).resolve().parent
spread = run_path(str(here/"ch39-prime-diffusion-wilson-curvature.py"))
axis = spread["axis"]


def verify():
    ctx.prec = 256
    indices = (35,39,70,140,280,560)
    centers = [acb.zeta_zero(n).imag for n in indices]
    a,b = axis["native"]["shell"]["a"], axis["native"]["shell"]["b"]
    width, rad = b-a, arb(1)/8192
    # 拍频窗内非零谐波的五个原子与有理系数，逐项身份已在宽窗枚举中核对。
    halves = arb(1)/2
    atoms = [(13,2,1,-halves,1), (2,2,-1,-halves,1), (5,2,0,1,-3*halves),
             (3,1,-2,-halves,1), (32,2,2,0,-halves/2)]
    rows = [[arb(1),arb(0),arb(0)] for _ in indices]
    data = []
    for n,i,j,p,q in atoms:
        gap = abs(2*abs(i*a+j*b)-arb(n).log())
        prime = 2 if n==32 else n
        mass = arb(prime).log()/arb(n).sqrt()
        weight = mass*axis["spline"](gap,width)
        for t, row in zip(centers,rows):
            value = weight*(t*gap).cos()
            row[1] += p*value
            row[2] += q*value
        data.append((n,gap,mass,p,q))
    tail = [arb(-1)/10,arb(1)/5,arb(9)/10]
    design = arb_mat(rows).transpose()
    first = arb_mat([[design[i,j] for j in range(3)] for i in range(3)])
    rhs = arb_mat([[-sum(design[i,j+3]*tail[j] for j in range(3))] for i in range(3)])
    top = first.solve(rhs)
    beta = [top[i,0] for i in range(3)]+tail
    assert sum(abs(c) for c in beta) < 7
    for j in range(3):
        assert abs(sum(c*r[j] for c,r in zip(beta,rows))) < arb("1e-38")
    print("三条精确消去条件定义的六个权", [w.str(12) for w in beta])
    limits = {13:400000, 2:2400000, 5:1800, 3:".0045", 32:"3e-6"}
    total = arb(0)
    for n,gap,mass,p,q in data:
        low = None
        for k in range(128):
            v = gap+((arb(k)+arb(1)/2+arb(0,arb(1)/2))/64-1)*rad
            win, slope, curvature = spread["spline_jet"](width,v)
            value = arb(0)
            for c,t in zip(beta,centers):
                sine,cosine = (v*t).sin_cos()
                value += c*((curvature-t*t*win)*cosine-2*t*slope*sine)
            signed = value if n==5 else -value
            low = signed.lower() if low is None else min(low,signed.lower())
        assert low>arb(limits[n]), (n,low)
        # 给 1/4<=s<=1/3 的系数绝对值取下界。
        min_coeff = arb(5)/32 if n==5 else (arb(1)/64 if n==32 else arb(1)/18)
        total += min_coeff*mass*arb(limits[n])/2
        print(n,"组合窗的有向曲率下界",low.str(10))
    assert total > 40000
    centers, readings, _ = axis["verify"](indices)
    observed = sum(c*v for c,v in zip(beta,readings))
    assert observed.contains(0) and abs(observed)<arb("8e-12")
    print("单位增益共方差系数与有限零点的组合读数",total.str(13),observed.str(5))


if __name__ == "__main__":
    verify()
