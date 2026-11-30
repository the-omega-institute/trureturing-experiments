"""同一壳轴与原五链的两个实际零点，比较全部温度的完整规范加标量自由能。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

native = run_path(str(Path(__file__).with_name("ch39-five-link-wilson-prime-torque.py")))
shell = native["shell"]


def verify():
    ctx.prec = 192
    s = arb(3822025)/12563572
    def background(height, first_twist=0):
        alpha = shell["a"]*height
        x, y = alpha.cos(), (shell["b"]*height).cos()
        sa, sb = 1-x*x, 1-y*y
        gauge = 8*s*sa*sb*(1+2*(sa+sb)-4*s*sa*sb)
        variational = 4*(1-(alpha-first_twist).cos())+4*(1-y)+4*s*sa*sb
        return gauge, variational
    zero39,zero315 = acb.zeta_zero(39),acb.zeta_zero(315)
    assert zero39.real == zero315.real == arb(1)/2
    base,_ = background(zero39.imag)
    other, cost = background(zero315.imag)
    bound = (1+arb(101).sqrt())/2
    separation = base-other-bound*cost
    assert separation > arb(".00407319")
    print("39与315每胞十方环规范作用、315平凡场试探系数",
          *(x.str(15) for x in (base,other,cost)))
    print("平凡背景近邻相关全温上界及联合自由能差下界",bound.str(14),separation.str(14))
    heights = native["prior"]["certified_heights"](8000)
    assert len(heights)==7830
    trial = heights[6342-1]
    # 在第一、三方向作反向的周期绕转，匹配使第一钟余角最小的整数步。
    angle = shell["a"]*trial
    label = (13*angle/(2*arb.pi())+arb(1)/2).floor().unique_fmpz()
    gauge,cost = background(trial,2*arb.pi()*label/13)
    upper = gauge+cost*bound
    assert gauge>0 and upper < arb(".00034402")
    defeated = 0
    for t in heights:
        lower,_ = background(t)
        assert not (lower-upper).contains(0)
        defeated += int(lower>upper)
    assert defeated==7619
    print("6342 周期试探绕转、上界、全温排除数与该证书保留数",
          int(label)%13,upper.str(14),defeated,len(heights)-defeated)


if __name__ == "__main__":
    verify()
