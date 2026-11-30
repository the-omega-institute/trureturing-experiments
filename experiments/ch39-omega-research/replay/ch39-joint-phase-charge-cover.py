"""用实际零点的双钟检验规范汤川盒与十七倍角净三盒的整盒包含。"""
from flint import acb, arb, ctx


def angles(n):
    height = acb.zeta_zero(n).imag
    ref = (1-arb(244)/1734).acos()
    return [acb(0,height*((1-arb(j)/1734).acos()-ref)).exp().arg() for j in (724,804)]


def verify():
    ctx.prec = 192
    u, v = angles(48068), angles(38)
    r, s = arb(".006"), arb(".0003")
    delta = [17*a+b for a,b in zip(u,v)]
    assert abs(delta[0]) < arb(".024") and abs(delta[1]) < arb(".073")
    assert arb(".073")+s < 17*r
    assert r < abs(u[0]) < arb.pi()-r
    assert 523*r < arb.pi()+s < 524*r
    bound = 2*(s/(17*arb.pi()))**2
    print("17 倍下的两角中心失配", *(d.str(13) for d in delta))
    print("两原像联合下密度下界",bound.str(14),"普遍整盒覆盖从 524 起")


if __name__ == "__main__":
    verify()
