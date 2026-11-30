"""同一自由能的非零温度区间延续，用共同熵界比较有限集上的独立零温间隔。"""
from flint import arb, ctx


def verify():
    ctx.prec = 160
    pi = arb.pi()
    integral = pi**2*((-arb(1)).exp()/2+pi.sqrt()*(1+arb(1).erf())/2)
    assert integral < 20 and 1+integral.log()<4
    for label, winner, gap, ceiling in (("实际",6342,".00028948267204417046",9),
                                         ("平滑",1870,".00020700545115515867",6)):
        temp = arb(ceiling)/10**6
        loss = temp*(4+2*(11/(pi*temp)).log())+6*temp**2/121
        remaining=arb(gap)-loss
        assert remaining > arb(".00002")
        print(label,winner,"最高认证温度、联合熵误差与统一剩余间隔",
              temp.str(9),loss.str(14),remaining.str(14))


if __name__=="__main__":
    verify()
