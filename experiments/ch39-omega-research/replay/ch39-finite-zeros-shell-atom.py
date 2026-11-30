"""用有限正负零点的两次观测分离 16、17，检验两种十九点候选壳的算术记录。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

finite = run_path(str(Path(__file__).with_name("ch39-finite-zero-two-loop-roots.py")))
order = 8


def frequencies(R, d, a, b):
    theta = lambda x:(1-arb(x)/(2*R)).acos()
    return (8*(theta(a)-theta(d)),7*(theta(b)-theta(d)),6*(theta(b)-theta(d)))


def verify():
    ctx.prec = 160
    t, cutoff = arb(100), arb(16000)
    step = arb.pi()/(arb(17)/16).log()
    counts = cutoff.zeta_nzeros().unique_fmpz()
    assert counts == 17425
    freq = [frequencies(*row) for row in ((867,244,724,804),(1083,224,776,864))]
    totals = [[acb(0) for _ in range(4)] for _ in freq]
    for start in range(1,int(counts)+1,128):
        for zero in acb.zeta_zeros(start,min(128,int(counts)-start+1)):
            g = zero.imag
            assert 0 < g < cutoff
            w = [(finite["window"](g-c,order),finite["window"](g+c,order)) for c in (t,t+step)]
            for fs,row in zip(freq,totals):
                phase = [acb(0,g*f).exp() for f in fs]
                for i,j in enumerate((0,1,2,2)):
                    plus,minus = w[int(i==3)]
                    row[i] += plus*phase[j]+minus*phase[j].conjugate()
    for R,fs,row in zip((867,1083),freq,totals):
        residual = [finite["nonprime"](c,fs[j],order)-v
                    for c,j,v in zip((t,t,t,t+step),(0,1,2,2),row)]
        err0 = finite["omitted"](t,cutoff,order)
        err1 = finite["omitted"](t+step,cutoff,order)
        large = [abs(z)+arb(0,err0) for z in residual[:2]]
        # 用 16 和 17 已知的相对拍频消去 17。这里不取素数侧的带权。
        g16 = fs[2]-arb(16).log()
        measured = (residual[2]+acb(0,-step*g16).exp()*residual[3])/2
        mag = abs(measured)+arb(0,(err0+err1)/2)
        print(R,"两处 27 读数模与 16 分离模",*[x.str(8) for x in (*large,mag)],flush=True)
        assert all(x>arb(".0001") for x in large)
        if R == 867:
            assert mag < arb("5.75e-10") < arb("4e-9")
        else:
            assert mag > arb("8e-9") > arb("4e-9")
    print("正零点个数（并用负向镜像）",counts)


if __name__ == "__main__":
    verify()
