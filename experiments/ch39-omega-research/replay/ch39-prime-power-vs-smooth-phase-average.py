"""相同编号、相同截止：用一项余弦读取13、169和非素数幂12的算术残差。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

here = Path(__file__).resolve().parent
native = run_path(str(here/"ch39-five-link-wilson-prime-torque.py"))
ctl = run_path(str(here/"ch39-smooth-midpoints-global-shell.py"))


def verify():
    ctx.prec=192
    smooth=[ctl["first_midpoint"]()]+[ctl["control"]["smooth"](i) for i in range(2,7831)]
    for cutoff in (4000,8000):
        real=native["prior"]["certified_heights"](cutoff)
        matching=smooth[:len(real)]
        # 编号比较强制等项数，4000 处另作独立平滑高度截止的读者可自行划分。
        for n in (12,13,169):
            f=arb(n).log()
            factor=-2*arb.pi()*arb(n).sqrt()/cutoff
            rows=[factor*sum((t*f).cos() for t in table) for table in (real,matching)]
            if n==13:
                assert abs(rows[0]-arb(13).log())<arb(".005") and abs(rows[1])<arb(".06")
            elif cutoff==8000 and n==169:
                assert abs(rows[0]-arb(13).log())<arb(".026") and rows[1]<arb(".63")
            elif n==12:
                assert abs(rows[0])<arb(".007")
            print(cutoff,len(real),n,*(r.str(14) for r in rows))


if __name__=="__main__":
    verify()
