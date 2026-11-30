"""连续弧的正质量传播子作为制备：六处一次势驻点所需的传播次数。"""
from pathlib import Path
from runpy import run_path

from flint import arb

ball = run_path(str(Path(__file__).with_name("ch39-four-ball-six-vacuum.py")))
pair, q = ball["pair"],ball["q"]


def verify():
    heights = (1342,36,1138,1649,2183,236)
    rows = pair["matched_rows"](heights,refine=True,radius_text="1e-12")
    forces,slopes = zip(*(ball["radial_force_and_slope"](parts) for _,parts in rows))
    for h,(w,_),a,r in zip(heights,rows,forces,slopes):
        threshold = 3 if h in (2183,236) else 4
        up,lepton = -5/(1+5*w),5/(1-5*w)
        previous_speed = max(-8/(1+4*w),2*(threshold-1)*up,2*(threshold-1)*lepton)
        assert a*previous_speed<r<a*2*threshold*up
        print(h,"逐高度调准势斜率后最少使用的正质量传播子次数",threshold,flush=True)
    # 只使用同一个参考 U 塔时，任意非负预制备动量与次数导致 log(g) 对 x 凸。
    x = [(1+5*w)**2 for w,_ in rows[:3]]
    log_read = [2*a.log() for a in forces[:3]]
    fraction = (x[1]-x[2])/(x[0]-x[2])
    excess = log_read[1]-fraction*log_read[0]-(1-fraction)*log_read[2]
    assert excess>q(".002")
    print("首次三个匹配根违反共用参考上型响应的对数凸条件，超出",excess.str(8),flush=True)


if __name__=="__main__":
    verify()
