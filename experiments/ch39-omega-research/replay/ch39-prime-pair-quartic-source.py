"""共同时间窗下旋转不变的两振幅乘积干涉，对十一处平方谱力作正权插值。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

waves = run_path(str(Path(__file__).with_name("ch39-prime-cubic-coordinate-waves.py")))
joint,inv = waves["joint"],waves["inv"]
recipes = ((1,6,3,3,0),(0,4,5,7,6),(1,3,8,8,3),(1,8,5,6,1),(2,7,4,8,1),
           (1,8,5,6,7),(1,1,4,6,1),(1,2,3,7,1),(1,2,3,7,3),(1,3,2,6,5),(0,6,1,8,3))


def modes():
    model = inv["pair"]["charged"]["equal"]["shell"]()[0]
    tag = {pow(2,k,13):k%3 for k in range(12)}
    channels = [(tag[n%13],gap) for axis in inv["band_table"](model) for band in axis
                for n,(gap,b) in band.items()]
    result = []
    for a,b,c,d,k in recipes:
        assert (channels[a][0]+channels[b][0]-channels[c][0]-channels[d][0])%3==0
        gap = channels[a][1]+channels[b][1]-channels[c][1]-channels[d][1]
        result.append((gap,waves["window_overlap"](gap),arb.pi()*k/4))
    return result


def readout(h,terms):
    T = acb.zeta_zero(h).imag
    return [1+overlap*(gap*T+angle).cos() for gap,overlap,angle in terms]


def fit():
    terms = modes()
    heights = joint["heights"]
    ratios = joint["gw"]["returns"]["expected_ratios"]
    target = arb_mat([[1/arb(ratios[h][1],arb(".000001"))**2 if h in ratios else arb(1)] for h in heights])
    system = arb_mat([readout(h,terms) for h in heights])
    coeff = system.inv()*target
    assert all(x>arb(".0009") for x in coeff.entries())
    return terms,coeff


def verify():
    terms,coeff = fit()
    for h,(lo,hi) in {8359:("1.163","1.166"),8622:("1.061","1.064")}.items():
        gain = (arb_mat([readout(h,terms)])*coeff)[0,0]
        assert arb(lo)<gain<arb(hi)
        print(h,"冻结的四次干涉源倍率",gain.str(7))
    print("十一处均正权精确可达，最小权",min(x.lower() for x in coeff.entries()).str(7))


if __name__ == "__main__":
    verify()
