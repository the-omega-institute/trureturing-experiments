"""平均共同的观测高度时，固定读出中的跨素数拍频和十一处的共同源误差。"""
from pathlib import Path
from runpy import run_path

from flint import arb

waves = run_path(str(Path(__file__).with_name("ch39-prime-cubic-coordinate-waves.py")))
joint = waves["joint"]


def verify():
    ratios = joint["gw"]["returns"]["expected_ratios"]
    heights = joint["heights"]
    rates = {h:arb(ratios[h][1],arb(".000001"))**2 if h in ratios else arb(1) for h in heights}
    upper = (1-rates[5457])/(1+rates[5457])
    assert arb(".09010") < upper < arb(".09012")
    peaks = {h:[] for h in ratios}
    for perm,totals,_ in waves["spectra_at"](heights,shared_character=True,common_window=True):
        is_even = (sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])%2 == 0)
        witness = 2183 if is_even else 236
        lower = min((a/(rates[5457]*b)).lower() for a,b in zip(totals[witness],totals[5457]))
        assert (lower-1)/(lower+1)>arb(".09010")
        for h in peaks:
            ratio = [a/b for a,b in zip(totals[h],totals[36])]
            if not is_even:
                assert all(ratio[0]>z for z in ratio[1:])
            peaks[h].extend(ratio)
        # 全部十九层相加等于入射范数，无论高度如何，恒等读数都给常量上界。
        level = totals[36][-1]
        assert all((v[-1]/level).contains(1) and abs(v[-1]/level-1)<arb("1e-30")
                   for v in totals.values())
    for h,expected in zip(peaks,("1.60611","2.2884","1.46304")):
        maximum = max(v.lower() for v in peaks[h]).union(max(v.upper() for v in peaks[h]))
        assert abs(maximum-arb(expected))<arb(".0001") and maximum>1/rates[h]
        print(h,"共同高度平滑后前缀的最高倍率",maximum.str(8))
    print("十一处共同非负非增谱权的最优最坏平方误差在 9.010% 与 9.012% 之间")


if __name__ == "__main__":
    verify()
