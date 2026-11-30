"""共同高度平滑与任意独立静态谱权。十一处匹配的正锥证书。"""
from pathlib import Path
from runpy import run_path

from flint import arb

waves = run_path(str(Path(__file__).with_name("ch39-prime-cubic-coordinate-waves.py")))
primal = ({4:700675629,5:21275277,6:222752497,7:113244758,18:23596763},
          {1:7064729,4:320411799,5:29593472,6:251336403,7:467376539})
dual = ({36:-102196415,2183:-181074147,236:-36921567,3539:-139034626,5457:460773818,6447:79999428},
        {36:-191015061,1138:-192255200,2183:-57025262,236:-21812766,5457:406428838,6447:131462873})


def verify():
    joint = waves["joint"]
    ratios = joint["gw"]["returns"]["expected_ratios"]
    heights = joint["heights"]
    for perm,_,layers in waves["spectra_at"](heights,shared_character=True,common_window=True):
        parity = sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])%2
        y = [dual[parity].get(h,0)-500 for h in heights]
        readings = []
        for h in heights:
            rate = arb(ratios[h][1],arb(".000001"))**2 if h in ratios else arb(1)
            readings.append([rate*v/base for v,base in zip(layers[h],layers[36])])
        for col in zip(*readings):
            assert sum(w*x for w,x in zip(y,col))<0
        lower = arb(sum(y))/sum(map(abs,y))
        upper = max(abs(sum(v*row[j-1] for j,v in primal[parity].items())/10**9-1).upper()
                    for row in readings)
        lo,hi = (".07577",".07579") if parity else (".08153",".08156")
        assert arb(lo)<lower<upper<arb(hi)
        print(perm,"全静态正读数最优最坏误差的下、上界",lower.str(8),upper.str(8))


if __name__ == "__main__":
    verify()
