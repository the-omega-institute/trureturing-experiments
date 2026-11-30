"""保持前六处严格局部稳定时，第七处所容许的十二站正源读数。"""
from pathlib import Path
from runpy import run_path

from flint import arb_mat, fmpq

source = run_path(str(Path(__file__).with_name("ch39-four-resolvent-site-source.py")))


def verify():
    heights = (1342,36,1138,1649,2183,236,3539)
    scales = (49600,51442,54132,58783,66424,78125,81357)
    _,_,_,response,target = source["source_system"](heights,scales)
    for speed_ratio in (fmpq(3,4),fmpq(5,2)):
        rhs = arb_mat(target)
        rhs[6,0] *= speed_ratio**2
        weights = response.solve(rhs)
        assert all(t>0 for t in weights.entries()), weights
        print("第3539枚速度与谱力之比",speed_ratio,"六处既有正曲率的共同正源已包围",flush=True)


if __name__=="__main__":
    verify()
