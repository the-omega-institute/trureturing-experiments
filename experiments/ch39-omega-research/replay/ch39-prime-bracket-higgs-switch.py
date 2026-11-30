"""用八分之一宽的有理高度格和有限素数相位选定第10995枚背景的物质波。"""
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx

root = Path(__file__).resolve().parent


def verify():
    ordinal = 10995
    hardy = run_path(str(root / "ch39-prime-hardy-gram-gauge.py"))
    lookup = acb.zeta_zero
    def prior_only(n):
        if n >= 10000:
            raise AssertionError("目标零点纵坐标必须来自变号与端点计数")
        return lookup(n)
    with patch.object(acb, "zeta_zero", prior_only), patch.object(
        acb, "zeta_zeros", side_effect=AssertionError("本检验不读取目标高度表")
    ):
        crossing = run_path(str(root / "ch39-thirteen-higgs-first-clock-crossing.py"))
        ctx.prec = 192
        smooth = crossing["regge"]["smooth"](ordinal)
        middle = int((8*smooth).floor().unique_fmpz())
        endpoints = [arb(k)/8 for k in range(middle-8, middle+10)]
        matches = []
        # 先用算术端确定变号，再只对变号格的端点作编号认证。
        signs = [hardy["sign"](t) for t in endpoints]
        for j, (s1, s2) in enumerate(zip(signs, signs[1:])):
            if s1 == s2:
                continue
            l, r = endpoints[j:j+2]
            if l.zeta_nzeros().unique_fmpz()==ordinal-1 and r.zeta_nzeros().unique_fmpz()==ordinal:
                matches.append((l,r))
        assert len(matches)==1
        l, r = matches[0]
        peak_switch = crossing["verify"](lower_endpoint=l)
        assert l == arb(85774)/8 and r-l == arb(1)/8 and r < peak_switch < smooth
        print("有限和素数数目与截止",len(hardy["logs"]),hardy["N"])
        print("有理端点、Hardy符号值、零点计数",l,r,
              hardy["hardy"](l).str(13),hardy["hardy"](r).str(13),ordinal-1,ordinal)
        print("整个变号格领先交叉点的高度裕量", (peak_switch-r).str(13))


if __name__ == "__main__":
    verify()
