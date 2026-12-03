# 二次整数代数中的等作用与异号指标

沿用原实验的取向、度量 $G_0=I_4-J_4/5$、五条线通量及权重 $(66,26,17,66,66)$。书面推导以 $S=\sqrt5\star_{G_0}$ 变换整通量，并给出 $S^2=5\operatorname{id}$。有限核验以这个关系和由几何得到的两个线性读出为输入。[原实验、几何推导与精确证书](https://github.com/the-omega-institute/trureturing-experiments/blob/72915bf0ecf7429f6e0a08ac22f38b0f62cb8ee4/experiments/ch39-omega-research/replay/ch39-equal-action-opposite-indices.md)

在 `Omega.IntQuadPoly 0 5` 中取 $\alpha=(0,1)$。库的 `QuadPoly.square Omega.intRing` 给出 $\alpha^2=(5,0)$ 及 $(a+b\alpha)^2=(a^2+5b^2,2ab)$。记平方坐标为 $(x,y)$，则指标读出为 $I=3x+21y$，加权作用读出为 $E=1290x+510y$。$E$ 是提去曲率因子后的常密度，以归一 Haar 测度积分。该模型的几何总作用为 $(2\pi)^2E/\sqrt5$。

置 $c=1+2M$、$t=M$，取 $(a_+,b_+)=(c+17t,-43t)$、$(a_-,b_-)=(c-17t,43t)$。展开 $E$ 时，交叉项的系数为 $2\cdot1290\cdot17-2\cdot510\cdot43=0$，故两边都等于 $1290c^2+11553240t^2$。代入下表的两个正模数，得到异号指标。所有表值都在整系数代数中核对。

| $M=2Q^2$ | $(a,b)$ | 平方坐标 $(x,y)$ | 指标 $I$ | 加权作用 $E$ |
| ---: | ---: | ---: | ---: | ---: |
| 338 | $(6423,-14534)$ | $(1097440709,-186703764)$ | $-628456917$ | $1320479594970$ |
| 338 | $(-5069,14534)$ | $(1081880541,-147345692)$ | $151382091$ | $1320479594970$ |
| 1352 | $(25689,-58136)$ | $(17558897201,-2986911408)$ | $-10048447965$ | $21127652571210$ |
| 1352 | $(-20279,58136)$ | $(17310210321,-2357879888)$ | $2415153315$ | $21127652571210$ |

Lean 内核检查一般平方坐标、线性读出复合，以及 $Q=13$（原生格）与 $Q=26$（原生格和半格）的两组见证。每组检查 $M=2Q^2$、$a\equiv1$、$b\equiv0\pmod M$、平方坐标、共同 $E$ 及严格异号的 $I$。原实验的书面论证负责把同余转为包含绕行的格边输运相等，把 $I$ 识别为普通连续 Dirac 指标，并建立加权 Yang–Mills 作用与联络、固定路径度量的驻定性。几何构造的量词是每个给定有限标记格细化可各自选取见证。这里的内核证书覆盖上面两组整系数实例。[Lean 源码](Ch39EqualActionOmega.lean)

## 复算

在 `replay/` 或下载包解出的目录用 Bash 或 Zsh 执行。需要 Python 3.9+ 和已安装的 `leanprover/lean4:v4.35.0`。依赖取自 `trureturing` 提交 `435664eda84384ebf36d9e99234ad07da3637bd8` 的清单，固定 OmegaMath 提交为 `c64650600c048fead65474535c97ea3586d63c28`。[依赖清单](https://github.com/the-omega-institute/trureturing/blob/435664eda84384ebf36d9e99234ad07da3637bd8/lake-manifest.json) · [二次整数代数源码](https://github.com/the-omega-institute/omegamath/blob/c64650600c048fead65474535c97ea3586d63c28/src/OmegaMath/Algebra/QuadraticExt/Basic.lean)

```sh
set -o pipefail
scratch=$(mktemp -d)
mkdir "$scratch/omega"
curl -fsSL https://codeload.github.com/the-omega-institute/omegamath/tar.gz/c64650600c048fead65474535c97ea3586d63c28 \
  | tar -xz --strip-components=1 -C "$scratch/omega"
python3 -B replay-ch39-equal-action-omega.py "$scratch/omega" "$scratch/olean"
```

复算脚本按 Lean 报告的导入关系串行从源码编译 34 个 Omega 模块，工具链的 Init 模块使用该版本自带产物。用 `prelude` 和显式 Omega 导入核验实验源码。退出码应为 0，五条 `#print axioms` 应各报告 `does not depend on any axioms`。[复算脚本](replay-ch39-equal-action-omega.py)
