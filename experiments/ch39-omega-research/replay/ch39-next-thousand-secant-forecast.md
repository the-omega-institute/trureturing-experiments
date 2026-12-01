# 第 72153–73152 枚的两列规范交点预测

原真实高度目录在第 72152 枚结束。本次从紧接的第一个编号开始，连续取 1000 枚，对每枚先用平滑中点和一次割线修正高度分别预测原高能闭窗有无根。下表锁定两列的全部阳性编号，表外编号在相应列预测为无根。[原目录终点](ch39-decoded-catalog-gauge-first-hit-counts.md) · [两种估计的完整历史对照](ch39-catalog-prime-secant-gauge-results.md)

| 目标高度 | 预测有根数 | 全部预测有根的编号 |
| --- | ---: | --- |
| 平滑中点 | 6 | 72361、72439、72527、72682、72770、72848 |
| 有限主和的一次割线 | 8 | 72196、72362、72439、72527、72604、72682、72770、72848 |

两列在 5 个编号同时预测有根，在 991 个编号同时预测无根。仅平滑侧预测有根的编号为 72361。仅修正侧预测有根的编号为 72196、72362、72604。

## 预测输入与闭窗

每次使用第 35 枚**真实**零点处的一份参考塔，以及同一目标高度处的十二份塔。十九站壳、五种荷以及两圈规范流均与原目录相同。阳性表示三支逆耦合在 $-0.45\le w\le-0.40$ 和 $10^{15}\le\mu/{\rm GeV}=1000 e^L\le10^{16}$ 两个闭区间所成的矩形内有唯一共同交点。对每个编号，无根也须覆盖整个矩形。[原规范流与闭窗分类](ch39-charged-unification-decade.py)

平滑高度 $g_n$ 取 $\vartheta(g_n)=(n-\tfrac32)\pi$ 的上升支根。以标准 Gram 点 $G_j$ 定义 $\delta_n=(G_{n-1}-G_{n-2})/16$，用有限 Riemann–Siegel 主和 $H_0$ 取
$$
s_n=\frac{H_0(g_n+\delta_n)-H_0(g_n-\delta_n)}{2\delta_n},\qquad
T_n=g_n-\frac{H_0(g_n)}{s_n}.
$$
每个编号都使用这一步完整位移。三次主和各按其取样点求和，保留全部编号。两个高度分别取最近的 $2^{-80}$ 整数码，并将半码误差带入规范窗计算。原相位盒排除后，平滑和修正两列分别有 56、50 例直接进入同一逐号原窗分类，其余编号由相位盒排除。两列各 1000 个编号均已判定。[先前冻结的一步规则](ch39-first-prime-height-correction.py) · [本次预测入口](ch39-next-thousand-secant-forecast.py)

预测进程从模型载入起限制真实零点接口，只准调用 Arb 的第 35 枚真实零点。该接口共调用 12 次，涉及的真实编号只有 35。其他编号的单点接口、批量零点接口与真实零点计数接口均调用 0 次。程序只读取此 replay 目录内的 Python 源或字节码，运行中未读取该目录内的数据或标签文件。此处的 Gram 点与平滑中点用对数伽马函数计算，可以在没有目标真实高度的条件下取得。

## 验真判据

公开本预测及程序的提交后，另行求出同一 1000 个连续编号的全部真实零点高度，对每枚用同一参考塔、十二份目标塔与完整参数窗重算。有根与无根都是预先锁定的预测。在真实高度分类完成后，对每列分别报告真阳性、漏判、误报、真阴性，并列出所有漏判与误报的编号。对两列之间的变化，分别统计修正挽回的漏判与误报、新增的漏判与误报，并报告误判总数的净变化。不能分类的编号须记为未决。本检验的判断单位是编号，各编号权重相同。

在本目录运行 `python3 -B ch39-next-thousand-secant-forecast.py` 可从规则复算两列。运行 `python3 -B ch39-next-thousand-secant-forecast.py --audit` 可快速核对所列程序摘要与两列位图。每个位图恰为 125 字节，第 72153 枚占首字节最高位。每列高度按编号顺序，将 $2^{80}$ 倍高度舍入为整数后逐项写为 16 字节有符号大端编码，再取 SHA-256。

```json
{
  "inclusive_indices": [
    72153,
    73152
  ],
  "frozen_rule_commit": "fde5aeb8178338ab9c95456ea2e25604fcdafe32",
  "files_sha256": {
    "ch39-next-thousand-secant-forecast.py": "e58333624c6ae4c96a67a0c543a971d09895c981c67c0ee8068ebf2487ecd0ec",
    "ch39-catalog-prime-secant-gauge-count.py": "fed792f756f01a85b9cc3815aa91a20fc61f2eacd7f5e6f4f3e90780f4684da3",
    "ch39-decoded-catalog-gauge-first-hit-census.py": "f9bfcd807be080350c21de1c0fa966981c47bbbd511c42e1d44270e03c4e76dc",
    "ch39-catalog-smooth-gauge-comparison-count.py": "53ccf70a1275b9ff355fb9df88ac678e917709664aea82a3e13aeee1e5e9d5c0",
    "ch39-first-prime-height-correction.py": "80e92d440494fdaf1377f569d57f1977bea40d16054310b8d26746c42cf00719",
    "ch39-continuum-charged-running.py": "889ac1104d17307c8a08b881c291c56a56e04de145b28da9e7d33b2c3f579640",
    "ch39-charged-unification-decade.py": "6369858b23e856626b592c92e98d7ae019f978119477c1f35bd7a8cb186d50d5"
  },
  "forecast": {
    "flint_actual_calls": {
      "acb.zeta_zero(35)": 12,
      "acb.zeta_zero(other)": 0,
      "acb.zeta_zeros": 0,
      "arb.zeta_nzeros": 0
    },
    "secant": {
      "bitmap_sha256": "71721411bc4a2e8331b0fd0c710c74af1b8c8cc0853efe6995007e5061886bb0",
      "full_window_cases": 50,
      "heights_i128be_sha256": "c6a123ceb46bb64dc58b23b80128458cfd9aff781c5dde00e542d705f3721921",
      "hits": [
        72196,
        72362,
        72439,
        72527,
        72604,
        72682,
        72770,
        72848
      ]
    },
    "smooth": {
      "bitmap_sha256": "757cc41632810d0528eac30dd738b3999124eba0e80d45bb9e09a7e77dba4883",
      "full_window_cases": 56,
      "heights_i128be_sha256": "6d99bca28175c8d7e9faebc94a4696ce1b1756a88c0fad22d0590f5e0595436f",
      "hits": [
        72361,
        72439,
        72527,
        72682,
        72770,
        72848
      ]
    }
  }
}
```

