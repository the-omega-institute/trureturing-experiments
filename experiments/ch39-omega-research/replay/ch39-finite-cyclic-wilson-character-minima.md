# 有限循环素数相位读出的 Wilson 角极小与闭盒延伸

固定 \(\lambda=1/20{,}000{,}000\)，令
\[
H_{K,z}(d)=F_A(d)+\lambda\operatorname{Re}\bigl(z(1-e^{2\pi i d})\bigr),
\qquad z\in\mu_K,
\]
其中 \(d\) 用最近整周代表，\(|d|\le1/2\)。旧全圆证书给出
\(F_A(d)\ge0.0081858d^2\)，而 8c908aef 的有限壳证书在
\(|d|\le93.49\times10^{-9}\) 给出
\[
4.2566196<F_A''(d)<33.888472.
\]
本页的脚本只用有理数与 Machin 公式的交错余项，检查新的有限角筛选。

## 全部正整数 (K)

当 \(K=1\) 时，\(z=1\)，因此角项是
\(\lambda(1-\cos(2\pi d))\ge0\)。旧全圆的严格二次下界使零角是唯一极小。
当 \(K=2\) 时，\(z=-1\) 的角项满足
\[
\lambda(\cos(2\pi d)-1)\ge-2\pi^2\lambda d^2,
\]
且 \(0.0081858-2\pi^2\lambda>0\)。所以这两个扇区仍只在 \(d=0\) 取全局极小。

对每个 \(K\ge3\)，正 \(K\) 边形有一个顶点的相位 \(\phi\) 满足
\(\sin\phi\le-\sqrt3/2\)。在 \(d=0\) 处，
\[
H'_{K,z}(0)=2\pi\lambda\sin\phi<0.
\]
共轭顶点给出相反的分支。用 \(F_A'(0)=0\)、曲率界和 \(|\sin(x+t)-\sin x|\le|t|\)，脚本以严格有理不等式得到
\[
H'_{K,z}(8.0283\times10^{-9})<0,
\qquad
H'_{K,z}(73.805\times10^{-9})>0.
\]
此外 \(H''\ge4.2566196-4\pi^2\lambda>0\) 在该局部区间成立。因此每个非实扇区在正侧有唯一局部极小，共轭扇区在负侧有镜像极小。旧全圆与局部曲率证书把全局极小定位到这个区间，得到
\[
8.0283<10^9|d_{\min}|<73.805,
\]
允许端点按原区间舍入约定外舍入。

## 新的有限尺度闭盒

把 39ca25cd 的全塔闭盒脚本左端从 \(9.27\times10^{-9}\) 扩至
\(8.0283\times10^{-9}\)，右端保留 \(73.82\times10^{-9}\)。该运行将连续角区间细分为 32 个相邻闭盒，覆盖总长度
\(1.315834\times10^{-7}\)。固定顶初值闭带与 1 TeV 规范中心，全部时间步的 Arb 管验证通过。

32 个盒的严格极差下界的最小值为
\[
0.00296406257269546\ldots>0.0029>0.001,
\]
同时逆耦合下界为 \(11.0949848821\ldots>11.09\)。因此把旧
\([9.27,73.82]\times10^{-9}\) 闭盒与本次扩展合并后，所有可能的有限循环非零极小角都满足严格的规范匹配排除 \(\Delta>0.001\)。

完整闭盒来源固定为 `39ca25cd6c502d4e156cbe7e31329e2cdab91486`。原脚本 SHA-256 为 `01a8c59465a1f62edcebd2b2d60af88aed35a6b63481316e7417ae70db591110`，本次只改变左端、闭盒长度断言和报告下界。扩展运行的脚本 SHA-256 为 `51cb2bf72626ed6b5e79baac17ef4b0ad5aae3efbda8be7a7dbbfe4c436d8036`，标准输出 SHA-256 为 `b4539b8848ed0a9d9c176a7e69e9a3d51f3dc184ebcb38301557f9a2522d8e24`。

## 证据边界

冻结 RH 只用于此前实际 ζ 零点高度与双钟读数的算术输入，沿用 OMEGA MATH 的冻结引用和 `GRH.riemannHypothesis` 语义。这里的 (K)-扇区极小与有限闭盒不推出新的 RH 结论，也不把物理角读出机制提升为数学定理。闭盒仍使用固定的物理场表、顶 Yukawa 边界、两圈规范流和给定减除约定。相互作用 Wilson 势、连续背景动力学、半径稳定和完整真空基线仍是模型输入，未由本证书确定。[OMEGA MATH](https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology) · [冻结 RH](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json)

## 复算

```sh
python3 -B -O ch39-finite-cyclic-wilson-character-minima.py
```

要重放全塔闭盒，先从固定提交解包 `experiments/ch39-omega-research/replay`，按上面的左端和阈值修改 `ch39-two-fixed-mass-restoring-band-all-scale.py`，再运行其 Python 3.12 与 `python-flint` 0.9.0 入口。新脚本只校验该运行的 32 个外向舍入结果和本次新增的有理角筛选。
