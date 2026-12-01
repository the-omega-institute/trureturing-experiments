# 完整九味反馈下前 77,152 枚零点的磁净三候选

在十九站连续弧、十二座同谱目标塔和一座自由参考塔的模型中，固定 1 TeV 处的九味轻汤川输入，将规范流中的反馈强度取为一。允许参考双角遍历整个环面，允许两个规范参数遍历原闭窗。前 77,152 枚正零点中，要求三支逆耦合在闭窗相等，并要求目标的完整单位荷 Wilson 核可逆且指数为 $+3$，下列必要条件共排除 **76,865 枚**。余下 **287 枚**均已证磁净三。名单给出需进一步判定的反馈规范方程目标。面积上界与这份有限编号名单分别来自连续角覆盖和逐号计数。[反馈规范方程与闭参数窗](ch39-light-yukawa-global-cover.md) · [原质量 $139/40$ 的完整磁核](ch39-free-reference-candidate-magnetic-index.md)

| 所用判据 | 本步排除 | 尚余原编号 |
|---|---:|---:|
| $213/4096$ 的全参考目标角罩 | 73,090 | 4,062 |
| 原磁证书中 14,400 个指数零的 $512$ 网格闭格 | 3,298 | 764 |
| 在已有 3,625 行磁表中查到的 762 枚，287 枚指数为 $+3$ | 475 | 289 |
| 对余下两个编号补算完整磁核，均得指数零 | 2 | **287** |

第 15,367、59,480 枚在整个认证高度区间上的 Schur 负正惯性均为 $(518,518)$。两枚的 Schur 谱隙均严格大于 $0.09$，完整核谱隙均严格大于 $2239870/10^{12}$。程序以同一组自由 Fourier 数据和每个目标自己的区间角重新调用原完整磁核证书。磁核计算得到的浮点本征向量用作试探子空间，正负符号由原球算术合同认证。[Schur 惯性与谱隙推导](ch39-free-reference-candidate-magnetic-index.md) · [全表复核](ch39-full-candidate-magnetic-audit.md)

余下原编号的首五项为 94、1,546、1,702、1,809、1,859，末五项为 76,129、76,539、76,784、76,785、76,951。程序将升序全表写入输出 JSON 的 `candidate_numbers`。

## 闭区间与环面接缝

原反馈证书用 $1/1024$ 周为单位，代表半环内余下 426 个边长为 8 的闭格。同时反转目标与参考角保持规范谱，目标格 $(i,j,8)$ 对应另一半中的 $(1016-i,1016-j,8)$。自由参考角已在上游证书中全称量化。将目标余格及反号格放在每周 128 格的网格上，恰有 852 格。已证磁净零的闭格取自 90 个母盒、原点盒及其反号像，程序验证其在每周 512 格的网格上共有 14,400 个不同坐标。[全角罩及参数传递](ch39-light-yukawa-global-cover.md) · [旧磁盒及周期边界](ch39-free-torus-magnetic-cover.md)

对正零点的整数高度码 $q$，高度属于 $[(2q-1)/2^{81},(2q+1)/2^{81}]$。记 $\theta_d=\arccos(1-d/1734)$，两条斜率是 $s_d=(\theta_d-\theta_{244})/(2\pi)$，其中 $d=724,804$。既有整数半角证书求出 $p_d=\lfloor 2^{96}s_d\rfloor$。高度与斜率均为正，缩放后的角坐标 $512\gamma s_d$ 包含在闭区间

$$
[L/D,H/D],\qquad
D=2^{177},\quad L=512(2q-1)p_d,\quad H=512(2q+1)(p_d+1).
$$

先在实线上取 $k=\lfloor L/D\rfloor$，逐项验证 $kD<L\le H<(k+1)D$，再将 $k$ 对 512 取模。同一个 512 格全落在一个反馈粗格中，因此这次核对也覆盖 128 格边界和周期接缝。程序遇到触及格界的高度区间会报告编号和钟弦。全目录两坐标合计检查 154,304 个闭区间。最小格界余量出现在第 43,883 枚的 804 钟。按单个 512 格的宽度为单位，向下舍入到 $10^{-12}$ 后仍有 $6876600/10^{12}$。[两份高度数据和整数钟](ch39-free-reference-real-zero-candidates.md)

旧 3,625 行磁表的取样范围由原候选清单固定。此处对 764 个编号按原编号连接，采用其中每一项的完整核指数。表外两枚由同一磁核程序补算。生成这份离散名单所用的三个判据是反馈角罩、旧净零闭格和实际目标的磁证书。[原始逐项证书](ch39-free-reference-candidate-magnetic-index.py) · [本次目录程序](ch39-full-feedback-magnetic-catalog.py)

## 复算与摘要

在含本页程序的公开复算包解压目录运行，使用 Python 3.12、NumPy 2.5.4、python-flint 0.9.0 与 FLINT 3.6.0。反馈全角罩程序及其依赖来自提交 `89e98bc888617ca8ccbb75a67b7d8b3e16333d89`。已有相同的旧候选清单和磁审计时，可将它们直接用作末条命令的输入。原 3,625 行亦可按磁表说明分块重放。[89e98bc8 反馈罩源码](https://github.com/the-omega-institute/trureturing-experiments/blob/89e98bc888617ca8ccbb75a67b7d8b3e16333d89/experiments/ch39-omega-research/replay/ch39-light-yukawa-global-cover.py) · [磁表复算入口](ch39-full-candidate-magnetic-audit.md)

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B ch39-light-yukawa-global-cover.py --target-budget 1664 --reference-budget 192 > feedback.out
python3 -B ch39-free-reference-chiral-gauge.py --part cover --size 512 --cells > old-cover.out
python3 -B ch39-free-reference-real-zero-candidates.py old-cover.out --extend --indices > candidates.json
python3 -B ch39-free-reference-candidate-magnetic-index.py candidates.json --first 1 --last 3625 > magnetic.jsonl
python3 -B ch39-full-candidate-magnetic-audit.py candidates.json magnetic.jsonl > magnetic-audit.json
python3 -B ch39-full-feedback-magnetic-catalog.py feedback.out candidates.json magnetic-audit.json > catalog.json
~~~

默认由 Arb 再取第 72,153 至 77,152 枚的高度，核对两端计数后生成第二份整数表。已有同一份认证表时，可在末条命令加 `--extension extension.u96be`。每个高度用大端 12 字节记录。默认重新生成接续表及读取已认证接续表的整套目录复算都以 0 退出，两次标准输出逐字节一致。程序从固定上游证书读取原始输入并核对 SHA-256。输出的 `source_sha256` 列出用于计算角、重建磁盒及补算磁核的源文件摘要。

| 输入或结果 | SHA-256 |
|---|---|
| 完整反馈角罩标准输出 | `da7fae095b0bda2201857d27ba074edabdf1e8569f2ffe07358aa34818156929` |
| 第 1 至 72,152 枚的原始高度表 | `73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef` |
| 接续 5,000 枚的原始高度表 | `845ab8056696d8f11d5fdd8d7128e34f872135925b8698263e564eb612ccf15b` |
| 旧候选清单原始文件 | `bb37365629841148e8c177eace2554afc9d66b776734ae388a9e819d4d9151aa` |
| 3,625 行磁审计的汇总 JSON 原始文件 | `cab0d01011dd64ed986675f4b88b5497ac33432462014058f3c03e2769e4ccfd` |
| 反馈罩内 4,062 个编号 | `29354e1ac8ac164b3ff0d534d462494ce823e01b0be91336e7785dcb3dcd8c24` |
| 扣除旧净零格后的 764 个编号 | `15cc6f9fd0593b1120500bd3dc2828c07a5729a80836dfc9de059a398698d0c5` |
| 磁净三的 287 个候选编号 | `8da3530a951e85fd61b56956894dc7da0a2ef2549332725d2a32d536b2c32792` |

三个编号摘要均对升序数组的紧凑 ASCII JSON 求值，末尾无换行。此次复算程序的 SHA-256 为 `f3358aa7a7b705e227a362493c2e4a26e4b24c557b23270eda99de6df4f6aaa0`。原始标准输出含末尾换行的 SHA-256 为 `712e6246439f81da7b49aecdd7735c9bbdbc2971c4a58a7cec6c47d92236914a`。
