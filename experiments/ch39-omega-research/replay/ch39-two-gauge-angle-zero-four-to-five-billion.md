# 四十亿至五十亿高度带的两个原 Wilson 选角窗

在 $4\times10^9<\gamma\le5\times10^9$，原温比 $29/21$ 和 $29/15$ 的四个有号闭窗排除了全部 35,444,828 个候选闭高度盒。覆盖带内 3,244,755,629 个按重数计的正非平凡零点，实际命中为 0，未决盒为 0。接续公开的两段证书及 `d769e74e`，从零到五十亿高度共排除 177,224,142 个闭高度盒，涵盖前 15,513,490,158 个计重编号。[本段证书][certificate] · [二十亿][two] · [三十亿][three] · [四十亿][four]

| 原温比 | 负窗分子（闭） | 正窗分子（闭） | 实际命中（负，正） |
| --- | --- | --- | --- |
| $29/21$ | $[-6790273,-6790266]$ | $[6790266,6790273]$ | $0,0$ |
| $29/15$ | $[-2281901,-2281899]$ | $[2281899,2281901]$ | $0,0$ |

窗端分母为 $10^{15}$，角单位为周。令 $v=(\arccos(1-804/1734)-\arccos(1-724/1734))/(2\pi)>0$，剩余角为 $d=k-v\gamma$。闭窗 $[a,b]$ 的逆像是 $[(k-b)/v,(k-a)/v]$，包含两端。取 $R=6790273/10^{15}$。Arb 向外舍入验证 $35444828+R<4\times10^9v<35444829-R$ 及 $44306035+R<5\times10^9v<44306036-R$。因 $2R<1$，相邻绕数的宽盒分离。完整绕数范围为 35,444,829 至 44,306,035，共 8,861,207 个。第 $s$ 段的闭整数界为 $[A+\lfloor(s-1)L/30\rfloor,A+\lfloor sL/30\rfloor-1]$，其中 $A=35444829$、$L=8861207$。[原角窗与模型][angles] · [本段证书][certificate]

在每个高度切点 $h$，三个精确探针 $h-2^{-72}$、$h$、$h+2^{-72}$ 分别给出相同的全临界带计数 $N$。单调性保证切点附近无零点。$N(4\times10^9)=12{,}268{,}734{,}529$，$N(5\times10^9)=15{,}513{,}490{,}158$，目标编号为 12,268,734,530 至 15,513,490,158。与 `d769e74e` 相比，公开链增补 106,334,484 个闭高度盒和 9,599,758,493 个计重编号。三十亿和四十亿接缝的末绕数分别为 26,583,621 和 35,444,828。[Arb 计数][count] · [二十亿][two] · [三十亿][three] · [四十亿][four]

~~~
原温比及闭角窗
      │ d = k − vγ
      ▼
(4×10⁹, 5×10⁹] ── 30 段、1,110 块 ── 35,444,828 个非零闭盒
      │ 4×10⁹ 接缝 N = 12,268,734,529              │
已公开的连续前缀 ────────────────────────────────┤
冻结 RH ── 全部非平凡零点的临界线定位 ──────────┘
~~~

## 原回执与复算

30 条独立 sshx runner 终态均为 COMPLETE，载体和 runner 均退出 0。它们在同一工作树的回执时间交集为 2026-12-02 18:30:28 至 18:39:54 UTC，共 566 秒。每条均有独立的实际绕数数值产物。时间交集取自载体生命周期，数值证据取自 30 份匹配汇总的证书及 1,110 个连续检查点。机器证书保留每段源码和数值文件的 SHA-256、每块原文件和轨迹摘要，以及 runner 状态与结果摘要。各原轨迹编码和数值路线可不同，包含直接 Arb 区间计算及带定向余项的 Hardy 函数包络。窄盒未能一次分离时，使用闭子盒覆盖。弃权、漏段、实零点见证、未决盒均为 0。[分块证书与终态][certificate]

Python 3.12、python-flint 0.9.0、FLINT 3.6.0。在复算包根目录运行。审计重算切点，核对公开前缀衔接和本段分块。数值重放复用公开的直接 Arb 核，先测包含四窗的宽盒，再测四个有号窄盒，必要时在 224 位下测八个闭子盒。返回严格正的模下界时，整盒任何重数的临界线零点均被排除。省略参数会重放整个新增带。[复算源码][replay] · [复算包][zip]

~~~sh
python3 -B ch39-two-gauge-angle-zero-four-to-five-billion.py --audit-only
python3 -B ch39-two-gauge-angle-zero-four-to-five-billion.py --block 44305574
python3 -B ch39-two-gauge-angle-zero-four-to-five-billion.py --segment 11
~~~

## 统一问题的输入范围

冻结的经典 RH 断言将全部非平凡零点定位到临界线，闭盒的有限非零性由区间计算给出。原窗依赖十九点贝伦德壳、$C_3=(7,6,6)$、自旋 $0011$、原五塔、两档共 168 个周期复标量和指定质量比。若原差钟所用编号必须是实际零点，且候选落在这四窗内，五十亿前缀排除此候选，连同额外首钟或素数门限制下的子集。更高高度的首个窄窗命中尚待确定。选择哪一温比，以及如何由同一作用给出共同能标、角和稳定真空，仍需独立的动力学输入。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [原角窗][angles] · [费米子相对势][fermion]

[certificate]: ch39-two-gauge-angle-zero-four-to-five-billion.json
[replay]: ch39-two-gauge-angle-zero-four-to-five-billion.py
[zip]: ../ch39-omega-math-replay.zip
[angles]: ch39-berend-c3-minimum-count-temperature.md
[count]: https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros
[two]: https://github.com/the-omega-institute/trureturing-experiments/blob/d769e74ed4f6eb29da9813065f3da4a2ac2e2a1a/experiments/ch39-omega-research/replay/ch39-two-gauge-angle-zero-two-billion.md
[three]: https://github.com/the-omega-institute/trureturing-experiments/blob/9e9bed3fea539d406020a3e185764a9261cd6012/experiments/ch39-omega-research/replay/ch39-two-gauge-angle-zero-three-billion.md
[four]: https://github.com/the-omega-institute/trureturing-experiments/blob/ef3417c2b5bd10b15e01c66dee00bbbc7bd18170/experiments/ch39-omega-research/replay/ch39-two-gauge-angle-zero-three-to-four-billion.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/commit/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8
