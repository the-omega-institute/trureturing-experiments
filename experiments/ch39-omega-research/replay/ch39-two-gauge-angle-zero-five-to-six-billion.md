# 五十亿至六十亿高度带的两个原 Wilson 选角窗

在 $5\times10^9<\gamma\le6\times10^9$，原温比 $29/21$ 和 $29/15$ 的四个有号闭窗排除了全部 35,444,828 个候选闭高度盒。每个有号窗排除 8,861,207 个盒，实际命中和未决盒各为 0。带内共有 3,276,802,292 个按重数计的正非平凡零点。[分块证书][certificate]

| 原温比 | 负窗分子（闭） | 正窗分子（闭） | 实际命中（负，正） | 未决盒（负，正） |
| --- | --- | --- | --- | --- |
| $29/21$ | $[-6790273,-6790266]$ | $[6790266,6790273]$ | $0,0$ | $0,0$ |
| $29/15$ | $[-2281901,-2281899]$ | $[2281899,2281901]$ | $0,0$ | $0,0$ |

沿用 `d769e74e` 的窗和方向。窗端分母为 $10^{15}$，角单位为周。令 $v=(\arccos(1-804/1734)-\arccos(1-724/1734))/(2\pi)$，剩余角为 $d=k-v\gamma$。闭窗 $[a,b]$ 对应闭高度盒 $[(k-b)/v,(k-a)/v]$。以 $R=6790273/10^{15}$ 包住四窗，Arb 验证 $44306035+R<5\times10^9v<44306036-R$ 及 $53167242+R<6\times10^9v<53167243-R$。因此整个目标高度带对应完整绕数 $44{,}306{,}036$ 至 $53{,}167{,}242$，且每个盒都在目标带内。相邻绕数的宽盒因 $2R<1$ 而分离。[原窗与模型][angles] · [二十亿证书][two]

在两个高度切点 $h$ 分别以精确二进有理数 $h-2^{-72}$、$h$、$h+2^{-72}$ 重算 $N$。两组三值各自相等，为 15,513,490,158 与 18,790,292,450。计数单调性保证切点附近无零点，带内计重编号为 15,513,490,159 至 18,790,292,450。该计数覆盖相邻闭盒间的高度间隙。非零判定只需检查映入四窗的闭盒。另取 29 个段间隙里的整数高度，用相同方法复算计重切点。相邻两段共享一个切点，逐段计重差之和等于全带计重差。[Arb 计数接口][count] · [数值审计][replay]

| 公开证书末高度 | 末绕数 | 计重编号上界 | 累计排除闭盒 |
| --- | ---: | ---: | ---: |
| [二十亿][two] | 17,722,414 | 5,913,731,665 | 70,889,658 |
| [三十亿][three] | 26,583,621 | 9,064,192,826 | 106,334,486 |
| [四十亿][four] | 35,444,828 | 12,268,734,529 | 141,779,314 |
| [五十亿][five] | 44,306,035 | 15,513,490,158 | 177,224,142 |
| 六十亿 | 53,167,242 | 18,790,292,450 | 212,668,970 |

四份公开前证书通过既有结构审计，计重切点与绕数接缝相接。由此得到六十亿连续前缀。与 `d769e74e` 相比，该前缀增加 141,779,312 个排除闭盒与 12,876,560,785 个计重编号。[公开前缀索引][five] · [本段接缝与分块][certificate]

## 运行回执与复算

30 路 sshx runner 使用同一工作树和 30 个互不重叠的闭绕数段。终态回执的生命周期交集为 2026-12-02 18:37:32 至 18:46:48 UTC，共 556 秒。每路均有实际算术检查点。前 28 路完整交付，29 和 30 号载体退出 0，runner 以 `RESULT_MISSING` 退出 1。它们分别留下 2 块和 1 块，归集时分别补算余下 35 块和 36 块，均无命中或未决。证书保存 1,110 个连续块的摘要、初次载体回执及补算范围。556 秒取自 runner 回执区间，数值进程的逐对同刻 PID 记录缺失。[运行账本][certificate]

Python 3、python-flint 0.9.0 和 FLINT 3.6.0 可直接复算。审计检查公开账本中的回执字段与分块覆盖，并重算全带及段间计重切点。直接数值重放先以 Arb 试包含四窗的宽盒，再试各个有号窄盒，必要时将窄盒分成八个闭子盒。严格正的模下界排除整个盒内任何重数的临界线零点。可选的 NumPy 2.5.4 Riemann–Siegel 宽盒筛查附有误差界，无法分离时仍执行 Arb 核验。使用加速方式重放补算块时还核对宽盒分支摘要。省略范围参数会重放整个新增带。[复算源码][replay] · [宽盒筛查][screen] · [复算包][zip]

~~~sh
python3 -B ch39-two-gauge-angle-zero-five-to-six-billion.py --audit-only
python3 -B ch39-two-gauge-angle-zero-five-to-six-billion.py --block 53166781
python3 -B ch39-two-gauge-angle-zero-five-to-six-billion.py --accelerated --block 52592879
~~~

## 与统一问题的关系

冻结的经典 RH 声明把所有非平凡零点定位到临界线。区间计算提供有限高度中的闭盒非零性。选角窗沿用十九点贝伦德壳、$C_3=(7,6,6)$、自旋 $0011$、原五塔和两档共 168 个周期复标量的模型。若原差钟须取实际零点且候选须进入这四窗，六十亿前缀排除该候选。更高高度的首次命中，以及由同一作用产生共同能标、选定温比和稳定真空所需的动力学，仍待确定。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [原角窗][angles] · [费米子相对势][fermion]

[certificate]: ch39-two-gauge-angle-zero-five-to-six-billion.json
[replay]: ch39-two-gauge-angle-zero-five-to-six-billion.py
[screen]: ch39-two-gauge-angle-zero-five-to-six-billion-rs.py
[zip]: ../ch39-omega-math-replay.zip
[count]: https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros
[two]: ch39-two-gauge-angle-zero-two-billion.md
[three]: ch39-two-gauge-angle-zero-three-billion.md
[four]: ch39-two-gauge-angle-zero-three-to-four-billion.md
[five]: ch39-two-gauge-angle-zero-four-to-five-billion.md
[angles]: ch39-berend-c3-minimum-count-temperature.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[fermion]: https://github.com/the-omega-institute/trureturing-experiments/commit/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8
