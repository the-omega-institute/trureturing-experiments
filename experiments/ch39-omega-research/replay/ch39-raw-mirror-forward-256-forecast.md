# 第 131073–131328 枚的原始镜像盲预测

这是高度预报的第一阶段封存。起点取大于 100000 的最小二幂 \(2^{17}=131072\) 的下一号，终点含 131328。三个模型对这 256 个编号各出一字。本阶段封存全部 768 字及评分程序。规范闭窗和联合磁标签的读出留给独立发布后的阶段，当前各路均有 256 项待读出。原第 39 章四问仍开放。[原始镜像基准](ch39-raw-mirror-amplitude-gauge-meetings.md) · [上一批 33 枚对照](ch39-raw-mirror-neighboring-zeros-and-primes.md)

本次封存的逐号高度字和评分所用元数据可从 [256 行预测文件](ch39-raw-mirror-forward-256-forecast.json) 取得。

## 高度预测与量化

令 \(\vartheta(t)=\Im\log\Gamma(1/4+it/2)-(t/2)\log\pi\)，取连续的 Riemann–Siegel 相位。三个模型固定为

\[
\begin{aligned}
 \vartheta(g_n)&=(n-\tfrac32)\pi,\qquad g_n\text{ 在上升支},\\
 T&=2^{\lfloor\log_2 g_n\rfloor},\qquad
 Y=\exp\!\left(\frac{\log T}{(\log\log T)^2}\right),\\
 H_n&=g_n+\frac{1}{\vartheta'(g_n)}
       \sum_{p\ {\rm prime},\,p\le Y}\frac{\sin(g_n\log p)}{\sqrt p}.
\end{aligned}
\]

全段 \(T=65536\)，严格有 \(6<Y<7\)，所以 \(H_n\) 只用 \(2,3,5\)。\(\vartheta'(t)=\tfrac12(\Re\psi(1/4+it/2)-\log\pi)\)。[公布的短素数和](ch39-prime-sum-published-height-block.md) · [平滑中点算法](ch39-smooth-count-gauge-control.py)

令 \(G_j\) 为上升支上满足 \(\vartheta(G_j)=j\pi\) 的 Gram 点，\(d_n=(G_{n-1}-G_{n-2})/16\)。第三路采用一次有限整数主和割线

\[
 S(u)=2\sum_{k=1}^{\lfloor\sqrt{u/(2\pi)}\rfloor}
       \frac{\cos(\vartheta(u)-u\log k)}{\sqrt k},
 \qquad
 R_n=g_n-\frac{S(g_n)}
                 {\bigl[S(g_n+d_n)-S(g_n-d_n)\bigr]/(2d_n)}.
\]

三个样点各自确定截断，每处恰有 123 个整数项。分母的绝对值全段严格大于 \(472662/10^6\)。程序采用原有的 `leading` 与 `corrected`，执行一次更新，输出原割线估计。生成时只编译两份固定来源中的 `smooth`、`leading`、`corrected` 函数定义，运行的算术限于相位、Gram 点和有限和。[原一次割线](ch39-first-prime-height-correction.py) · [整数主和的既有高度对照](ch39-catalog-prime-secant-gauge-results.md)

每路连续估计 \(x\) 转成 \(k=\lfloor 2^{40}x+1/2\rfloor\)，半格向上。256 位 Arb 对整个输入包围给出唯一整数 \(k\)。后来读出以 \(k\,2^{-40}\) 为中心，采用半径 \(2^{-41}\) 的闭格，以便同一证书覆盖舍入前的输入与码中心。规范和磁端始终固定实际第 35 枚为一座参考塔。

## 承诺与复算

二进制预报共 6144 字节。每个高度字是八字节无符号大端整数，按编号升序写 \(g,H,R\)，无文件头。JSON 一行，同行的四列为 `[n,g_word,H_word,R_word]`。

| 内容 | SHA-256 |
| --- | --- |
| 768 字二进制预报 | `e83be68fde680514a0a33184e55a1b417071244cdf8469fb3f0661ef26213293` |
| 完整 JSON 预报 | `e12cfc131fed7c84af043fc57d483af2db9971bf6b663bc461ebf2d07383cafc` |
| 预测与评分程序 | `50a8b5b2ab39aea6d2bcc065f0e60ade6ec3f18d0dc173a56d829cd6c08f05b7` |

在公开实验的 `replay` 目录运行，环境为 Python 3.12.13、python-flint 0.9.0 和 FLINT 3.6.0，单线程。

~~~sh
python3 -B ch39-raw-mirror-forward-256-forecast.py forecast > forecast.json
python3 -B ch39-raw-mirror-forward-256-forecast.py forecast --binary > height-words.u64be
sha256sum forecast.json height-words.u64be
~~~

384 位重跑得到相同的 6144 字节。独立复算对全部中点及 Gram 点做相位异号和正导数检验，经素因数分解重建各 \(\log k\)，再用精确半格逐字核对。受限复算只打开上述两份公式源码，阻断 Arb/Acb 的零点、计数及 zeta 接口，全部成功。合成样例核对了评分程序的整数误差、混淆计数、位图和未决分母。一字篡改的预报以退出码 2 被拒绝。[复算及评分程序](ch39-raw-mirror-forward-256-forecast.py)

## 发布后的闭窗读出和评分

独立发布席先重跑生成器，将这两个源码文件在公开实验仓固定到同一提交 SHA，核对两个预报摘要，再进入揭晓。以原始镜像功率基准 `b50192c213f2c32407f346ef058373eb3522fc81` 为准，采用十九站壳、十二座同谱目标塔、实际第 35 枚参考塔和五荷 \((1,-4,6,2,-3)\)。平方规范钟保留原始镜像透射幅度，九味反馈固定 \(t=1\)。规范窗为

\[
 W=[-9/20,-2/5]\times[12\log10,13\log10],\qquad
 L=\log(Q/(1000\,\mathrm{GeV})).
\]

对每个目标高度闭格，沿用原始镜像弧铅笔惯性夹逼和整窗参数像。整个闭格在 \(W\) 内无根记 `window=0`，整个闭格有共同根记 `window=1`，证书未闭合记 `null`。有根后使用一次原钟、原格步、闭合第五链、绕数 1 与 Wilson 质量 \(139/40\) 认证单位荷磁核。闭格内核可逆且净指标为 \(+3\) 记 `joint=1`，规范排除或磁端有证书排除所需条件记 `joint=0`。其余记 `null`。真值侧先独立认证编号和高度，确认实际高度包在相同定义的闭格，再应用相同读出规则。[原始镜像整窗证书](ch39-raw-mirror-amplitude-gauge-meetings.py) · [规范与磁读出入口](ch39-raw-mirror-neighboring-zeros-and-primes.py) · [单位荷磁核证书](ch39-free-reference-candidate-magnetic-index.py)

评分程序读取显式 JSON 输入，真值的出处和证书由揭晓工具提供。两个输入都带 `baseline`、`reference`、`feedback`、`fraction_bits`，取值与 `forecast.json` 相同。每份输入均列出完整的升序编号，标签取 `0`、`1` 或 `null`。

| 输入 | `format` | `rows` 每行 | 其余字段 |
| --- | --- | --- | --- |
| `truth.json` | `ch39-raw-mirror-forward-256/truth-v1` | `[n,actual_word,window,joint]` | |
| `readout.json` | `ch39-raw-mirror-forward-256/readout-v1` | `[n,[g_window,g_joint],[H_window,H_joint],[R_window,R_joint]]` | `models=["g","H","R"]` 和预报的 `words_sha256` |

~~~sh
python3 -B ch39-raw-mirror-forward-256-forecast.py score forecast.json truth.json --readout readout.json > scores.json
~~~

可省略 `--readout readout.json` 来输出纯高度评分。绝对误差和除以 \(256\cdot 2^{40}\) 得平均绝对误差，平方误差和除以 \(256\cdot 2^{80}\) 得均方误差。报告还给出舍入前均方误差的上下界，逐项由码差 \(e\) 的 \([\max(0,e-1),e+1]\) 推出。逐号胜负按整数绝对误差比较。窗口和联合标签各有四项混淆计数，分母为双方均判定的编号数，任一侧未决另计。每张位图长 32 字节，按十六进制输出。首字节的最高位对应 131073。`positive` 标阳性，`decided` 标已判定，二者合用即可读出阴性和未决。
