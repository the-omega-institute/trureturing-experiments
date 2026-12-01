# 从零到完整轻汤川反馈的全角闭覆盖与实际零点筛查

沿用十九站连续弧十三塔模型。十二座目标塔共用双角 $x$，第十三座参考塔的双角 $y$ 独立取值。两组角各遍历 $\mathbb T^2$，角以整圈为单位。质量分裂和运行尺度取原闭窗
$$
D=[-9/20,-2/5]\times[12\log 10,13\log 10],\qquad Q=1000e^L\,\mathrm{GeV}.
$$
强度 $t$ 在 $[0,1]$ 内取值，乘在规范两圈方程的轻汤川反馈项上。九味沿各自强度的规范轨道运行。源值、CKM、五荷九层及阈值沿用原模型。磁条件为 $13^4$ 周期格、严格闭合第五链、质量 $139/40$ 的单位荷完整 Wilson 核可逆且净指数 $+3$。原书四问仍开放。 [模型和强度处方](ch39-light-yukawa-full-magnetic-rectangles.md) · [完整磁核](ch39-free-torus-magnetic-cover.md) · [原四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 全域参数条带和必要根像

记 $A_i=4\pi/g_i^2$，用两行 $U=((115,-333,218)/128,(0,-1,1))$ 读取三支之差。归一化差 $Z^{(t)}$ 满足
$$
A^{(t)}=A^{(0)}+tZ^{(t)},\qquad
(Z_i^{(t)})'=\sum_j M_{ij}\frac{Z_j^{(t)}}{A_j^{(0)}(A_j^{(0)}+tZ_j^{(t)})}
+\frac{(D_Y\tau^{(t)})_i}{32\pi^3},\qquad Z^{(t)}(0)=0.
$$
方程在 $t=0$ 亦可积分。在全目标谱、全参考谱和 $D$ 的四个闭参数子窗上，前段和末段各用 512 步积分，包围三支轨道及有符号投影 $UZ^{(t)}$。对每个子窗的投影包围乘上强度区间，再取四窗的共同包围 $H\supset tUZ^{(t)}$。两条 $H$ 的闭包围为 $[-40236829616,50935847849]/10^{12}$ 与 $[-13748417201,19994845964]/10^{12}$。角罩重放的全域与局部流管均给出 $A_i^{(0)},A_i^{(t)}\ge3388404186840/10^{12}$。

把 $D$ 每边等分成八段。对每个闭参数格 $B$，由原补偿恒等式写 $UA^{(0)}=K_B+12S(x)+S(y)$，得全强度条带
$$
S(x)\in (-K_B-S(\mathbb T^2)-H)/12.
$$
目标闭格与每一个条带至少有一行严格分离时才可删除。代表半环由两个边长半周的闭方块开始。第一次参数收缩从整个 $D$ 开始。对当前闭盒 $E$、锚点 $m$ 和可逆矩阵 $C$，任何规范根都满足
$$
p\in E\cap\left[m-CUA^{(0)}(m)+(I-CJ^0(E))(E-m)-tCUZ^{(t)}(E)\right].
$$
$J^0$ 包围纯规范均值雅可比。全参考角阶段用共同投影包围末项，局部参考角阶段用目标和参考各自的闭谱表直接积分这两条有符号行。严格坐标分离才排除路径。交集沿子格传递。参考角从全环面开始，两个目标代表闭方块用 $(x,y)\mapsto(-x,-y)$ 覆盖另一侧。相位共轭保持各荷谱、方程和磁指数。程序按整数 Morton 区间重验目标与每个参考分割。共享边、周期接缝、参数窗边界和强度端点均由闭盒覆盖。 [补偿投影和 1664/192 调度](ch39-light-yukawa-global-cover.md) · [归一化积分](ch39-light-yukawa-full-magnetic-rectangles.py)

在单个闭强度段 $[0,1]$、1664 个目标格和 192 个参考子格的预算下，代表半环保留 431 个目标闭格和 572 个角对分支。目标角在任意强度、参考角和参数下可能有根的并集面积至多 $431/8192=5.26123046875\%$。对每个强度，目标与参考的乘积 Haar 测度也至多 $431/8192$。面积取整片余格的闭包面积。同一程序可用 `--strength-parts` 将强度再作等分闭覆盖并输出各段及联合上界。

与独立磁净零、净二闭盒及六个全强度反馈排除矩形相交后，仍可能联合命中的目标角面积至多 $5098677/536870912$，约 $0.949703\%$。在分母 32768 的格上，程序将候选闭单位格与排除矩形的覆盖掩码按位取并，余下 10,197,354 个闭格。共享边面积为零。连续目标角的这项面积界使用深度三磁细分，其中 Gram 与残差范数的舍入界要求 BLAS 遵从 binary64 点积舍入模型。有限目录中归入闭盒磁净二的全部 23 枚另有逐号 Arb 完整核惯性证书，程序对每枚均要求独立磁表给出 $I=2$。 [深度三磁细分的舍入模型](ch39-newton-remainder-magnetic.md) · [逐号完整核审计](ch39-full-candidate-magnetic-audit.md) [闭磁盒和矩形验算](ch39-light-feedback-joint-cover.py)

## 前 77,152 枚实际正零点

在整个 $D$、整个参考环面和所有 $t\in[0,1]$ 上，前 77,152 枚实际正零点中，完整 Wilson 核可逆且净指数为 $+3$ 的每一枚均排除三支规范共同根。联合命中、未决编号和未决参数盒均为空。

对照两个同预算角罩，前缀中 4,062 枚同时被两罩保留，40 枚只被全强度角罩保留，73,050 枚两罩均已排除。这个对照只用于量化筛查差异。

沿用固定的 72,152 枚 96 位高度码与 Arb 校验的 5,000 枚扩展码。每个高度码 $q_n$ 对应 $[(2q_n-1)/2^{81},(2q_n+1)/2^{81}]$。用整数半角斜率界和 Arb 反余弦交验，并用整数乘积严格定位在分母 32768 的一个角闭格。把各号送入本次全强度角罩，使用独立的闭盒及逐号 Wilson 惯性证书筛去磁指数 0 或 2 等情形。六个区间反馈矩形的规范排除覆盖同一强度全段。逐号磁证书的旧编号清单仅用于读出可核对的磁证据。逐号精算重新从全参考环面、整个参数闭窗和全强度段起步。目标有序谱直接使用实际高度球，局部积分继续使用 $tZ^{(t)}$。 [高度码和整数半角](ch39-free-reference-real-zero-candidates.md) · [先验闭磁盒](ch39-unit-gauge-root-index-range-zero.md) · [固定逐号惯性](ch39-free-reference-candidate-magnetic-index.md) · [伴随区间收缩](ch39-newton-remainder-reference.md)

另以同一归一反馈方程复算第 36 枚目标和第 35 枚参考的正对照。该闭参数盒的必要映射严格内含，四面的最小内含裕量至少为 $1041654385/10^{12}$，所以每个 $t$ 都存在规范根。这个正对照的目标在原磁净零域内。 [正对照和磁判定](ch39-light-yukawa-full-magnetic-rectangles.md)

逐号初筛得到 73,050 枚全强度规范排除，3,315 枚闭盒磁净零，23 枚闭盒磁净二，以及 443 枚逐号磁排除。321 枚进入逐号复核，其中 319 枚已证磁净三，2 枚的逐号磁指数待补。固定的 287 枚全强度逐号清单可严格排除其中 278 枚。旧清单之外还有 34 枚须独立判断。 [固定逐号全强度输入及核验](ch39-real-zero-all-strengths.py)

下表的 SHA-256 对应每一行的升序零点编号数组，编码为无空白、无末尾换行的 JSON。

| 最终排除依据 | 枚数 | 编号数组 SHA-256 |
| --- | ---: | --- |
| 全强度闭角罩 | 73,050 | `337428ea7667438a26865766fc25546bb6a23718bd2fea284ff91e484251fd6d` |
| 闭磁盒，净零 | 3,315 | `c97f0dde266c1978797bdc3dd705cfe3e3c238dd49a128fa53869e450e35b748` |
| 闭盒及逐号完整核，净二 | 23 | `51e05f36e1c1b580bb358ee480a8e8c0ce49309d5ac7ed60709794693f9b125d` |
| 固定逐号磁证书，净指数非三 | 443 | `05660be6032fae2407e7927be9536c00d5d3381d47b32785162df91ac860a043` |
| 固定逐号全强度参数像 | 278 | `3fc3d0a13b29ff4da06deeb9fce77f8b79b45edb1ae5cf0b04df10c0728673f1` |
| 本次逐号全强度参数像 | 34 | `1cb070a608c34e33192732769a63de5e5511da8d09142990f772fd22c4aedff6` |
| 本次逐号闭参考树 | 7 | `0d36843ece1c07d0d599c7d07e5bf8628a88d166a3e90b413f9a21e9ecda7165` |
| 本次重算完整磁核，净零 | 2 | `8e08a491bfa412a9571e83c2cb7ba41cdefcb28fd09d8b42627a41897392858b` |
| 合计 | 77,152 | |

40 枚只被全强度角罩保留的实际零点中，32 枚由本次全强度参数像排除，2 枚由固定逐号磁证书排除，6 枚由闭磁净零盒排除。两枚重算完整核的编号为 15367、59480，惯性均为 $(518,518)$，完整 Wilson 谱隙均大于 $2239870/10^{12}$。闭参考树处理第 1809、7270、9207、38678、40986、53668、61817 枚。全树叶记录的最小严格分离下界为第 40986 枚的 $6417421/10^{12}$，七枚均以整个 $[0,1]$ 作区间包围，闭参考树用整数审计核对全部终端和边面。 [磁核逐号计算](ch39-free-reference-candidate-magnetic-index.py) · [参考闭树和强度细分](ch39-real-zero-all-strengths.py)

## 重放

在公开 ZIP 解压出的脚本目录，按输入生成说明准备 `feedback-inputs/`，再生成三轮固定端点证书。先前已生成的同摘要文件可以复用。主环境为 Python 3.12.13、python-flint 0.9.0、FLINT 3.6.0 与 NumPy 2.5.4，主精度为 160 位。 [输入生成](ch39-light-feedback-joint-cover.md#生成输入) · [端点目录](ch39-real-zero-full-feedback.md#重放与完整清单) · [287 枚粗筛与九树](ch39-real-zero-all-strengths.md#重放)

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
D=feedback-inputs
python3 -B ch39-finite-287-all-strengths.py > "$D/finite-287-all-strengths.jsonl"
python3 -B ch39-all-strength-feedback-cover.py cover > cover.jsonl
python3 -B ch39-all-strength-feedback-cover.py census cover.jsonl \
  b1c27ece9fad151e1bdfe71785e17838d16aa15542c6b7d114ca99fddd7a1bf9 \
  --extension "$D/extension.u96be" --magnetic "$D/magnetic-refined-torus-cover.out" \
  --six-feedback "$D/light-feedback-area-six.out" --magnetic-refined "$D/magnetic-independent-depth3.out" \
  --magnetic-points "$D" --magnetic-table "$D/magnetic.jsonl" --points --fresh-magnetic \
  --point-archive "$D/finite-287-all-strengths.jsonl" > census-points.jsonl
~~~

`cover` 的末行给出整个闭强度段的目标与参考闭角罩。`census` 的末行收录 77,152 条判定、八组升序编号的摘要、连续目标角面积上界和未决参数盒。`--points` 启用实际高度的参数收缩，`--fresh-magnetic` 补算缺少逐号磁证书的目标。完整磁单表与分片表均按全部 3,625 条磁记录核对。 [复算源码](ch39-all-strength-feedback-cover.py)

闭角格 `[i,j,s]` 表示 $[i,i+s]\times[j,j+s]$ 除以 1024。逐号格 `[i,j]` 表示分母 32768 的闭单位格。参数端点以 $10^{-12}$ 为单位向外取整。严格分离下界向下取整。数组摘要使用键排序后的 ASCII 紧凑 JSON，无末尾换行。原字节摘要包含输出中的换行。

| 对象 | SHA-256 |
| --- | --- |
| 复算程序 | `1df43f3fca678b9ffd8c759ab4f243682af682008c62b1f3089f251c3016f18a` |
| 全强度角罩输出原字节 | `b1c27ece9fad151e1bdfe71785e17838d16aa15542c6b7d114ca99fddd7a1bf9` |
| 逐号复算输出原字节（公开磁单表） | `280a2a0749cd8959bc98b51e30de61a85b361399da5dc3f07a46773aa1344c01` |
| 固定 287 枚逐号全强度输入原字节 | `4dbdd444f9d9bd9e70f1ad99a63b422658836169e4e8ba0f575e5a7d948ac571` |
| 77,152 行最终数组 | `25e09ea197346a06d20a8a46cb6c2327516f4b8d517635408ad3d442278cf91f` |
| 最终余盒空数组 | `4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945` |
