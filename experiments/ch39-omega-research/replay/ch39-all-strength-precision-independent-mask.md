# 全强度规范余区和深度三磁罩的真实交集

固定原十九站弧谱、九味反馈强度闭带 $[0,1]$、任意参考双角和原参数闭窗。联合成功要求三支规范逆耦合相等，且质量 $139/40$ 的完整 $13^4$ 闭合单位荷 Wilson 核可逆并有净指数 $I=3$。这里给出该固定模型的连续角面积界。第 39 章四问仍开放。 [e7f5d941 的模型和闭覆盖](https://github.com/the-omega-institute/trureturing-experiments/blob/e7f5d94161604d5e3c659efca47bfdb3985c1767/experiments/ch39-omega-research/replay/ch39-global-all-strength-joint-torus.md)

## 去掉磁罩后的余区

从 e7f5d941 的规范角罩及参数盒出发，撤掉深度三的净二罩。其余公开排除包括原净零罩、独立 Arb 磁盒、六个净三而无规范根的闭矩形及四个全强度规范排除格。用整数行位集比较撤罩前后的目标域。差异只落在下表八个代表父格。每格边长为 $8/1024$。最后一列是该父格内相交面积乘 $32768^2$，只计代表半环。

| 父格左下角（分母 1024） | 代表闭叶数 | 相交面积的整数单位 |
| --- | ---: | ---: |
| $(248,760)$ | 100 | 3,760 |
| $(248,768)$ | 481 | 54,592 |
| $(248,776)$ | 1 | 1,024 |
| $(256,760)$ | 295 | 13,504 |
| $(256,768)$ | 286 | 64,480 |
| $(256,776)$ | 26 | 23,552 |
| $(264,768)$ | 227 | 16,640 |
| $(264,776)$ | 4 | 1,024 |

在这些父格上重算规范条带、参考角细分、参数像和边长 $4/1024$ 的目标子格。复算重新套入深度三磁罩，逐项核对目标闭矩形、参考闭格和继承参数盒都与 e7f5d941 余数组相同。原运行的 120 个新磁格排除了零格，因此此处的规范结算可跳过这些判定。

撤罩后，公开深度三净二罩的 1,420 个代表闭叶全都落进这八个父格的规范余覆盖。其中 573 个边长为 $1/8192$，415 个为 $2/8192$，390 个为 $4/8192$，42 个为 $8/8192$。逐叶用分母 32768 的整数矩形相交，交集内部面积逐叶等于整叶面积。算入反号后，交集面积恰为

$$
\frac{11161}{33554432}
=\frac{31}{8192}-\frac{115815}{33554432}.
$$

所以 $31/8192$ 是当前规范余罩撤掉这一磁输入后的实算上界。这个相等依赖规范重放及闭盒交集审计。输出的 `necessary_leaves` 枚举了在这张规范余罩中具有面积贡献的叶及交集坐标。

## 闭盒上的单侧惯性

写 $S(x)=G^{-1}+K(x)$。公开自由核重放用 Arb 核对 $\|X-G^{-1}\|_2<10^{-9}$ 和自由 Schur 惯性。联合条件要求 $n_-(S)=521$。在一个固定 516 维子空间上证明 $S(x)$ 正定，就有 $n_-(S(x))\le520$，包括 $S$ 可能奇异的情形。 [公开 Fourier 自由核与反号对称](https://github.com/the-omega-institute/trureturing-experiments/blob/e7f5d94161604d5e3c659efca47bfdb3985c1767/experiments/ch39-omega-research/replay/ch39-free-torus-magnetic-cover.md)

在一个中心 $x_0$ 取浮点提名的 516 列向量 $V=(V_l,V_h)$。它们的已存数值作为二进有理数读进 Arb。用 Arb 合同直接上界 $m\ge\|V^*V\|_2$ 和 $e\ge\|V^*(X+K(x_0))V-\Lambda\|_2$，其中 $\Lambda$ 是浮点提名的实对角阵。令 $D$ 为 $\Lambda$ 的高块，$H=\min\operatorname{diag}D$。在全盒用公开改边公式包住 $\|K(x)-K(x_0)\|_2$，记上界为 $d$。令 $\epsilon=10^{-9}$。若 $\eta=1-[e+m(d+\epsilon)]/H>0$，则真高块 $A$ 满足 $A\succeq\eta D\succ0$。

用原 $1024$ 格坐标记偏移 $z=x-x_0$，每条边的相位增量为 $\delta\phi=2\pi(pz_1+qz_2)/1024$。Taylor 余项 $R=K(x)-K(x_0)-DK(x_0)[z]$ 的每条边块范数至多为 $|\delta\phi|^2/2$。以各站入射边权之和为对角系数，张量乘四维单位阵，得到非负对角矩阵 $W(z)$。由 $2\|u_i\|\|u_j\|\le\|u_i\|^2+\|u_j\|^2$ 得 $-W\preceq R\preceq W$。因此可写 $R=W^{1/2}CW^{1/2}$，其中 $C$ 是 Hermitian 收缩。设
$$
r(z)=\|V_l^*W(z)V_l\|_2,\qquad W_*\ge\max_{z\text{ 在闭盒}}\|W(z)\|_2.
$$
$W_*$ 由四个顶点取得上界。真低块相对仿射压缩的误差至多为 $r(z)+m\epsilon$。若 $B$ 为真高低交叉块，则
$$
\|D^{-1/2}B\|_2\le
\frac{e+m\epsilon}{\sqrt H}
+\|D^{-1/2} V_h^*DK(x_0)[z]V_l\|_2
+\sqrt{m W_* r(z)/H}.
$$
最后一项用 $\|V_hD^{-1/2}\|_2^2\le m/H$ 和 $R$ 的收缩分解。程序在四顶点以 Arb 核对仿射低块的 Gershgorin 下界，扣去 $r(z)+m\epsilon$ 及右侧上界平方除以 $\eta$。严格正即认证低块 Schur 补正定。

仿射低块的最小本征值是凹函数。式中的导数项是线性映射的范数，$\sqrt{r(z)}$ 也是线性映射的范数，因为 $W$ 由各边的平方权组成。由此，扣除项是凸函数，四顶点检验包含所有边与角。正定性同时证实 516 列满秩。反号将闭盒 `[a,b,c,d]` 映成 `[32768-b,32768-a,32768-d,32768-c]`，保持完整核的惯性。数值本征分解仅供提名，采纳条件全部由 Arb 验证。

## 独立排除面积与剩余依赖

32 个中心共认证 33 个代表闭叶，其中 32 个边长为 $8/8192$，一个为 $4/8192$。例如叶 `[2072,6208,8]` 的 Schur 补下界为 $2553271940/10^{12}$。全批记录的最小下界为 $625379845/10^{12}$。加上反号，独立排除面积为 $129/2097152$，占深度三磁罩交集面积的约 $18.49\%$。

余下 1,387 个代表叶的反号并面积为 $9097/33554432$。由此得到独立于 binary64 点积舍入假设的上界

$$
\frac{115815}{33554432}+\frac{9097}{33554432}
=\frac{7807}{2097152}.
$$

$115815/33554432$ 仍要扣除这 $9097/33554432$。复算用整数单位格独立核对了每个交集、反号不交、闭叶清单划分及两个面积。沿用后续 68 格规范细分，对闭罩外可能受旧磁标签影响的点加回尚待独立磁认证的全部面积，可得 $62567/33554432+9097/33554432=4479/2097152$。这个全强度目标面积上界适用于原参考角与参数窗，并给出实际正零点中联合命中的上自然密度界。[68 格规范覆盖](ch39-all-strength-refined-joint-cells.md)

## 复算

从公开 e7f5d941 的复算目录取源码与 ZIP 中的固定数据。按公开重放入口生成 `cover.jsonl`、`collar.json`、三份磁罩输入和 `all-strengths-final.jsonl`。最后一份取 $[0,1]$ 运行，程序核对其规范余数组摘要以及受影响父格的参考和参数分支。独立复算使用公开完整文件，原字节 SHA-256 为 `f61059d98ea252fae5b8d04ff542773676ffc2401a4e8ba281d4f98401e3e061`。逐条核对的 120 条新磁记录均未排除目标格。三个磁罩输入中的深度三表仅供定位旧叶和安排试探次序。使用 Python 3.12.13、python-flint 0.9.0、FLINT 3.6.0、NumPy 2.5.4。规范段使用 160 位，磁段使用 128 位，两段各用单线程。 [公开复算包](https://github.com/the-omega-institute/trureturing-experiments/blob/e7f5d94161604d5e3c659efca47bfdb3985c1767/experiments/ch39-omega-research/ch39-omega-math-replay.zip) · [全强度输出生成](https://github.com/the-omega-institute/trureturing-experiments/blob/e7f5d94161604d5e3c659efca47bfdb3985c1767/experiments/ch39-omega-research/replay/ch39-global-all-strength-joint-torus.md#重放与结果) · [磁罩输入生成](https://github.com/the-omega-institute/trureturing-experiments/blob/e7f5d94161604d5e3c659efca47bfdb3985c1767/experiments/ch39-omega-research/replay/ch39-light-feedback-joint-cover.md#生成输入)

```sh
python3 -B ch39-all-strength-precision-independent-mask.py \
  --final all-strengths-final.jsonl --cover cover.jsonl --collar collar.json \
  --magnetic feedback-inputs/magnetic-refined-torus-cover.out \
  --six feedback-inputs/light-feedback-area-six.out \
  --refined feedback-inputs/magnetic-independent-depth3.out \
  > precision-independent-mask.json
```

用 `--audit-only` 复算余区和逐叶交集。完整模式默认使用 32 个试探中心。完整模式的 `certificates` 逐锚点记录闭叶和以 $10^{-12}$ 为单位向下取整的 Schur 补下界。`remaining_binary64_leaves` 记录其余旧叶和与规范余区相交的整数矩形。叶的 `[i,j,w]` 表示 $[i,i+w]\times[j,j+w]$ 除以 8192，交集的 `[a,b,c,d]` 表示 $[a,b]\times[c,d]$ 除以 32768。`independent_target_area_upper` 将这些尚依赖旧表的面积全部加回 $115815/33554432$，包括反号。有限闭矩形的边界面积为零，因此同一上界也约束真实正零点的联合命中上自然密度。 [双钟等分布推导](https://github.com/the-omega-institute/trureturing-experiments/blob/e7f5d94161604d5e3c659efca47bfdb3985c1767/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md#逐字符的零点平均)

| 对象 | SHA-256 |
| --- | --- |
| 公布的全强度余数组 | `f571719a27a472d097c33d48d6688fedb6b7cad000fe932175236980cb4a15f4` |
| 相交叶数组 `necessary_leaves` | `440c524f0009feb5437e909b3f28e5cad0a2544daf5088808302b6b59961828b` |
| 剩余叶数组 `remaining_binary64_leaves` | `04b9af22bc44b1be6c81a264d4c8bab3801b0b86cc3552b11728f3b7b00becb4` |
| 本次复算输出原字节 | `9469d7c7a428ba11540ada132d733ee6a9c7f923eaf8aa0bf6287035316c32fe` |

数组摘要采用带键排序的 ASCII 紧凑 JSON，无末尾换行。
