# 十三塔自由参考模型的目标角闭格排除

原十三塔模型的目标双角联合集合的归一 Haar 面积至多 **$359/524288$（约 $0.068474\%$）**。从给定的 $12{,}076$ 个 $512^2$ 闭格起步，折合 $1024^2$ 网格后严格排除 $47{,}586$ 格，保留 $718$ 格。面积上界从 $3019/65536$ 降低约 $67.28$ 倍。该上界也适用于目标角与参考角的乘积 Haar 概率。[起始闭格细筛](ch39-continuous-target-gauge-refinement.md)

设 $x,y\in\mathbb T^2=(\mathbb R/2\pi\mathbb Z)^2$。十二座目标塔同取 $x$，第十三塔取任意 $y$。使用十九站连续弧、荷 $(1,-4,6,2,-3)$、原 1 TeV 源值和纯规范两圈阶跃流。闭窗为

$$
D=[-9/20,-2/5]\times[12\log 10,13\log 10],\qquad \mu=1000e^L\ \mathrm{GeV}.
$$

记 $P(x)$ 为原单位荷全磁核在 $x$ 处可逆且净指数为 $+3$。记 $A$ 为三支逆耦合的终点，$F=(u_1A,u_2A)$，其中 $u_1=(115,-333,218)/128$，$u_2=(0,-1,1)$。两行独立且系数和为零，故 $F=0$ 等价于三支逆耦合相等。面积取自目标集合

$$
\{x:P(x)\ \land\ \exists y\in\mathbb T^2\ \exists (w,L)\in D,\ F(x,y,w,L)=0\}.
$$

全域推论以输入的联合闭覆盖为前提。程序验证反号展开后的完整坐标摘要，再对剩余目标闭格验证规范方程的排除。新证书覆盖每个被删闭格的边和内部，计算无需真实零点编号。[原模型](ch39-free-reference-chiral-gauge.md) · [固定角的 Newton 证书](ch39-refined-340-gauge.md)

## 逐秩阈值与相关投影

对目标闭方块 $T$，用 Arb 包围中心处各九阶厄米轻块的有序特征值。角半宽为 $h$ 时，相位因子 $e^{iq\theta}$ 的变化模至多 $|q|h$。外站每行至多两条变动边，内站每列至多四条。由矩形块的行列和范数，轻块的厄米扰动谱范数至多 $\sqrt8\,\eta |q|h$，其中 $\eta$ 是变动边系数最大模的上界。用 Weyl 界包围整个方块后，对每秩施加 $(\lambda-0.00007)/1.001<E<\lambda$，并与复算的全环面逐秩能量界取交。取 $\ell_{q,j}=\frac12\log E_{q,j}-\log32$ 得到目标对数阈值表。参考使用全环面逐秩表。[逐秩 Schur 界](ch39-all-phase-light-tower-floor.md)

令 $g_*=(36,28,33)/1000$，对每一投影行 $u$ 定义 $c_q=u(b_q+M_qg_*)$，其中 $b_q,M_q$ 已包含两圈方程的分母。参考相关投影 $R_u(y)=\sum_{q,j}c_q\ell_{q,j}(y)$ 只计算一次，用 $128^2$ 个闭格取包络。目标投影 $S_u(x)$ 使用相同公式，在目标格 $X\subseteq T$ 上另取包围。四角行列式由有球包围的九阶矩阵直接计算。原 Laurent 插值提供双角二阶误差，公开投影程序再纳入连续谱的 Schur 损失。一个包含多个目标格的方块可以共用逐秩阈值、流和余项，各格仍使用各自的相关谱投影。[Laurent 行列式与投影](ch39-free-reference-chiral-gauge.py)

## 同时变动两张谱表的 Taylor 公式

设 $B$ 是当前闭参数盒，$m$ 为其中点。目标、参考逐秩球的中点分别组成表 $t^\circ,r^\circ$。固定两表与参数 $m$，按十二重目标和一重参考作逐阈值 Taylor 积分。提前开启轻层使三支纯规范流的速度逐分量降低。在正域中，流的非对角雅可比非负。程序核对这些符号及积分流管的正性，因而能用早、晚舍入时刻的两条轨道包围中点表的三分量终点，再作投影。

对任意目标与参考阈值表，从中点表沿线段积分变分。令 $d^t_{q,j},d^r_{q,j}$ 为线段平均阈值导数，按单副本计。原伴随程序在同一个状态管和伴随管中包住两表的这些量。目标响应按重数乘十二。阈值交换可按顺序分段。重合时，零长流为恒等，相同时间的跳项相加。参数方向的均值雅可比 $J(B)$ 同样由原伴随程序包围。其中 $w$ 改变相对阈值，$L$ 改变纯标准模型前段的长度。[原参考 Taylor 与伴随程序](ch39-refined-340-gauge.py)

把常数 $c_q$ 从阈值导数拆出，可以在参数中点写成

$$
\begin{aligned}
uA(m,t,r)={}&uA(m,t^\circ,r^\circ)+12S_u(x)+R_u(y)\\
 &+12\sum_{q,j}\big[(d^t_{q,j}-c_q)(t_{q,j}-t^\circ_{q,j})-c_qt^\circ_{q,j}\big]\\
 &+\sum_{q,j}\big[(d^r_{q,j}-c_q)(r_{q,j}-r^\circ_{q,j})-c_qr^\circ_{q,j}\big].
\end{aligned}
$$

右端用 Arb 外包。$S_u(X)$ 是每个被检查子格唯一替换的区间。任意固定 $(x,y)$ 在 $B$ 中的根都属于

$$
B\cap\big(m-CF(x,y,m)+[I-CJ(B)](B-m)\big),
$$

其中数值预条件矩阵 $C$ 的可逆性由球算术验证。程序以某一坐标严格分离排除目标块或子格上的当前参数盒。对存活格，取参数交集的共同包络供下一次检查，从而保留各路径此前的所有可能根。初始目标块在 $1024$ 网格上的边长为 16。程序先查整块，再查其中包含的基线格，递归到宽 8 和 4 的块。到宽 4 时，一个存活的原格可闭四分一次。每块至多作两遍 Newton 收缩，宽 4 时至多三遍。尾段伴随管使用 64 步。这些是本次复算的预算。

## 逐格证据

坐标 $(i,j,s)$ 以 $1024$ 为分母，表示闭区间 $[i,i+s]/1024$ 与 $[j,j+s]/1024$，单位为整圈。JSON 的 `trace` 依执行顺序给出共享谱表块、当时的参数盒、整块排除记录、逐格排除记录和下一参数盒。每个排除记录给出目标坐标、分离分量 $0=w$ 或 $1=L$、间隙的整数下界。参数端点乘 $2^{40}$ 后向外舍入，间隙取下整。程序以原 Arb 区间判定分离。粗块的分离用于仍沿该块进入当前参数盒的格，坐标可沿父块路径重建。最小的间隙整数下界是 $445{,}600$。

每条未决记录 `remaining` 给出闭目标格 $X$、最后的共享谱表块及外舍入参数盒 $B_X$。其量词为

$$
\forall x\in X\ \forall y\in\mathbb T^2\ \forall p\in D,\qquad
(P(x)\land F(x,y,p)=0)\ \Longrightarrow\ p\in B_X.
$$

所有 $718$ 条全域未决路径都到达宽 1 的细格。反号格使用同一参数盒，并把参考角同时反号。闭格的重叠只在网格边界上，面积按格数相加。未决格中的联合根是否存在及联合集合的精确面积仍待判定。第 39 章的四项原问题仍开放。[原书四项问题](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#sec-ch39-11-4)

## 复算

在共享工作区根目录执行下列命令。输入文件末行来自前一连续闭格细筛。环境为 Python 3.12.13、python-flint 0.9.0、NumPy 2.5.4，Arb 采用 160 位单线程。[输入生成命令](ch39-continuous-target-gauge-refinement.md#面积与复算)

```sh
replay=.cache/ch39-experiments-public/experiments/ch39-omega-research/replay
python3 -B -u "$replay/ch39-free-torus-newton-cover.py" \
  .cache/ch39-continuous-refinement-result.jsonl > .cache/ch39-free-torus-newton-cover-result.jsonl
```

两次全域复算均退出 0，分别用时 105.10 秒和 106.15 秒，输出末行逐字节一致。另从基线坐标沿 1,099 条记录重建细格的删留和参数盒传递，得到同样的 718 个全域细格和面积分数。输出末行包含证明记录和完整未决清单。各 JSON 摘要取无空白 UTF-8 编码，数组坐标按字典序排列。37 个运行依赖已逐字节核对至两个公开提交。依赖摘要取按文件名排序的 `[文件名,SHA-256]` 数组。[36 个原基线脚本](https://github.com/the-omega-institute/trureturing-experiments/commit/01e1ccff6bb123a34067a87dbe833f62285148b9) · [原 Newton 脚本](https://github.com/the-omega-institute/trureturing-experiments/commit/9b2e249712b03962eb6da66b3020e17698687a79)

| 对象 | SHA-256 |
| --- | --- |
| 输入的 $12{,}076$ 个 $512^2$ 全域闭格 | `afafdfcb65db297cc719aa85832cf3ec2d618edc03ab8d839f552f51126daf20` |
| 排除的 $47{,}586$ 个 $1024^2$ 全域细格 | `4023b998fcd75992ee8b7291a34cff8a94eee44d8c461329e9e67b5b93fa398b` |
| 保留的 $718$ 个 $1024^2$ 全域细格 | `819cca9e5ff5241149b1df850f6aef51331e0f45e415d2220f4c89522407bc4b` |
| 1,099 条参数盒记录 | `a287c928772f822d9e8a93139c69e62a918fd273097c7c1be6538256a020ff5d` |
| 代表格及未决参数盒 | `5e96c5adf7adba17f5933727f9828f6c240e55b5a8f16922f9eb4d7cd288abd3` |
| 37 个公开运行依赖 | `f3991a496c4bcbaa521011590affb1ee8008a892ccc4c03addcb7f924ca84076` |
| 输入 JSONL 文件字节 | `4a58cadf10c10f3bdca30bc1d2a904a49c9208b8769a0b565c84580683005c84` |
| 输出末行 JSON 字节，去掉换行 | `40a299e972c979144a8a85e8124b5198e78aa200d651cc38b78211ec14b750a8` |
| 复算程序文件字节 | `7d1a30149430c13b64bba66fe4fcdf523547c082178bd5b2f96467b22e4b53c4` |
