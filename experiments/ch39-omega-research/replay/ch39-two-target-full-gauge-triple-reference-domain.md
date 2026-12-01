# 两枚实际靶点的共同规范三元组

原始镜像 \(12+1\) 塔、九味汤川流和闭窗 \(D=[-9/20,-2/5]\times[12\log 10,13\log 10]\) 内，第 99596 与第 4194321 枚实际零点有精确相同的 \((w,L,\alpha_\star^{-1})\)。第一组固定用实际零点 #132 的参考塔和强度 \(s=0.77845\)。第二组的参考取原双钟环面上的连续坐标 \((u,v)\)，反馈强度为 \(t\)。下表包围同一个横截根，端点已向外舍入。能标按 \(Q=1000e^L\,\mathrm{GeV}\) 换算。[区间复算](ch39-two-target-full-gauge-triple-reference-domain.py)

| 量 | 区间 |
| --- | --- |
| \(w\) | \([-0.405400818843,-0.405400818763]\) |
| \(L\) | \([28.336924931887,28.336924932997]\) |
| \(\alpha_\star^{-1}\) | \([7.761847610011,7.761847611056]\) |
| \(Q\)（GeV） | \([2025676696727267,2025676698974131]\) |
| \(t\) | \([0.462308878953,0.462308998446]\) |
| \(u\)（周数） | \([0.145000178688,0.145000188616]\) |
| \(v\)（周数） | \([0.381711389738,0.381711424546]\) |

固定公版已分别认证共享参考时的分离、独立参考时的共同能标，以及固定实际参考 #161、#92 的共同能标。这里先在实际参考 #132、#181 及建议的强度附近分别尝试移动 #181 的一个角。浮点估算在两组 \(w,L\) 接近时给出约 \(0.00696\) 的逆耦合差，两个单角线性修正都把反馈强度推到物理窗之外。随后让第二参考两角共同移动，用浮点结果提议区间中心。单角试探的范围限于选点邻域。 [共享参考](ch39-two-positive-zeros-common-gauge-scale.md) · [独立参考](ch39-two-independent-reference-energy-overlap.md) · [固定实际参考](ch39-fixed-actual-references-exact-common-scale.md)

## 五维区间方程

记 \(\boldsymbol A_i\) 为第 \(i\) 组在共同测试点 \(w,L\) 的三支末端逆耦合，投影 \(P\) 的两行为 \((115,-333,218)/128\) 与 \((0,-1,1)\)。复算求
\[
 \mathcal F(w,L,t,u,v)=
 \bigl(P\boldsymbol A_1,\ P\boldsymbol A_2,\ A_{1,2}-A_{2,2}\bigr)=0.
\]
前四个标量各自对齐每次交汇的三支耦合。最后一个标量单独要求两次交汇的共同逆耦合相等。原闭窗对每组在任何固定参考和强度下均只有一个规范根。 [原闭窗根数](ch39-two-target-reference-existence-domain.md)

三个实际输入各用 \(N\) 与 Hardy \(Z\) 的异号切口核验零点编号和高度，包括参考 #132。每座塔的五荷各有九个轻谱。复算按序验证能量惯性。两角以原双钟周数表示，因此钟边因子为 \(e^{4\pi i q u}\) 或 \(e^{4\pi i q v}\)。第二参考的试探角盒用铅笔的相位扰动估计，把中心的有序能量包围扩到全盒。具体地，设 \(x=\sqrt{E\rho\theta_d}\)，一条弧的两种极端本征值是 \(-x\tan(x/2)\) 和 \(x\cot(x/2)\)。在第一极点以下二者均递减，输运模小于等于一时的两个本征值分别落在对应的固定凸组合上。因此全铅笔含顶点项 \(-EI\) 后对能量的导数至多为 \(-I\)。相位扰动的厄米算子范数用最大绝对行和控制，给出每个有序能量的外包。全盒轻谱带彼此分离。对每个轻值，验证一个余子块可逆，令余下的本征向量坐标为 \(1\)，再用
\[
 \partial_\xi\log m=\frac{-z^*(\partial_\xi M)z}{2E\,z^*(\partial_E M)z}
\]
包围质量对数对角 \(\xi\) 的导数。 [原镜像输运与弧谱](ch39-raw-mirror-amplitude-gauge-meetings.md)

两组在整个试探盒内的 90 个分组事件分别至少相隔 \(0.000032616428\) 和 \(0.000009211886\) 个对数单位。同一个目标阈值的十二份副本合成一个跳跃。中心用 20 阶区间 Taylor 在验证过的 Picard 步管内积分三支规范及三个 \(3\times3\) Hermitian 九味方程。盒上的变分用有号规范伴随和 Yukawa 矩阵伴随的范数界。若荷 \(q\) 的阈值推迟，其规范响应由事件处的伴随作用于 \(b_q+M_q\boldsymbol A^{-1}\)。其中 \(\boldsymbol A^{-1}\) 逐分量取倒数。角导数只乘一份参考的阈值移动。反馈导数将规范方程的 Yukawa 迹项沿同一流积分。 [公开点积分](ch39-raw-mirror-zero-height-entry.py) · [公开伴随及事件响应](ch39-two-zero-paired-flow-reference-residual.md)

令 \(C\) 为源码中经 Arb 检查可逆的常数矩阵。对每一行分别在两组流内计算 \(C D\mathcal F\) 对应的带符号投影，再合并两组贡献。使用试探盒半宽 \((5\cdot10^{-10},10^{-9},1.2\cdot10^{-6},2\cdot10^{-8},5\cdot10^{-8})\) 作为加权最大范数的权重。复算检查 \(x-C\mathcal F(x)\) 的区间像严格位于原盒内部，且 \(I-CD\mathcal F\) 的范数小于 \(0.141\)。由收缩映射得到盒内唯一根，导数也在全盒可逆。八次闭交给出表中的根包围。阈值顺序和谱秩均在求根盒上认证，浮点提议路线上跨阈值的外推没有进入证明。

## 实际零点参考的逼近与精确性

第一参考继续用实际 #132。令 \(\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})\)，其中 \(\theta_d=\arccos(1-d/1734)\)。三个 \(e^{i\theta_d}\) 分别属于不同的虚二次域，其 Galois 符号字符两两正交。每个 \(e^{i\theta_d}+e^{-i\theta_d}\) 是非整数有理数，故这些相位因子都不是单位根。对任意乘积关系按三条 Galois 字符取幂相乘，分离出的每个单独指数都必须为零。因此 \(k\cdot\omega\ne0\) 对所有非零整数 \(k\) 成立，且 \(\omega_2/\omega_1\) 无理。固定公版的 Weyl 等分布适用于按重数排列的全临界带零点纵坐标，给出任意大编号的实际参考进入任意小的根邻域。由冻结的黎曼猜想定理，每一枚非平凡零点的实部均为 $1/2$，上述近似可全部取临界线上的实际零点作参考。模型的钟读取其纵坐标。[冻结声明](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json) [公开算术等分布证明](ch39-dilated-zero-phase-independence.md)

第二组自身规范根的 \(L\) 对 \(t\) 的导数在认证范围内包于 \([-0.012044065444,-0.010267128817]\)。由隐函数定理，对每个足够接近根的实际参考角，有唯一附近的强度 \(t(u,v)\) 精确保持 \(L=L_*\)。它在 \((0,1)\) 内。沿上述实际参考序列，两个交汇的 \(w\) 和 \(\alpha_\star^{-1}\) 分别趋于相同值。这一论证给出任意精度的三元组逼近，并在逼近中保持能标精确相等。

固定 \(w,L\) 为第一组的根后，第二组两条规范方程关于 \((t,u)\) 的二阶行列式属于 \([-0.009207878064,-0.005891015195]\)。在这两个方程的解上，\(t,u\) 可局部写成 \(v\) 的函数，第三残差关于 \(v\) 的导数属于
\[
 [0.343737065341,\ 0.732211654526].
\]
复算对盒内连接两解的整条线段取平均导数。平均导数仍在同一个区间矩阵内，故上式也约束任意两点的割线。由 Cramer 法则，割线的 \(\Delta u/\Delta v\) 属于 \([0.241776033430,0.595186458775]\)。因此在这段精确共用 \(w,L\) 的解上，第三残差至多一次为零。

对实际第二参考，令 \(\nu=\omega/\pi\)，即原镜像输运的双倍周频。精确达到根 \((u_*,v_*)\) 的高度必须满足两个整数绕行条件
\[
 \gamma=\frac{k+2u_*}{\nu_1},\qquad
 \frac{\nu_2}{\nu_1}(k+2u_*)-2v_*=\ell,\qquad k,\ell\in\mathbb Z .
\]
这两个条件是角环面的普适覆盖上的精确提升条件。两高度若给出同一对双倍角，其差必须在两轴上都是整数绕行。由于频比无理，差只能为零。故固定第一参考和强度的该根至多来自一处实高度。密度只保证逼近。精确命中还须满足两个绕行条件且该高度确为零点纵坐标。

当 \(0<\gamma\le2{,}300{,}000\) 时，复算覆盖试探角盒内全部可能的 301,710 个第一轴绕行。对根角包围，所有对应的第二绕行读数距整数至少 \(7.58446\times10^{-7}\)。因此该高度段任何实际第二参考都无法在此盒精确给出共同三元组。进一步，若这样的参考在盒内已满足精确共用 \(w,L\)，写 \(r=\nu_2/\nu_1\)，则
\[
 7.58446\times10^{-7}
 \ \le\ 2|r\Delta u-\Delta v|
 \ \le\ 2(1+|r|\sup|\Delta u/\Delta v|)|\Delta v|.
\]
乘上第三残差的割线下界，可得 \(|\Delta\alpha_\star^{-1}|>7.7794\times10^{-8}\)。排除的高度段高过两枚实际靶点。其他强度、更高实际参考与该盒之外的精确匹配仍未知。原第 39 章四问仍开放。 [根与绕行复算](ch39-two-target-full-gauge-triple-reference-domain.py)

## 复算

在公开实验仓库根目录执行。提取只读 Git 对象到项目缓存。脚本核验 63 个固定源文件的 SHA-256。环境为 Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0 和 FLINT 3.6.0。谱与流用 160 位 Arb，零点切口用 192 位。标准输出为一行 JSON，字段后缀 \(\texttt{e12}\) 表示乘 \(10^{-12}\) 的外包整数。两次完整复算均退出 0，标准错误为空，标准输出逐字节一致。

~~~sh
set -eu -o pipefail
cache="$PWD/.cache/ch39-two-target-full-gauge-triple-reference-domain"
public="$PWD"
replay=experiments/ch39-omega-research/replay
p1=7511086aaf2db418ccf998c791ad5291fda261c8
p2=5240f2851e412d145dff68f21e427484bfe703b9
p3=05efcc1ac314b775c3d8934820d139cfbca8266a
mkdir -p "$cache"
snapshot=$(mktemp -d "$cache/replay.XXXXXX")
fixed=ch39-fixed-actual-references-exact-common-scale
worker="$public/$replay/ch39-two-target-full-gauge-triple-reference-domain.py"
git -C "$public" archive "$p1" "$replay/$fixed.py" "$replay/$fixed.md" |
  tar -xf - -C "$snapshot"
git -C "$public" archive "$p2" "$replay/ch39-raw-mirror-enriched-4194305-forecast.py" \
  "$replay/ch39-two-independent-reference-energy-overlap.md" \
  "$replay/ch39-dilated-zero-phase-independence.md" | tar -xf - -C "$snapshot"
python3 -B "$snapshot/$replay/$fixed.py" --sources "$snapshot/$replay" --list-sources |
  sed "s|^|$replay/|" | xargs git -C "$public" archive "$p2" | tar -xf - -C "$snapshot"
git -C "$public" archive "$p3" "$replay/ch39-two-positive-zeros-common-gauge-scale.py" \
  "$replay/ch39-two-positive-zeros-common-gauge-scale.md" | tar -xf - -C "$snapshot"
python3 -B "$worker" --sources "$snapshot/$replay" > "$cache/replay-first.json"
python3 -B "$worker" --sources "$snapshot/$replay" > "$cache/replay-second.json"
cmp "$cache/replay-first.json" "$cache/replay-second.json"
shasum -a 256 "$worker" "$cache/replay-first.json"
~~~

| 对象 | SHA-256 |
| --- | --- |
| 44 个原镜像模型读出文件汇总 | `989efb6e4f17c22319f5d5aba16c29bb705200549c639d4aa939b0bc539564c6` |
| 本页 Python 源码 | `4a7fbccb36c7f8bace54ac0e916edc65408f81eeb3a3fe51fa0921909d7fcea1` |
| 含末尾换行的标准输出 | `e48353c1e300541270462a705028eb766a06d01622158e0482e55cab70d99991` |
