# 两枚实际参考在共同规范三元组附近的成对匹配

固定实际靶点 #99596、#4194321，第一参考固定为实际零点 #132。第二参考取实际零点，其双钟角逼近提交 `6389f53789bf6c134d7a56dc4dbccfd5ea3fc121` 的连续参考根。如果两组分别选择九味反馈强度 \(s,t\)，则 \((w,L)\)、\((w,\alpha_\star^{-1})\)、\((L,\alpha_\star^{-1})\) 三对都可分别精确匹配。对每一对读数和每个足够接近的第二参考角，附近的配对强度唯一。两组的交点都留在原物理窗内，余项之差可从零的任一侧逼近。模型沿用公版的原始镜像 \(12+1\) 塔、两圈规范和九味汤川流。此前固定实际参考的共同能标，以及取实际参考 \((132,181)\) 的共同 \((w,L)\)，是不同参考条件下的有限见证。 [连续三元组](ch39-two-target-full-gauge-triple-reference-domain.md) · [独立参考](ch39-two-independent-reference-energy-overlap.md) · [固定实际参考](ch39-fixed-actual-references-exact-common-scale.md) · [实际参考的共同阈值与能标](ch39-actual-reference-common-scale-and-threshold.md)

## 两组各自交点的强度导数

写 \(p=(w,L)\)，\(r=(u,v)\) 为第二参考的原双钟周数，\(c=\alpha_\star^{-1}\) 为各自三支相等时的逆耦合。设 \(A_i\) 为第 \(i\) 组的三支末端逆耦合，\(F_i=P A_i\) 为两个规范差，其中 \(P\) 的两行是 \((115,-333,218)/128\) 和 \((0,-1,1)\)。先在一般测试点取 \(c_i=(A_i)_2\)。在每组自身的规范根 \(p_i\) 上，令 \(R_i=(p_i,c_i(p_i,\sigma,r))\)。第一组用 \(\sigma=s\) 和固定参考，第二组用 \(\sigma=t\) 和参考 \(r\)。对强度微分得
\[
 \partial_\sigma p_i=-(D_pF_i)^{-1}\partial_\sigma F_i,\qquad
 \partial_\sigma R_i
 =\bigl(\partial_\sigma p_i,\ \partial_\sigma c_i+D_pc_i\,\partial_\sigma p_i\bigr).
\]

程序先重放固定公版三元组，以其原盒上的 \(I-CD\mathcal F\) 为导数包围。随后逐次闭交，每轮重新居中，用同一预条件矩阵 \(C\) 和 32 阶 Taylor 点积分计算新中心的残差。固定靶点与 #132 用 \(N\) 和 Hardy \(Z\) 切口认证编号与临界线零点。谱惯性二分的括限宽不超过 \(10^{-27}\) 后取 Arb 外包，连续参考角盒的轻谱沿用公版铅笔行和扰动界。两组的 90 个分组事件在精化根盒上的最小间隔分别大于 \(3.2618428\times10^{-5}\) 和 \(9.389748\times10^{-6}\)。每组自身 \(D_pF_i\) 的行列式落在 \((-11.521,-11.519)\)。公版 19 阶 Taylor 变分按 \((w,L,\sigma)\) 积分，包含各分段长度随阈值变化的导数，并检查正逆耦合的 Picard 流管。参考角上的可微性来自轻谱分离、余子块可逆、能量导数严格为负及固定的事件顺序。 [谱与相位导数](ch39-two-target-full-gauge-triple-reference-domain.py) · [分段 Taylor 变分](ch39-actual-reference-common-scale-and-threshold.py)

令 \(H=R_1(s)-R_2(t,r)\)。表中条目为以 \(10^{-12}\) 为单位向外取整的整数。任取两行即得到对应的 \(2\times 2\) 雅可比区间矩阵。

| \(H\) 的分量 | \(\partial_s H\) | \(\partial_t H\) |
| --- | --- | --- |
| \(w_1-w_2\) | \([583771220,583771221]\) | \([-583668639,-583668637]\) |
| \(L_1-L_2\) | \([-11131894124,-11131894120]\) | \([11129963744,11129963746]\) |
| \(c_1-c_2\) | \([12883967237,12883967241]\) | \([-12882425624,-12882425621]\) |

直接对 Arb 矩阵取行列式，再以 \(10^{-15}\) 为单位外包。复算逐一检查符号。

| 精确匹配的两项 | \(\det D_{s,t}H_{\rm pair}\)（单位 \(10^{-15}\)） |
| --- | --- |
| \(w,L\) | \([15034,15041]\) |
| \(w,c\) | \([-421720,-421713]\) |
| \(L,c\) | \([7709745,7709855]\) |

四个连续参数的基点为 \((s_*,t_*,u_*,v_*)\)，其中 \(s_*=0.77845\)，\(t_*\in[0.462308938769655931,0.462308938769667335]\)，\(u_*\in[0.145000183645200617,0.145000183645201117]\)，\(v_*\in[0.381711407126061185,0.381711407126062549]\)。两组规范根及三对匹配方程均可应用隐函数定理。每对读数得到各自的局部 \(C^1\) 强度函数 \((s(r),t(r))\)。基点属于物理窗 \(D=[-9/20,-2/5]\times[12\log 10,13\log 10]\) 的内部，共同逆耦合严格为正。缩小邻域可保持这些条件和 \(0<t(r)<s(r)<1\)。因此该局部结论使用两个独立强度，共同强度 \(s=t\) 不在这段局部分支内。参数 \(\sigma\) 只缩放规范方程的九味迹项，Yukawa 矩阵沿联立流演化。强度按参考和所选读数对调整，书中的动力学选权仍开放。 [原闭窗存在与唯一性](ch39-two-target-reference-existence-domain.md)

## 余项的相位密度

对指定的匹配对，将所得强度函数代入余项差，记为 \(h(r)\)。有 \(h(r_*)=0\) 和 \(Dh(r_*)\ne 0\)。为证后者，固定第一组的 \(p,s\)。公版对 \((F_2,c_1-c_2)\) 关于 \(\xi=(t,u,v)\) 的行列式外包为 \([-4313469970,-3165088991]10^{-12}\)。记 \(M=D_pF_2\)，\(B=D_\xi F_2\)。把第二组沿其自身规范根微分时，\(D_\xi H\) 的前两行为 \(M^{-1}B\)，第三行为 \(-D_\xi c_2+D_pc_2\,M^{-1}B\)。减去前两行的相应倍数，第三行成为 \(-D_\xi c_2\)。因此 \(D_\xi H\) 满秩。若 \(Dh(r_*)=0\)，则解掉两项后的三个分量对 \(r\) 的一阶变化全为零，\(D_rH\) 的两列便都落在 \(D_{s,t}H\) 的列空间，和 \(D_\xi H\) 满秩矛盾。 [公版对连续参考的横截性](ch39-two-target-full-gauge-triple-reference-domain.py)

于是可在相位邻域取 \((h,b)\) 作 \(C^1\) 坐标，其中 \(b\) 是原两角之一。在坐标图内固定一个跨过 \(h=0\) 的闭矩形。对充分小的 \(\varepsilon>0\)，截出的两条带 \(0<h<\varepsilon\) 与 \(-\varepsilon<h<0\) 的 Haar 面积分别为 \(\Theta(\varepsilon)\)，因为逆坐标映射的雅可比绝对值在矩形上有严格正的下界和有限上界。两带边界均为 Haar 零测。固定带宽后令编号上限趋于无穷，单点 Weyl 等分布给出等于各自面积的自然密度。因此每对读数都有任意高编号的实际第二参考可精确配对，且余项差的任一符号都可在任意给定精度内实现。沿逼近 \(r_*\) 的参考序列，两组完整读数都趋于公版三元组。在同一局部图内，精确三项同时相等的相位位于 \(h=0\) 的曲线，对应编号自然密度零。曲线是否命中实际参考、密度常数、邻域半径和首次命中的编号仍待确定。 [计重纵坐标的公开 Weyl 等分布](ch39-dilated-zero-phase-independence.md)

Weyl 等分布对全临界带按重数排列的正非平凡零点纵坐标无条件成立。若要求由临界线零点充当任意高的实际参考，则沿用公版引用的 RH 将全部这些纵坐标认作临界线输入。三个固定输入的有限认证、雅可比区间及绕行排除均独立于这一假设。 [全带等分布](ch39-dilated-zero-phase-independence.md) · [公版所引用的临界线冻结声明](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json)

## 实际编号的有限限制

公版试探相位盒中心为 \((0.14500018274,0.38171140456)\)，半宽为 \((2\times10^{-8},5\times10^{-8})\) 周。在模型采用的半周等价下，整个公版试探盒排除 \(0<\gamma\le 2{,}300{,}000\) 的所有实高度。令 \(\nu=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/\pi\)。固定第一轴整数绕行 \(k\) 时，第二绕行读数为 \((\nu_2/\nu_1)(k+2u)-2v\)。公版的 301,710 个 \(k\) 覆盖试探盒的全部候选。复算对精化根和原盒之间的读数改变量取上界 \(1.52592\times10^{-7}\)。从公版根处的整数距离下界扣去它，仍有至少 \(6.05854\times10^{-7}\) 的余量。这个排除适用于全部反馈强度和任一匹配对。若将局部论证的邻域取在该盒内，实际第二参考必高于此高度上限。这里没有新的已认证编号，更远相位处的匹配也超出该排除范围。第 39 章原四问仍开放。 [公版绕行判据](ch39-two-target-full-gauge-triple-reference-domain.md) · [本页复算](ch39-actual-reference-paired-observables-at-triple.py)

## 复算

在公开实验仓库根目录执行。命令从公版证书登记的固定 Git 对象导出依赖，并加载两个直接证书。Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0、FLINT 3.6.0。谱与流采用 160 位 Arb，编号切口采用 192 位。程序输出一行 JSON。后缀 `e12`、`e15`、`e18` 分别表示端点单位 \(10^{-12}\)、\(10^{-15}\)、\(10^{-18}\)。

~~~sh
set -eu -o pipefail
public="$PWD"
cache="$PWD/.cache/ch39-paired-observables-replay"
replay=experiments/ch39-omega-research/replay
name=ch39-actual-reference-paired-observables-at-triple
fixed=ch39-fixed-actual-references-exact-common-scale
triple=ch39-two-target-full-gauge-triple-reference-domain
p1=7511086aaf2db418ccf998c791ad5291fda261c8
p2=5240f2851e412d145dff68f21e427484bfe703b9
p3=05efcc1ac314b775c3d8934820d139cfbca8266a
p4=6389f53789bf6c134d7a56dc4dbccfd5ea3fc121
mkdir -p "$cache"
snapshot=$(mktemp -d "$cache/public.XXXXXX")
git -C "$public" archive "$p1" "$replay/$fixed.py" "$replay/$fixed.md" |
  tar -xf - -C "$snapshot"
git -C "$public" archive "$p2" "$replay/ch39-raw-mirror-enriched-4194305-forecast.py" \
  "$replay/ch39-two-independent-reference-energy-overlap.md" \
  "$replay/ch39-dilated-zero-phase-independence.md" | tar -xf - -C "$snapshot"
python3 -B "$snapshot/$replay/$fixed.py" --sources "$snapshot/$replay" --list-sources |
  sed "s|^|$replay/|" | xargs git -C "$public" archive "$p2" | tar -xf - -C "$snapshot"
git -C "$public" archive "$p3" "$replay/ch39-two-positive-zeros-common-gauge-scale.py" \
  "$replay/ch39-two-positive-zeros-common-gauge-scale.md" | tar -xf - -C "$snapshot"
git -C "$public" archive "$p4" "$replay/$triple.py" \
  "$replay/ch39-actual-reference-common-scale-and-threshold.py" | tar -xf - -C "$snapshot"
python3 -B "$public/$replay/$name.py" --sources "$snapshot/$replay" > "$cache/$name.json"
shasum -a 256 "$public/$replay/$name.py" "$cache/$name.json"
~~~

完整复算退出 0，实测耗时 138.88 秒。程序与标准输出的 SHA-256 如下，输出摘要包含末尾换行。

| 对象 | SHA-256 |
| --- | --- |
| Python 源码 | `51dae0ffb8fae932a0bff2ffedfc6bc625f0bb0c965c91879a060b9defcc001e` |
| JSON 标准输出 | `f8939b159ed13713df20e8077b0052286208527003b6428b40d7ba7c6670adc2` |
