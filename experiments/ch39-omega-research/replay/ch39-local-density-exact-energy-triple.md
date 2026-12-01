# 实际零点在精确能标下同时逼近阈值与逆耦合的局部密度

原始镜像 $12+1$ 塔与九味汤川反馈模型中，取实际零点 #99596 和 #4194321 为靶点。第一参考固定为 #132，第一强度为 $s=0.77845$。第一组规范根确定阈值 $w_*$、对数能标 $L_*$ 和共同逆耦合 $A_*=\alpha_*^{-1}$，能标为 $1000e^{L_*}$ GeV。第二参考取连续双钟相位时，已定位一处三量相等的解，第二强度约为 $0.462309$，原周数坐标约为 $(0.14500018,0.38171141)$。[三元组区间证书](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.md)

在这处解周围固定一个充分小的相位邻域。遍历实际第二参考零点，每当其相位落入该邻域，就调节第二强度使能标精确等于 $L_*$。以全部正虚部非平凡零点为分母、按重数计，同时满足 $|w-w_*|<a$ 和 $|A-A_*|<b$ 的自然密度为

$$
d(a,b)=C ab+o(ab),\qquad 111.84<C<172.16 .
$$

这里先对固定的正容差求零点序列的自然密度，再让两项容差分别趋零。两项同时减半，在小容差极限中命中比例降至原来的四分之一。

## 固定能标后的两个行列式

记第二组末端逆耦合向量为 $\boldsymbol B(w,L,t,u,v)$。投影行 $(115,-333,218)/128$ 与 $(0,-1,1)$ 分别给出规范残差 $F,G$。当 $F=G=0$ 时，可以取第二分量 $B_2$ 为共同逆耦合。以下固定 $L=L_*$，记

$$
 M=\det\frac{\partial(F,G)}{\partial(w,t)},\qquad
 H=\det\frac{\partial(F,G,D)}{\partial(t,u,v)},\qquad
 D=A_1(w,L_*)-B_2(w,L_*,t,u,v).
$$

$A_1(w,L)$ 表示第一组在给定测试点的第二分量。在 $H$ 的三个偏导中，$w,L$ 同时固定，故其中的 $A_1$ 也可换成常数 $A_*$。原证书将轻谱带和各组阈值事件隔开，在此邻域中谱值及相邻事件之间的流均连续可微。区间计算给 $M<0$，隐函数定理给出唯一的局部函数 $w(u,v),t(u,v)$，使两项规范残差为零。缩小邻域后有 $0<t<1$。等价地，若 $Q_g=\det\partial(F,G)/\partial(w,L)$，原规范根满足 $dL/dt=-M/Q_g<0$。[原导数证书](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.py)

定义输出 $\Phi(u,v)=(w-w_*,B_2-A_*)$，其中 $t,w$ 取上述函数。在源坐标 $(w,t,u,v)$ 中，沿第三行展开 $(F,G,w,A_*-B_2)$ 的雅可比行列式得 $H$。改用 $(F,G,u,v)$ 作源坐标，同一行列式等于 $M$ 乘以 $F=G=0$ 上 $(w,A_*-B_2)$ 的二维行列式。因此 $\det D\Phi=-H/M$。若采用 $D$ 的原始写法，多出的微分是 $(\partial_w A_1)\,dw$，它对二维行列式贡献为零。

复算从上游整数外包矩阵的第 2、3 行，第 0、2 列（下标从零开始）求 $M$。$H$ 使用分块预条件后的紧区间，并直接用原区间矩阵按余子式展开，独立核对符号。表中端点向外舍入。

| 原周数坐标中的量 | 下界 | 上界 |
| --- | ---: | ---: |
| \(M\) | \(-0.136224106164\) | \(-0.120610617186\) |
| \(H\), 分块预条件 | \(-0.004313469965\) | \(-0.003165088996\) |
| \(H\), 有理区间直接展开 | \(-0.006913004795\) | \(-0.000570933683\) |
| \(\det D\Phi\) | \(-0.035763600798\) | \(-0.023234426601\) |
| \(4|M|/|H|\) | \(111.845561152015\) | \(172.158326461298\) |

## 按实际零点的编号计数

$\det D\Phi$ 在根处非零。缩小至固定开邻域 $U$，使 $\Phi$ 在其上为连续可微微分同胚。充分小的闭输出矩形落在像内。开矩形原像 $E_{a,b}$ 的边界由四条紧的连续可微弧组成，面积为零。换元给出

$$
\mu(E_{a,b})=\int_{-a}^a\int_{-b}^b\left|\det D\Phi^{-1}(x,y)\right|\,dy\,dx
=\frac{4ab}{|\det D\Phi(u_*,v_*)|}+o(ab).
$$

被积函数在原点连续，故矩形中被积函数与中心值的最大偏差趋于零，即使两边以不同速度趋零也成立。这里采用原双钟周数的 Haar 面积 $du\,dv$，整个环面面积为一。

实际第二参考的原周数为 $p_n=\gamma_n(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi)\pmod 1$，其中 $\theta_d=\arccos(1-d/1734)$。已发表的等分布论证以三个不同虚二次域的 Galois 特征分离频率，再由零点计数的均方界，把平滑反计数纵坐标的 Weyl 平均转移到实际纵坐标。对按重数计的全临界带正纵坐标，该论证无条件成立。边界面积为零遂给出 $d(a,b)=\mu(E_{a,b})$。在 RH 下，所计纵坐标全部来自临界线。[双钟等分布证明](https://github.com/the-omega-institute/trureturing-experiments/blob/5240f2851e412d145dff68f21e427484bfe703b9/experiments/ch39-omega-research/replay/ch39-dilated-zero-phase-independence.md) · [书库引用的冻结声明](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json)

整数荷只通过 $e^{4\pi i q u},e^{4\pi i q v}$ 读参考相位。两轴各平移半周给出四个互不相交的邻域，每个贡献相同的 $C$。若在双倍周数环面上计一个邻域，面积归一化后系数为 $4C$。若只以 $U$ 内的零点为分母，则原周数单邻域的条件密度还要除以 $\mu(U)$。其他分支对全域密度的贡献、给定容差下首个命中编号，以及随编号同时收紧容差的速率都需要额外估计。原第 39 章四问仍开放。

## 有理区间复算

系数复算只用 Python 标准库。输入是上游全区间复算的完整 JSON 标准输出，含末尾换行。两次已有全复算的 SHA-256 均为 `e48353c1e300541270462a705028eb766a06d01622158e0482e55cab70d99991`。脚本先核实这一散列，再读取有理区间。上游使用 Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0 和 FLINT 3.6.0。在含固定对象的实验仓库根目录执行以下命令。已有上游 JSON 时，也可把文件路径作为系数脚本的唯一参数。[上游复算](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.md#复算) · [系数复算](ch39-local-density-exact-energy-triple.py)

~~~sh
set -eu -o pipefail
replay=experiments/ch39-omega-research/replay
mkdir -p .cache
snapshot=$(mktemp -d "$PWD/.cache/density-triple.XXXXXX")
pin=6389f53789bf6c134d7a56dc4dbccfd5ea3fc121
p1=7511086aaf2db418ccf998c791ad5291fda261c8
p2=5240f2851e412d145dff68f21e427484bfe703b9
p3=05efcc1ac314b775c3d8934820d139cfbca8266a
fixed=ch39-fixed-actual-references-exact-common-scale
full=ch39-two-target-full-gauge-triple-reference-domain.py
git archive "$pin" "$replay/$full" | tar -xf - -C "$snapshot"
git archive "$p1" "$replay/$fixed.py" "$replay/$fixed.md" | tar -xf - -C "$snapshot"
git archive "$p2" "$replay/ch39-raw-mirror-enriched-4194305-forecast.py" \
  "$replay/ch39-two-independent-reference-energy-overlap.md" \
  "$replay/ch39-dilated-zero-phase-independence.md" | tar -xf - -C "$snapshot"
python3 -B "$snapshot/$replay/$fixed.py" --sources "$snapshot/$replay" --list-sources |
  sed "s|^|$replay/|" | xargs git archive "$p2" | tar -xf - -C "$snapshot"
git archive "$p3" "$replay/ch39-two-positive-zeros-common-gauge-scale.py" \
  "$replay/ch39-two-positive-zeros-common-gauge-scale.md" | tar -xf - -C "$snapshot"
python3 -B "$snapshot/$replay/$full" --sources "$snapshot/$replay" |
  python3 -B "$replay/ch39-local-density-exact-energy-triple.py"
~~~
