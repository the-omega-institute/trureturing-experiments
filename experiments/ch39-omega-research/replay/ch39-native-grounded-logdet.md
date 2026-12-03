# 十九点原生带荷高斯行列式的参考味相位排除

**证据等级。** 256 bit Arb/Acb 球算术严格区间与下述代数证明，属于指定有限模型的证书。四维主联络作用及全部四问仍待推导。

## 固定输入与规范

冻结源码为 [fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8](https://github.com/the-omega-institute/trureturing-experiments/tree/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay)。按其中 `ch39-shell-clock-holonomy.py` 的原顶点编号、135 条无向边、整数 Berry 分子和有向钟指数建图。对于升序端点 $i<j$，设 $g_{ij}=(u+i\sqrt3v)/\sqrt{u^2+3v^2}$，$a_{ij}=1_{d=724}, b_{ij}=1_{d=804}$。取
$$
 H_{ii}=\deg(i),\qquad H_{ij}=-[g_{ij}e^{i(a_{ij}x+b_{ij}y)}]^q,\qquad H_{ji}=\overline{H_{ij}}.
$$
删去极点 $(17,17,17)$ 的行列，保留其所有边在其他顶点上的对角贡献。单位边权、零裸质量。钟角用弧度，升序矩阵元的正号与冻结 `ch39-arc-relative-determinant.py` 一致。所有极点边的钟指数为零且 Berry 为一，故原参考规范与此处接地规范一致。统一的标量归一化 19 只给 log det 加常数。

冻结的 `ch39-height-independent-flavor-vacuum.py` 采用 `reference_angles(flavor)[0]`。六个 $(32,724,804)$ 三角的有向统一几何分子恰为三对 $816\pm23i\sqrt3$，所以正弦系数精确消失。记第 11661 枚实际正零点高度为 $\gamma$，则参考角为
$$
 d=-\arccos\cos[\gamma(\theta_{724}-\theta_{804})],
 \quad\theta_l=\arccos(1-l/1734).
$$
严格包围 $d\in(-0.14965576381078,-0.14965576381076)$，目标 $x_*=-0.01046, y_*=x_*-d\approx0.1391957638107688545$。冻结源码直接交叉检查了该分支、全部整数边和 Berry 相位。全部六个源码文件 SHA-256 登记于 JSON。

## 代数与区间证书

极点与每个其余顶点相连。对 $z\in\mathbb C^{18}$，令 $z_{pole}=0$，则
$$
 z^*H_qz=\sum_{i<j\text{ edge}}|z_i-[g_{ij}e^{i(a_{ij}x+b_{ij}y)}]^qz_j|^2\ \ge\|z\|^2.
$$
因此 $H_q\succeq I$，$S_q=\log\det H_q$ 在整个角环面实解析。Jacobi 公式为 $\partial_j S=\operatorname{tr}(H^{-1}\partial_jH)$，
$$
 \partial_{jk}S=\operatorname{tr}(H^{-1}\partial_{jk}H-H^{-1}\partial_kH H^{-1}\partial_jH).
$$
非对角元的角导数由乘子 $iqa,iqb$ 生成，对角导数为零。Acb 对逆矩阵、迹及实部作外包围。

| 作用 | 在目标处 $\partial_x S$ 的严格区间 | $\partial_y S$ 的严格区间 |
| --- | --- | --- |
| $S_2$ | (-0.072838,-0.072837) | (0.240879,0.240881) |
| $S_{-4}$ | (-0.223211,-0.223210) | (0.753746,0.753747) |
| $S_2+S_{-4}$ | (-0.296049,-0.296047) | (0.994625,0.994628) |

共同降能方向为 $(0,-1)$。任意常数 $c_2,c_{-4}>0$ 时，该方向的导数严格小于 $-0.240879c_2-0.753746c_{-4}<0$。因此全部正混合、两个单独扇区与等权和均无此驻点或局部极小。两扇区各自的 Hessian 在该点正定，故其正混合也正定，但一阶必要条件已失败。

整数图证书还逐边核对了交换后两空间坐标的反射保持钟指数且共轭 Berry 分子，极点固定。于是该置换将 $H_q(x,y)$ 变为 $\overline{H_q(-x,-y)}$，故 $S_q(x,y)=S_q(-x,-y)$。另有 $H_{-q}=\overline{H_q}$，$S_{-q}=S_q$，各轴周期 $2\pi/|q|$（非零整数 $q$）。零相位为驻点，镜像目标同样被排除。结论只覆盖这里的单位权接地行列式及所列正混合。

## 四问的精确范围

直接约束第三问的候选味真空选择环节。第一问的规范阈值与希格斯质量、第二问的四维手征三代、第三问的完整汤川和重子算符选择定则、第四问的引力传播子与非循环暗能量推导，均需要从同一微观作用另行确定。此有限高斯积分未给出那些推导，整体完成数 0/4。

## 复算

使用 Python 与 python-flint 0.9.0。独立计算无需其他数据文件。

```sh
python3 experiments/ch39-omega-research/replay/ch39-native-grounded-logdet.py
```

要同时交叉校验冻结源码，从实验仓库根目录运行（源提交若在另一分支，可先以 `git fetch origin fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8` 取得提交）。

```sh
pin=fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8
replay=experiments/ch39-omega-research/replay
source_dir=$(mktemp -d)
for file in ch39-shell-clock-holonomy.py ch39-height-independent-flavor-vacuum.py ch39-mincut-reference-ckm-action.py ch39-chiral-neutral-flavor-phase.py ch39-arc-relative-determinant.py ch39-shell-clock-ckm-blocks.py; do
  git show "$pin:$replay/$file" > "$source_dir/$file"
done
python3 "$replay/ch39-native-grounded-logdet.py" --frozen-replay "$source_dir"
```

普通模式与 `python3 -O` 的冻结交叉校验均通过，标准输出完全一致。[计算程序](ch39-native-grounded-logdet.py) · [机器证书](ch39-native-grounded-logdet.json)
