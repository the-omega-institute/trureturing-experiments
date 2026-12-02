# 六边球壳相位的精确几何因子与十三个夸克味读数

固定半径平方为 \(867\) 的十九站球壳、原来的 \(135\) 条边和极点平行运输。考虑闭路 \(C=(0,7,2,9,12,13,0)\) 及坐标置换得到的六个有向闭路。用每条闭路的**完整**和乐替换中性六面探针的相对钟，先等权平均六个实味坐标，再用原 Yukawa 矩阵读数。令 \(d\) 是原差钟，以周为单位。下式在整圆精确成立：
\[
c(d)=
\sqrt{\frac{7080623907788318976}{7258667016988758007}}\,\cos(2\pi d).
\]
平方根取正根。系数完全由有限格点的整数坐标决定。指定这条闭路及平均规则是模型的离散选择。[原图的边与极点运输](https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py) · [原六面与味矩阵](https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-chiral-neutral-flavor-phase.py)

**在整个 \(|d|\le10^{-7}\) 周内**，九个 CKM 模方、三个下型 Yukawa 奇异值和有号 Jarlskog 不变量 \(J\) 均落在各自六面参考值的千分之一相对容差内。这些参考值来自编号 11661 的固定标定，包含已经输入的味信息。下表给出逐组最坏相对偏差的严格上界。[复算程序](ch39-six-edge-algebraic-quark-observables.py)

| 读数 | 项数 | 相对偏差上界 |
| --- | ---: | ---: |
| 所有 \(|V_{ij}|^2\) | 9 | \(0.000885\) |
| 下、奇、底型的三个 Yukawa 奇异值 | 3 | \(0.000000157\) |
| 有号 \(J\) | 1 | \(0.000541\) |

## 从整数坐标得到振幅

按原源文件对格点排序，此闭路的平方弦长依次是 \(724,804,296,224,504,296\)。顶点为 \((1,5,29),(13,23,13),(5,1,29),(7,17,23),(11,25,11),(17,7,23)\)。所有被平均的闭路都沿正向经过一次 \(724\) 边，反向经过一次 \(804\) 边，故其钟因子均为 \(\exp(2\pi i d)\)。

对每条有向边的常数相位，写 \(z=(x+i\sqrt3\,y)/|x+i\sqrt3\,y|\)。源式的虚部含 \(\sqrt{867}=17\sqrt3\)，故 \(x,y\) 可取整数。沿路相乘时只需把 \((x,y)\) 与 \((v,w)\) 换为 \((xv-3yw,xw+yv)\)，再约去正的最大公约数。六条闭路各有三条给 \((9782883,851122)\) 与其共轭。它们的均值是正实数 \(R\)，满足 \(R^2=31901599930563/32626008589447\)。原六个 \(32,724,804\) 三角形统一钟方向后同样分成共轭的三对，整数对为 \((816,\pm23)\)，其实振幅 \(A\) 满足 \(A^2=221952/222481\)。相乘即得 \(c(d)\) 的系数。

## 规范与味的共同编号

以固定矩阵 \(Y(c)\) 形成 \(H=YY^\dagger\)。区间计算隔离其三个正本征值，读出三个谱投影的对角元、三个本征值的正平方根，以及
\[
J=\frac{\Im(H_{01}H_{12}H_{20})}
{(\lambda_1-\lambda_0)(\lambda_2-\lambda_0)(\lambda_2-\lambda_1)} .
\]
在输入端将整段 \(c(d)\) 一次包入闭区间，随后逐项与同一矩阵在参考值上的读数比较。证书采用 256 位 Arb 球算术。

四枚实际正 ζ 零点的原生差钟都在这一带内。编号 \(1\,665\,780\,304\) 与 \(2\,852\,211\,511\) 在同一给定能标、固定两档标量质量和整个实测顶参数带上已满足规范极差 \(<0.001\)。编号 \(991\,831\,665\) 与 \(1\,939\,980\,794\) 有各自所属的纯规范固定能标见证。规范部门沿用原双钟和场表。这里得到的联合结果依赖选用的六边味观测与已校准的 Yukawa 系数。由同一主作用选择闭路、场表及真空仍是第 39 章的开放步骤。[四枚零点的隔离](https://github.com/the-omega-institute/trureturing-experiments/blob/270c4a4841633c8d59ce70e96c814b07603055d3/experiments/ch39-omega-research/replay/ch39-difference-clock-event-fft.md) · [两枚同能标全顶带证书](https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md) · [两套规范谱上的原共钟排除](https://github.com/the-omega-institute/trureturing-experiments/blob/1e48b7f0d08621eddb80d55d87d6851e4dad9168/experiments/ch39-omega-research/replay/ch39-native-q1-q3-all-scale-exclusion.md)

在复算目录或公开复算包解压根目录运行下列命令。

~~~sh
python3 -B ch39-six-edge-algebraic-quark-observables.py
~~~
