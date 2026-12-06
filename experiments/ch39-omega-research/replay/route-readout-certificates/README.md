# 回路的有限数值证书

三维码完整信号态的唯一性证明使用一个负特征线满支撑的三维矩阵。在本目录执行 `python3 query-notes/stabilizer_signal_uniqueness.py` 可核验全部十二个特征值的符号与两个混合谱块的非零耦合。[完整证明](query-notes/stabilizer-signal-uniqueness.md)

这组脚本复算八拍回路的素数读数与六段路径的格拉姆观测。测试环境为 Python 3.11、python-flint 0.8.0。四个零点脚本采用 128 位 Arb 区间运算，每个输入纵坐标的半径为 3 × 10⁻⁹。

稳定子基概率唯一性的证明使用一个负特征线满支撑的三维矩阵。在本目录执行 `python3 query-notes/stabilizer_probability_uniqueness.py` 可独立核验该矩阵的惯性与两个耦合系数。[完整证明](query-notes/stabilizer-probability-uniqueness.md)

从 [Odlyzko 的前十万个零点表](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1) 取得原始文件 `zeros1`。其 SHA-256 为 `3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632`。各脚本在计算前核对输入指纹。

```sh
python3 -m pip install python-flint==0.8.0
python3 coherent_return.py zeros1
python3 register_bank.py zeros1 63
python3 quadrature_samples.py zeros1
python3 detuned_quadrature.py zeros1
python3 gram_witnesses.py
python3 shared_axis_rank.py
python3 corner_return_variation.py
python3 dyadic_planar_phases.py
```

最后两个脚本从给定种子枚举 152 对六段几何路径，使用精确有理矩阵。每个四拍排程对应一对路线及两份正半定协方差矩阵，共 35 条。矩阵的条目依次为三个对角元与位置 (1,2)、(1,3)、(2,3) 的非对角元。协方差、迹与全部被观测的格拉姆条目由脚本逐项检验。七组六拍排程的满秩计算见 `shared_axis_rank.py`。[四拍见证](four-tick-witnesses.json)

The four zero-table programs print the coherent return, six-bit register margins, per-channel sample counts and detuned quadratures. All use the exact input bytes identified above. The two Gram programs use rational matrix arithmetic. The witness file gives the two integer-coordinate paths (divide each vertex by six) and both rational covariance matrices for each of the 35 four-tick schedules. Running `gram_witnesses.py` verifies positive semidefiniteness and all observed entries before emitting each witness. Running `shared_axis_rank.py` checks all seven six-tick schedules on the 152 pairs and prints the exact squared half-gap for the unknown sharing probability.

平面相位脚本无需零点文件。它以精确有理运算验证八点配方，并构造消去前 32 阶谐波的 64 个带正权重的有理单位相位。[数学陈述与完整证明](https://github.com/the-omega-institute/trureturing-books/issues/6142#issuecomment-7435148463)

角返回脚本采用标准库有理数计算 64 个后缀三角形在原点重抽和继承方向时的归一化投影面积。它核对三次与七次返回的全变差，以及从两个获益门变为一个获益门的首个整数。可在本目录运行 `python3 corner_return_variation.py`。[数学推导](https://github.com/the-omega-institute/trureturing-requests/issues/1594#issuecomment-7436145709)

四位角度查表的六视角比较使用标准库。从本目录运行 `python3 angular_six_views.py` 可复核分离观测与同射线联合观测的秩。运行 `python3 angular_contrast_capacity.py` 可核对掩码下的四组碰撞、固定行列边际的相对相位上界和均匀面积算例。[书面证明](https://github.com/the-omega-institute/trureturing-books/issues/6142#issuecomment-7436837987)

运行 `python3 signed_zero_quadratures.py zeros1` 可用同一份已核验的零点表重算有符号双钟的单点间隔、双延迟统一灵敏度与十单位时间窗内的首高度偏差。它另以精确分数核对一个三高度实例的双侧边际。[推导](https://github.com/the-omega-institute/trureturing-books/issues/6142#issuecomment-7436992995)

运行 `python3 complete_gate_height.py` 可验证 64 门有理探针最优高度的完整阶梯。前四个可改善最小角间隔的高度为 9、15、47、115。[逐预算计算与证明](complete-gate-height.md)

有理探针的高度取互素整数四元数的平方范数。运行 `python3 rational_gate_height.py` 可复算最优点附近两支重叠度多项式，以及产生锐下极限的连分数探针。[高度界与证明](rational-gate-height.md)

运行 `python3 tangent_shared_marker.py` 可精确复算同一随机标架内，第三轴标记与边轴半转的联合读数。运行 `python3 tangent_frame_clock.py zeros1` 可用表中带号零点验证两个奇异延迟的区间及相应的双倍延迟响应。[共同标记证明](https://github.com/the-omega-institute/trureturing-requests/issues/1616#issuecomment-7437397853)

运行 `python3 inverse_frame_returns.py` 可对全部 24 种立方体旋转复算回程相合的五类碰撞概率，并从边轴半转、体对角线三分之一转的两个非返回率恢复两种标架抽样参数。[逆路径证明](https://github.com/the-omega-institute/trureturing-books/issues/6142#issuecomment-7437719687)
