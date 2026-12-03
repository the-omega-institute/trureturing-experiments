# 原双钟味参考点的全阶 Poisson 对数行列式驻点排除

**模型内书面证明与 Arb 区间证书。** 固定十九点贝伦德球壳、原 724 和 804 双钟、原三条软化辐边，以及原高度无关 Wilson 味真空证书的参考点。对任意角度无关的衰减率 \(0<r<1\)，给每圈权 \(r^k/k\)，裸作用沿双钟同转的方向导数大于 \(3.5r\)，原辐边软化后仍大于 \(3.49r\)。因此参考点在模型的每个正零点高度都无法驻定。结论也覆盖非平凡正混合及局部相对作用的 Abel 端点 \(r=1\)。[原作用][action] · [参考点证书][target] · [软化定律][softening]

## 双钟相位与三角面取向

写 \(t=(x,y)\)，取 \(t_*=(-523/50000,-523/50000-\eta_-)\)。\(\eta_-\) 是原参考角例程返回的第一支，用第 11661 枚正黎曼零点的六面味读数确定。逐面复算给出 \(-0.149655763810769<\eta_-<-0.149655763810768\) 弧度。这与有限尾界中 \(x-y=-d\) 的支一致，其中 \(d=-\eta_-\)。[双钟根与参考支][reference] · [六面读数][flavor] · [有限尾界][tail]

三角面取 \(i\to j\to k\to i\)，其中 \(i<j<k\)。反向边取原有向输运的共轭，两只钟的指数也取反。将带钟频率 \(m_T\) 归到字典序非负的一支时，同时共轭原生相位 \(z_T\)。这样保留了实 Wilson 能及其对 \(t\) 的导数。记 \(s_T=1\) 表示该面含一条软辐边，其余为零。复算逐面核对整数相位与原作用，包括零频面和每个软化标记。整数相位在 \(\mathbb Q(\sqrt{-867})\) 中乘接后归一为单位相位，保留原平方弦距 200 处的符号翻转。极点辐边没有钟，也没有该翻转。[原图及边取向][geometry] · [整数三角枚举][triangles]

| 频率 \(m_T\) | 三角面数 | 软化面数 |
| --- | ---: | ---: |
| \((0,0)\) | 433 | 21 |
| \((1,0)\) | 42 | 3 |
| \((0,1)\) | 42 | 3 |
| \((1,-1)\) | 12 | 0 |
| 合计 | 529 | 27 |

96 个带钟面中有 6 个软化面。零频面在以下相对作用和梯度中恒为零。

## 全阶求和与导数符号

令 \(u_T(t)=z_T\exp(i\,m_T\cdot t)\)。沿用原作用的逐面符号，在 \(0<r<1\) 时有
\[
\sum_{k\ge1}\frac{r^k}{k}\Re\bigl(z_T^k-u_T(t)^k\bigr)
   =\log|1-r u_T(t)|-\log|1-r z_T|.
\]
这是标量 \(1-r u_T\) 的对数行列式实部在两相位处的差。固定 \(r<1\) 时，角梯度级数逐面由几何级数一致控制。原能量中负号后的余弦求导给出 \(+k m_T\Im(u_T^k)\)。所以其求和核为
\[
K_r(u)=\Im\frac{ru}{1-ru}
      =\frac{r\,\Im u}{1-2r\Re u+r^2}.
\]
在 \(t_*\) 处记裸梯度 \(G=\sum_T m_T K_r(u_T)\)，软化响应梯度 \(B=\sum_T s_T m_T K_r(u_T)\)。原辐边亏额 \(\delta\) 把逐面能量乘以 \(1-\delta s_T\)，因此物理梯度为 \(G-\delta B\)。这里的软化作用是逐面系数，定义在全阶求和之外。[原四列梯度][target] · [原逐面系数][action]

## 投影的严格下界

对六个活跃软化面，证书给出 \(\Re u_T>0.99\)。两组各有三个面，\(\Im u_T\) 分别落在 \((0.04719,0.04720)\) 和 \((0.08891,0.08892)\)。由
\[
D_T(r)=1-2r\Re u_T+r^2=(r-\Re u_T)^2+(\Im u_T)^2
\]
可见这些面的分母在 \(0\le r\le1\) 上为正且至多为一，也至少为 \((\Im u_T)^2\)。故对 \(0<r\le1\)，
\[
B_x>0.14157\,r,\qquad B_y>0.26673\,r,\qquad
0<B_x+B_y<\left(\frac{3}{0.04719}+\frac{3}{0.08891}\right)r<100r .
\]

取未归一方向 \(v=(1,1)\)。由 \(v\cdot(1,-1)=0\)，\(v\cdot G/r\) 只含两组共 84 个单钟面。校验器把该投影写成各 \(D_T(r)\) 的倒数乘有符号分子之和，用闭二分区间覆盖 \([0,1]\)。每次二分都保留两个子区间，并且只在所有分母的区间下界为正、整个投影的区间下界大于 \(7/2\) 时接受。224 位 Arb 复算接受 24 段，最大端点分母为 2048，得 \(v\cdot G>(7/2)r\) 对所有 \(0<r\le1\) 成立。

原亏额为 \(\delta=(23/25)2^{-20}/(\gamma^2+c_0)\)，其中 \(c_0>0\)，正零点的第一枚高度大于 14。因而整个原物理亏额范围以及单位辐边极限均落在 \(0\le\delta<4.48\times10^{-9}\)。有
\[
v\cdot(G-\delta B)>(7/2-100\delta)r>3.49r.
\]
故沿 \(-v\) 小幅移动会降低作用。这条变化也保持 \(x-y=\eta_-\)。

## \(r\to1\) 与正混合

证书对每个活跃面给出 \(2(1-\Re u_T(t_*))>0.00000167\)。活跃面有限，故在目标的一个共同邻域，所有活跃分母 \((1-r)^2+2r(1-\Re u_T(t))\) 在 \(0\le r\le1\) 上统一远离零。将相对作用的参照点取为 \(t_*\)，逐面写成 \(\log|1-r u_T(t)|-\log|1-r u_T(t_*)|\)，即可在 \(r=1\) 处定义光滑局部相对作用。这给出 Abel 极限及其梯度。\(r=0\) 的梯度为零，上述投影除以 \(r\) 后连续延拓到该端点。端点论证使用局部相减后的作用。

设 \(\mu\) 为 \([0,1]\) 上角度无关的非负测度，且 \(0<a_1=\int r\,d\mu(r)<\infty\)。在上述共同邻域，逐面导数和相对作用差均有常数乘 \(r\) 的上界。支配收敛给出积分下求导。积分后的裸投影大于 \((7/2)a_1\)，软响应两分量分别大于 \(0.14157a_1\) 和 \(0.26673a_1\)，物理投影大于 \(3.49a_1\)。这允许测度含 \(r=1\) 原子。

若采用原归一绕行权模型，令 \(a_k=\int r^k/k\,d\mu(r)\)，并要求 \(W=\int -\log(1-r)\,d\mu(r)<\infty\)。由非负性有 \(W=\sum_{k\ge1}a_k\)。未求和的相对能量级数可绝对积分，归一权 \(w_k=a_k/W\) 的各投影下界以 \(w_1=a_1/W\) 替换 \(a_1\)。此梯度证明只需局部分母界，允许绕行权的第一矩无穷。若 \(W\) 无穷，局部相对作用与上述 \(a_1\) 界仍有定义。

## 与旧证书的关系及适用范围

`6a2e614e` 用第 105 圈的对偶与全局能量竞争点，给出有限支撑必要份额及对非单调无限尾的排除条件。其 \(r^k/k\) 正混合的指数包络条件要求传播率至多 \(0.99\)。已有全阶单调权定理还覆盖可求和的单调权的全局取小。这里直接证明固定参考点在每个物理亏额下都无法驻定，量化了裸作用和软化响应，覆盖任意逼近 \(1\) 的衰减率以及满足局部积分条件的 Abel 端点。有限阶计算只用于复核导数符号，全阶投影界来自闭式核及连续区间覆盖。[有限尾界][tail] · [全阶单调权的全局证书][monotone]

排除对象是第三问中用指定 Poisson 权选择这一个原双钟味参考真空的机制。结论假设逐面可加、同一标量权用于全部面，以及原软化系数。第三问仍需从微观作用导出选权并验证质量、混合和质子保护。第一问的规范与希格斯动力学、第二问的相互作用手征世代、第四问的自旋二引力及宇宙学常数仍待同一作用推导。其他味相位、一般正权、带自旋或秩扭转的传输，以及可抵消该梯度的附加相互作用在本结果的适用域之外。[四问与联合验收][questions]

## 复算

从本目录或完整复算包的解压目录运行，环境为 Python 3.12 与 python-flint 0.9.0。校验器使用同目录的原作用、整数三角枚举和参考角例程。也可把固定实验提交 `fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8` 的 `experiments/ch39-omega-research/replay` 目录作为可选路径参数。程序逐面核对 529 个相位和标记，在 \(r=1/2\) 将原四列梯度之和复算至第 160 圈，与闭式核的各列差严格小于 \(96\cdot2^{-160}\) 的解析尾界。源相位的取向检验与连续区间覆盖均可离线重放。[复算脚本][verifier]

```sh
python3 -B ch39-poisson-logdet-stationarity.py
```

[action]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-mincut-global-winding.py
[target]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-height-independent-flavor-vacuum.py
[softening]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-three-ray-chiral-boundary.py
[reference]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-mincut-reference-ckm-action.py
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-chiral-neutral-flavor-phase.py
[geometry]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py
[triangles]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-mincut-real-triangle-tomography.py
[tail]: https://github.com/the-omega-institute/trureturing-experiments/blob/6a2e614ef5e94d0c6d23d74ff460933566fe58fd/experiments/ch39-omega-research/replay/ch39-positive-transfer-winding-tail.md
[monotone]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-monotone-winding-action.py
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/README.md#01-origin-of-the-four-questions-and-the-scientific-weight-of-04
[verifier]: ch39-poisson-logdet-stationarity.py
