# 点态曲率上界与有限坐标格的丛同构判据

固定有向平坦环面 \(X=\mathbb R^d/\mathbb Z^d\) 和常系数正定度量 \(g\)。每轴等分 \(N\ge2\)，坐标格距 \(h=1/N\)。设 \(E_i\to X\) 是同秩的 Hermitian 丛，配光滑酉联络 \(\nabla_i\)，\(i=0,1\)。假定反厄米曲率满足逐点的算子余质量（comass）上界
\[
\|F_i(u,v)\|_{\rm op}\le K_i\,|u\wedge v|_g,
\qquad |u\wedge v|_g^2=g(u,u)g(v,v)-g(u,v)^2.
\]
任一顶点 \(v\) 有酉识别 \(U_v:(E_0)_v\to(E_1)_v\)。用同一组 \(U_v\) 比较每条正向坐标边 \(e:a\to b\) 的真实平行输运 \(P_i(e)\)，包括跨周期接缝的边，且
\[
\|P_1(e)U_a-U_bP_0(e)\|_{\rm op}\le\delta,\qquad 0\le\delta\le2.
\]
取逆和酉不变性给反向边同一个界。设 \(c_{jk}^2=g_{jj}g_{kk}-g_{jk}^2\)（\(j\ne k\)），\(K=K_0+K_1\)，\(\eta=2\arcsin(\delta/2)\)。以下充分条件给出光滑酉丛同构 \(E_0\simeq E_1\)：
\[
B=\frac{\sqrt{d(d+1)}}2\,\eta+
  \frac{Kh^2}{8}\sqrt{(d+1)\sum_{j\ne k}c_{jk}^2}
  <\frac{\pi}{2}. \tag{1}
\]
和取有序轴对。若只知 \(g\le\Lambda I\)，可把第二项换成 \(Kh^2\Lambda\sqrt{d(d^2-1)}/8\)。该结论适用于任意相同有限秩的酉联络，包括没有平行线分裂的联络。相应陈类相等。固定同一自旋结构和取向时，偶维 Dirac 算子的扭曲指标相等。四环面的正手征指标依此处约定为 \(\int_X\operatorname{ch}_2(E)\)，因为切丛平凡。指标约束净手征数，核的两个维数仍可随联络变化。

## 格面拼接和三角形误差

在一个格胞的共同仿射提升中写 \(x\) 的归一坐标为 \(t\in[0,1]^d\)，角点为 \(v\in\{0,1\}^d\)。令 \(w_v(x)=\prod_j t_j^{v_j}(1-t_j)^{1-v_j}\)，各因子在端点按所选位取 \(t_j\) 或 \(1-t_j\)。令 \(R_i(v,x)\) 是由 \(v\) 沿直线到 \(x\) 的输运，定义
\[
A_v(x)=R_1(v,x)U_vR_0(v,x)^{-1},\qquad
T(x)=\sum_v w_v(x) A_v(x).
\]
所有加数都是同一对纤维之间的映射。在面上，只有该面角点的权重可能非零，其权重就是同一面上的乘积权重，直线段也留在该面内。周期相邻的格胞沿共同面的提升相差整平移，投影后的直线和顶点识别一致。故各式拼成全局连续的 \(\operatorname{Hom}(E_0,E_1)\) 截面，格胞内光滑。

用联络 \(i\) 沿直线从 \(x\) 延伸酉标架。对边 \(ab\) 取放射参数 \(H(s,r)=x+r(a+s(b-a)-x)\)，\(0\le r,s\le1\)。在拉回的放射规范中，连接分量 \(\omega_r=0\)、\(\omega_s(s,0)=0\)，所以
\[
\omega_s(s,1)=\int_0^1 F_{rs}(s,r)\,dr,\qquad
\int_0^1\|\omega_s(s,1)\|_{\rm op}\,ds
   \le K_i\,\operatorname{area}_g(xab).
\]
这是三角形的非阿贝尔输运估计，三角形退化时右侧为零。曲率在酉标架中取范数，估计不交换矩阵。沿边移动单位向量在实单位球面的弧长至多这个积分。因此，记 \(H_i=R_i(b,x)P_i(ab)R_i(a,x)^{-1}\)，球面角距离 \(\angle(z,H_i z)\) 至多 \(K_i\operatorname{area}_g(xab)\)。同时逐边条件成为 \(\|H_1A_a-A_bH_0\|_{\rm op}\le\delta\)。单位向量的弦长 \(s\) 对应实球面角 \(2\arcsin(s/2)\)，故对所有单位 \(\xi\in(E_0)_x\)
\[
\angle(A_a\xi,A_b\xi)\le\eta+K\operatorname{area}_g(xab).
\]
沿两个角点间的坐标路径把边依轴序各翻一次，并把各边连到 \(x\)，可相加夹角界。所用路径最长 \(d\) 条边。

也可只用弦长证明一个直接的版本。以坐标上最近的一角为基准，各轴翻位概率 \(m_j=\min(t_j,1-t_j)\le1/2\)。对任一被翻轴，未处理的其他轴在最近侧，偏移平方至多 \(1/4\)。已处理的其他轴分布是 Bernoulli\((t_k)\)，归一偏移平方的均值为 \(t_k(1-t_k)\le1/4\)。给定该轴被翻，这些分布不变。由 \(g\le\Lambda I\)，单边三角形面积的条件期望至多 \(\Lambda h^2\sqrt{d-1}/4\)。乘权后平均翻位数至多 \(d/2\)。弦长版本沿边使用直接的 \(\delta+K\operatorname{area}_g\) 界，于是
\[
\left\|T(x)-A_{v_*(x)}(x)\right\|_{\rm op}
 \le \frac d2\delta+\frac{d\Lambda\sqrt{d-1}}8 Kh^2.
\]
右侧严格小于一也足够。最近角在中面可任选，拼接仍按 \(T\) 的同一个公式。

## 两个角点的方差

固定 \(x\) 与单位 \(\xi\)。独立取 \(V,W\)，概率分别为角点形函数 \(w_v\)。令 \(I_j=\mathbf 1_{V_j\ne W_j}\)，\(D=\sum_j I_j\)，\(s_j=t_j(1-t_j)\)，\(p_j=2s_j\)。各 \(I_j\) 独立，故
\[
\mathbb E D^2=\sum_j p_j+2\sum_{j<k}p_jp_k\le d(d+1)/4 .
\]
路径按轴序把 \(V\) 改为 \(W\)。第 \(j\) 个三角形的面积若该轴翻位，为 \(a_j=(h^2/2)|e_j\wedge Z|_g\)，这里 \(Z_k=W_k-t_k\) 对 \(k<j\)，\(Z_k=V_k-t_k\) 对 \(k>j\)，取 \(Z_j=0\)。横向各坐标独立且均值为零，\(\mathbb E Z_k^2=s_k\)。在 \(I_k=1\) 时所选位等概为零或一，所以
\[
\mathbb E[I_k Z_k^2]=s_k(1-2s_k)\le1/8 .
\]
展开 \(|e_j\wedge Z|_g^2\)，在 \(\mathbb E[D I_j a_j^2]\) 中横向的混合项都消失。事实上在 \(I_j=1\) 下 \(D=1+\sum_{\ell\ne j} I_\ell\)，每项至多乘一个其他轴的指标，混合项至少有一个剩下的独立零均值因子。对 \(k\ne j\)，对角项系数为
\[
 \mathbb E[D I_j Z_k^2]
 =p_j\left(s_k+s_k(1-2s_k)+s_k\sum_{\ell\ne j,k}p_\ell\right)
 \le p_j(d+1)/8 .
\]
因此由 Cauchy–Schwarz 和 \(p_j\le1/2\)，
\[
\mathbb E\left(\sum_j I_j a_j\right)^2
 \le \sum_j\mathbb E[D I_j a_j^2]
 \le \frac{h^4(d+1)}{64}\sum_{j\ne k}c_{jk}^2.
\]
令 \(L=\eta D+K\sum_j I_j a_j\)。由 \(L^2\) 范数的三角不等式，\((\mathbb E L^2)^{1/2}\le B\)。球面角至多 \(\min(\pi,L)\)。函数 \(q\mapsto \cos(\min(\pi,\sqrt q))\) 在 \(q\ge0\) 上凸且递减。在 \(0<r=\sqrt q<\pi\) 时二阶导数为 \((\sin r-r\cos r)/(4r^3)\ge0\)，在 \(q=\pi^2\) 与常数部分以零斜率相接。Jensen 不等式给
\[
\|T(x)\xi\|^2
 =\mathbb E\operatorname{Re}\langle A_V(x)\xi,A_W(x)\xi\rangle
 \ge\mathbb E\cos(\min(\pi,L))
 \ge\cos B>0 .
\]
于是 \(T\) 在各点可逆，且最小奇异值至少为 \(\sqrt{\cos B}\)。用局部平滑和单位分解在此裕量内一致逼近，所得光滑截面仍处处可逆。取其极分解的酉因子得到光滑酉丛同构。极因子无需把两个联络互相拉回。对于固定自旋结构，丛同构后可用联络的仿射路径连接两扭曲 Dirac 算子，指标沿 Fredholm 连续路径恒定。

## 原五线参考与每轴五等分

四个坐标步的 Gram 为 \(G=I_4-J_4/5\)，\(J_4\) 是全一矩阵。第五步为负的四步之和，判据只用前四步。参考曲率以周表示为 \((S,L,-S-L,S,-S)\)，在顺序 \((12,13,14,23,24,34)\) 下，\(S=(1,0,0,0,0,0)\)，\(L=(0,1,-1,1,-1,3)\)。按 \(c_1=iF/(2\pi)\) 约定，反厄米曲率为 \(-2\pi i\) 乘这些实二形式。参考行列式平凡。零平坦扭转用作数据示例，有指定平坦周期时，应使用对应的参考边输运。平坦项不改曲率帽和指标。[固定五线模型与五步数据](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-five-step-orientation-loop.md)

\(G^{-1}=I_4+J_4\)，\(\det G=1/5\)。二形式的 Gram 元是 \(G^{-1}_{ik}G^{-1}_{jl}-G^{-1}_{il}G^{-1}_{jk}\)。因此五个平方范数为 \((3,15,18,3,3)\)，Pfaffian 为 \((0,0,3,0,0)\)。实二形式在正交基有两个标准反对称块，强度的平方和等于范数平方，积等于 \(\operatorname{Pf}^2/\det G\)。故五个平方余质量为 \((3,15,15,3,3)\)。对角酉曲率在每个二平面上的算子范数取五线中的最大，取所有二平面的上确界仍是五个余质量的最大。因此 \(K_0=2\pi\sqrt{15}\) 恰为参考的点态算子余质量。正向基本胞的坐标体积为一，\(\int_X\operatorname{ch}_2(E_0)=\sum_j\operatorname{Pf}_j=+3\)。

\(c_{jk}^2=3/5\) 对所有 \(j\ne k\)，所以式 (1) 化为
\[
\sqrt5\,2\arcsin(\delta/2)+\frac{3(K_0+K_1)}{4N^2}<\frac{\pi}{2}.
\]
若 \(K_1\le K_0\) 且 \(\delta=1/1000\)，每轴 \(N=5\) 即可。在 \(3<\pi<22/7\)、\(\sqrt{15}<31/8\)、\(\sqrt5<9/4\) 和 \(2\arcsin(\delta/2)\le2\delta\) 下，左侧严格小于 \(20523/14000<3/2<\pi/2\)。所需输入是 625 个顶点的酉识别和 2500 条正向标记边的统一误差界。复算使用覆盖空间内的上三角联络势与周期换基，以精确有理数生成零平坦扭转的参考边相位，并核对所有 3750 个坐标小面和原点的四个坐标周期。[固定逐边相位公式](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-smooth-holonomy-small-energy.py)

## 读数、归一和先前结果

\(\delta\) 为单位矩阵输运之间的算子弦长。一条已对齐边的相对酉矩阵若有最大主辐角 \(a\in[0,\pi]\)，弦长就是 \(2\sin(a/2)\)。若实验所用口径是**该同一相对矩阵**的 \(b=1-\operatorname{Re}\operatorname{tr}(U)/5\)，则弦长至多 \(\sqrt{10b}\)，因为 Frobenius 范数平方为 \(10b\)。若两边输入为测量值，分别有逐边算子标定界 \(\epsilon_0,\epsilon_1\)，应将它们同对齐后的测量残差相加。不同边各自拟合一个共轭不能建立共同顶点识别的假设。曲率帽的单位是**弧度每 \(g\)-面积**，四环面坐标小面的 \(g\)-面积为 \(\sqrt{3/5}/N^2\)。周归一的点态帽须乘 \(2\pi\)。离散小面的和乐角可由曲率帽乘以物理面积控制。反向推断点态帽需要对所有点和切平面有任意小尺度的相应面积估计，固定格面上的小口径不足以给出这种控制。

此前的半格 55 个归一复迹利用五线平行分裂、平凡行列式、能量和总 Maxwell 残量来识别正三指标，读数不需给线贴标签。本判据用完整的逐边输运及共同顶点识别，曲率条件是点态上界。两类输入各有独立适用范围。已知的光滑管反例甚至可以在平凡丛上完全复制整张有限图的输运，并使积分能量任意小，故逐点条件有实际作用。未知联络能否由微观动力学导出该上界，或能否独立标定该上界，是额外的输入问题。这里的 \(+3\) 是拿到这些输入后的连续指标。[55 个迹的固定证书](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-gauge-invariant-chiral-index.md) · [完整格链的管反例](ch39-smooth-holonomy-small-energy.md)

- Lüscher 在四维超立方 \(SU(2)\) 格上用小格面作用密度定义整数拓扑荷，并核对经典连续极限。Phillips–Stone 1986 在四维单形格上由足够小的 \(SU(2)\) 格面乘积得到带近似过渡函数的唯一主丛。其 1990 年文章扩展到复一般线性群的单形格联络和陈类计算。这三项给出格规范场定义拓扑扇区的先例。式 (1) 直接从两个光滑酉丛的实际输运出发，采用逐边噪声与连续曲率帽，通过全局丛映射得出同构。对仅有的离散链，光滑实现是另一个存在性问题。这三处历史结论按期刊摘要核对。[Lüscher 1982](https://doi.org/10.1007/BF02029132) · [Phillips–Stone 1986](https://doi.org/10.1007/BF01211167) · [Phillips–Stone 1990](https://doi.org/10.1007/BF02161414)
- Christiansen 的命题 3.1 给出矩形和乐与曲率的精确积分关系。这里复用酉输运保范数的基本估计思路，三角形版本由上面的放射规范直接推出。Adams 在定理中对平坦四环面上连续 \(SU(N)\) 场的采样证明了充分细格时的 overlap 指标对应。本文只比对连续丛及连续指标，式 (1) 没有 Wilson 核质量或格算子谱隙的结论。原十三格实验另行验证其指定 Wilson 核和格指标。[Christiansen，命题 3.1](https://arxiv.org/pdf/1307.3376) · [Adams，四环面连续极限](https://arxiv.org/pdf/hep-lat/0009026) · [原十三格实验](ch39-rank-five-lattice-chiral-three-index.md)

## 复算

在归档复算目录运行 <code>python3 -B ch39-curvature-cap-link-index.py</code>。本程序只用 Python 标准库，从相邻的固定五步模型读取整数曲率。输出为同目录的 JSON。加 <code>--links</code> 可同时输出 2500 个参考矩阵的相位分子，每边按五线顺序，以 \(25\) 为分母并按周取模。数据还对若干有理格内位置枚举角点对，交叉核对二阶矩公式，连续位置的保证来自上述证明。[复算程序](ch39-curvature-cap-link-index.py) · [精确数据](ch39-curvature-cap-link-index.json)
