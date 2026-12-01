# 第 34 枚实际零点的双倍荷核在一整圈平坦色和乐上指数为零

固定原十九站壳、第 34 枚实际正零点、$13^4$ 周期格、闭合有序第五步和 Wilson 质量 $139/40$。令 $\theta\in(\mathbb R/2\pi\mathbb Z)^4$ 为 $u^c$ 的一个反基本色字符。每个字符的核有 $4\cdot13^4=114244$ 维。用 $|\theta_j|_{2\pi}$ 表示到 $0$ 的圆周距离，谱隙为 $\min_{\lambda\in\sigma(H)}|\lambda|$。

| 字符范围 | 完整核谱隙严格下界 | 净指数 |
| --- | ---: | ---: |
| $\theta=(t,0,0,0)$，任意 $t\in\mathbb R/2\pi\mathbb Z$ | $1/60$ | $0$ |
| $\theta_1$ 任意，后三角各满足 $|\theta_j|_{2\pi}\le 1/40$ | $1/200$ | $0$ |
| $\theta$ 在 $\pm(4\pi/5)(1,1,1,1)$ 任一闭盒内，逐角半宽 $1/125$ | $1/200$ | $0$ |

四条基本环的 $\mathrm{SU}(3)$ 和乐两两对易，因而在共同幺正基下对角化。反基本表示对逐色特征值取共轭，三个反基本色字符仍在每个方向相乘为 $1$。若三个字符均落入表中区域的并集，完整 $u^c$ 核的指数为三项之和，谱隙为三项的最小值。特别地，第一条色环可取任意 $\mathrm{SU}(3)$ 元素，其余三条取单位元，此时全表示谱隙严格大于 $1/60$。原模型中 $u^c$ 缺少三份净手征模的判定延伸到这一整族。现有证书未覆盖完整 $\mathrm U(1)^4$ 上的带纹理核。原书四问仍开放。[单位色处的五表示计算](https://github.com/the-omega-institute/trureturing-experiments/blob/01e1ccff6bb123a34067a87dbe833f62285148b9/experiments/ch39-omega-research/replay/ch39-real34-five-representation-indices.md) · [原书 §33.9.4](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#sec-ch39-11-4)

## 带号输运与周期截面

超荷为 $6Y=-4$，弱权为零，故 $u^c$ 的磁线幂是 $-2$。令 $a,b$ 为第 34 枚高度乘以弦长码 $724,804$ 相对于 $244$ 的原壳角差。地址 $(p,q)$ 的前向纹理相位取 $\exp[-2i(pa+qb)]$。程序读取整段认证高度球，用 Arb 重算第 34 枚零点并核对高度包含关系。用公开固定版本的地址程序独立导出 425 条改边，按周期站点、步号排序后的有序地址哈希见下。五条步长依次是 $e_1,e_2,e_3,e_4,s_5$，其中 $s_5=-e_1-e_2-e_3-e_4$。在全体 $13^4$ 个起点逐一核查第五步地址抵消先行四步的地址。[公开闭合地址](https://github.com/the-omega-institute/trureturing-experiments/blob/01e1ccff6bb123a34067a87dbe833f62285148b9/experiments/ch39-omega-research/replay/ch39-closed-five-link-three-clock38.py) · [带号表示](https://github.com/the-omega-institute/trureturing-experiments/blob/01e1ccff6bb123a34067a87dbe833f62285148b9/experiments/ch39-omega-research/replay/ch39-sm-clock38-representation-indices.py)

取每坐标 $[-6,6]$ 为周期基本域。全部 259 个纹理支撑站点及改边端点位于其内部。令提升的波函数满足 $\psi(x+13e_j)=e^{i\theta_j}\psi(x)$，把平坦色相位放在周期截面。设 $U$ 是支撑站点的四自旋等距嵌入。此时 $H_\theta=H_{0,\theta}+UKU^*$，其中 $H_{0,\theta}$ 是带色边界的自由核，$K$ 是与 $\theta$ 无关的 $1036$ 维纹理改边矩阵。完整核包含周期截面的所有输运，包括第五步可能同时绕过多条截面。每个有序五步字在提升格的总步长为零，平坦色的五步乘积等于 $1$。[公开自由自旋与 Green 压缩](https://github.com/the-omega-institute/trureturing-experiments/blob/01e1ccff6bb123a34067a87dbe833f62285148b9/experiments/ch39-omega-research/replay/ch39-fifth-root-index-torus.py)

## 移谱惯性给连续谱隙

对每个中心和实能量 $E$，枚举全部 $13^4$ 个自由 Fourier 纤维。前四步相位角为 $p_j=(2\pi k_j+\theta_j)/13$，第五步为 $p_5=-\sum_{j=1}^4p_j$。自旋系数满足 $\{\Gamma_j,\Gamma_l\}=2(\delta_{jl}-1/5)I_4$、$\{\Gamma_j,\gamma_5\}=0$。自由纤维 $h(p)$ 无迹且满足 $h(p)^2=D(p)I_4$，其中

$$
D(p)=\left(\frac{61}{40}-\sum_{j=1}^5\cos p_j\right)^2+
\sum_{j=1}^5(\sin p_j-\bar s)^2,\qquad
\bar s=\frac15\sum_{j=1}^5\sin p_j .
$$

代码对每个纤维检查 $D(p)>E^2$。所以 $H_{0,\theta}-E$ 非退化，惯性为 $(57122,57122)$。用 $(h(p)+EI_4)/(D(p)-E^2)$ 做精确公式的球算术离散 Fourier 反变换，得到 $G_{\theta,E}=U^*(H_{0,\theta}-E)^{-1}U$ 的包围。反变换以 $x-y\bmod 13$ 查表，乘 $e^{i\theta\cdot(x-y)/13}$ 恢复截面规范的提升，保留符号和周期绕行。

若 $G=G_{\theta,E}$ 可逆，列空间 $(H_{0,\theta}-E)^{-1}UG^{-1}$ 与 $\ker U^*$ 在自由形式下正交，且 $U^*(H_{0,\theta}-E)^{-1}UG^{-1}=I$。因此在上述分解下，自由支撑块是 $G^{-1}$，改边后的支撑块是 $S=G^{-1}+K$，其余块相同。这给出

$$
n_-(H_\theta-E)-57122=n_-(S)-n_-(G^{-1}).
$$

代码用浮点提出厄米近似逆 $C$，用球算术验证 $\rho=\|I-GC\|_\infty<10^{-8}$，并以 $\|C\|_\infty\rho/(1-\rho)$ 控制 $\|C-G^{-1}\|_2$。最后一个误差是厄米矩阵，故无穷范数上界也控制谱范数。浮点本征向量只提出两个子空间。对每个子空间验证移谱后二次型的严格行对角占优，从而认证 $C$ 与 $C+K$ 的厄米惯性和至少 $1/1000$ 的隙，近似逆误差小于 $10^{-6}$。每次检查的两组惯性均为 $(518,518)$。在两个能量端点得到相同的全核负计数，且端点均非退化，故端点之间无本征值，指数为零。

为覆盖中心之间的所有角度，把平坦色相位从截面规范幺正转到均匀规范。前四步乘 $e^{i\theta_j/13}$，第五步乘 $e^{-i\sum_j\theta_j/13}$。原方向 Clifford 矩阵满足 $\Gamma_j^2=(4/5)I$。令 $r=2/\sqrt5$，以 $P_{j,\pm}$ 表示 $\Gamma_j$ 的正负投影。原跳跃系数为 $C_j=-\gamma_5(\alpha P_{j,-}+\beta P_{j,+})$，其中 $\alpha=(1+r)/2$、$\beta=(1-r)/2$。$\gamma_5$ 交换两个投影空间，空间输运 $T_j$ 与它们交换。按两个投影空间分块，$zC_jT_j+\bar zT_j^*C_j^*$ 的对角块为零，两个非对角块互为伴随。其中一块等距等价于 $-\alpha zT_j-\beta\bar z T_j^*$，范数至多 $(\alpha+\beta)|z|=|z|$。用 $|e^{iu}-e^{iv}|\le|u-v|$ 得

$$
\|H(\theta+\Delta)-H(\theta)\|_2
\le\frac{\sum_{j=1}^4|\Delta_j|+|\sum_{j=1}^4\Delta_j|}{13}
\le\frac{2}{13}\sum_{j=1}^4|\Delta_j|.
$$

每个圆周点离最近的十等分中心至多 $\pi/10$。角度接缝处取对应的实数提升，$2\pi$ 平移是周期格上的大规范变换。十个中心在两个能量端点 $\pm13/200$ 都通过区间检验，故整圈谱隙严格大于 $13/200-(2/13)(\pi/10)$，后者大于 $1/60$。后三角各加 $1/40$ 的偏差后，仍有 $13/200-(2/13)(\pi/10+3/40)>1/200$。对角盒中心用 $\pm1/100$ 两个能量端点，减去 $8/(13\cdot125)$ 后仍严格大于 $1/200$。

## 全字符域检验

**自由核在全四角域的最小谱隙介于 $1/52$ 与 $1/49$ 之间。** 下界可直接检查连续的五相位组 $\sum_j p_j=0\bmod 2\pi$，无需对边界角抽样。若 $D(p)\le \epsilon^2$，其中 $\epsilon=1/52$，令 $v=\bar s$、$\eta_i=\sin p_i-v$，则 $\sum_i\eta_i=0$、$\sum_i\eta_i^2\le\epsilon^2$，并且质量偏差至多 $\epsilon$。整组 $p$ 反号允许取 $v\ge 0$。将 $[0,1]$ 分成 2048 个闭区间包围 $v$，并枚举负余弦个数 $m$。用 $|\eta_i|\le\epsilon$ 先限定余弦绝对值，从质量偏差排除所有可能出现零余弦的区间。记 $c_{\min}>0$ 为其余区间上余弦绝对值的下界，$n=5-2m$。

取 $t=\arcsin v$。以余弦符号 $\ell_i\in\{-1,1\}$ 写提升相位 $p_i=\ell_i\arcsin(v+\eta_i)+\pi(1-\ell_i)/2$。在均值相位 $m\pi+nt$ 加上 Taylor 误差后，只需枚举其中的 $2\pi l$。一阶项由 $|\sum_i\ell_i\eta_i|\le2\sqrt{m(5-m)/5}\epsilon$ 控制，二阶项用 $\sup|(\arcsin)''|\sum_i\eta_i^2/2$ 控制。对每个相位候选，组合函数 $f(s)=\sqrt{1-s^2}+v\arcsin s$ 的导数为 $(v-s)/\sqrt{1-s^2}$。据此实际余弦和与
$$
n\sqrt{1-v^2}+v(m\pi+n\arcsin v-2\pi l)
$$
的偏差至多 $\epsilon^2/(2c_{\min})$。利用上式对 $v$ 的导数 $m\pi+n\arcsin v-2\pi l$ 进一步做区间包围，每个存留区间均和目标质量窗分离。上界取 $p_1=\cdots=p_5=2\pi/5$，对应 $\theta=(-4\pi/5)^4$，带来显式自由本征模 $5\cos(2\pi/5)-61/40<1/49$。两个对角盒说明带纹理核在这个尺度附近仍有正隙。

**以单位色为单一基点的未加权 Neumann 判据在全域失效。** 在 $E=0$ 令 $B_0=K(I+G_{0,0}K)^{-1}$。全域充分条件是 $\|B_0(G_{\theta,0}-G_{0,0})\|_2<1$，由在 $I+KG_{\theta,0}$ 中分离单位色处可逆因子得到。代码在 $\theta=(4\pi/5)^4$ 用一个提出的测试向量认证该范数严格大于 $7/5$。计算 $B_0=K-K(G_{0,0}^{-1}+K)^{-1}K$ 在该向量上的作用，只需认证一次 Schur 逆作用的残差，残差向量误差由单位色真实 Schur 隙与 Green 逆误差控制。同一个色角的带纹理核已通过上面的移谱检验。即使单锚点充分条件失效，该点仍可逆，指数为零。整个带纹理四角域的可逆性和可能的符号穿越仍待判定。

## 复算和固定输入

在本文件所在目录，使用 Python 3.12.13、NumPy 2.5.4 和 python-flint 0.9.0（FLINT 3.6.0）。三段可合在同一次运行。BLAS 和 Arb 取单线程，全部验收判断使用外向球算术。

~~~sh
python3 -B -u ch39-real34-continuous-flat-color.py
~~~

可分别给命令附加 `circle`、`global-probe` 或 `anchor-probe`。公开输入固定在 `01e1ccff6bb123a34067a87dbe833f62285148b9`。高度表 `ch39-prime-two-zero-heights.u96be` 的 SHA-256 为 `73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef`。周期地址按 `[site, direction, address]` 行排序并用无空格 JSON 序列化，SHA-256 为 `f8de670f5b5299a343a556d470b56f7ab610763877fbf5c471c8e05f9e1c3a2e`。程序从公开地址独立重建同一 425 条边，亦与固定版本的自旋系数逐元对照。三挠格只对应同一磁纹理的离散比对，连续证明由移谱惯性和角度算子界给出。[固定版本](https://github.com/the-omega-institute/trureturing-experiments/tree/01e1ccff6bb123a34067a87dbe833f62285148b9/experiments/ch39-omega-research/replay) · [复算程序](ch39-real34-continuous-flat-color.py)
