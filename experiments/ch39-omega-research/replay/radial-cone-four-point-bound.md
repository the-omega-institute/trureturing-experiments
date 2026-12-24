# 固定三张端点表的径向锥图：三条不同臂的四点图不低于三角值

本说明对应《OMEGA 统一》附录 D.8.2“任意有限图的严格界”一节，回答开放问题 `prob-ou-native-radial-three-terminal-extrema` 中“特别地”一问。证书是同目录的 `radial-cone-four-point-certificate.py`。

证据标注：〔推导〕自己推导，步骤写在下面；〔精确〕精确有理、整数或符号运算；〔精确·区间〕带外向舍入的区间运算或球运算，结论是严格的，但不是有理运算；〔浮点〕只有浮点证据；〔未核〕没有检查。

## 0 结论

**定理**〔推导＋精确·区间〕。一个隐藏点 $h$ 用臂 $(x_a,1,z_a)$ 连三个端点 $a\in\{A,B,C\}$，三条臂都在径向锥内：$x_a\ge1\ge z_a\ge0$，$x_a+z_a\ge2$。三个端点之间另有三条正权端边，按书中正权拟合复现三张目标表。记

$$
d_a=x_a+3z_a+8,\qquad \lambda_a=\frac{x_a-z_a}{d_a},\qquad \mu_a=\frac{x_a+3z_a-4}{d_a}.
$$

若三条臂两两满足 $\lambda_a\lambda_b\le1/25$，则

1. 三条臂都有 $\lambda_a\le1/5$ 时，$q-q_\triangle\ge\lambda_A\lambda_B\lambda_C/100$；
2. 若 $\lambda_A\ge1/5$（此时另两条臂的 $\lambda\le1/5$），则 $q-q_\triangle\ge(1-\lambda_A)\lambda_B\lambda_C/400$。

两条合起来还给出一条对称的弱形式：$q-q_\triangle\ge\lambda_A\lambda_B\lambda_C\,(1-\max_a\lambda_a)/400$〔推导〕。

**推论**〔推导〕。书中的乘积界说：端边满足 $X\ge1\ge Z\ge0$ 的拟合必有 $\lambda_a\lambda_b\le1/25$。所以每个精确复现三张表、六条边都在径向锥内的四点图都有 $q\ge q_\triangle$，等号恰在某条臂为常数时成立。三条臂都非恒定时 $q>q_\triangle$。第 2 项的答案是**不能**。四点图读数的最小值就是 $q_\triangle$。只看三条非恒定臂时，$q_\triangle$ 是下确界但取不到：书中弱臂一段给出锥内拟合，臂趋于常数时读数连续地趋于 $q_\triangle$。

原题的全图下确界仍在 $[2/75,q_\triangle]$ 内。这里只排除了四点图。

## 1 记号

- 12 条射线 = 3 个陪集 × 4 条。两条射线的关系：0 同一条，1 异陪集，2 同陪集异射线。边权 $(x,1,z)$ 依次给这三种关系。
- 端点三元组的类 $r=(r_{AB},r_{AC},r_{BC})$ 共 12 个，按字典序为
  `000, 011, 022, 101, 110, 111, 112, 121, 202, 211, 220, 222`，
  计数 $\nu=(12,96,36,96,96,384,288,288,36,288,36,72)$，总和 1728〔精确〕。
- 星和 $s_r=\sum_h\prod_a e_a(\mathrm{rel}(h,t_a))$ 只依赖类〔精确，遍历 1728 个三元组〕。拟合律 $p_r\propto\nu_rs_r\prod_pe_p(r_p)$，$q=p_{222}$。
- $T_r\in\{0,1\}^6$：三对的"同射线"与"同陪集异射线"指示量。目标：每对 $P(r_p=0)=23/200$，$P(r_p=2)=9/40$。
- 正权拟合存在且唯一（书中"正权拟合与径向锥条件"一段的论证对任意正的 $s_r$ 成立）。拟合律可写成 $\log(p_r/\nu_r)=\log s_r+\theta\cdot T_r+c$。

## 2 五个对数交比

整数矩阵 $A\in\mathbb Z^{12\times5}$ 的五列（下标是类）：

| 列 | $+1$ | $+2$ | $-1$ |
|---|---|---|---|
| $E$ | 000 | 111 | 011, 101, 110 |
| $F_{AB}$ | 022 | 111 | 011, 112, 121 |
| $F_{AC}$ | 202 | 111 | 101, 112, 211 |
| $F_{BC}$ | 220 | 111 | 110, 121, 211 |
| $O$ | 222 | 111 | 112, 121, 211 |

〔精确〕$A^T[\mathbf1,T]=0$，$\operatorname{rank}A=5$，$\operatorname{rank}[\mathbf1,T]=7$，所以 $A$ 的列空间正是 $\{v:\mathbf1\cdot v=0,\ T^Tv=0\}$（维数 $12-7=5$）。类 $O=222$ 那一行是 $e_5$。

令 $L=A^T\log s$，即五个对数交比，例如 $L_O=\log\bigl(s_{222}s_{111}^2/(s_{112}s_{121}s_{211})\bigr)$。由拟合律的形式，$L=A^T\log(p/\nu)$〔推导〕。若 $\log s_r$ 是各对坐标的函数之和，则 $L=0$。三角形（$s$ 为常数）给出 $A^T\log(p_0/\nu)=0$，证书里用球运算核对〔精确·区间〕。

## 3 精确恒等式〔推导〕

记三角律为 $p_0$，$\delta=p/p_0-1$，$\varphi(t)=t-\log(1+t)\ge0$。两个律满足同一组线性约束，所以 $p-p_0=A\Delta$。令

$$
S_0=A^T\operatorname{diag}(1/p_0)A,\quad \eta=S_0^{-1}e_5,\quad w=A\eta,\quad J=\operatorname{diag}(1/p_0)AS_0^{-1},\quad \Pi=JA^T.
$$

由 $\delta=\operatorname{diag}(1/p_0)A\Delta$ 与 $L=A^T\log(1+\delta)=A^T\delta-A^T\varphi(\delta)=S_0\Delta-A^T\varphi(\delta)$ 得 $\Delta=S_0^{-1}(L+A^T\varphi(\delta))$。于是

$$
\delta=JL+\Pi\,\varphi(\delta),\qquad q-q_\triangle=\Delta_5=\eta\cdot L+\sum_kw_k\,\varphi(\delta_k).
$$

数值〔精确·区间，arb 200 位〕：

- $q_\triangle=0.03079181331166903097534993882429176033\ldots$（半径 $2.6\times10^{-47}$），端边 $X_\triangle=1.37551389407153591234\ldots$，$Z_\triangle=0.91284322586273099151\ldots$。二维 Krawczyk 判别给出拟合根的唯一性。
- $\eta=(0.00077770,\,-0.00487657,\,-0.00487657,\,-0.00487657,\,0.02040107)$。
- $w$：`000` $0.00077770$；`011`、`101`、`110` 各 $0.00409887$；`022`、`202`、`220` 各 $-0.00487657$；`111` $0.01309812$；`112`、`121`、`211` 各 $-0.01064793$；`222` $0.02040107$。每个 $w_k$ 的符号都被区间确定。$w_k<0$ 恰在六个类上：三类 $F$（两端同射线、第三端同陪集异射线）与三类 $H$。

恒等式的浮点核对误差为 $8.6\times10^{-14}$〔浮点〕。

## 4 路径引理与带符号自举〔推导〕

**路径。** 对 $t\in[0,1]$，把基测度 $\nu s$ 换成 $\nu s^t$ 再拟合，得律 $p_t$。$s^t$ 仍为正，所以拟合存在唯一；Hessian 正定，隐函数定理给出 $p_t$ 对 $t$ 连续。$p_0$ 是三角律，$p_1=p$，且 $A^T\log(p_t/\nu)=tL$。所以 $\delta_t=tJL+\Pi\varphi(\delta_t)$。

**缩放。** 设 $P>0$，$L=P\tilde L$，$\tilde\delta_t=\delta_t/P$。则 $\tilde\delta_t=tJ\tilde L+\Pi\,\varphi(P\tilde\delta_t)/P$。

**不变盒引理。** 设盒 $E=[\ell,u]\subset\mathbb R^{12}$。若对一切 $t\in[0,1]$ 与 $\tilde\delta\in E$，右端都落在 $E$ 的内部，则 $\tilde\delta_t\in E$ 对一切 $t$ 成立。证明：$\tilde\delta_0=0$ 在 $E$ 内部（见下）。令 $t^*$ 为 $\tilde\delta$ 停在 $E$ 内的最大时刻。若 $t^*<1$，则 $\tilde\delta_{t^*}$ 等于右端，在 $E$ 的内部，由连续性稍后仍在 $E$ 内，矛盾。

可检验的充分条件：记 $[\underline{j},\overline{j}]$ 为 $J\tilde L$ 的区间包络，$M_k$ 为 $\varphi(P\tilde\delta_k)/P$ 在 $E$ 上的上界，要求

$$
\min(0,\underline j)+\Pi^-M>\ell,\qquad \max(0,\overline j)+\Pi^+M<u,
$$

$\Pi^\pm$ 为 $\Pi$ 的正、负部。左式右端 $\le0$，所以 $\ell<0<u$，$0$ 在内部。

**$P$ 单调性。** $\partial_P[\varphi(Pd)/P]=h(Pd)/P^2$，其中 $h(x)=x^2/(1+x)-x+\log(1+x)$。$h(0)=0$，$h'(x)=x/(1+x)^2$，所以 $h\ge0$。故 $\varphi(Pd)/P$ 随 $P$ 不减。$\varphi(Pd)$ 对 $d$ 凸，在 $d=0$ 取零。所以在区间上，上界取端点，下界取离零最近的端点（区间含零时为 $0$）。

**下界。** 设 $E_1$ 是 $\tilde\delta_1$ 的包络。则

$$
\frac{q-q_\triangle}{P}\ \ge\ \eta\cdot\tilde L+\sum_{w_k>0}w_k\min_{E_1}\frac{\varphi(P\tilde\delta_k)}P-\sum_{w_k<0}\lvert w_k\rvert\max_{E_1}\frac{\varphi(P\tilde\delta_k)}P .
$$

## 5 谱形式与 $L$ 的因式分解

把臂除以 $d/12$ 后的核记为 $\kappa$：$\kappa(0)=1+2\mu+9\lambda$，$\kappa(1)=1-\mu$，$\kappa(2)=1+2\mu-3\lambda$。〔精确，sympy〕$(d/12)\kappa=(x,1,z)$，并且

$$
g_r:=\frac{144\,s_r}{d_Ad_Bd_C}=1+\pi_{AB}(r_{AB})+\pi_{AC}(r_{AC})+\pi_{BC}(r_{BC})+\omega_r,
$$

$\pi_{ab}(0)=9\lambda_a\lambda_b+2\mu_a\mu_b$，$\pi_{ab}(2)=-3\lambda_a\lambda_b+2\mu_a\mu_b$，$\pi_{ab}(1)=-\mu_a\mu_b$，
$\omega_r=M_r\mu_A\mu_B\mu_C+N_{r,A}\mu_A\lambda_B\lambda_C+N_{r,B}\mu_B\lambda_A\lambda_C+N_{r,C}\mu_C\lambda_A\lambda_B+\Lambda_r\lambda_A\lambda_B\lambda_C$：

| 类 | $M$ | $N_A$ | $N_B$ | $N_C$ | $\Lambda$ |
|---|---:|---:|---:|---:|---:|
| 000 | 2 | 18 | 18 | 18 | 54 |
| 011 | −1 | 0 | 0 | −9 | 0 |
| 022 | 2 | −6 | −6 | 18 | −18 |
| 101 | −1 | 0 | −9 | 0 | 0 |
| 110 | −1 | −9 | 0 | 0 | 0 |
| 111 | 2 | 0 | 0 | 0 | 0 |
| 112 | −1 | 3 | 0 | 0 | 0 |
| 121 | −1 | 0 | 3 | 0 | 0 |
| 202 | 2 | −6 | 18 | −6 | −18 |
| 211 | −1 | 0 | 0 | 3 | 0 |
| 220 | 2 | 18 | −6 | −6 | −18 |
| 222 | 2 | −6 | −6 | −6 | 18 |

令第三条臂为常数，得 $1+\pi_{ab}(r)$ 等于两臂星和的正倍数，所以它为正。$A^T$ 消去常数与各对坐标的函数，所以 $L=A^T\log g$，并且可以先除掉成对因子。

**区域 I**（三条臂 $\lambda\le1/5$）。写 $\mu_a=s_a\lambda_a$，$s_a\in[-1,1]$，$P_3=\lambda_A\lambda_B\lambda_C$。〔精确，sympy〕

$$
g_r=D_r\,(1+P_3x_r),\quad D_r=\prod_{ab}(1+\lambda_a\lambda_bc_{ab}),\quad x_r=\tilde N_r/D_r,
$$

$c(0)=9+2s_as_b$，$c(2)=-3+2s_as_b$，$c(1)=-s_as_b$；$\tilde N_r=W_r-\lambda_Ac_{AB}c_{AC}-\lambda_Bc_{AB}c_{BC}-\lambda_Cc_{AC}c_{BC}-P_3c_{AB}c_{AC}c_{BC}$，$W_r=M_rs_As_Bs_C+\sum_aN_{r,a}s_a+\Lambda_r$。于是 $L=P_3\tilde L$，$\tilde L=A^T[x_r\psi(P_3x_r)]$，$\psi(y)=\log(1+y)/y$。这个形式在 $\lambda\to0$ 时没有相消。

**区域 II**（$\lambda_A\ge1/5$）。写 $\lambda_A=1-\alpha$，$\mu_A=1-\alpha\sigma$。锥条件对这条臂恰为 $\alpha\in(0,4/5]$、$\sigma\in[1,3/2]$〔推导〕。〔精确，sympy〕

$$
g_r-(1+\pi_{AB})(1+\pi_{AC})=\alpha\lambda_B\lambda_C\,\hat Q_r,\qquad \hat Q_r\in\mathbb Z[\alpha,\sigma,s_B,s_C],
$$

例如 $\hat Q_{111}=-\alpha s_Bs_C\sigma^2$，$\hat Q_{110}=-\sigma(\alpha s_Bs_C\sigma-3s_Bs_C-9)$。令 $P=\alpha\lambda_B\lambda_C$，$x'_r=\hat Q_r/((1+\lambda_Be_B)(1+\lambda_Ce_C))$，$e_b(0)=9\lambda_A+2s_b\mu_A$，$e_b(2)=-3\lambda_A+2s_b\mu_A$，$e_b(1)=-s_b\mu_A$。于是 $L=P\hat L$，$\hat L=A^T[x'_r\psi(Px'_r)]$。$\alpha\to0$（$x_A\to\infty$）时 $L\to0$：图退化成三角形。

## 6 区域划分〔推导〕

- 乘积界把可行配置放进 $\Lambda=\{\lambda_a\lambda_b\le1/25\}$。若 $\lambda_A>1/5$，则 $\lambda_b\le1/(25\lambda_A)<1/5$，所以至多一条臂 $\lambda>1/5$。
- 读数对端点置换不变（目标对三对相同，$222$ 对称，拟合唯一）。所以可把那条强臂叫作 $A$。
- 区域 I 的盒 $[0,0.2]^3\times[-1,1]^3$（坐标 $(\lambda,s)$）。当 $\lambda\le1/5$ 时，$3\lambda\le1+2\mu$ 由 $\mu\ge-\lambda$ 推出，所以这个盒正好是锥的这一部分。
- 区域 II 的盒：$\alpha\in[0,0.8]$ 分 16 片，$\sigma\in[1,1.5]$，$\lambda_B,\lambda_C\in[0,\min(0.2,1/(25(1-\alpha_{\max})))]$，$s_B,s_C\in[-1,1]$。整盒都满足 $\lambda_A\lambda_b>1/25$ 的盒被丢弃。这是 $\Lambda$ 的一个超集，超集不影响结论。
- $P=0$ 恰是某条臂为常数（$\lambda_a=0$ 在锥内只有 $x=z=1$）。区域 II 里 $\alpha>0$ 对一切有限臂成立。

## 7 分支定界〔精确·区间〕

区间运算：numpy 双精度，每次 $+,-,\times,\div$ 后用 `nextafter` 向外移一格；$\log(1+y)$ 用 python-flint 的 arb（64 位）求包络，再向外移一格；$\psi,\psi',(x-\log(1+x))/x^2$ 在 $\lvert y\rvert<10^{-3}$ 时用级数加显式余项；同号项的矩阵求和再放宽相对 $10^{-14}$。每个盒上：

1. 主项 $\eta\cdot\tilde L$ 的下界：区间梯度符号确定的坐标取最坏的角，其余坐标用中值形式扣罚。
2. $\tilde L$ 的包络：中点值加区间梯度乘半径，与朴素包络取交。
3. 不变盒：浮点迭代给候选（不进入证明），再用区间运算验证第 4 节的充分条件。
4. 修正项下界：按第 4 节的公式。

盒的下界大于阈值即为叶子，否则沿得分最高的坐标对半切。队列清空即覆盖全部初始盒。

| 区域 | 阈值 | 处理的盒 | 叶子 | 丢弃 | 最小叶下界 |
|---|---|---:|---:|---:|---:|
| I | $1/100$ | 33 276 | 16 670 | 0 | $0.0100000$ |
| II | $1/400$ | 674 267 | 334 861 | 4 609 | $0.0025001$ |

全证书一次运行 243 秒，退出码 0，末行 `RESULT: as stated`。阈值 0 的早期运行（另一份实现，$\log(1+y)$ 用 libm，没有归档）也全部通过，最小叶下界为 $1.8\times10^{-5}$ 与 $1.9\times10^{-8}$。

## 8 取等

任一臂为常数时，书中的二邻点消元给出 $q=q_\triangle$。其余情形 $P>0$，由第 7 节 $q-q_\triangle>0$。三条都非恒定的弱臂（书中"三条很弱的隐藏臂"一段）有锥内拟合，读数连续地趋于 $q_\triangle$，所以下确界取到 $q_\triangle$ 而不被非恒定臂达到〔推导〕。

## 9 作者的核对

下面各项用工作脚本完成，脚本没有归档。

- 随机点对照〔浮点〕：5954 个随机点（两区各约 3000，含 $\lambda$ 极小的点），把证书的盒评估器用在点盒上，与按定义枚举星和再浮点拟合的 $q-q_\triangle$ 比较。下界从不超过真值（超出量 $\le8.3\times10^{-14}$，在浮点参照的误差内），比值最小 0.987。三个变异（$\eta_O$ 放大 1.3 倍、去掉 $w<0$ 项、翻转 $\eta_F$ 的符号）都被检出。
- 高精度对照〔浮点，mpmath 40 位〕：两区各取上面超出量最大的 40 个点，用同一组盒坐标在 40 位下重做星和与拟合。下界都低于真值，$(P\cdot\mathrm{LBn}-\text{真值})/\text{真值}$ 最大为 $-4.3\times10^{-15}$。浮点比较里 $8.3\times10^{-14}$ 的超出量因此来自浮点参照本身（臂坐标的舍入与拟合容差）。
- 证书自身的变异：改动谱表的一项，第 E 部分报错，退出码 1；把区域 I 的阈值改成 $0.05$（高于下界的最小值），300 秒内队列持续增长、不终止，没有输出成功。
- 早期：用全部 $12^4$ 个标号核对类公式〔精确〕；在 200 个随机有理臂三元组上核对谱恒等式〔精确〕。
- 浮点地形〔浮点〕：随机样本上真实的 $(q-q_\triangle)/P$ 最小约为 0.069（区域 I）与 0.029（区域 II）；证书阈值分别为它们的约七分之一与十一分之一。

## 10 依赖与假设

- 乘积界 $\lambda_a\lambda_b\le1/25$：书中已有（`ARGUED`，星和最大性为 `CERT`），本任务没有重新证明，只引用。它只用到 $X\ge1\ge Z\ge0$。
- 正权拟合的存在唯一性与常数臂的消元：书中已有（`ARGUED`）。
- 信任 IEEE 754 双精度的就近舍入与 python-flint（arb）的球运算。
- 证书中 sympy 的符号恒等式检查是精确的。

## 11 失败的路线

- 线性泛函路线：设 $R$ 为正交指示量在三角律下对 $\mathbf1,T$ 投影的残差。猜想"任意锥内图都有 $E_p[R]\ge0$"不成立〔浮点〕：锥内三角形最小 $-0.00783$（2.06% 为负），锥内四点图最小 $-0.00505$（0.22% 为负）。
- 凸性路线：把最弱臂按 $\tau\in[0,1]$ 线性缩向常数，$q(\tau)$ 在样本中单调，但大多是凹的，所以"$q(1)\ge q(0)+q'(0)$"走不通〔浮点〕。
- 对称自举（对 $\lvert\delta_k\rvert$ 取统一上界）偏弱：下界与主项 $\eta\cdot L$ 之比最小只有 0.49〔浮点〕。按 $w_k$ 的符号分开估计后，这个比值最小约为 0.70〔浮点〕，盒上的余量才够用。
- 区域 II 第一次分支定界：39 万个盒没有一片叶子。原因是朴素区间包络 $[\hat L]$ 很宽（例如 $[-65,90]$），自举发散。改用中值形式的包络和带符号自举后通过。
- 直接对数形式在 $\lambda$ 很小时相消严重，符号不可靠；第 5 节的因式分解解决了这个问题。

## 12 运行与复核

```sh
python3 -B experiments/ch39-omega-research/replay/radial-cone-four-point-certificate.py
python3 -B experiments/ch39-omega-research/replay/radial-cone-four-point-second-reader-check.py 3000
```

第一条需要 numpy、sympy 与 python-flint，单核约四分钟，末行为 `RESULT: as stated`，任一项不成立时以退出码 $1$ 结束。第二条只需 numpy，约二十秒。

另一位读者重推了第 3 节的恒等式、第 4 节的路径与不变盒引理（含它的可检验充分条件）以及第 6 节的锥条件换算（$\lvert\mu\rvert\le\lambda$ 等价于 $z\le1$ 与 $x+z\ge2$，$3\lambda\le1+2\mu$ 等价于 $z\ge0$；强臂区域恰为 $\alpha\in(0,4/5]$、$\sigma\in[1,3/2]$），重跑了证书（177 s，`RESULT: as stated`），并另写了第二条命令的程序。它不用证书的任何代码：按定义枚举十二条射线上的星和，用阻尼牛顿法做正权拟合，在锥内随机取臂，保留两两满足 $\lambda_a\lambda_b\le1/25$ 的三元组，直接比较 $q-q_\triangle$ 与定理的两条下界。$3000$ 个点（$1667$ 个三条臂都有 $\lambda\le1/5$，$1333$ 个有一条强臂）上两条下界都成立，真值与下界之比最小为 $11.5$ 与 $14.4$；它算出的 $q_\triangle=0.030791813311669$ 与证书一致。没有复核的部分：第 5 节两个区域的因式分解只靠证书里的 sympy 检查；第 7 节分支定界的区间实现没有另写一份。
