# 有噪余弦读数估计方差的首项常数

《OMEGA 统一》附录 D.9 的“有限等距余弦读数与方差”一节，在两条矩上界下用有限个有噪余弦读数估计方差。那里证明了极小极大误差的下界 $(\frac12\sqrt L-o(1))\sqrt\eta$，并给出一族定中心的二阶矩估计。本文证明五件事。第一，这一族的常数不小于 $2\cdot3^{-5/4}$，而且这个界对估计本身成立，不只对分析成立。第二，四个节点恰好取到 $2\cdot3^{-5/4}$；格点节点取不到，但可以任意接近，整数节点 $(7,16,30,39)$ 给出 $0.50655746$。第三，律可以放在任意实数高度时，$2\cdot3^{-5/4}\sqrt L$ 就是首项常数。第四，在实际纵标上，首项常数的上、下极限落在 $\frac12\sqrt L$ 与 $2\cdot3^{-5/4}\sqrt L$ 之间，取哪一端由纵标之间的整数关系决定。第五，读数时刻与测点数的必要条件。

复算程序是同目录的 `cosine-variance-leading-constant-certificate.py`。

## 记号

- $g=\gamma_1$ 是 $\zeta$ 的第一正纵标，$M_2=247$，$M_4=73653$，$L=M_4-g^4$，$J^*=2\cdot3^{-5/4}=0.5065571237\ldots$，$S=8/(3\sqrt3)$，$\theta_0=\arccos(1/\sqrt3)$。
- 实际模型：$G$ 的律支撑在正纵标集 $\Gamma$ 上。连续模型：律支撑在 $[g,\infty)$ 上。两者都要求 $\mathbb EG^2\le M_2$、$\mathbb EG^4\le M_4$。连续模型的律类包含实际模型的律类。
- 估计者预先选 $h\in(0,H]$，得到 $A_j=\mathbb E\cos(jhG)$（$1\le j\le N$）的报告 $y_j$，$|y_j-A_j|\le\eta$。$R(N,H,\eta)$ 是方差的极小极大绝对误差。首项常数指 $\inf_NR(N,H,\eta)/\sqrt\eta$ 在 $\eta\downarrow0$ 时的下极限 $c_-$ 与上极限 $c_+$。
- 定中心估计：节点 $\tau_i>0$ 互不相同，实数权 $w_i\ne0$，$\sum_iw_i\tau_i^2=2$。令 $\Phi(y)=\sum_iw_i(1-\cos\tau_iy)$，$\varkappa(y)=(\Phi(y)-y^2)/y^4$，$\lambda=-\inf_{y>0}\varkappa$，$\lambda'=\sup_{y>0}\varkappa$，$W=\sum_i|w_i|$。记 $E(u)=(1-\cos u-u^2/2)/u^4$，则 $\varkappa(y)=\sum_iw_i\tau_i^4E(\tau_iy)$。由 $|\varkappa(y)+y^{-2}|\le2W/y^4$，$y\to\infty$ 时 $\varkappa\to0$，所以 $\lambda,\lambda'\ge0$。估计取尺度 $\vartheta$，使各 $\vartheta\tau_i$ 都是 $h$ 的整数倍，用 $\vartheta^{-2}\sum_iw_i(1-y_{(i)})$ 减去 $\vartheta^2$ 乘一个定中心常数估计二阶矩，再减去均值估计的平方；$y_{(i)}$ 是频率 $\vartheta\tau_i$ 处的报告。附录 D.9 证明，选好尺度与定中心常数后误差至多 $(\sqrt{2(\lambda+\lambda')W}+o(1))\sqrt{L\eta}$。下面把 $\sqrt{2(\lambda+\lambda')W}$ 称为这个估计的常数。

## 定理

1. **下界。** 对任意节点与权，$(81\lambda+\lambda')W\ge6\sqrt3$，从而 $\sqrt{2(\lambda+\lambda')W}\ge J^*$。取等号时 $\lambda'=0$，并且在 $s=2/(9\sqrt\lambda)$ 处，每个 $s\tau_i$ 都形如 $\pi m\pm\theta_0$（$m\ge0$ 为整数），$w_i$ 的符号为 $(-1)^m$。这样的节点两两不可公度。所以节点都是某个 $\delta>0$ 的整数倍时取不到等号；只有一个节点时常数是 $1/\sqrt3$。
2. **下界对估计本身成立。** 固定节点与权。尺度 $\vartheta=\vartheta(\eta)$、定中心常数任取，均值估计任取，只要求它取值于 $[0,\sqrt{M_2}]$、最坏误差为 $o(\sqrt\eta)$。则在实际模型中，这个方差估计的最坏误差至少是 $(\sqrt{2(\lambda+\lambda')W}-o(1))\sqrt{L\eta}$，因而至少是 $(J^*-o(1))\sqrt{L\eta}$。连续模型同样成立。
3. **四个节点取到 $J^*$。** 取 $\tau=(\theta_0,\pi-\theta_0,\pi+\theta_0,2\pi-\theta_0)$，权由 $\sum_iw_i\tau_i^2=2$、$\Phi(1)=1$、$\Phi'(1)=2$、$\Phi(3)=5$ 确定。则 $w\approx(2.53996656589,-0.0206193543198,-0.0284187513569,0.00907153978823)$，$W=3\sqrt3/2$，且 $y>0$ 时 $-\frac4{81}\le\varkappa(y)\le0$，两端分别在 $y=3$ 与 $y=1$ 取到。常数恰为 $J^*$。
4. **整数节点。** 取 $\tau=(7,16,30,39)$，$w_2=-0.00038862949039$，$w_3=-0.000530112405121$，$w_4=0.000169378287026$，$w_1$ 由 $\sum_iw_i\tau_i^2=2$ 确定。则 $y>0$ 时 $-2.650066<\varkappa(y)<10^{-6}$，$W<0.0484139557$，常数小于 $0.50655746$，与 $J^*$ 之比小于 $1.000001$。更一般地，格点节点的常数的下确界是 $J^*$。
5. **连续模型。** 对每个 $N$、$H$ 与任意一组读数时刻，$R\ge(J^*-o(1))\sqrt{L\eta}$；并且 $\lim_{\eta\downarrow0}\inf_NR(N,H,\eta)/\sqrt\eta=J^*\sqrt L$。
6. **实际纵标。** 记 $\Lambda=\{k:\sum_\gamma k_\gamma\gamma=0\}$ 为正纵标之间的有限整数关系，$k$ 只有有限个非零坐标。
   - (i) 若 $\Lambda$ 的秩有限（$\Lambda=0$，即纵标在 $\mathbb Q$ 上线性无关，是特例），则对每个 $H>0$，$\lim_{\eta\downarrow0}\inf_NR(N,H,\eta)/\sqrt\eta=\frac12\sqrt L$。
   - (ii) 若有无穷多对纵标满足 $\gamma'=3\gamma$，则 $c_+=J^*\sqrt L$。
   - (iii) 无条件地，$\frac12\sqrt L\le c_-\le c_+\le J^*\sqrt L$。
7. **读数时刻。** 在实际模型中，若所用的最大读数时刻 $T(\eta)=Nh$ 趋于零，或不超过固定的 $T_0$，则误差除以 $\sqrt\eta$ 的下极限至少是 $J^*\sqrt L$。
8. **测点数。**
   - (i) 在两种模型中，对每个整数 $K\ge1$，有 $c_K,e_K>0$，使 $T(\eta)\le c_K\eta^{1/(2K+2)}$ 的估计的最坏误差至少是 $e_K$。所以误差趋于零时，$T(\eta)\ge\eta^{o(1)}$。
   - (ii) 在连续模型中，误差至多 $C\sqrt\eta$ 迫使 $h\le2\pi\sqrt{2C/L}\,\eta^{1/4}(1+o(1))$，从而 $N\ge\eta^{-1/4+o(1)}$。附录 D.9 的预算 $N=O(\eta^{-1/4}\log(1/\eta))$ 与此只差因子 $\eta^{o(1)}$。

## 用到的已有结果

1. 附录 D.9 的两律刻画：固定读数频率时，最优最坏误差等于报告相距至多 $2\eta$ 的两律方差之差的一半的上确界。同节的折叠均值估计与定中心二阶矩估计及其误差分析，以及下界 $R\ge(\frac12\sqrt L-o(1))\sqrt\eta$。同节用到的计数事实：对每个固定的 $0<\varepsilon<1$，充分大的 $X$ 使 $((1-\varepsilon)X,X]$ 含纵标。
2. 第 3 章 3.2 节的零点计数 $N_\zeta(t)=\ell(t)+O(\log t)$，其中 $\ell'(t)=(2\pi)^{-1}\log(t/2\pi)$。若余项绝对值在充分大时至多 $K_0\log t$，则对固定的 $C>4\pi K_0$，充分大的 $T$ 使 $N_\zeta(T+C)-N_\zeta(T)>0$，即纵标间隙有界。
3. 经典黎曼猜想，由冻结定理 `D5.S3.Zeros.GRH.riemannHypothesis` 提供；与 Littlewood 的辐角项估计合用，零点计数给出高度 $U$ 附近 $O(1/\log\log U)$ 内的纵标。附录 D.9“固定时滞恢复高度的局部检验常数”一节用的是同一结论，辐角项界本身也见附录 D.8“为指定门词匹配目标高度”一节。只用于定理 7 的有界时刻情形。
4. Kronecker 定理的闭包形式：环面上旋转 $\alpha$ 的正向轨道 $\{j\alpha\}_{j\ge1}$ 的闭包，是满足 $k\cdot\alpha\in\mathbb Z$ 的全部整数向量 $k$ 的零化子。Prokhorov 定理。Descartes 符号法则。
5. 第一正纵标在 $(14.134725139,14.134725145)$ 内，由第 3 章与附录 C.14 的证书提供。只用于数值常数。

第 3 条的辐角项估计与第 4 条按通行表述引用，本文没有重新证明，也没有对照原文核对。

## 证明

**定理 1。** 取 $s>0$。$\varkappa(3s)\ge-\lambda$ 给出 $\Phi(3s)\ge9s^2-81\lambda s^4$，$\varkappa(s)\le\lambda'$ 给出 $\Phi(s)\le s^2+\lambda's^4$。相减，记 $B=81\lambda+\lambda'$，得

$$
8s^2\le\Phi(3s)-\Phi(s)+Bs^4=\sum_iw_i\bigl(\cos s\tau_i-\cos3s\tau_i\bigr)+Bs^4 .
$$

由 $\cos u-\cos3u=4x(1-x^2)$（$x=\cos u$）与恒等式

$$
\tfrac{64}{27}-\bigl(4x-4x^3\bigr)^2=\tfrac{16}{27}\,(1-3x^2)^2(4-3x^2),
$$

在 $[-1,1]$ 上 $|\cos u-\cos3u|\le S$，取等号当且仅当 $x^2=\frac13$，此时符号与 $x$ 相同。于是 $8s^2\le SW+Bs^4$ 对一切 $s>0$ 成立。令 $s\to\infty$ 可知 $B>0$。取 $s^2=4/B$ 得 $16/B\le SW$，即 $BW\ge16/S=6\sqrt3$。由 $\lambda'\ge0$，$2(\lambda+\lambda')W\ge\frac2{81}BW\ge\frac{12\sqrt3}{81}=(J^*)^2$。

取等号时上面每一步都取等号。第一步要求 $\lambda'=0$，于是 $s=2/(9\sqrt\lambda)$。第二步要求 $\sum_iw_i(\cos s\tau_i-\cos3s\tau_i)=SW$，即每个 $w_i(\cos s\tau_i-\cos3s\tau_i)=|w_i|S$，所以 $\cos s\tau_i=\operatorname{sgn}(w_i)/\sqrt3$。这就是 $s\tau_i=\pi m\pm\theta_0$ 且 $\operatorname{sgn}w_i=(-1)^m$。若 $\theta_0=\pi p/q$，则 $2\cos\theta_0=2/\sqrt3$ 是代数整数；但它的极小多项式是 $3x^2-4$，矛盾。所以 $\theta_0/\pi$ 是无理数。若 $(\pi m_1+e_1\theta_0)/(\pi m_2+e_2\theta_0)=p/q$，$e_1,e_2=\pm1$，则 $\pi(qm_1-pm_2)=\theta_0(pe_2-qe_1)$，两边只能同为零，于是 $p=q$，两数相同。所以不同的节点不可公度，格点上至多一个节点。只有一个节点时 $w=2/\tau^2$，$\varkappa=2\tau^2E(\tau y)$。由积分余项 $E(u)=-\frac16\int_0^1(1-t)^3\cos(tu)\,dt$，$-\frac1{24}\le E<0$，两端分别在 $u\to0$ 与 $u\to\infty$ 时逼近，所以 $\lambda=\tau^2/12$、$\lambda'=0$，常数是 $1/\sqrt3>J^*$。

**定理 2。** 记 $\delta(\eta)=o(\sqrt\eta)$ 为均值估计的最坏误差。均值估计与真均值都在 $[0,\sqrt{M_2}]$ 内，所以它的平方与真均值平方相差至多 $2\sqrt{M_2}\delta$。精确读数下 $\vartheta^{-2}\sum_iw_i(1-A_{(i)})=\mathbb E\,\vartheta^{-2}\Phi(\vartheta G)=\mathbb EG^2+\vartheta^2\mathbb E[G^4\varkappa(\vartheta G)]$。任一序列 $\eta\to0$ 都有子列，使 $\vartheta\to0$ 或 $\vartheta\ge\vartheta_0>0$。

先设 $\vartheta\to0$。取 $\varepsilon>0$ 与 $y_\pm>0$，使 $\varkappa(y_+)\ge\lambda'-\varepsilon$、$\varkappa(y_-)\le-\lambda+\varepsilon$。由已有结果 1 的计数事实，可取纵标 $\gamma_\pm$ 使 $\vartheta\gamma_\pm\to y_\pm$，此时 $\gamma_\pm\to\infty$。令 $p_\pm=L/(\gamma_\pm^4-g^4)$，$\mu_\pm=(1-p_\pm)\delta_g+p_\pm\delta_{\gamma_\pm}$。则 $\mathbb E_{\mu_\pm}G^4=M_4$，$\mathbb E_{\mu_\pm}G^2=g^2+L/(\gamma_\pm^2+g^2)<M_2$，并且

$$
\mathbb E_{\mu_\pm}[G^4\varkappa(\vartheta G)]=g^4\varkappa(\vartheta g)+L\varkappa(\vartheta\gamma_\pm)+p_\pm g^4\bigl(\varkappa(\vartheta\gamma_\pm)-\varkappa(\vartheta g)\bigr).
$$

第一项与律无关，第三项为 $O(p_\pm)\to0$，$\varkappa(\vartheta\gamma_\pm)\to\varkappa(y_\pm)$。在 $\mu_+$ 下令 $y_{(i)}=A_{(i)}-\eta\operatorname{sgn}w_i$，在 $\mu_-$ 下令 $y_{(i)}=A_{(i)}+\eta\operatorname{sgn}w_i$，其余报告取精确值。两种情形的误差之差中，定中心常数与 $\vartheta^2g^4\varkappa(\vartheta g)$ 都消去，差至少为

$$
\vartheta^2L(\lambda+\lambda'-2\varepsilon)+\frac{2\eta W}{\vartheta^2}-o(\vartheta^2)-4\sqrt{M_2}\,\delta
\ \ge\ (1-o(1))\,2\sqrt{2(\lambda+\lambda'-2\varepsilon)WL\eta}-o(\sqrt\eta).
$$

较大的一个误差不小于差的一半。令 $\varepsilon\to0$ 即得。

再设 $\vartheta\ge\vartheta_0>0$。取一个纵标 $\gamma\ge23$，使 $\gamma^2-g^2>4W/\vartheta_0^2$，令 $p=L/(\gamma^4-g^4)$，比较 $\delta_g$ 与 $\mu=(1-p)\delta_g+p\delta_\gamma$，报告都取精确值。$\mu$ 的二阶矩至多 $g^2+L/(23^2+g^2)<247$。两律的二阶矩估计相差 $p\vartheta^{-2}(\Phi(\vartheta\gamma)-\Phi(\vartheta g))$，绝对值至多 $2pW/\vartheta_0^2$；真二阶矩相差 $p(\gamma^2-g^2)$。所以两个误差之差的绝对值至少是 $p(\gamma^2-g^2)/2-4\sqrt{M_2}\delta$，最坏误差不趋于零。

连续模型的律类更大，所以下界同样成立。

**定理 3。** 对 $\tau=\pi m\pm\theta_0$，$\cos^2\tau=\frac13$，$\sin^2\tau=\frac23$，所以 $\cos3\tau=\cos\tau(4\cos^2\tau-3)=-\frac53\cos\tau$，$\sin3\tau=\sin\tau(3-4\sin^2\tau)=\frac13\sin\tau$。记 $\cos\tau_i=\epsilon_i/\sqrt3$，$\epsilon=(+,-,-,+)$；$\sin\tau_i=\sigma_i\sqrt{2/3}$，$\sigma=(+,+,-,-)$。$\Phi(1)=1$ 与 $\Phi(3)=5$ 化为 $\sum_iw_i-\sum_i\epsilon_iw_i/\sqrt3=1$ 与 $\sum_iw_i+\frac53\sum_i\epsilon_iw_i/\sqrt3=5$，所以 $\sum_iw_i=\frac52$、$\sum_i\epsilon_iw_i=\frac{3\sqrt3}2$，即

$$
w_1+w_4=\tfrac{5+3\sqrt3}{4}=:A,\qquad w_2+w_3=\tfrac{5-3\sqrt3}{4}=:B .
$$

$\Phi'(1)=2$ 化为 $\sum_i\sigma_i\tau_iw_i=\sqrt6$。代入 $w_3=B-w_2$、$w_4=A-w_1$，并用 $\tau_1+\tau_4=\tau_2+\tau_3=2\pi$，得 $w_1+w_2=P:=(\sqrt6+\tau_3B+\tau_4A)/(2\pi)$。$\sum_iw_i\tau_i^2=2$ 用 $\tau_1^2-\tau_4^2=-4\pi(\pi-\theta_0)$ 与 $\tau_2^2-\tau_3^2=-4\pi\theta_0$ 化为 $(\pi-\theta_0)w_1+\theta_0w_2=Q:=(\tau_3^2B+\tau_4^2A-2)/(4\pi)$。于是

$$
w_1=\frac{Q-\theta_0P}{\pi-2\theta_0},\qquad w_2=P-w_1,\qquad w_3=B-w_2,\qquad w_4=A-w_1 .
$$

程序用球算术算出这组权，验证它满足原来四个方程，符号为 $(+,-,-,+)=(-1)^m$。由符号与 $|\cos\tau_i-\cos3\tau_i|=S$，$\Phi(3)-\Phi(1)=SW$，所以 $W=4/S=3\sqrt3/2$。由方程组，$\varkappa(1)=0$；$\varkappa'(1)=\Phi'(1)-2-4(\Phi(1)-1)=0$；$\varkappa(3)=(5-9)/81=-\frac4{81}$；又 $\Phi'(3)=\Phi'(1)/3=\frac23$，所以 $\varkappa'(3)=(\frac23-6)/81-4(5-9)/243=0$。

其余用球算术覆盖 $(0,\infty)$：

1. $(0,\frac18]$：由积分余项，$0\le E(u)+\frac1{24}\le\frac16\int_0^1(1-t)^3\frac{t^2u^2}2dt=\frac{u^2}{720}$，所以 $|\varkappa(y)-\varkappa(0^+)|\le y^2\sum_i|w_i|\tau_i^6/720$，$\varkappa(0^+)=-\sum_iw_i\tau_i^4/24\approx-0.0395$。这个界严格落在 $(-\frac4{81},0)$ 内。
2. $[\frac18,\frac58]$、$[\frac{23}{16},\frac74]$、$[\frac{17}4,5]$：分成宽 $1/256$ 的小段，以中点值加上 $\varkappa'$ 在小段上的包络乘半宽，必要时二分，都严格落在 $(-\frac4{81},0)$ 内。
3. $[\frac58,\frac{23}{16}]$：$\varkappa''<0$。$\varkappa$ 在此凹，且 $\varkappa(1)=\varkappa'(1)=0$，故 $\varkappa\le0$；两端的值大于 $-\frac4{81}$，凹函数不低于两端的较小值。
4. $[\frac74,\frac{17}4]$：$\varkappa''>0$。$\varkappa$ 在此凸，且 $\varkappa(3)=-\frac4{81}$、$\varkappa'(3)=0$，故 $\varkappa\ge-\frac4{81}$；两端的值小于 $0$，凸函数不高于两端的较大值。
5. $[5,\infty)$：记 $P_+=w_1+w_4$、$N_-=|w_2|+|w_3|$，则 $-2N_-\le\Phi\le2P_+<25$，所以 $\varkappa\le(2P_+-y^2)/y^4<0$，$\varkappa\ge-(y^2+2N_-)/y^4\ge-(25+2N_-)/625>-\frac4{81}$。

$E$ 及其一、二阶导数在 $|u|<3$ 时用级数 $E(u)=\sum_{j\ge0}(-1)^{j+1}u^{2j}/(2j+4)!$ 及其逐项导数，截去 $j\ge30$ 的项，余项按比值小于 $\frac12$ 的几何级数取界；其余用闭式。权以球给出，所有判断对球内每一组权成立，因而对精确解成立；四个恒等式只用于精确解。于是 $\lambda=\frac4{81}$、$\lambda'=0$，常数 $\sqrt{2\cdot\frac4{81}\cdot\frac{3\sqrt3}2}=J^*$。

**定理 4。** $23/7$ 是 $\pi/\theta_0=3.28854\ldots$ 的渐近分数，$(7,16,30,39)=(q,p-q,p+q,2p-q)$，$p/q=23/7$，所以这组整数与定理 3 的节点近似成比例。$w_1$ 是精确有理数。覆盖为：$(0,2^{-7}]$ 用定理 3 第 1 步的界；$[2^{-7},1]$ 分成宽 $2^{-10}$ 的小段，用定理 3 第 2 步的包络并二分；$y\ge1$ 用定理 3 第 5 步的界，这里 $2P_+<1$。程序给出 $-2.650066<\varkappa<10^{-6}$，并用精确有理运算检查 $2(2.650066+10^{-6})W<0.50655746^2$ 与 $W<0.0484139557$。另一侧，程序检查 $\varkappa(0.4096706)<-2.6500651$ 与 $\varkappa(0.1364826)>6.56\times10^{-7}$，所以这组节点的实际常数大于 $0.5065573$，与 $J^*$ 之比在 $1.0000003$ 与 $1.000001$ 之间。

一般格点：把定理 3 的节点换成收敛于它们的有理数，保持 $w_2,w_3,w_4$，由归一化重新确定 $w_1$。$y$ 小时用第 1 步的界，其系数一致有界；$y$ 大时用 $|\varkappa(y)+y^{-2}|\le2W/y^4$；中间的紧区间上 $\varkappa$ 一致收敛。所以 $\lambda,\lambda',W$ 都收敛到定理 3 的值，常数趋于 $J^*$。每组有理节点都是某个格点的整数倍，所以格点常数的下确界是 $J^*$；由定理 1 它取不到。

**定理 5。** 下界：令 $c=2\eta/S=3\sqrt3\,\eta/4$，$b^4=(L/c+g^4)/81$，比较 $\mu=(1-c)\delta_g+c\delta_{3b}$ 与 $\nu=(1-c)\delta_g+c\delta_b$。$\mu$ 的四阶矩恰为 $M_4$，$\nu$ 的更小，二阶矩都是 $g^2+O(\sqrt\eta)<M_2$。对每个实数 $t$，$|\mathbb E_\mu\cos tG-\mathbb E_\nu\cos tG|=c|\cos3bt-\cos bt|\le cS=2\eta$，所以两律能给出同一份报告。方差之差为 $8cb^2-4c(1-c)gb-8c^2b^2=\frac89\sqrt{cL}\,(1+O(\eta^{1/4}))$，其一半除以 $\sqrt{L\eta}$ 趋于 $\frac49\sqrt{2/S}=J^*$。上界：附录 D.9 的折叠均值只用到 $G\ge a=14$ 与 $\mathbb EG^4\le M_4$，截断均值用到 $\mathbb EG^2\le M_2$，定中心二阶矩估计只用到 $G\ge g$ 与两条矩界。这些在连续模型中都成立，误差分析不用律的离散性。用定理 4 的一般格点，常数任意接近 $J^*$。

**定理 6 (i)。** 先把 $N$ 去掉。对固定的 $h$，记 $R_N(h,\eta)$ 为前 $N$ 个读数的最优最坏误差，$R_\infty(h,\eta)$ 为全部 $j\ge1$ 的读数都受限时的值。由两律刻画，$R_N$ 随 $N$ 不增，且不小于 $R_\infty$。设 $\lim_NR_N>R_\infty+\varepsilon$，取律对 $(\mu_N,\nu_N)$，前 $N$ 个读数相距至多 $2\eta$，方差之差至少 $2(R_\infty+\varepsilon)$。四阶矩有界给出胎紧性，由 Prokhorov 定理取弱收敛子列。$\Gamma$ 是闭集，极限仍支撑在 $\Gamma$ 上；矩约束在弱极限下保持；全部读数相距至多 $2\eta$；由 $\mathbb E[G^2\mathbf 1_{G>X}]\le M_4/X^2$，二阶矩一致可积，方差收敛。这与 $R_\infty$ 的定义矛盾。所以 $\inf_NR(N,H,\eta)=\inf_{0<h\le H}R_\infty(h,\eta)$。

秩有限时，取 $\Lambda$ 中有限个元素组成 $\Lambda\otimes\mathbb Q$ 的基，每个关系都是它们的有理组合，所以全部关系只涉及一个有限集 $F_0$ 中的纵标。令 $Z$ 为使某个 $h\sum_\gamma k_\gamma\gamma\in2\pi\mathbb Z\setminus\{0\}$ 的 $h$ 的集合，$k$ 取遍有限支撑的整数向量。$Z$ 可数。对 $h\notin Z$ 与有限集 $F\supseteq F_0$，满足 $k\cdot(h\gamma/2\pi)_{\gamma\in F}\in\mathbb Z$ 的 $k$ 恰是 $F$ 上的关系，由 Kronecker 定理，相位 $(jh\gamma)_{\gamma\in F}$ 在 $(\mathbb R/2\pi\mathbb Z)^F$ 中的闭包为 $C_{F_0}\times(\mathbb R/2\pi\mathbb Z)^{F\setminus F_0}$，其中 $C_{F_0}$ 由 $F_0$ 上的关系确定，与 $h$ 和 $F$ 无关。$C_{F_0}$ 含 $0$，也含每个 $(t\gamma)_{\gamma\in F_0}$，$t\in\mathbb R$。

固定 $h\notin Z$，$h\le H$，设全部读数相距至多 $2\eta$，记 $\sigma=\mu-\nu$，$\sigma_0$、$\sigma_1$ 为它在 $F_0$ 与 $\Gamma\setminus F_0$ 上的部分。对闭包中的相位 $\phi$，有 $|\sum_{\gamma\in F}\sigma_\gamma\cos\phi_\gamma|\le2\eta+|\sigma|(\Gamma\setminus F)$，最后一项在 $F\uparrow\Gamma$ 时趋于零。令 $F_0$ 上的相位为 $0$，$F\setminus F_0$ 上的相位取 $0$ 或 $\pi$，使 $\cos\phi_\gamma=\pm\operatorname{sgn}\sigma_\gamma$，两种符号都取；由 $\max(|a+b|,|a-b|)=|a|+|b|$，再令 $F\uparrow\Gamma$，得 $|\sigma(F_0)|+\|\sigma_1\|_1\le2\eta$。因为 $\sigma(\Gamma)=0$，$\sigma(F_0)=-\sigma_1(\Gamma)$，左边等于 $2\max(\sigma_1^+(\Gamma),\sigma_1^-(\Gamma))$，所以 $\sigma_1^\pm(\Gamma)\le\eta$。再令 $F\setminus F_0$ 上的相位为 $\pi/2$，得 $|\sum_{\gamma\in F_0}\sigma_\gamma\cos\phi_\gamma|\le2\eta$ 对一切 $\phi\in C_{F_0}$ 成立。$x\mapsto\sup_{\phi\in C_{F_0}}|\sum_{\gamma\in F_0}x_\gamma\cos\phi_\gamma|$ 是 $\mathbb R^{F_0}$ 上的半范数；它为零时 $\sum_\gamma x_\gamma\cos(t\gamma)\equiv0$，而不同正频率的余弦线性无关，所以 $x=0$，它是范数。有限维空间上范数等价，所以 $\|\sigma_0\|_1\le C'\eta$，$C'$ 只依赖 $F_0$。

$\sigma_1^+\le\mu$，$\sigma_1^-\le\nu$。对 $\gamma\ge g$ 有 $(\gamma^2-g^2)^2\le\gamma^4-g^4$ 与 $(\gamma-g)^4\le\gamma^4-g^4$，且 $\int(\gamma^4-g^4)\,d\mu\le L$。由 Cauchy–Schwarz 不等式，$0\le\int(\gamma^2-g^2)\,d\sigma_1^\pm\le\sqrt{\eta L}$；由 Hölder 不等式，$0\le\int(\gamma-g)\,d\sigma_1^\pm\le\eta^{3/4}L^{1/4}$。因为 $\sigma(\Gamma)=0$，

$$
V(\mu)-V(\nu)=\int(\gamma^2-g^2)\,d\sigma-\Bigl(\int\gamma\,d\mu+\int\gamma\,d\nu\Bigr)\int(\gamma-g)\,d\sigma ,
$$

所以 $|V(\mu)-V(\nu)|\le\sqrt{\eta L}+2\sqrt{M_2}\,\eta^{3/4}L^{1/4}+O(\eta)$，$O(\eta)$ 的常数只依赖 $F_0$。故 $\inf_NR(N,H,\eta)\le R_\infty(h,\eta)\le\frac12\sqrt{L\eta}+O(\eta^{3/4})$。与附录 D.9 的下界合起来即得 (i)。$\Lambda=0$ 时 $F_0$ 为空，$\sigma$ 的总变差至多 $2\eta$。

**定理 6 (ii)。** 对一对 $\gamma'=3\gamma$，取 $c=L/(81\gamma^4-g^4)$、$\eta_\gamma=cS/2$，比较 $(1-c)\delta_g+c\delta_{\gamma'}$ 与 $(1-c)\delta_g+c\delta_\gamma$。所有实数时刻的读数差至多 $cS=2\eta_\gamma$，方差之差为 $8c\gamma^2-O(c\gamma)$。与定理 5 同样计算，误差除以 $\sqrt{\eta_\gamma}$ 至少趋于 $J^*\sqrt L$。$\gamma\to\infty$ 时 $\eta_\gamma\to0$，所以 $c_+\ge J^*\sqrt L$；与 (iii) 的上界合起来得等号。

**定理 6 (iii)。** 下端是附录 D.9 的下界。上端来自定理 4 的一般格点与附录 D.9 的上界分析：对每个 $\varepsilon>0$，有格点估计使 $c_+\le(J^*+\varepsilon)\sqrt L$；尺度为 $\eta^{1/4}$ 的固定倍数，当 $\eta$ 小时步长不超过 $H$。

由 (i)、(ii)，不加算术信息时区间两端都不能改进：证明 $c_->\frac12\sqrt L$ 会推出 $\Lambda$ 的秩无限，从而推翻线性无关；证明 $c_+<J^*\sqrt L$ 要求只有有限多对纵标满足 $\gamma'=3\gamma$。

**定理 7。** 设充分高处纵标的间隙至多 $\bar\varepsilon$。给定 $\eta$，取纵标 $\gamma$ 与离 $3\gamma$ 最近的纵标 $\gamma'$，$|\gamma'-3\gamma|\le\bar\varepsilon$，令 $c=L/(\gamma'^4-g^4)$，比较 $\mu=(1-c)\delta_g+c\delta_{\gamma'}$ 与 $\nu=(1-c)\delta_g+c\delta_\gamma$。时刻 $t$ 处 $|\cos t\gamma'-\cos t\gamma|\le|\cos t\gamma'-\cos3t\gamma|+|\cos3t\gamma-\cos t\gamma|\le t\bar\varepsilon+S$，所以 $t\le T$ 时读数差至多 $c(S+T\bar\varepsilon)$。相邻纵标之比趋于 $1$，所以可选 $\gamma$ 使 $c(S+T\bar\varepsilon)\le2\eta$ 且 $c\ge(1-o(1))\,2\eta/(S+T\bar\varepsilon)$。与定理 5 同样计算，

$$
R\ \ge\ J^*\sqrt{L\eta}\,\bigl(1+T\bar\varepsilon/S\bigr)^{-1/2}\bigl(1-o(1)\bigr).
$$

$T\to0$ 时用已有结果 2 的有界间隙，$\bar\varepsilon$ 固定。$T\le T_0$ 时用已有结果 3：$\eta\to0$ 迫使 $\gamma\to\infty$，所以 $\bar\varepsilon$ 可取得任意小。只用已有结果 1 的比值事实时，$|\gamma'-3\gamma|=o(\gamma)$，只能处理 $T=O(\eta^{1/4})$ 的情形。

**定理 8 (i)。** 固定 $K\ge1$ 与 $K+2$ 个点 $0<x_0<\cdots<x_{K+1}$（实际模型取前 $K+2$ 个纵标）。由 Descartes 符号法则，$1,x,x^2,x^4,\ldots,x^{2K}$ 的非零实组合至多有 $K+1$ 个正根，所以它们在这些点上的取值矩阵非奇异。于是有支撑在这些点上的符号测度 $\sigma\ne0$，使 $\int x^{2k}d\sigma=0$（$0\le k\le K$）而 $\int x\,d\sigma\ne0$。取在各点都有正质量、两条矩都有余量的基律 $p_0$，均值记为 $m_0>0$，取 $\varepsilon>0$ 小到 $p_0\pm\varepsilon\sigma$ 都是合规概率律（$K=1$ 时四阶矩改变，由余量吸收）。由 $|\cos u-\sum_{k\le K}(-1)^ku^{2k}/(2k)!|\le u^{2K+2}/(2K+2)!$，时刻 $t\le T$ 的读数差至多 $2\varepsilon\|\sigma\|_1(Tx_{K+1})^{2K+2}/(2K+2)!$。二阶矩相同，所以方差差为 $4\varepsilon m_0|\int x\,d\sigma|$，与 $\eta$ 无关。令 $c_K$ 使 $T=c_K\eta^{1/(2K+2)}$ 时读数差恰为 $2\eta$，$e_K=2\varepsilon m_0|\int x\,d\sigma|$ 即可。

**定理 8 (ii)。** 在连续模型中，对正整数 $m$，$\delta_g$ 与 $(1-p)\delta_g+p\delta_{g+2\pi m/h}$ 在所有 $jh$ 上读数相同。取 $m$ 使 $g+2\pi m/h\ge23$，$p=L/((g+2\pi m/h)^4-g^4)$，则二阶矩至多 $g^2+L/(23^2+g^2)<247$。$h$ 落在固定区间 $[h_0,H]$ 内时 $m$ 有界，半个方差差 $\frac12p(1-p)(2\pi m/h)^2$ 有与 $\eta$ 无关的正下界，所以误差趋于零迫使 $h\to0$。$h$ 小时取 $m=1$，半个方差差为 $\frac12L(h/2\pi)^2(1+O(h))$，它不超过 $C\sqrt\eta$ 就给出 $h\le2\pi\sqrt{2C/L}\,\eta^{1/4}(1+o(1))$。再由 (i)，$N=T/h\ge c_K\eta^{1/(2K+2)}/h$ 对每个 $K$ 成立，所以 $N\ge\eta^{-1/4+o(1)}$。

## 运行

```sh
python3 -B experiments/ch39-omega-research/replay/cosine-variance-leading-constant-certificate.py
```

需要 Python 与 python-flint 0.9.0，不读任何文件，单核约一秒。程序用 $128$ 位球算术与精确有理运算，检查定理 1 的恒等式、定理 3 的权与覆盖、定理 4 的界与常数以及书中引用的数值，每项输出一行 `[ok]`，全部通过时末行为 `RESULT: as stated`，否则输出 `[FAIL]` 并以退出码 $1$ 结束。同目录的 `run_default.out` 是一次运行的输出。
