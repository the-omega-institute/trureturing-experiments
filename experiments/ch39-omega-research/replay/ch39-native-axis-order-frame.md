# 同钟的单弧与正交双段如何区分

在每个固定正频率 $\gamma$，令 $H,H_1,H_2$ 是彼此独立、同率 $A>0$ 的指数延时。$H_2-H_1$ 与给 $H$ 加独立公平符号同分布。因此两个转角 $\gamma H,\gamma(H_2-H_1)$ 模 $2\pi$ 折叠到 $s\in[0,\pi]$ 后同分布，差钟的符号给定 $s$ 仍然公平。取 $a=s/2,b=(\pi-s)/2$。单弧从 1 直达 $Q_+=e^{ia}e^{jb}$；双段按符号选择 $Q_+$ 或 $Q_-=e^{jb}e^{ia}$。两支实部同为 $\sin(s)/2$，内点的对数钟同为 $-\log(\sin(s)/2)$。直达弧长 $\arccos(\sin(s)/2)$，双段总长 $\pi/2$。对于有界 Borel 端点读数，逐个正零点的均值全部相等，当且仅当两支读数对几乎处处的 $s$ 相等。这时逐频率的读数分布也相同。[准备协议与积分唯一性证明](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7319312390)

## 定参考的整数证书

令 $I=(u,v,0,0),J=(v,0,u,0)$。对所有整数有 $IJ=(uv,v^2,u^2,uv)$ 且 $JI=(uv,v^2,u^2,-uv)$。对正整数，除以 $u^2+v^2$ 即得到斜率 $\tan(s/2)=v/u$ 的两个单位端点。采用固定 Hurwitz 单位 $U=(1,1,1,1)/2$ 和射影读数 $\kappa_p(q)=(p\cdot q)^2/(\|p\|^2\|q\|^2)$。$\kappa_U(Q_+)=(1+\sin s)^2/4$，$\kappa_U(Q_-)=1/4$。在 $u=2,v=1$，两个端点是 $(2,1,4,\pm2)/5$，命中概率分别为 $81/100$ 与 $25/100$。给定该角，单弧相对公平双段的命中概率差是两支之差的一半，即 $7/25$。[整数证明](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7319739959) · [参考射线与条件平均](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7319955862) · [严格读数定义](https://github.com/the-omega-institute/trureturing/blob/3c2b40898227cb21e1bb59aaa3060dec83c488d8/src/OmegaMath/Ternion/Heap/Fidelity.lean#L27)

## 换框与原生门轨道

$G(w,x,y,z)=(z,x,y,-w)$ 逐点将正支送至负支。正支的两端 $j,i$ 与中点 $U$ 张成 $w=z$，故指定该三维超平面的像与正行列式即唯一确定正交变换。射线上只多出整体反号。$G(1)=-k$，所以固定初始射线会排除这个正向换框。固定种子的镜像 $R(w,x,y,z)=(w,x,y,-z)$ 反转四元数乘法次序。以各半概率对单弧终点施加恒等映射或 $G$，可复现双段终点分布。对于有全支撑的折叠角，单弧支撑是闭区间，双段支撑是两条仅在端点相交的弧组成的圆，任何一个固定正交变换都保持支撑的拓扑类型。[换框证明](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7320657691)

原生门以六个质数 $2,3,5,7,11,13$ 的整除位指定两个正实部 Hurwitz 半单位，动作为 $q\mapsto Lq\bar R$。在四个基向量上逐门核验 $GgG^{-1}$，所得重标号 $(a,b,c,d,e,f)\mapsto(b,1-a,c,1-e,d,f)$ 恰有 16 个四循环。精确枚举全部门字所得的 288 个变换，排除了 $G$ 和 $-G$。$G^2$ 的最短长度为 2，有 32 个最短有序字，按地址数值排序首个为先 5 后 105。从 1 能到达全部 24 个 Hurwitz 单位；斜率 $1/2$ 的两个连续端点均在该种子轨道外，而且其射线彼此也属于不同的原生轨道。[门地址、轨道与有理复算](ch39-native-axis-order-frame.py)

## 全谱数值与缩短弧长

取临界线正零点（计重数），以 $A^{-2}=\sum_\gamma\gamma^{-2}$ 归一化，权重为 $A^2/\gamma^2$。在上述 $a+b=\pi/2$ 协议中，固定 $U$ 的单弧减公平双段命中概率差介于 0.218717 与 0.218719，在 24 个 Hurwitz 单位中为最优。任意实单位参考的最优值介于 0.254238 与 0.254240。复算以 160 位 Arb 计算前 700 个正零点，并用整个余项质量及条件矩上下界包住尾部。[优化与尾界](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7319955862) · [数值证书](native-axis-order/native-ray-axis-gap.py)

同一折叠角取 $t=s/\pi$，改用 $a=Lt,b=L(1-t)$。对任意小的 $L>0$，两支路径都在以 1 为中心、半径 $L$ 的闭球内。固定 $U$ 的单弧减公平双段概率差除以 $L^2$，当 $L\to0$ 时趋向 $C=\mathbb E[t(1-t)]/2$。这是因为两支第四坐标为 $\pm\sin a\sin b$，其余坐标和趋于 1，且 $\sin a\sin b/L^2\to t(1-t)$ 一致成立。记 $S_n=\sum_\gamma\gamma^{-2n}$，由 $t(1-t)$ 的余弦级数及 $\mathbb E[\cos(2ns)\mid\gamma]=(A/\gamma)^2/((A/\gamma)^2+4n^2)$，有
$$C=\frac{1}{2\pi^2}\sum_{r\ge0}\zeta(2r+2)(-A^2/4)^r S_{r+1}/S_1.$$
相邻项绝对值之比至多 $A^2/(4\gamma_1^2)<0.055$。从中心 $\log\xi$ 的偶次系数提取 $S_n$，以 22 项与下一项的交错包围得到 $0.08241472225465820347921216<C<0.08241472225465820347921218$。[896 位区间证书](native-axis-order/small-orthogonal-order.py)

### 用有限素数幂独立复算

在同一临界线输入下，记 $H(z)=\sum_{\gamma>0}(\gamma^2+z)^{-1}$，其中 $H(0)=A^{-2}$。令 $s=1/2+\sqrt z$。配对的中心 $\xi$ 乘积给出 $H(z)=\xi'(s)/(2\sqrt z\,\xi(s))$。由上述余弦级数按 $n$ 求和，小球二次系数也可写为
$$C=\frac{1}{2\pi^2H(0)}\sum_{n=1}^{\infty}\frac{H(1/(4H(0)n^2))}{n^2}.$$
取 $y=16-z$，把 $H(16-y)$ 在 $y=0$ 展开。完成化因子的对数导数用 Arb 计算，$\zeta'(s)/\zeta(s)=-\sum_{p^m}\log(p)(p^m)^{-s}$ 取到 $p^m\le N$。在 $|y|\le8$ 上，$\Re s\ge\sigma=1/2+\sqrt8$，所以省略项对 $H$ 的误差至多 $E=(2\sqrt8)^{-1}\int_N^\infty(\log t)t^{-\sigma}dt$。Cauchy 估计将第 $j$ 个 Taylor 系数的误差界为 $E/8^j$。[ξ 的完成化因子](https://dlmf.nist.gov/25.4.E4) · [von Mangoldt 级数与对数导数](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/NumberTheory/LSeries/Dirichlet.lean#L435)

写 $B_k=\sum_\gamma(\gamma^2+16)^{-k}$，则 $[y^j]H(16-y)=B_{j+1}$。每个 $(\gamma^2+16)^{-1}\le\sqrt{B_2}$，两档均由素数数据得到 $q=16\sqrt{B_2}<0.092$。在 $0\le z\le16$，$J$ 阶截断的正余项至多 $B_1q^{J+1}/(1-q)$。先包围 $H(0)$ 并核验 $0<1/(4H(0))<16$，再将各个 $(16-1/(4H(0)n^2))^j$ 展开，以 Bernoulli 数给出的偶数 $\zeta$ 值求完整谐波和。[偶数自变量的精确值](https://dlmf.nist.gov/25.6.E2)

| 素数幂上限 $N$ | 个数 | 阶数 $J$ | $C$ 的严格区间 |
| ---: | ---: | ---: | --- |
| $2^{17}$ | 12,370 | 8 | $(0.08241471963,\ 0.08241472488)$ |
| $2^{20}$ | 82,267 | 10 | $(0.08241472216,\ 0.08241472235)$ |

### 两个原生参考给出四阶读数

令 $a=Lt,b=L(1-t),m=t(1-t)$，其中 $0<L\le\pi/2$，并写 $w=\cos a\cos b$、$z=\sin a\sin b$。在同一折叠角分布与角长下，分别以 $U=(1+i+j+k)/2$ 和 $U'=(1-i-j+k)/2$ 为固定参考。将单弧命中概率减去公平双序命中概率，两项差分别为 $\Delta_U=(w+\sin L)z/2$ 和 $\Delta_{U'}=(w-\sin L)z/2$。由于 $w-z=\cos L$，有逐点恒等式
$$\Delta_U+\Delta_{U'}-\cot L\,(\Delta_U-\Delta_{U'})=z^2.$$
由 $0\le 1-\sin u/u\le u^2/6$（在零处取连续值），得到 $0\le m-z/L^2\le m(1-2m)L^2/6$。乘以 $m+z/L^2\le2m$ 并用 $m\le1/4$，对任意分割比的分布均有
$$\mathbb E[m^2]-L^2/48\ \le\ \mathbb E[z^2]/L^4\ \le\ \mathbb E[m^2].$$
左边组合的差分读数所带噪声会乘以 $|\cot L|$。[两参考的恒等式与测量条件](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7322853739)

对 $t\in[0,1]$ 一致展开 $\Delta_U=m(L^2+L^3)/2-m(1-2m)L^4/3+O(L^5)$。平均后，二、三阶系数均为 $C$，四阶系数为 $D_4=(-2C+2\mathbb E[m^2])/3$。另一个两参考组合 $(\Delta_U+\Delta_{U'})/2-(\Delta_U-\Delta_{U'})/(2\sin L)=(w-1)z/2$ 的四阶系数为 $3D_4/4$。

对上述临界线逆平方钟，$m^2=1/30-(3/\pi^4)\sum_{n\ge1}\cos(2\pi nt)/n^4$。取条件余弦矩并对零点求和，得到
$$\mathbb E[m^2]=\frac{3}{\pi^4H(0)}\sum_{n\ge1}\frac{H(A^2/(4n^2))}{n^4}.$$
复用相同的 $2^{20}$ 截止、82,267 个素数幂和十阶系数，将谐波权重换为 $n^{-4}$；Cauchy 截断界和正余项界仍按前节计算。区间算术给出 $0.03280942772<\mathbb E[m^2]<0.03280942779$ 与 $-0.03307019642<D_4<-0.03307019625$。[多项式恒等式与区间复算](native-axis-order/prime-small-arc-quartic.py)

逐发重抽隐藏分割比、每组保留同一分割比和使用纯 $k$ 参考，会给出不同的二元抽样成本。固定精度下，指定的 $U,U'$ 两枚参考逐发重抽需 $\Theta(L^{-10})$ 发，固定大小的重复组可达 $\Theta(L^{-8})$ 发，纯 $k$ 参考逐发重抽可达 $\Theta(L^{-4})$ 发。[抽样模型、置信区间与相合下界](native-axis-order/small-arc-shot-cost.md)

## 复算

在本文件所在目录运行。整数与门字枚举仅依赖标准库，全谱脚本使用 python-flint 0.9.0。

```sh
python3 ch39-native-axis-order-frame.py
uv run --no-project --with python-flint==0.9.0 native-axis-order/native-ray-axis-gap.py
uv run --no-project --with python-flint==0.9.0 native-axis-order/small-orthogonal-order.py
uv run --no-project --with python-flint==0.9.0 native-axis-order/prime-power-small-arc.py
uv run --no-project --with python-flint==0.9.0 native-axis-order/prime-small-arc-quartic.py
```

以下命令从本文件所在目录启动。将 `core` 设为已构建严格 Quaternion、Fidelity 和宿主 StrictReplay 的 trureturing 钉版检出。三组独立空内核重放依次含 7、4、5 个根，传递声明数分别为 195、204、198，均为零公理。最后一个 Mathlib 文件核对三条实数坐标公式，其公理闭包为 `propext, Classical.choice, Quot.sound`。[严格内核检查器](https://github.com/the-omega-institute/trureturing/blob/3c2b40898227cb21e1bb59aaa3060dec83c488d8/src/OmegaChecks/InitPort/StrictReplay.lean) · [证明与重放入口](native-axis-order/)

```sh
set -eu
src="$PWD/native-axis-order"
core=/absolute/path/to/trureturing
cd "$core"
test "$(git rev-parse HEAD)" = 3c2b40898227cb21e1bb59aaa3060dec83c488d8
out=$(mktemp -d)
strict="$PWD/.lake/build/omega-strict/lib/lean"
for mod in OmegaAxisOrderWitness OmegaAxisRayReadout OmegaAxisFrame; do
  LEAN_PATH="$out:$strict" lean -R "$src" -o "$out/$mod.olean" "$src/$mod.lean"
done
for mod in ReplayAxisWitness ReplayAxisRayReadout ReplayAxisFrame; do
  LEAN_PATH="$PWD/.lake/build/lib/lean" lean --run "$src/$mod.lean" "$out:$strict"
done
lake env lean "$src/OmegaClockAxisExchange.lean"
```
