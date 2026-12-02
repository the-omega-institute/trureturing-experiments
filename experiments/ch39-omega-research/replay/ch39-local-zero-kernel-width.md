# 逐锚重建双素数味核需要的零点高度跨度

固定双素数核的 [联合首返][first] 和 [正密度][density] 在各高度保留同一个核。这里改为在第 $n$ 枚锚重新以其编号邻域的相对相位生成核。即使每枚锚可重选非负归一权、两条正强度和素数对，固定编号半径的成功锚仍只有有限枚。结论分两步。有限矩阵计算先给出必要高度跨度。零点计数再限制能达到该跨度的锚。两组已知高编号锚的 [三点正权见证][adjacent] 保留各自的有限适用范围。

## 模型、谱与素数域

按解析重数列出全部正高度非平凡零点 $\gamma_1\le\gamma_2\le\cdots$。[冻结 RH][rh] 给出 $s_n=1/2+i\gamma_n$。取不同素数 $p<q$，$L=\log(q/p)$，$\alpha=p^{-s_n}$、$\beta=q^{-s_n}$，源矩阵 $S$ 的两列分别为 $(1,\alpha,\alpha^2)^T$ 与 $(1,\beta,\beta^2)^T$。对整数 $H\ge0$ 和 $n>H$，设
$$
W_n=\gamma_{n+H}-\gamma_{n-H},\qquad
C=\sum_{j=-H}^{H}w_j e^{iL(\gamma_{n+j}-\gamma_n)},\qquad
w_j\ge0,\quad\sum_j w_j=1.
$$
取两条正强度 $a,d>0$，核的非对角元为 $\sqrt{ad}\,C$。整体除以 $d$ 后，令 $x=\sqrt{a/d}>0$，得到
$$
K=\begin{pmatrix}x^2&xC\\x\overline C&1\end{pmatrix},
\qquad B=SKS^\dagger .
$$
这里用一个共同正标量归一化，保持两列之间的强度比。取共轭相位给出同样的界。原平方质量矩阵可写成 $m_0^2 I+\kappa UBU^\dagger$，其中 $m_0^2>0$、$\kappa>0$，$U$ 为任意行置换和行重相位的乘积。共同基线、正尺度和酉行操作都保持有序谱差比 $\rho=(m_s^2-m_d^2)/(m_b^2-m_d^2)$。

由三角不等式 $|C|\le1$，所以 $K\succeq0$。因 $|\alpha|\ne|\beta|$，$S$ 满列秩。若 $|C|=1$，则 $B$ 秩一，最轻的两个平方质量相同，故 $\rho=0$。若 $|C|<1$，则 $K\succ0$，$B$ 恰有一个零特征值，两个正特征值记为 $\lambda_-\le\lambda_+$，从而 $\rho=\lambda_-/\lambda_+$。成功锚必须满足原 [四角及质量比闭盒][first]，特别是 $\rho\in[99,101]/250000$。函数 $r/(1+r)^2$ 在 $[0,1]$ 递增，因此成功锚有
$$
\frac{\rho}{(1+\rho)^2}\ge c_0
=\frac{24750000}{62549509801}.
$$

秩二时轻谱线由 $S^\dagger$ 的核确定，向量为 $(\overline{\alpha\beta},-\overline{\alpha+\beta},1)^T$。首分量归一化后的模平方至多 $1/(pq)$。四角闭盒的标准 PDG 首列三个模平方均严格大于 $1/40000$，所以任意行排列都必须有 $pq<40000$。[原全角盒区间证书][angles] 已验证此事实。也可仅用有理下界复核。用 $\sin t\ge t-t^3/6$、$\cos t\ge1-t^2/2$、$\sin t\le t$ 分别在区间端点外包。设 $s_{12}^-,s_{23}^-$ 为正弦下界，$c_{12}^-,c_{13}^-,c_{23}^-$ 为余弦下界，$s_{13}^+=0.00385$。首列三项的模分别至少为 $c_{12}^-c_{13}^-$、$s_{12}^-c_{23}^--s_{13}^+$、$s_{12}^-s_{23}^--s_{13}^+$。三者均大于 $1/200$，对相位 $\delta$ 取全范围也成立。$q<20000$，在轻列相位筛之前有限域有 9,744 对。

## 有限算术不等式

设 $A=1+p^{-1}+p^{-2}$、$D=1+q^{-1}+q^{-2}$。当 $LW_n<\pi/2$ 时，每项相位的绝对角度至多 $LW_n$，所以 $u=\Re C\ge\cos(LW_n)>0$。$B$ 的每个对角元非负，其常数行贡献为 $x^2+2xu+1\ge2x(1+u)$。两个正特征值是 $K^{1/2}S^\dagger S K^{1/2}$ 的特征值，故其乘积等于 $x^2(1-|C|^2)\det(S^\dagger S)$。由 Gram 行列式 $\det(S^\dagger S)\le AD$，得
$$
\frac{\rho}{(1+\rho)^2}
 =\frac{\lambda_-\lambda_+}{(\operatorname{tr}B)^2}
 \le\frac{AD}{4}\frac{1-u}{1+u}
 \le\frac{AD}{4}\tan^2\!\left(\frac{LW_n}{2}\right).
$$
因此每枚成功锚都满足
$$
W_n\ge w_*(p,q)
=\frac{2}{L}\arctan\!\left(2\sqrt{\frac{c_0}{AD}}\right).
$$
因为 $AD\ge1$ 且 $4c_0<1$，$Lw_*<\pi/2$，所以 $LW_n\ge\pi/2$ 的分支也涵盖在内。下表给出严格有理下界。

| 素数范围 | $w_*$ 严格下界 | $L$ 严格上界 | $AD$ 上界 |
| --- | ---: | ---: | --- |
| $(29,443)$ | $143/5000$ | $2727/1000$ | 对应两列范数平方的积 |
| $(31,389)$ | $77/2500$ | $253/100$ | 对应两列范数平方的积 |
| $pq<40000,\ q\ge1000$ | $13/2000$ | $461/50$ | $(7/4)(1+1/1000+1/1000000)$ |
| $pq<40000,\ q<1000$ | $13/2000$ | $25/4$ | $(7/4)(13/9)$ |

给定表中的宽度 $w$、对数上界 $l$ 和范数上界 $d_0$，取 $t=wl/2<1/2$。由有限和 $\sum_{k=0}^{24} l^k/k!$ 严格超过相应的 $q/p$ 上界，得 $l>L$。最后两行用 $q/p<10000$ 和 $q/p<500$。再用 $\tan t\le t/(1-t^2/2)$，逐行以有理数核验 $d_0[t/(1-t^2/2)]^2/4<c_0$。因此每行成功锚的 $W_n$ 严格超过所给下界。有限证书使用整数与有理数。[复算程序](ch39-local-zero-kernel-width.py) · [精确结果](ch39-local-zero-kernel-width.json)

## 完整有限编号段的计数

设 $b\ge a>H$，所需的全部实际编号从 $a-H$ 至 $b+H$。设 $M_{a,b}$ 为满足味盒的锚数，可以另加任何 Wilson 条件。取适用的统一有理宽度下界 $w=13/2000$，或按固定素数对取更强的下界。精确恒等式为
$$
\begin{aligned}
w M_{a,b}
&\le \sum_{n=a}^b W_n \\
&= \sum_{i=0}^{2H-1}(\gamma_{b-H+1+i}-\gamma_{a-H+i})\\
&\le 2H(\gamma_{b+H}-\gamma_{a-H}).
\end{aligned}
$$
把两组窗口和写成前缀差即可得到边界式。每边只用 $2H$ 个编号。若两边重叠，重叠项自行抵消。若 $H=0$，和为空且相干核退化为秩一。所有差值均按计重编号，包括同高度重复项。用有限目录时只将左右窗口完整的锚纳入该式。例如只认证了前 $N$ 个编号，则上端取至 $N-H$。若截断按高度给出，先确认左右边界的实际编号和重数。只对已认证的边界值作区间运算即可得到整个完整编号段的计数上界。取上界和除以 $w$ 后向下取整即可。若有命中，第一步实际为严格不等式。

对于前 $N$ 个锚，取 $a=H+1$、$b=N$。前 $H$ 枚因无完整左窗而另计至多 $H$。Riemann–von Mangoldt 的主项无条件给出 $N(T)\sim T\log T/(2\pi)$，故固定 $H$ 下 $\gamma_{N+H}=O(N/\log N)$。所以上界为 $O_H(N/\log N)$，全列相对自然密度为零。这里的计数论证只用无条件的零点计数主项。物理源振幅取临界线值时仍使用上面的冻结 RH。

## 逐点尾部与固定核首返的量词

Carneiro、Chandee 与 Milinovich 的 Theorem 2 在 RH 下给出 $S(T)=O(\log T/\log\log T)$。合用其式 (1) 得 $N(T)=F(T)+O(\log T/\log\log T)$，其中 $F(T)=\frac{T}{2\pi}\log\frac{T}{2\pi}-\frac{T}{2\pi}+\frac78$。若 $T$ 正处在零点高度，用单侧极限得到严格小于 $T$ 和小于等于 $T$ 两种计数的同阶估计。同高重数因此也为 $O(\log T/\log\log T)$。[已出版定理及公式][ccm] · [公开原文][arxiv]

任取固定 $\epsilon>0$。开区间 $(T,T+\epsilon)$ 中的计重零点数为 $\frac{\epsilon}{2\pi}\log T+O_\epsilon(\log T/\log\log T)$，故充分高处每个这样的区间都有零点。于是 $\gamma_{n+1}-\gamma_n\to0$，重复高度时差为零。固定 $H$ 的 $W_n$ 是 $2H$ 个相邻间距之和，故也趋于零。统一正宽度下界便排除所有充分大的锚，允许逐锚重选素数、强度和配权。本证明使用渐近误差，未给出显式最后成功编号。要认证有限末端，需给出带明确常数及起算高度的间距上界，并另对该高度以下的所有待查完整窗口给出计重排除或见证。

若允许 $H=H_n$ 随锚增大，成功仍要求 $W_n>w$。于是至少一侧跨度大于 $w/2$。该侧长度 $w/2$ 的开高度区间内所有零点编号都夹在锚和相应的窗口边界之间，至多 $H_n$ 枚。由同一计数式，成功序列上
$$
H_n\ge\frac{w}{4\pi}\log\gamma_n-O_w\!\left(\frac{\log\gamma_n}{\log\log\gamma_n}\right).
$$
这给出增长的必要条件。核、Wilson 差钟与真空还须通过各自的约束。

固定核证书的正密度来自绝对素数相位与固定 Wilson 窗的联合等分布，两个支路约为 $8.60\times10^{-15}$ 和 $6.04\times10^{-15}$，且各有已认证的首返。逐锚重建使用相对相位，所有局部相位随固定编号窗一起收缩到 $1$，归一交叉项也靠近 $1$。上述谱界对全部强度比一致，因而任意重选对角强度也无法保持质量比。有限三点构造仍是其两处高度上的见证。共同动力学如何选出核、半周 Wilson 角以及稳定真空仍是开放问题。[固定核密度与量词][density] · [两处有限构造][adjacent]

复算命令从 `replay/` 目录执行。
~~~sh
python3 -B ch39-local-zero-kernel-width.py > recomputed.json
cmp ch39-local-zero-kernel-width.json recomputed.json
~~~

[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/9ff70a2da119e9c95b06c1204c4a1255dffbf408/experiments/ch39-omega-research/replay/ch39-frozen-natural-coherent-kernel-first-return.md
[density]: https://github.com/the-omega-institute/trureturing-experiments/blob/9e1cd74f93e1643710203a03a3e0ed1ed933b2ca/experiments/ch39-omega-research/replay/ch39-frozen-kernel-wilson-density.md
[angles]: https://github.com/the-omega-institute/trureturing-experiments/blob/7e56b2badcf9f8fb7c4d29e04fce4e6067a36b33/experiments/ch39-omega-research/replay/ch39-natural-coherent-two-prime-five-zeros.md
[adjacent]: https://github.com/the-omega-institute/trureturing-experiments/blob/73cd2502654e2a61155e2048a3b48f486d18028f/experiments/ch39-omega-research/replay/ch39-adjacent-zero-coherent-kernel.md
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[ccm]: https://doi.org/10.1007/s00208-012-0876-z
[arxiv]: https://arxiv.org/abs/1309.1526
