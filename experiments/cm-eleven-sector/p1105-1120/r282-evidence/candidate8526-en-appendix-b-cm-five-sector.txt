# I.4.1 Complete Mixed Lower Bounds for Five, Seven, and Nine Sectors

<a id="i41-a-complete-mixed-lower-bound-for-five-sectors"></a>

The [localization appendix](appendix-b-cm-localization.md#sec-ou-appb-cm-complement) resolves the fine-cell tail on the original interval of length ten into phase sectors. Increasing the carrier count alone still misses these directions. Here five phase sectors and all their couplings are retained together. Gamma growth pays for the arithmetic cost at higher carriers, rather than charging every carrier against the smallest Gamma lower bound. This is a manual derivation (`ARGUED`) supported by integer and rational-interval certificates, not Lean verification.

## The space and complete matching blocks

Fix $N=512$, $M=1024$, $m=NM=524288$, $h=10/m$, $\Delta=10/N$, and $T=2\pi/h$. Take $S_5=\{-2,-1,0,1,2\}$. For every $p\in\mathbb Z\setminus\{0\}$, each sector has an independent complex $N$-dimensional envelope. Write $\mathcal S_5$ for the closed span of these orthonormal basis vectors. Retain the parent section's $F_s$, $B_d=F^*\mathsf S_dF$, and zero-extended shifts, without identifying the endpoints periodically.

For each arithmetic displacement $r_n=(d_n+\theta_n)h$, $0\le\theta_n<1$, the complete matching block is

$$
\begin{aligned} A_n&=(1-\theta_n)B_{d_n}+\theta_nB_{d_n+1},\\ V^{pp}&=\frac12\sum_n a_n  \left(e^{ipTr_n}A_n+e^{-ipTr_n}A_n^*\right). \end{aligned}
$$

The sum keeps all $322$ signed terms, including the primitive corrections at $25,625,15625$. Retain the established bounds $A:=\sum_n|a_n|<97$ and $\|V_{10}\|<1269/50$. The three-sector, $1536$-dimensional receipts cannot certify these $2560$-dimensional blocks. Complex conjugation sends $(s,p)$ to $(-s,-p)$ and preserves both forms. Since $S_5$ is balanced, certificates for positive carriers also cover negative ones.

## Two complete crossing budgets

Put $w_s=e^{2\pi is/M}$, $W=\operatorname{diag}(w_s)$, $D_0=I-W$, $J=\mathbf1\mathbf1^*$, and

$$
\begin{aligned} (C_b)_{st}&=\frac1M\sum_{k=0}^{b-1}(w_t/w_s)^k,\\ K_b&=WJ/M-C_bD_0,\\ H_b(z)&=D_0+(1-z)K_b,\qquad |z|=1. \end{aligned}
$$

For $d=aM+b$, $0\le b<M$, the bilateral envelope symbol satisfies $B_d(z)-B_{d+1}(z)=z^aW^bH_b(z)$. The finite operator is its orthogonal compression to the original $N$ cells, retaining both outer endpoints and the carry at $b=M-1$. The matrix $C_b$ compresses a coordinate projection by a Fourier isometry. Thus $0\preceq C_b\preceq I$, and

$$
\|K_b\|\le5/M+2\sin(2\pi/M)<123/7168.
$$

The [complete reproduction sources and acceptance receipts](https://gist.github.com/AlyciaBHZ/db6156998367adaf83c21c803623625d/932b17bcbde7e3624de7f0180995a69b3b689aba) use rational intervals to verify all five strictly positive LDL pivots of $(33/2000)^2I-H_b(e^{2\pi ij/128})^*H_b(e^{2\pi ij/128})$ for every $b=0,\ldots,1023$ and $j=0,\ldots,127$. Every cross-sector entry participates in elimination. Machin's formula encloses $\pi$. After reduction to $|x|<4$, a degree-sixty Taylor polynomial with remainder $4^{62}/62!$ encloses cosine. Strictly positive pivots keep interval reciprocals and subsequent Schur steps enclosing the true matrices. Each grid norm is therefore strictly below $33/2000$.

Every angle lies within $\pi/128$ of the grid. The bound for $K_b$ gives

$$
\kappa_5:=\sup_d\|B_d-B_{d+1}\|  <\frac{33}{2000}+\frac{22}{7\cdot128}\frac{123}{7168}  =\frac{6792357}{401408000}<\frac{17}{1000}.
$$

**A Gamma estimate retaining cancellation between carrier signs.** First write the complete compressed resolvent. Let $0<\rho<1$, $u=1-\rho$, $\beta=\rho^M$, let $\mathsf U$ be the zero-extended one-step shift on the original $N$ envelope cells, and set

$$
\begin{aligned} (a_\rho)_s&=(1-\rho w_s)^{-1},\qquad b_\rho=Wa_\rho,\\ A_\rho&=\operatorname{diag}_s\frac{1-w_s}{1-\rho w_s},\\ \mathcal R_\rho&:=F^*(I-\mathsf S_1)(I-\rho\mathsf S_1)^{-1}F\\  &=A_\rho\otimes I_N+  \frac{u(1-\beta)}M b_\rho a_\rho^{\mathsf T}\otimes  (I_N-\mathsf U)(I_N-\beta\mathsf U)^{-1}. \end{aligned}
$$

The tensor factors are ordered by sector and envelope; the transpose takes no complex conjugate. This finite identity retains both outer endpoints: $\mathsf U^N=0$, so the inverse is a finite geometric sum. At $\rho=0$ it extends continuously to $F^*(I-\mathsf S_1)F$. To verify the formula, first solve $y_k-\rho y_{k+1}=w_t^k$, $y_M=zy_0$, in the bilateral envelope symbol $|z|=1$:

$$
y_k=\frac1{1-\rho w_t}  \left(w_t^k+\frac{(z-1)\rho^{M-k}}{1-\beta z}\right).
$$

Pairing $y_k-y_{k+1}$ with $w_s^k$ and using $\sum_{k=0}^{M-1}\rho^{M-k}w_s^{-k}=\rho w_s(1-\beta)/(1-\rho w_s)$ gives the displayed five-dimensional diagonal-plus-rank-one symbol with $\mathsf U=z$. Compress its nonnegative shift powers back to the original interval to obtain the finite identity. Directly from the finite boundary-difference sum,

$$
\mathcal R_\rho=\sum_{d=0}^{m-1}\rho^d(B_d-B_{d+1}), \qquad \|u\mathcal R_\rho\|\le\kappa_5.
$$

For each $\alpha_\ell=\ell+1/2$, put $\rho_\ell=e^{-\alpha_\ell h}$. Fine-cell triangle and rectangle integration gives the error block

$$
(E_\ell)^{pq}=\frac{u_\ell}h  \left[\frac{\mathcal R_{\rho_\ell}}  { (\alpha_\ell-ipT)(\alpha_\ell-iqT)}+  \frac{\mathcal R_{\rho_\ell}^*}  { (\alpha_\ell+ipT)(\alpha_\ell+iqT)}\right].
$$

Taking absolute values term by term loses cancellation between the carrier signs. Instead use the operator from carriers to Gamma terms

$$
(\mathcal L_Jc)_\ell=\sum_{p\ne0}\frac{c_p}{\alpha_\ell-ipT}, \qquad 0\le\ell<J.
$$

The coefficients $c_p$ may be vectors in the envelope space. For $p>0$, put $e_p=(c_p+c_{-p})/\sqrt2$, $o_p=(c_p-c_{-p})/\sqrt2$. Then $\mathcal L_Jc=\mathcal L_e e+i\mathcal L_o o$, with the two real kernels

$$
(\mathcal L_e)_{\ell p}=\frac{\sqrt2\alpha_\ell}{\alpha_\ell^2+p^2T^2}, \qquad (\mathcal L_o)_{\ell p}=\frac{\sqrt2pT}{\alpha_\ell^2+p^2T^2}.
$$

These kernels can be summed completely first. For an absolutely continuous integrable function $f$ of finite total variation, integration on each unit interval gives the midpoint error $|\sum_{\ell\ge0}f(\ell+1/2)-\int_0^\infty f(x)\,dx|\le\frac12\int_0^\infty|f'(x)|\,dx$. For $a=pT$, $b=qT$,

$$
\int_0^\infty\frac{x^2\,dx}{(x^2+a^2)(x^2+b^2)}  =\int_0^\infty\frac{ab\,dx}{(x^2+a^2)(x^2+b^2)}
 =\frac\pi{2(a+b)}.
$$

The first integrand is unimodal with maximum $(a+b)^{-2}$; the second decreases from $(ab)^{-1}$. Consequently, the Gram kernels, including those for any partial sum, satisfy the entrywise bounds

$$
\begin{aligned} (\mathcal L_e^*\mathcal L_e)_{pq}  &\le\frac\pi{T(p+q)}+\frac2{T^2(p+q)^2}  \le\frac\pi{T(p+q)}+\frac1{2T^2pq},\\ (\mathcal L_o^*\mathcal L_o)_{pq}  &\le\frac\pi{T(p+q)}+\frac1{T^2pq}. \end{aligned}
$$

The Hilbert matrix $(p+q)^{-1}$ has norm at most $\pi$: use Schur weights $p^{-1/2}$ and bound the decreasing sum in $q$ by $\int_0^\infty x^{-1/2}/(p+x)\,dx=\pi p^{-1/2}$. The rank-one kernel $(pq)^{-1}$ has norm $\sum_{p\ge1}p^{-2}<2$. Apply these entrywise bounds to the absolute values of the coefficients; an entrywise comparison is not being treated as a positive-semidefinite order. Thus

$$
\|\mathcal L_e\|^2\le\frac{\pi^2}T+\frac1{T^2},\qquad
\|\mathcal L_o\|^2\le\frac{\pi^2}T+\frac2{T^2},\qquad
\|\mathcal L_J\|^2\le\frac{2\pi^2}T+\frac3{T^2}.
$$

Finally, put $\mathsf P(c)_p=c_{-p}$ and let $\mathcal M_J$ act on Gamma coordinate $\ell$ as $u_\ell\mathcal R_{\rho_\ell}$. Since $\overline{(\alpha_\ell-ipT)^{-1}}=(\alpha_\ell+i pT)^{-1}$, the complete partial error factors exactly as

$$
G_J-D_J=\frac1h\left(
 \mathsf P\mathcal L_J^*\mathcal M_J\mathcal L_J+
 \mathcal L_J^*\mathcal M_J^*\mathcal L_J\mathsf P\right).
$$

Here $D_J$ must use the same partial Gamma diagonal. The reflection $\mathsf P$ is a unitary involution and $\|\mathcal M_J\|\le\kappa_5$. Hence, for every $J$, every finite signed carrier set and all its sector couplings,

$$
\begin{aligned} \|G_J-D_J\|&\le\kappa_5\left(\frac{4\pi^2}{hT}+\frac6{hT^2}\right)  =\kappa_5\left(2\pi+\frac3{\pi T}\right)\\  &<\frac{17}{1000}\left(\frac{44}7+\frac3{1024000}\right)  =\frac{765952357}{7168000000}<\frac{107}{1000}<\frac18. \end{aligned}
$$

This uses $hT=2\pi$, $25/8<\pi<22/7$, and $T>327680$. Any finite carrier set is an orthogonal compression of the operator on all signed carriers, so the finite set itself need not be closed under reflection. The bound follows analytically, with no new matching-block enumeration or truncation of the complete Gamma tail.

The parent section's full-integer Hilbert commutator and the complete Gamma estimate above give

$$
\begin{aligned} \|V_{\mathrm{off}\ p}\|&<\eta_5:=\frac{1649}{1000},\\ \|G_J-D_J\|&<\varepsilon_5:=\frac{107}{1000}<\frac18,\\ \varepsilon_5/2+\eta_5&=\frac{3405}{2000}. \end{aligned}
$$

The same uniform partial-form comparison and monotone-convergence argument identify the exact domain as

$$
\mathcal S_5\cap\operatorname{Dom}\mathfrak g
 =\left\{\sum_{p\ne0}c_p:
   \sum_{p\ne0}\tau_0(|p|T)\|c_p\|^2<\infty\right\},
$$

where $c_p$ denotes the whole five-sector carrier component. Finite carrier sums are a form core.

## Finite certificates and the lowest carrier

The sources regenerate the complete five-sector coefficients for $1\le p\le12699$. Phases and weights have denominator $W_0=2^{25}$, and matrix coefficients are rounded at denominator $D=2^{20}$. Each complex summand has error at most $200/W_0+2/D$. A scalar row has at most two shifts, five target sectors, and Hermitian reflection. Hence, for the Hermitian candidate $Q_p$,

$$
\|V^{pp}-Q_p\|\le\delta_5
 :=20\cdot322\left(\frac{200}{2^{25}}+\frac2{2^{20}}\right)
 =\frac{26565}{524288}.
$$

All $5\times5$ products retain their order. With $q_{-d}=q_d^*$, integer convolution computes the first row of the square, and

$$
(Q_p^2)_{i+1,j+1}-(Q_p^2)_{ij}
 =q_{-(i+1)}q_{j+1}-q_{N-1-i}q_{-(N-1-j)}
$$

recovers every finite entry. The two terms are the contributions entering and leaving the finite interval. The parent section's rational chord bounds enclose complex moduli. Upward-rounded complete scalar row sums and integer square roots bound $\|Q_p\|$. Integer ranges are checked before multiplication; arbitrary-precision direct products separately check selected interior and endpoint entries. An infinite Toeplitz symbol does not replace the original finite matrix here.

The lowest carrier uses a sharper fourth-power certificate. Put $d=2560$, $E=4096$, and truncate the real and imaginary entries of $EQ_1^2$ toward zero to obtain an integer Hermitian matrix $R$. Each complex entry has error below $2/E$, so

$$
\begin{aligned} \|Q_1^2-R/E\|&\le2d/E,\\ \|R\|&\le378654,\\ \|Q_1^2\|&\le\frac{378654+5120}{4096} =\frac{191887}{2048}. \end{aligned}
$$

The second line uses all scalar rows of $R^2$: twice their row sum is at most $286756372760$, and $2\cdot378654^2$ is no smaller than this integer. Taking another upward square root and adding $\delta_5$ gives

$$
\|V^{11}\|\le\frac{1275367}{131072}.
$$

Independent arbitrary-precision products check $125$ rounded entries of $Q_1^2$ and five entries of $R^2$, including interior and boundary positions. These finite checks support the integer programs; the continuous-form and closure arguments remain the manual analysis above.

## Gamma growth pays for the carrier cost

For a positive carrier, take $t_p=327680p<pT$. The complete Gamma series and its positive logarithmic tail give

$$
\tau_0(pT)>H_p:=\sum_{j=0}^{63}
 \frac{2t_p^2}{(j+1/2)((j+1/2)^2+t_p^2)}
 +\log\left(1+\frac{4t_p^2}{129^2}\right).
$$

Write the logarithm's argument as $2^e y$, $1\le y<2$, and use the positive sum

$$
\ell(y)=2\sum_{k=0}^{11}\frac{((y-1)/(y+1))^{2k+1}}{2k+1}
$$

to bound $\log y$ from below, using $e\ell(2)+\ell(y)$ for the complete logarithm. Round the resulting rational lower endpoint down to $10^{-9}$ to define $L_p$. Use each carrier's $L_p$ for $1\le p<64$ and monotonicity's $L_{64}$ for the remaining finite carriers. Let $C_p$ be the complete arithmetic norm upper bound, using the fourth-power result at $p=1$. The [complete finite receipts](https://gist.github.com/AlyciaBHZ/db6156998367adaf83c21c803623625d/932b17bcbde7e3624de7f0180995a69b3b689aba) accept, individually,

$$
L_{\min(p,64)}/2-C_p>L_{12700}/2-1269/50,
\qquad 1\le p\le12699.
$$

Higher carriers need no further finite enumeration. At $t_{12700}=4161536000$, the same head and positive logarithmic tail give $L_{12700}=48209776263/1000000000$. Monotonicity of the complete Gamma symbol $\tau_0$ extends this lower bound to every $|p|\ge12700$. Together with $\|V_{10}\|<1269/50$, the matching-carrier diagonal is strictly greater than $L_{12700}/2-1269/50=-2550223737/2000000000$.

Consequently, every nonzero $f\in\mathcal S_5\cap\operatorname{Dom}\mathfrak g$ satisfies

$$
\frac{\mathfrak g(f)/2+\langle f,V_{10}f\rangle}{\|f\|^2}
 >\frac{L_{12700}}2-\frac{1269}{50}-\frac{\varepsilon_5}{2}-\eta_5
 =-\frac{5955223737}{2000000000}>-\frac{149}{50}>-\frac{121}{40}.
$$

This establishes the complete mixed floor on precisely this five-sector subspace. A basis vector with $s=3$, however, is still orthogonal to $\mathcal S_5$. We next add the two adjacent sectors and control these new directions first at carriers where Gamma growth can pay the complete arithmetic cost.

<a id="a-high-carrier-lower-bound-for-seven-sectors"></a>

## A complete mixed lower bound for seven sectors

Keep the same $N,M,h,T$, original interval and zero extension at both endpoints, and take $S_7=\{-3,-2,-1,0,1,2,3\}$. Every nonzero signed carrier still has an independent seven-sector envelope. Use the same $W,D_0,C_b,K_b,H_b$, now indexed by the larger sector set. Every cross-sector entry remains, and $0\preceq C_b\preceq I$ gives

$$
\|K_b\|\le\frac7M+2\sin\frac{3\pi}M
 <\frac{181}{7168}.
$$

**Quadratic angular covering error.** For arbitrary finite matrices $A,K$ and a positive integer $J$, put $H(\theta)=A-e^{i\theta}K$ and $\theta_j=2\pi j/J$. Then

$$
\max_\theta\|H(\theta)\|
 \le\max_{0\le j<J}\|H(\theta_j)\|
   +\|K\|\left(1-\cos\frac\pi J\right)
 \le\max_{0\le j<J}\|H(\theta_j)\|
   +\frac{\|K\|\pi^2}{2J^2}.
$$

To prove this, take a global maximizing angle $\theta_*$ and denote the maximum by $F$. If $F=0$ the claim holds; otherwise choose a unit vector $x$ with $\|H(\theta_*)x\|=F$ and set $y=H(\theta_*)x/F$. The scalar function $f(\theta)=\operatorname{Re}\langle y,H(\theta)x\rangle$ is everywhere at most $F$ and equals $F$ at $\theta_*$. With $a=\langle y,Ax\rangle$ and $b=\langle y,Kx\rangle$, it is $f(\theta)=\operatorname{Re}(a-e^{i\theta}b)$. If $b=0$ it is constant; otherwise its maximum satisfies $e^{i\theta_*}b=-|b|$, giving

$$
f(\theta_*+\delta)=F-|b|(1-\cos\delta).
$$

Choose a nearest grid point at circular distance at most $\pi/J$. The inequalities $|b|\le\|K\|$, $f(\theta_j)\le\|H(\theta_j)\|$ and $1-\cos\delta\le\delta^2/2$ prove both bounds. No differentiability of the spectral norm or simplicity of its largest singular value is required.

The [complete seven-sector sources and exact receipts](https://gist.github.com/AlyciaBHZ/2e4fbed72b73b8e355523d6635d0e72e/5acc10ea7f064f741eb548dace578dcfef3fbc9f) verify all seven strictly positive LDL pivots of

$$
\left(\frac{23}{1000}\right)^2I
 -H_b(e^{2\pi ij/8})^*H_b(e^{2\pi ij/8})
$$

for every $b=0,\ldots,1023$ and $j=0,\ldots,7$. There are $8192$ matrices and $57344$ strict pivots; elimination retains all $21$ cross-sector pairs. The interval scale is $10^{40}$, using the same Machin formula, cosine enclosures and interval reciprocals with positive denominators as above. No numerical eigenvalue enters acceptance. Apply the quadratic covering bound with $A=D_0+K_b$, $K=K_b$ and $J=8$ to obtain

$$
\kappa_7:=\sup_d\|B_d-B_{d+1}\|
 <\frac{23}{1000}+\frac{181}{7168}\frac{(22/(7\cdot8))^2}{2}
 =\frac{35050969}{1404928000}<\frac1{40}.
$$

The full bilateral symbol is again compressed orthogonally to the original $N$ envelope cells, retaining both outer endpoints and the carry at $b=M-1$. Independent exact arithmetic in $\mathbb Q(\sqrt2,i)$ checks $11025$ direct finite-overlap entries, including $9800$ endpoint entries and $1323$ carry entries. These finite checks support the programs; the derivation above supplies the general compression identity.

The signed Cauchy-kernel estimate is independent of the envelope-factor dimension. The finite resolvent, reflection factorization and Hilbert-matrix bound above therefore apply to seven sectors and give

$$
\begin{aligned} \|G_J-D_J\|&<\varepsilon_7  :=\frac1{40}\left(\frac{44}7+\frac3{1024000}\right)  =\frac{45056021}{286720000}<\frac4{25},\\ \|V_{\mathrm{off}\ p}\|&<\eta_7:=\frac{97}{40},\\ \varepsilon_7/2+\eta_7&=\frac{1435648021}{573440000}. \end{aligned}
$$

The first line holds for every Gamma prefix and every finite subset of Gamma indices; $D_J$ must use the same indices as $G_J$. It is uniform over finite signed carrier sets, retaining both carrier signs, all cross-sector terms and the complete Gamma tail. The arithmetic bound still includes all $322$ signed terms and the three primitive corrections. Independent exact checks also cover $2205$ finite resolvent entries, $441$ twisted-symbol entries and three signed quadratic factorizations.

Let $\mathcal S_7$ be the closed span of all seven-sector basis vectors with $p\ne0$. To obtain a lower bound on this whole space, Gamma growth first handles the high carriers. The same positive logarithmic series gives

$$
\begin{aligned}
L_{27000}&=\frac{6214780751}{125000000},\\
\tau_0(|p|T)/2-\|V^{pp}\|
 &>\frac{L_{27000}}2-\frac{1269}{50}
 =-\frac{130219249}{250000000},\qquad |p|\ge27000.
\end{aligned}
$$

**Complete finite matching blocks.** The remaining $26999$ positive carriers use their complete $3584$-dimensional blocks. The [finite reproduction sources and complete acceptance receipts](https://gist.github.com/AlyciaBHZ/9e1af59f7ffafa0bc415ed0fdf50b643/7a5e80eb0ece77fc3a29a28e9eb3ee2ed97ff8af) retain all $322$ signed arithmetic terms, the corrections at $25,625,15625$, every sector coupling and both original endpoints. Conjugation of the balanced sector set also covers negative carriers.

Use the same phase and weight denominator $2^{25}$ and coefficient denominator $D=2^{20}$ as above. Two envelope shifts, seven target sectors and Hermitian reflection give

$$
\|V^{pp}-Q_p\|\le\delta_7
 :=28\cdot322\left(\frac{200}{2^{25}}+\frac2{2^{20}}\right)
 =\frac{37191}{524288}.
$$

The actual fine-shift residues never equal $1023$ modulo $1024$, so interpolation and rounding use the same two envelope lags. Any lag $512$ is discarded by the original zero extension. The ordered $7\times7$ Toeplitz-square recurrence above retains both finite endpoint corrections. Complete scalar row sums, enclosed by the same rational chords, certify $26985$ of the positive carriers. Their Gamma lower endpoint is $L_{\min(p,64)}$; monotonicity justifies using $L_{64}$ for larger finite carriers.

The other carriers are

$$
\mathcal P_4=\{1,2,3,4,5,6,7,8,9,10,11,12,14,18\}.
$$

They use their individual $L_p$ and a sharper fourth-power bound. For each $p\in\mathcal P_4$, truncate both components of $EQ_p^2$, $E=4096$, toward zero to obtain a Hermitian integer matrix $R_p$. With $d=3584$, the complete entry error and all-row certificate give

$$
\begin{aligned}
\|Q_p^2-R_p/E\|&\le2d/E,\\
\max_i\sum_j|(R_p^2)_{ij}|&\le r_p^2,\\
\|V^{pp}\|&\le\sqrt{\frac{r_p+2d}{E}}+\delta_7\le C_p.
\end{aligned}
$$

The final square root is rounded upward rationally in acceptance. For example, $r_1=407160$ gives $\|Q_1^2\|\le51791/512$ and $\|V^{11}\|\le10620487/1048576$. Before multiplication, integer range checks bound every product, accumulator and chord operation. For each fourth-power block, independent arbitrary-precision multiplication checks $245$ rounded-square entries and five fourth-power entries, including interior and boundary positions. Further direct products check five complete $7\times7$ square entries at carriers $2,3,64,3890,26999$. These samples support the programs; acceptance uses every scalar row, not the samples alone.

The complete receipts verify, individually,

$$
\frac{L_{b(p)}}2-C_p>-\frac{130219249}{250000000},
\qquad 1\le p\le26999,
\qquad
b(p)=\begin{cases}p,&p\in\mathcal P_4,\\\min(p,64),&p\notin\mathcal P_4.\end{cases}
$$

Here $C_p$ is the upward-rounded complete arithmetic bound from the square or fourth-power certificate. Thus the same matching-carrier lower bound holds for every nonzero signed carrier; none of the low blocks is inferred from the smaller five-sector compression.

**The exact domain and complete mixed floor.** The positive partial Gamma forms increase to their limit, with a uniformly bounded error against their corresponding partial diagonals. Consequently,

$$
\mathcal S_7\cap\operatorname{Dom}\mathfrak g
 =\left\{\sum_{p\ne0}c_p:
   \sum_{p\ne0}\tau_0(|p|T)\|c_p\|^2<\infty\right\}.
$$

Finite carrier sums are a form core: both the weighted diagonal tail and the bounded error tail tend to zero. Mere $L^2$ convergence is not substituted for form convergence. The complete crossing allowances apply across low and high carriers as well as across their signs and sectors. For every nonzero $f\in\mathcal S_7\cap\operatorname{Dom}\mathfrak g$,

$$
\frac{\mathfrak g(f)/2+\langle f,V_{10}f\rangle}{\|f\|^2}
 >-\frac{130219249}{250000000}
   -\frac{1435648021}{573440000}
 =-\frac{5419811642457}{1792000000000}
 >-\frac{121}{40}.
$$

The final strict margin is $988357543/1792000000000$. This establishes the complete mixed floor on the seven-sector closure, with all nonzero signed carriers and the full Gamma and arithmetic kernels. The other $1017$ phase sectors remain outside this subspace. The original continuous-tail floor and the $17/2$ Schur gap with its finite-rank correction remain unresolved. The [Schur appendix](appendix-b-cm-multilevel-schur.md#sec-ou-appb-cm-signed-residual-certificate) already gives complete residual Gram acceptance with coefficient $2/17$ and margin $1/10^8$; its matching continuous lower bound remains missing.

## The Nine-Sector Boundary and the Complete Mixed Floor

<a id="the-nine-sector-boundary-and-the-high-carrier-lower-bound"></a>

The seven-sector certificate controls a balanced phase compression, but it does not cover the additional fine-cell directions. We now enlarge it to $S_9=\{-4,-3,-2,-1,0,1,2,3,4\}$ and keep every cross-sector, signed-carrier, and finite-endpoint correction in one budget. This remains a manual derivation (`ARGUED`) supported by rational-interval and integer receipts; it is not Lean verification.

Keep $N=512$, $M=1024$, $m=NM=524288$, $h=10/m$, and $T=2\pi/h$. Each carrier $p\ne0$ has an independent complex $N$-dimensional envelope in each of the nine sectors. Let $\mathcal S_9$ denote the closed span of all these basis vectors. Write $w_s=e^{2\pi i s/M}$, $W=\operatorname{diag}(w_s)$, $D_0=I-W$, and

$$
\begin{aligned}
(C_b)_{st}&=\frac1M\sum_{k=0}^{b-1}(w_t/w_s)^k,\\
K_b&=WJ/M-C_bD_0,\\
H_b(z)&=D_0+(1-z)K_b,\qquad |z|=1.
\end{aligned}
$$

Here $J=\mathbf1\mathbf1^*$ and $0\le b<M$. For $d=aM+b$, the bilateral envelope symbol satisfies $B_d(z)-B_{d+1}(z)=z^aW^bH_b(z)$. It is then orthogonally compressed to the original $N$ envelope cells, so both outer endpoints and the carry at $b=M-1$ remain. Since $C_b$ is a Fourier compression of a coordinate projection, $0\preceq C_b\preceq I$, and

$$
\|K_b\|\le 9/M+2\sin(4\pi/M)<239/7168.
$$

For all $1024$ residues, the complete receipts check all nine LDL pivots of

$$
(3/100)^2I-H_b(e^{2\pi i j/8})^*H_b(e^{2\pi i j/8})\quad(0\le j<8)
$$

There are $8192$ complete matrices and $73728$ strictly positive pivots; every nine-by-nine elimination retains all $36$ cross-sector pairs. At interval scale $10^{40}$, Machin's formula encloses $\pi$. After reduction to $|x|<4$, a degree-sixty Taylor polynomial with remainder $4^{62}/62!$ encloses cosine. Every interval division requires a strictly positive denominator lower endpoint. A supporting-sinusoid lemma compares every angle with its nearest eight-angle sample, with loss $\|K_b\|\pi^2/(2\cdot8^2)$, giving

$$
\kappa_9:=\sup_d\|B_d-B_{d+1}\|
 <\frac{9152543}{280985600}<\frac{33}{1000}.
$$

Independent exact arithmetic over $\mathbb Q(\sqrt3,i)$ checks $26973$ finite-overlap entries, including $23976$ outer-endpoint entries and $2187$ wrap-carry entries. They check the finite-overlap identities at $M=12$, without estimating the spectrum at $M=1024$.

### Complete Gamma and Arithmetic Crossing Budgets

The finite resolvent from the preceding sections keeps the same form for the nine-dimensional sector factor. For $0<\rho<1$, $u=1-\rho$, $\beta=\rho^M$, and the zero-extended one-step shift $\mathsf U$ on the original $N$ envelope cells,

$$
\mathcal R_\rho=A_\rho\otimes I_N+\frac{u(1-\beta)}M b_\rho a_\rho^{\mathsf T}\otimes(I_N-\mathsf U)(I_N-\beta\mathsf U)^{-1}.
$$

Here $(a_\rho)_s=(1-\rho w_s)^{-1}$, $b_\rho=Wa_\rho$, and $(A_\rho)_{ss}=(1-w_s)/(1-\rho w_s)$. The transpose is still not an adjoint, and $\mathsf U^N=0$ makes the inverse a finite sum; the two endpoint corrections therefore survive. Directly from the finite boundary differences, $\mathcal R_\rho=\sum_{d=0}^{m-1}\rho^d(B_d-B_{d+1})$, so $\|u\mathcal R_\rho\|\le\kappa_9$.

Pairing positive and negative carriers into even and odd parts gives the same reflected signed-Cauchy factorization for the complete Gamma error. The estimate $\|\mathcal L_J\|^2\le2\pi^2/T+3/T^2$, together with $hT=2\pi$, $T>327680$, and $25/8<\pi<22/7$, gives $\varepsilon_9=(33/1000)(44/7+3/1024000)$; the arithmetic bound is $\eta_9=97(33/1000)$. Thus, for every finite Gamma index subset and every finite signed-carrier set, with the diagonal using the same Gamma indices,

$$
\begin{aligned}
\|G_J-D_J\|&<\varepsilon_9:=\frac{1486848693}{7168000000}<\frac{21}{100},\\
\|V_{\mathrm{off}\ p}\|&<\eta_9:=\frac{3201}{1000},\\
\frac{\varepsilon_9}{2}+\eta_9&=\frac{47376384693}{14336000000}.
\end{aligned}
$$

These budgets retain the complete Gamma tail, cancellation between carrier signs, and all $322$ signed arithmetic terms in the full-integer Hilbert commutator, including the primitive corrections at $25$, $625$, and $15625$. Independent exact resolvent receipts check $3645$ finite entries, $729$ twisted-symbol entries, and three signed quadratic factorizations. Monotone convergence of the positive partial Gamma forms and their uniformly bounded error against the corresponding partial diagonals give the exact form domain

$$
\mathcal S_9\cap\operatorname{Dom}\mathfrak g
 =\left\{\sum_{p\ne0}c_p:
   \sum_{p\ne0}\tau_0(|p|T)\|c_p\|^2<\infty\right\}.
$$

Finite carrier sums form a core; the weighted tail condition cannot be replaced by bare $L^2$ convergence.

### A Complete Positive Lower Bound for the Lowest Carriers

Gamma growth at high carriers cannot replace a matching-block certificate at the lowest carrier. For $p=1$, retaining all nine sectors, all $322$ signed arithmetic terms and both finite endpoints gives

$$
\begin{aligned} L_1&=\frac{14655530859}{500000000},\\ \|V^{11}\|&\le C_1:=\frac{10916271}{1048576},\\ \frac{L_1}{2}-C_1&=\frac{8693685402357}{2048000000000}. \end{aligned}
$$

Here $L_1<\tau_0(T)$. Use the first $64$ terms of the complete positive Gamma series above and its integral tail bound: at $t=327680<T$, the tail bound is $\log(1+4t^2/129^2)$. Write each logarithm argument as $2^e y$, $1\le y<2$, use $2\sum_{k=0}^{11}((y-1)/(y+1))^{2k+1}/(2k+1)$ to bound $\log y$ and $\log2$ below, and round down to denominator $10^9$. All omitted logarithm-series terms are positive.

**An operator norm from the complete finite matrix.** Put $D=2^{20}$ and $W_0=2^{25}$. Round phases and weighted finite-overlap coefficients at denominator $W_0$, then their products at denominator $D$, to obtain a Hermitian block-Toeplitz matrix $Q$. Each weighted term has modulus below $49$, and each phase and coefficient has rounding error below $3/W_0$ in modulus. Thus $200/W_0+2/D$ bounds the product error per term. Integer intervals also check $d_n\not\equiv1023\pmod{1024}$ for every actual fine-cell shift, so adjacent interpolation shifts share two envelope lags; zero extension discards lags beyond the original interval. Each row has at most two lags, nine target sectors and two Hermitian orientations, giving

$$
\begin{aligned} \|V^{11}-Q\|&\le\delta_9,\\ \delta_9&=36\cdot322\left(\frac{200}{2^{25}}+\frac2{2^{20}}\right)  =\frac{47817}{524288}. \end{aligned}
$$

All norms below are operator norms on complex Euclidean space. Write $Q_{ij}=q_{j-i}/D$, $q_{-d}=q_d^*$, where $q_d$ is a nine-by-nine Gaussian-integer matrix and $0\le i,j<N$. For $S_{ij}=\sum_{k=0}^{N-1}q_{k-i}q_{j-k}$, shifting the finite summation index gives

$$
S_{i+1,j+1}-S_{ij}
 =q_{-i-1}q_{j+1}-q_{N-1-i}q_{-(N-1-j)}
 \qquad(0\le i,j<N-1).
$$

The products add the left endpoint and remove the right endpoint, retaining their matrix order. This computes the complete $Q^2=S/D^2$, rather than substituting a periodic symbol. With $E=4096$, truncate each real and imaginary component of $EQ^2$ toward zero to obtain a Hermitian Gaussian-integer matrix $R$. Scalar entry errors are below $2/E$. In dimension $4608$, the finite Schur bound from row and column sums gives

$$
\|Q^2-R/E\|\le\frac{2\cdot4608}{E}=\frac94.
$$

The complete integer computation covers $R^2$ in all $4608$ scalar rows. Put $x=\max(|\Re z|,|\Im z|)$ and $y=\min(|\Re z|,|\Im z|)$, so $0\le y\le x$. The rational chords at $0,5/12,3/4,1$ retain the square-root upper bounds $1,13/12,5/4,99/70$, but follow directly from homogeneous squared differences:

$$
\begin{aligned}
(10x+2y)^2-100(x^2+y^2)&=8y(5x-12y),\\
(7x+4y)^2-64(x^2+y^2)&=(12y-5x)(3x-4y),\\
(53x+46y)^2-4900(x^2+y^2)&=(4y-3x)(697x-696y).
\end{aligned}
$$

On the first branch $12y\le5x$, the second branch $5x\le12y$ with $4y\le3x$, and the third branch $3x\le4y$, the corresponding factors on the right are nonnegative; the third also uses $697x-696y=x+696(x-y)\ge0$. The linear expressions on the left are nonnegative too, so dividing them by $5,4,35$, respectively, gives bounds at least $2|z|$. This includes $x=y=0$, with no ratio or division-by-zero branch. The integer upward ceilings are $2x+\lfloor(2y+4)/5\rfloor$, $\lfloor(7x+4y+3)/4\rfloor$ and $\lfloor(53x+46y+34)/35\rfloor$, exactly the $\chi(x,y)$ used below.

After upward integer rounding, twice every absolute row sum is at most $B=364595699334$, with $2\cdot426963^2<B\le2\cdot426964^2$. Hermitian symmetry also bounds the column sums, and the Euclidean operator norm satisfies $\|A\|^2=\|A^2\|$ for Hermitian matrices, hence

$$
\begin{aligned}
\|R\|&\le426964,\\
\|Q^2\|&\le\frac{426964+9216}{4096}=\frac{109045}{1024},\\
\|Q\|&\le\frac{10820637}{1048576},\\
\|V^{11}\|&\le\frac{10820637}{1048576}+\delta_9=C_1.
\end{aligned}
$$

The last square root is rounded upward by integer inequalities. The original program checks overflow bounds before multiplication. Independent arbitrary-precision products check $405$ entries of the first square and five fourth-power entries; the complete matrix computation supplies the full row-sum certificate. Reproduction sources, hashes and original acceptance receipts are in [the complete lowest-carrier integer certificate](https://gist.github.com/AlyciaBHZ/a8f46b858663cc6923bfab231559fab9/871fdc12cacb4d0d0e603aca048fb6257205ec4c). This is a manual mathematical and integer-certificate result, not Lean verification.

Complex conjugation sends $(s,1)$ to $(-s,-1)$ and preserves the balanced sector set and both complete forms. The same bound therefore covers $p=-1$. Let $\mathcal S_{9,\pm1}$ contain only these two carriers; it is finite-dimensional and lies in the complete Gamma form domain. Subtracting the established complete cross-sector and signed-carrier allowances, every nonzero $f\in\mathcal S_{9,\pm1}$ satisfies

$$
\begin{aligned}
\frac{\mathfrak g(f)/2+\langle f,V_{10}f\rangle}{\|f\|^2}
 &>\frac{8693685402357}{2048000000000}
  -\frac{47376384693}{14336000000}\\
 &=\frac{13479413123499}{14336000000000}>\frac9{10}.
\end{aligned}
$$

This positive floor covers only the two lowest signed carriers. The complete nine-sector bound also needs individual certificates for the other $60998$ positive matching blocks and their coupling to all other carriers; we combine these blocks with the high-carrier bound next.

### Matching Blocks for All Carriers and the Complete Mixed Floor

<a id="the-high-carrier-result-and-the-unresolved-low-carrier-blocks"></a>

The lowest-carrier computation illustrates the complete finite argument. Higher carriers can pay more arithmetic cost from Gamma growth. At $p=61000$, the positive Gamma head and logarithmic tail give

$$
L_{61000}=\frac{12837080001}{250000000},\qquad
\frac{L_{61000}}2-\frac{1269}{50}
=\frac{147080001}{500000000}.
$$

Since $\tau_0$ is increasing and $\|V_{10}\|<1269/50$, this is a strict matching-block lower bound for every $|p|\ge61000$. The remaining $60999$ positive blocks use their own complete $4608$-dimensional certificates; the seven-sector compression cannot supply them. The [reproduction sources](https://gist.github.com/AlyciaBHZ/a8f46b858663cc6923bfab231559fab9/871fdc12cacb4d0d0e603aca048fb6257205ec4c) retain all $322$ signed terms and both ordered finite endpoint corrections.

**Complete finite matching blocks.** Use the same phase and weight denominator $2^{25}$, coefficient denominator $D=2^{20}$ and error $\delta_9=47817/524288$ as for the lowest carrier. For each $2\le p\le60999$, the complete Toeplitz-square recurrence gives all scalar row sums. If $u_p$ is the resulting integer upper bound for twice the largest scalar row sum, the least integer $r_p$ with $2r_p^2\ge u_p$ gives

$$
\|V^{pp}\|\le C_p^{(2)}:=r_p/D+\delta_9.
$$

These squared-row bounds suffice for $60915$ carriers. The other blocks, together with the previously established lowest one, are precisely

$$
\mathcal P_4=\{1,\ldots,71,74,75,78,79,81,82,84,85,92,96,101,125,127\}.
$$

For $p\in\mathcal P_4$, truncate each component of $E_pQ_p^2$ toward zero to obtain the Hermitian integer matrix $R_p$, with $E_1=4096$ and $E_p=512$ otherwise. Put $d=4608$. Every scalar row of $R_p^2$ participates in an upward-rounded integer certificate $\max_i\sum_j|(R_p^2)_{ij}|\le\rho_p^2$. The Euclidean operator-norm identity for Hermitian matrices therefore gives

$$
\|Q_p^2-R_p/E_p\|\le2d/E_p,\qquad
\|V^{pp}\|\le\sqrt{\frac{\rho_p+2d}{E_p}}+\delta_9\le C_p^{(4)}.
$$

Define $C_p^{(4)}$ by rounding the last square root upward at denominator $D$ and adding $\delta_9$. Set $C_p=C_p^{(4)}$ on $\mathcal P_4$ and $C_p=C_p^{(2)}$ elsewhere. Integer range checks precede multiplication, endpoint updates and row accumulation. Each refined block also has $405$ independently multiplied rounded-square entries and five fourth-power entries, covering interior and boundary positions. Further direct products check five complete $9\times9$ square entries at carriers $2,3,1024,3890,60999$. These samples check the programs; the norm acceptance uses all $4608$ scalar rows.

The [complete finite acceptance receipts](https://gist.github.com/AlyciaBHZ/4e92e70961499061698dae7666da0683/d3429dfe76dcf837fa65cb7169cf43beea93858e) verify every carrier separately:

$$
\begin{aligned}
\frac{L_{b(p)}}2-C_p&>\frac{147080001}{500000000},
 &&1\le p\le60999,\\
b(p)&=\begin{cases}p,&p\in\mathcal P_4,\\\min(p,1024),&p\notin\mathcal P_4.\end{cases}
\end{aligned}
$$

The endpoints $L_p$ use the positive rational logarithm expansion already defined above; monotonicity justifies reusing $L_{1024}$ for larger unrefined carriers. Conjugation sends $(s,p)$ to $(-s,-p)$ and preserves both forms, so the balanced sector set transfers all positive-block certificates to their negative partners.

**The closed-subspace conclusion.** The preceding Gamma and arithmetic crossing estimates are linear in the boundary upper bound. Retaining the sharper certified value $\kappa_9^*=9152543/280985600$ makes the complete crossing loss strictly smaller than

$$
\ell_9^*:=\kappa_9^*\left(97+\frac{22}{7}+\frac3{2048000}\right)
=\frac{13139830245067403}{4028209561600000}.
$$

Every matching block now has the same strict lower bound. Subtract $\ell_9^*$ once, including crossings between low and high carriers. First on finite carrier sums, then on their exact Gamma form closure, every nonzero $f\in\mathcal S_9\cap\operatorname{Dom}\mathfrak g$ satisfies

$$
\begin{aligned}
\frac{\mathfrak g(f)/2+\langle f,V_{10}f\rangle}{\|f\|^2}
&>\frac{147080001}{500000000}-\ell_9^*\\
&=-\frac{7471807570231704923}{2517630976000000000}>-3>-\frac{121}{40}.
\end{aligned}
$$

The strict margin above $-3$ is $81085357768295077/2517630976000000000$. Form convergence follows from the weighted carrier condition above and the uniformly bounded complete crossing error. Any nonzero vector has a nonzero carrier component with a strictly positive diagonal margin, so strictness persists on the closure. This covers all nonzero signed carriers in the nine-sector closure, rather than only its high-carrier part.

The other $1015$ phase sectors remain outside this subspace. The full continuous tail and the finite-rank-corrected $17/2$ Schur gap remain unresolved. The [Schur appendix](appendix-b-cm-multilevel-schur.md#sec-ou-appb-cm-signed-residual-certificate) already supplies complete residual Gram acceptance with coefficient $2/17$ and margin $1/10^8$; its matching continuous lower bound is still missing. The boundary and complete crossing suppliers are recorded in [the nine-sector certificate](https://gist.github.com/AlyciaBHZ/35baf77c2bd86dc0cd515ccfd97c82bc/eaa4e27725f6cfad4273bae648995a37f76b5c96).

## The Eleven-Sector Boundary and Its High-Carrier Domain {#sec-ou-appb-cm-eleven-sector-boundary}

The complete nine-sector floor still controls only part of the fine-cell phase directions. Add one direction on each side, taking $S_{11}=\{-5,-4,\ldots,4,5\}$, and keep the same $N,M,h,T$, interval length, and zero extension at both endpoints. Every nonzero signed carrier has an independent eleven-sector envelope. We first control the complete crossing cost of these added directions, then determine which carriers Gamma growth can cover. These are manual derivations (ARGUED), not yet Lean verification.

### The Complete Boundary Symbol

Use the preceding $W,D_0,C_b,K_b,H_b$, with sector indices enlarged to $S_{11}$. For $0\le d<m$ and $d=aM+b$, the finite boundary difference is still an orthogonal compression of the bilateral envelope symbol $z^aW^bH_b(z)$. Since $C_b$ is a Fourier compression of a coordinate projection, $0\preceq C_b\preceq I$, and

$$
\begin{aligned}
K_b&=W\mathbf1\mathbf1^*/M-C_bD_0,\qquad
H_b(z)=D_0+(1-z)K_b,\\
\|K_b\|&\le11/M+2\sin(5\pi/M)<\frac{297}{7168}.
\end{aligned}
$$

For all $1024$ residues and eight angular samples, exact interval arithmetic checks

$$
(3/80)^2I-H_b(e^{2\pi i j/8})^*H_b(e^{2\pi i j/8})
\succ0\qquad(0\le j<8).
$$

This gives $8192$ complete eleven-by-eleven matrices and $90112$ strictly positive LDL pivots, retaining all $55$ cross-sector pairs in every elimination. Interval endpoints are integers at scale $10^{40}$; Machin's alternating formula encloses $\pi$, a degree-sixty Taylor polynomial with remainder $4^{62}/62!$ encloses cosine after reduction to $|x|<4$, and every division requires a strictly positive denominator lower endpoint. Acceptance uses no floating eigenvalues.

The preceding supporting-sinusoid lemma controls the gaps between the eight samples. At a global norm-maximizing angle, choose a maximizing unit input and its normalized image. The resulting scalar sinusoid attains its global maximum at the same point. At angular distance $\delta$, its loss is at most $\|K_b\|(1-\cos\delta)\le\|K_b\|\delta^2/2$. Thus, without assuming simplicity of the largest singular value,

$$
\begin{aligned}
\kappa_{11}:=\sup_d\|B_d-B_{d+1}\|
&<\frac3{80}+\frac{297}{7168}\frac{(22/7)^2}{2\cdot8^2}\\
&=\frac{2287077}{56197120}<\frac1{24}.
\end{aligned}
$$

Orthogonal compression cannot increase the norm, so both outer endpoints and the carry at $b=M-1$ remain in this result. Independent exact arithmetic over $\mathbb Q(\sqrt3,i)$ checks $40293$ finite-overlap entries at $M=12,N=3$ with eleven distinct sectors, including $35816$ entries touching an outer endpoint and $3267$ at carry residues. These checks establish identities, without extrapolating the small-scale spectrum to $M=1024$.

### Complete Crossing Budgets and the High-Carrier Floor

The finite resolvent formula above is unchanged apart from its eleven-dimensional sector factor. Its rank-one term still uses a transpose without conjugation, and the envelope shift still satisfies $\mathsf U^N=0$. Independent exact checks cover $5445$ finite resolvent entries, $1089$ twisted-symbol entries, and three signed quadratic factorizations.

The signed Cauchy-operator bound is independent of the sector dimension. For any finite Gamma index set $J$ and any finite signed-carrier set, use the same indices to form the diagonal $D_J$. The reflection factorization and $\|\mathcal L_J\|^2\le2\pi^2/T+3/T^2$ give

$$
\begin{aligned} \|G_J-D_J\|&<\varepsilon_{11}  :=\frac1{24}\left(\frac{44}7+\frac3{1024000}\right)  =\frac{45056021}{172032000}<\frac{27}{100},\\ \|V_{\mathrm{off}\ p}\|&<\eta_{11}:=\frac{97}{24},\\ \frac{\varepsilon_{11}}2+\eta_{11}  &=\frac{1435648021}{344064000}. \end{aligned}
$$

These budgets retain the complete Gamma tail, coupling between carrier signs, all $322$ signed arithmetic terms, and the primitive corrections at $25,625,15625$. A finite carrier set need not be closed under sign reversal: it is an orthogonal compression of the bounded error operator on the full signed space. Monotone convergence of the positive partial forms, together with the uniform bounded error, also gives the exact domain

$$
\mathcal S_{11}\cap\operatorname{Dom}\mathfrak g
=\left\{\sum_{p\ne0}c_p:
\sum_{p\ne0}\tau_0(|p|T)\|c_p\|^2<\infty\right\}.
$$

Use the positive Gamma head and logarithmic tail lower bound above, substitute $p=150000$, and round down at denominator $10^9$. This gives $L_{150000}=3321740179/62500000$, $L_{150000}/2-1269/50=149240179/125000000$.

Monotonicity of $\tau_0$ and the complete arithmetic bound $\|V_{10}\|<1269/50$ control every matching block with $|p|\ge150000$. Subtract the complete crossing loss $\varepsilon_{11}/2+\eta_{11}$ from the matching lower bound above: the mixed quotient is strictly above $-16013478709693/5376000000000>-3$ for every nonzero $f$ in the exact Gamma form domain of the eleven-sector closure restricted to these carriers.

The strict margin is $114521290307/5376000000000$. The same monotone sufficient criterion first passes at $p=146839$; failure of that criterion at the preceding integer is not a negative Rayleigh-quotient witness.

[Exact eleven-sector reproduction sources and complete pivot receipts](https://gist.github.com/AlyciaBHZ/a364ef3e175c9dec86618cfe153a1575/e845b665a620422eba5cc4c48294acc77f0f6763) provide the interval and algebraic evidence for the boundary, crossing budgets and high-carrier floor above. Low carriers require separate control of their complete matching blocks because Gamma growth alone is insufficient.

### A Complete Lower Bound for the Lowest Carriers

For $p=1$, apply the nine-sector finite-matrix method to all eleven sectors, retaining every ordered cross-sector product, all $322$ signed arithmetic terms and both finite endpoints. The complete $5632$-dimensional certificate gives $L_1=14655530859/500000000<\tau_0(T)$, $\|V^{11}\|\le C_1:=11153551/1048576$, $L_1/2-C_1=8230247902357/2048000000000$. The Gamma lower endpoint still evaluates the series at $t=327680<T$, using its first $64$ positive terms and the integral tail $\log(1+4t^2/129^2)$. The twelve-term positive rational logarithm expansion above, rounded down at denominator $10^9$, gives $L_1$. An independent fifty-term logarithm enclosure with an explicit positive tail also exceeds this endpoint.

**The enlarged complete integer norm certificate.** Keep the phase and weight denominator $W_0=2^{25}$ and coefficient denominator $D=2^{20}$. Combine the two fractional-shift contributions by sector pair and envelope lag before rounding; the combined weight is a convex combination. Each weighted compression entry has modulus below $49$; phase and weight rounding each have modulus error below $3/W_0$, and each product error is at most $200/W_0+2/D$. Every actual displacement still satisfies $d_n\not\equiv1023\pmod{1024}$. Each row therefore needs only two envelope lags, eleven target sectors and both Hermitian orientations; lag $512$ is discarded by zero extension. The resulting Hermitian matrix $Q$ satisfies $\|V^{11}-Q\|\le\delta_{11}=44\cdot322(200/2^{25}+2/2^{20})=58443/524288$. Apply the ordered Toeplitz-square recurrence and componentwise truncation derived for nine sectors, now with $E=4096$ and $n=5632$, retaining both finite endpoints and the matrix product order.

For $R^2$, the complete integer computation covers all $5632$ scalar rows and $15862528$ upper-triangle entries, using the rational chords above and integer ceiling divisions to bound complex moduli. The largest upper bound on twice the absolute row sum is $B=391623085889$, with $2\cdot442505^2<B\le2\cdot442506^2$. Hermitian symmetry controls the column sums. The preceding fourth-power estimate gives $C_1$ above, using $\|A\|^2=\|A^2\|$ for Hermitian matrices in the complex Euclidean operator norm. The final square root is rounded upward by the exact integer inequalities $11036664^2\cdot4096<D^2(442506+11264)\le11036665^2\cdot4096$. The program checks integer ranges before multiplication, endpoint updates and row-sum accumulation. Arbitrary-precision integer arithmetic independently checks $605$ first-square entries and five fourth-power entries, covering interior positions and both endpoints; the norm certificate uses every row, rather than these samples. [Eleven-sector lowest-carrier reproduction sources and complete receipts](https://gist.github.com/AlyciaBHZ/934ff83429256cebeb7ca127c15b5f1a/4dabd699d37a333cf2d34acd489ef4deadf73aeb) retain the exact interval coefficients, integer program and complete crossing suppliers. This is manual mathematics with integer certificates, not Lean verification.

**The two signed unit carriers.** Complex conjugation sends $(s,1)$ to $(-s,-1)$ and preserves the balanced sector set and both complete forms, so the same matching bound covers $p=-1$. Write $\mathcal S_{11,\pm1}$ for the eleven-sector subspace containing only these two carriers. It is finite-dimensional and lies in the complete Gamma form domain. After subtracting the complete crossing loss above, every nonzero $f\in\mathcal S_{11,\pm1}$ satisfies $\frac{\mathfrak g(f)/2+\langle f,V_{10}f\rangle}{\|f\|^2}>\frac{8230247902357}{2048000000000}-\frac{1435648021}{344064000}=-\frac{6620796675503}{43008000000000}>-\frac4{25}$. The strict margin above $-4/25$ is $260483324497/43008000000000$. This negative lower bound proves neither positivity nor a negative Rayleigh-quotient witness. It includes the complete Gamma tail, coupling between carrier signs and every signed arithmetic term.

**From unit carriers to a finite carrier band.** For each $p=2,\ldots,1088$, set $t_p=327680p<pT$ and use the same complete Gamma head and positive logarithmic tail bound to obtain $L_p<\tau_0(pT)$. Each complete matching block still has dimension $5632$ and retains the original length-ten interval, all $322$ signed arithmetic terms, the three primitive corrections and zero extension at both endpoints.

The [exact endpoint table for complete matching blocks](appendix-b-cm-endpoints.md) preserves every original endpoint and the reproduction sources for each band.

These upper bounds use the same interval coefficients, error $\delta_{11}$ and ordered finite-endpoint recurrence. Complete squared-row bounds are inconclusive for all 1103 blocks; this supplies no counterexample. For each block, continue with the complete rounded fourth power above: let $R_p$ be the componentwise truncation of $EQ_p^2$ toward zero, let $B_p$ be an integer upper bound on the maximum of twice the absolute row sums of $R_p^2$, and choose an integer $r_p$ satisfying $2(r_p-1)^2<B_p\le2r_p^2$. The lowest-carrier fourth-power argument then gives $C_p^{\mathrm{old}}=\lceil D\sqrt{(r_p+11264)/4096}\rceil/D+\delta_{11}$.

For $4\le p\le784$, the table uses $C_p=C_p^{\mathrm{old}}$; $785\le p\le848$ use the diagonal refinement below. Carriers $p=2,3$ and $849\le p\le864$ use complete row bounds for their original rounding errors, retaining the original $B_p,r_p$, Gamma endpoints and matrices. Carriers $865\le p\le880$ use the least integer residue ceiling below. Carriers $881\le p\le896$ use that ceiling and the sign-guarded quartic norm test below; $897\le p\le912$ use the following complete chord residue rows and staged integer square roots; $913\le p\le928$ use the weighted Schur bounds below; $929\le p\le944$ also use an exact shifted-weight update; $945\le p\le960$ use two exact updates; the original unweighted bounds for $961\le p\le1072$ already pass the prescribed target. Put $n=5632$; both components $\Re U_{p,ij},\Im U_{p,ij}$ of the Gaussian-integer remainder have absolute value below $P$. The preceding rational chords and integer ceilings bound twice the complex modulus:

$$
\begin{aligned} A_p&:=DQ_p,\qquad P:=D^2/E=2^{28},\qquad U_p:=A_p^2-PR_p,\\ Q_p^2-R_p/E&=U_p/D^2,\\ \chi(x,y)&:=\begin{cases} 2x+\lceil2y/5\rceil,&12y\le5x,\\ \lceil(7x+4y)/4\rceil,&12y>5x,\ 4y\le3x,\\ \lceil(53x+46y)/35\rceil,&4y>3x, \end{cases}\\ H_p&:=\max_i\sum_j\chi\left(\max(|\Re U_{p,ij}|,|\Im U_{p,ij}|),\min(|\Re U_{p,ij}|,|\Im U_{p,ij}|)\right),\\ \|Q_p^2-R_p/E\|&\le H_p/(2D^2),\qquad \|Q_p\|^2\le r_p/E+H_p/(2D^2),\\ 2(k_p-1)^2&<2r_pP+H_p\le2k_p^2,\qquad C_p=k_p/D+\delta_{11}. \end{aligned}
$$

Componentwise truncation preserves Hermitian symmetry, so the row bound also controls columns; the finite Schur inequality follows by applying weighted Cauchy–Schwarz to each row and then summing. This uses the Euclidean identities $\|Q_p^2\|=\|Q_p\|^2$ and $\|R_p^2\|=\|R_p\|^2$ for Hermitian matrices, without requiring the truncated $R_p$ to be positive semidefinite. This distinction is necessary: for any positive integer $s$, take $E=s^2$ and $Q_s=\frac1{2s}\begin{pmatrix}3&1\\1&1\end{pmatrix}$. Then $EQ_s^2=\begin{pmatrix}5/2&1\\1&1/2\end{pmatrix}$ is positive definite, with determinant $1/4$, but componentwise truncation toward zero gives $R=\begin{pmatrix}2&1\\1&0\end{pmatrix}$ and $(1,-3)R(1,-3)^T=-4$. The error is exactly $EQ_s^2-R=I/2$, so $\|Q_s^2-R/E\|=1/(2E)$: positivity can fail at arbitrarily fine square denominators, including $E=4096$. This is an abstract counterexample, not a negative vector for an actual CM block. The [complete error rows, reproduction sources and original matrix hashes](https://gist.github.com/AlyciaBHZ/c988ecc2506837909aa8547f55914684/89c8c70c695d9c1d55b5873a3124b8a7ee5afb6d) give the following table, with $\ell_{11}:=1435648021/344064000$; $i_*$ is the zero-based maximizing row:

| $p$ | $(B_p,r_p)$ | $H_p$ | $i_*$ | $k_p$ | $L_p/2-C_p$ | $L_p/2-C_p-\ell_{11}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $2$ | $(351676337050,419331)$ | $2345212417286$ | $2829$ | $10664705$ | $10376297703021/2048000000000$ | $38446249138441/43008000000000$ |
| $3$ | $(418788713682,457597)$ | $2342841513839$ | $2817$ | $11135829$ | $2057305236341/409600000000$ | $7312209438161/8601600000000$ |

The two upward square roots are checked by the doubled integer-square comparisons $227471822815232<227471828817158\le227471865474050$ and $248013330491168<248013360232303\le248013375034482$, respectively. The complete error enumeration covers $11264$ scalar rows and $63438848$ scalar entries. All original coefficient-array hashes and both rounded-matrix hashes match the original receipts, so the original fourth-power bounds remain applicable. Arbitrary-precision direct products check $1210$ first-square entries; an independent direct signed-$128$-bit producer recomputes eight complete rows, including both endpoints, the middle and both actual maximizing rows, agreeing with the complete enumeration. This is not an independent full audit. For maximum coefficient component $M_q$, the checks $512^2\cdot11M_q^2<2^{62}$ and $99\cdot6\cdot512\cdot11M_q^2<2^{63}$ cover the actual signed-$64$-bit products, endpoint recurrence and chord operations; error-row sums use $128$-bit accumulators with $H_p<3nP<2^{61}$. The complete Gamma tail, product order and both finite endpoints remain present.

**A smaller truncation error from Hermitian diagonals.** For $785\le p\le896$, retain the same $Q_p,R_p,B_p,r_p$ and use the following general estimate. If $n\ge1$, $E>0$ and $Q$ is Hermitian, componentwise truncation toward zero is odd and commutes with conjugation, so both $R$ and $F:=Q^2-R/E$ are Hermitian. Every component of $F$ has magnitude below $1/E$, and each diagonal entry has imaginary part exactly zero. Since $(99/70)^2-2=1/4900>0$, we have $|F_{ii}|<1/E$, while off-diagonal entries satisfy $|F_{ij}|<99/(70E)$. Every absolute row sum is therefore at most $\alpha=(99n-29)/(70E)$. For any complex matrix $A$ whose absolute row and column sums are all at most $\alpha\ge0$, take unit vectors $x,y$ and put $u_j=|x_j|$, $v_i=|y_i|$. Then

$$
|\langle Ax,y\rangle|\le\sum_{i,j}|A_{ij}|u_jv_i
\le\frac12\sum_{i,j}|A_{ij}|(u_j^2+v_i^2)
\le\frac\alpha2(\|x\|^2+\|y\|^2)=\alpha.
$$

The second step uses $2u_jv_i\le u_j^2+v_i^2$: the $u_j^2$ term uses column sums and the $v_i^2$ term uses row sums. Taking the supremum over unit vectors gives $\|A\|\le\alpha$. Hermitian symmetry equates each absolute row sum of $F$ with the corresponding column sum, so $\|F\|\le\alpha$. The squared-norm identities for $R$ and $Q$, together with the complete row bound $\|R^2\|\le r_p^2$, now give

$$
\begin{aligned}
\|Q_p\|^2&\le\frac{r_p}{E}+\frac{99n-29}{70E},\\
D^2(70r_p+99n-29)&\le70E k_p^2,\qquad
C_p=\frac{k_p}{D}+\delta_{11}.
\end{aligned}
$$

Choose the smallest nonnegative integer $k_p$ satisfying this comparison and check failure at $k_p-1$. No positive-semidefiniteness of $R_p$ is required. For $n=5632$, $E=4096$, the squared-norm rounding debit decreases from $2n/E=11/4$ to $557539/286720$, an exact reduction of $230941/286720$; the coefficient error $\delta_{11}$ is unchanged. Hermitian symmetry is essential to control the Euclidean norm by the largest absolute row sum: the matrix with first column all ones and every other entry zero has maximum row sum one but norm $\sqrt n$. The [original sources, receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/a22cdee903c5b53fbf3658481ee6989c30c612c9/experiments/cm-eleven-sector/p785-800) preserve the old conservative endpoints alongside this improvement. This is a manual norm proof, not Lean verification, and no earlier endpoint is rewritten.

**Complete rounding-residue rows.** On $849\le p\le864$, reuse the original remainder-row formula above with the same $Q_p,R_p,B_p,r_p,L_p$. Complete enumeration gives $1<H_p/(2D^2)<107/100<557539/286720$ for every block. The $90112$ scalar residue rows retain both finite endpoints; a separate direct-convolution calculation reproduces $48$ complete rows, including every maximizing row and both endpoint rows, totaling $270336$ entries. Before accumulation, the component bound gives $\chi<3P$ and each row sum is below $3nP<2^{63}$; the guarded product $P\,\operatorname{trunc}(S/P)$ is below $2^{58}$ in magnitude. At $p=849$, the unchanged fourth-power parameters are $B_{849}=423526731283$, $r_{849}=460178$, while $H_{849}=2330697335047$ at zero-based row $2034$. The residue, uniform Hermitian and conservative comparisons respectively give $k_{849}=11166622$, $11210091$ and $11249523$. These are three estimates for the same matrix, with identical full Gamma endpoints and coefficient error. Their original receipts and both earlier norm estimates remain in the [complete reproduction archive](https://github.com/the-omega-institute/trureturing-experiments/tree/8c75224b7b13daf80e86973101815b3b50d0eec4/experiments/cm-eleven-sector/p849-864). This is a manual finite certificate, not a complete independent numerical audit or Lean verification.

**The least integer complex-modulus ceiling.** For $865\le p\le880$, keep the same $Q_p,R_p,B_p,r_p,L_p$ and replace only the residue chord ceiling by its least integer ceiling. For a Gaussian integer $z=u+iv$, put $a(z)=4(u^2+v^2)$ and define

$$
h(z)=\begin{cases}0,&a(z)=0,\\1+\lfloor\sqrt{a(z)-1}\rfloor,&a(z)>0.\end{cases}
$$

When $a(z)>0$, the adjacent-square inequalities for the integer square root give $(h(z)-1)^2<a(z)\le h(z)^2$, hence $h(z)\ge2|z|$. If a nonnegative integer $b\ge2|z|$, then $b^2\ge a(z)$, so $b>h(z)-1$ and $b\ge h(z)$; the zero branch is immediate. Thus this is the least integer ceiling of twice the full complex modulus, with $h(\overline z)=h(z)$ and $h(u)=2|u|$, and is entrywise no larger than the proved chord ceiling $\chi$. For example, $h(1+i)=3$; rounding down to $2$ fails because $2^2<8$. Define

$$
\begin{aligned}
H_p^{\mathrm{rad}}&:=\max_i\sum_j h(U_{p,ij}),\\
\|U_p/D^2\|&\le H_p^{\mathrm{rad}}/(2D^2),\qquad
\|Q_p\|^2\le r_p/E+H_p^{\mathrm{rad}}/(2D^2),\\
2(k_p-1)^2&<2r_pP+H_p^{\mathrm{rad}}\le2k_p^2,\qquad C_p=k_p/D+\delta_{11}.
\end{aligned}
$$

Hermitian symmetry gives the same column bound, so the unit-vector pairing proof above supplies the norm estimate. The complete computation of $R_p^2$ still uses the original chord ceiling; only the rounding residue of the same matrix is tightened here. All $5632$ radical residue rows and $5632$ old chord residue rows per block are retained; separate direct convolution reproduces $48$ complete maximizing and endpoint rows, totaling $270336$ entries. Since $|u|,|v|<P=2^{28}$, we have $a(z)<2^{59}$ and $h(z)<3P$, with each row sum below $3nP<2^{63}$. Floating square roots only propose integers, which are corrected and accepted by signed-$128$-bit adjacent-square comparisons; the independent direct-row check uses arbitrary-precision integer square roots. The first-square, finite-endpoint and ordered-product range checks remain unchanged.

At $p=872$, the original parameters are $B_{872}=412564056857$ and $r_{872}=454183$; $H_{872}^{\mathrm{rad}}=2319911230366$ and $H_{872}=2336470143186$ both attain their maxima at zero-based row $2857$. The radical, chord, uniform Hermitian and conservative comparisons respectively give $k_{872}=11094088$, $11094461$, $11138082$ and $11177768$. These four estimates use the same matrix, full Gamma endpoints and coefficient error. The [original sources, complete row receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/6af8312196a47709d0feab2b45141ad6bf33b706/experiments/cm-eleven-sector/p865-880) retain every comparison. This is a manual finite certificate, not a complete independent numerical audit or Lean verification.

**A sign-guarded quartic norm test.** For $881\le p\le896$, retain the same $Q_p,R_p,B_p,L_p$ and complete residue rows, and put $H=H_p^{\mathrm{rad}}$, $B=B_p$. Instead of first rounding $\|R_p\|$ upward to $r_p$, take the least nonnegative integer $k$ satisfying

$$
d:=2k^2-H\ge0,\qquad d^2\ge2BP^2,\qquad C_p=k/D+\delta_{11}.
$$

The subtraction is signed. The [unified weighted paired proof](appendix-b-cm-endpoints.md) specializes to unit weights and constant row bounds $B,H$, giving $\|Q_p\|\le k/D$ without square-root functions or intermediate rounding. It reuses the [frozen complex row estimate](lean:D5/S3/Weil/ProjectiveRayleigh/ScaledComplexQuadraticRowBound.norm_complex_quadratic_le_scaled_rows) with coefficients $a_i=\overline{x_i}$. No positivity of $R_p$ or commutation is used. The combination and actual suppliers remain manual and require separate Lean formalization. Leastness is checked by the adjacent rejection $2(k-1)^2-H<0$ or $(2(k-1)^2-H)^2<2BP^2$, used only when $k>0$. When $B=H=0$, the least root is zero. Once the sign condition holds, $d$ and its square increase with $k$, so binary-search admission is monotone; arbitrary-precision integers handle the new quartic comparison, with native product, finite-endpoint and accumulator widths unchanged.

The sign condition is necessary. The scalar example $D=2,E=1,P=4,Q=1/2,R=0,U=1,H=2,B=0,k=0$ satisfies the same exact decomposition and both norm bounds, but has $d=-2$. The square condition holds, yet $\|Q\|=1/2>k/D$. If the old staged root $k_{\mathrm{st}}$ satisfies $2k_{\mathrm{st}}^2\ge2Pr_p+H$, then $d_{\mathrm{st}}\ge2Pr_p\ge0$ and $d_{\mathrm{st}}^2\ge4P^2r_p^2\ge2BP^2$, so the new least root cannot exceed it. This compares identical matrices and complete row bounds.

At $p=889$, $B_{889}=451385392633$, $r_{889}=475072$ and $H_{889}^{\mathrm{rad}}=2322518511562$. The quartic, staged radical, chord, uniform Hermitian and conservative estimates respectively give $k=11344040,11344049,11344414,11387020,11425841$. $15$ of the same sixteen matrices have strictly improved integer roots; the weakest carrier improves by $9/1048576$. All four earlier estimates remain available; the complete modulus bound for $R_p^2$ still uses the original chords. All $90112$ radical residue rows and $90112$ chord residue rows are retained, while separate direct convolution reproduces $50$ complete endpoint and maximizing rows, totaling $281600$ entries. The [original sources, complete receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/73534af805958a4ec83d09460d5016ec3e52fea2/experiments/cm-eleven-sector/p881-896) supply the adjacent sign and square comparisons and independently enclosed full Gamma endpoints. This remains a manual finite certificate, not a complete independent numerical audit or Lean verification.

For $897\le p\le912$, reuse the complete chord residue bound $H_p$ without claiming a least-integer residue or quartic norm improvement for this band. All $90112$ residue rows satisfy $1<H_p/(2D^2)<107/100<557539/286720$. At the weakest carrier $p=910$, $B_{910}=414803222288$, $r_{910}=455414$ and $H_{910}=2332515294906$; the chord residue, uniform Hermitian and conservative estimates respectively give $k=11109254,11152906,11192539$. These compare identical matrices, Gamma endpoints and coefficient errors. Adjacent integer-square comparisons are checked for each carrier, and an independent fifty-term positive logarithm expansion with an explicit tail re-encloses all sixteen full Gamma endpoints. The [original sources, exit receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/04fc2ed8192362bb0bbab5e6b7945fff098d312b/experiments/cm-eleven-sector/p897-912) preserve the actual algorithm and evidence scope; complete row-sum computation is distinct from sampled independent product checks, and no independent complete numerical replay or Lean verification is claimed.

**Positive-diagonal weighted Schur bounds.** For $913\le p\le928$, retain the same $Q_p,R_p$, coefficient error $\delta_{11}$ and complete chord residue bound $H_p$. Let $u_{ij}\ge2|(R_p^2)_{ij}|$ be the original symmetric nonnegative integer majorant. The exact diagonal is $(R_p^2)_{ii}=\sum_j((\Re R_{p,ij})^2+(\Im R_{p,ij})^2)$. Choose positive integer weights and two row suppliers:


$$
\begin{aligned}
w_i&=\max\left(1,\left\lceil\sqrt{(R_p^2)_{ii}}\right\rceil\right),\\
B_0&=\max_i\sum_j u_{ij},\qquad
B_w=\max_i\left\lceil\frac{\sum_j u_{ij}w_j}{w_i}\right\rceil,\qquad
B=\min(B_0,B_w).
\end{aligned}
$$

The [unified proof](appendix-b-cm-endpoints.md) uses the weighted row step to give $\|R_p\|^2\le B_w/2$; unit weights give $\|R_p\|^2\le B_0/2$, hence the minimum $B$. Zero rows receive weight one. No positivity of $R_p$ or optimality of these weights is assumed. The unweighted fallback matters: $R=\begin{pmatrix}1&1&1\\1&0&0\\1&0&-1\end{pmatrix}$ has weights $(2,1,2)$, $B_0=8$ and $B_w=10$.

**Exact weights at a prescribed threshold.** The desired norm bound first specifies a rational threshold to test. The following is a self-contained manual derivation (`ARGUED`). On a finite nonempty index set let $\mathsf U\ge0$ entrywise and $\theta>0$, put $A=\mathsf U/\theta$, and let $\mathbf1$ be the all-ones vector. With coordinatewise inequalities and integer powers,

$$
\exists w>0:\ \mathsf Uw<\theta w
\quad\Longleftrightarrow\quad
\exists m\ge1:\ A^m\mathbf1<\mathbf1.
$$

For the reverse implication, take $z_m=\sum_{j=0}^{m-1}A^j\mathbf1\ge\mathbf1$. Finite telescoping gives $(I-A)z_m=\mathbf1-A^m\mathbf1>0$, supplying the required weight. Conversely, given a strictly feasible $w$, put $b=\max_i(\mathsf Uw)_i/w_i<\theta$, $C=\max_iw_i/\min_iw_i\ge1$, and $\eta=1-b/\theta\in(0,1]$. Nonnegative matrices preserve coordinatewise order, so induction gives

$$
A^m\mathbf1\le C(1-\eta)^m\mathbf1,
\qquad (1-\eta)^m(1+m\eta)\le1.
$$

The second inequality also follows by induction, since $(1-\eta)(1+(m+1)\eta)=1+m\eta-(m+1)\eta^2$. Thus any integer $m\ge1$ with $1+m\eta>C$ makes the bound strictly smaller than $\mathbf1$; for example, $m=\lfloor(C-1)/\eta\rfloor+1$. No symmetry, irreducibility or spectral-radius theorem is needed.

For integral $\mathsf U$ and $\theta=a/c$ with positive integers $a,c$, the certificate can be entirely integral:

$$
\begin{aligned}
v_m&=\sum_{j=0}^{m-1}a^{m-1-j}(c\mathsf U)^j\mathbf1
       \ge a^{m-1}\mathbf1>0,\\
(aI-c\mathsf U)v_m&=a^m\mathbf1-(c\mathsf U)^m\mathbf1.
\end{aligned}
$$

Starting from $p_0=\mathbf1,v_0=0$, the recurrence $p_{r+1}=c\mathsf Up_r$, $v_{r+1}=av_r+p_r$ retains only two vectors. For rational $\mathsf U=G/f$ with integral $G$ and positive integer $f$, clear the matrix denominator too, using the integer pair $(af,cG)$. Exact common scaling preserves row ratios; componentwise rounding need not. Growing integers still require the existing range guards or arbitrary-precision arithmetic.

**A row test directly from the matching floor.** Retain the same $Q_p,R_p,H_p,L_p,\delta_{11}$, $D,E$ and $P=D^2/E$. For a desired strict matching floor $T$ and positive weights, set

$$
\begin{aligned}
k&=\left\lceil D(L_p/2-\delta_{11}-T)\right\rceil-1,\\
d&=2k^2-H_p>0,\qquad \theta_k=\frac{d^2}{2P^2},\\
2P^2(\mathsf Uw)_i&\le d^2w_i\quad\text{for every }i.
\end{aligned}
$$

Here $k$ is the largest integer satisfying $k/D+\delta_{11}<L_p/2-T$; use it only when $k\ge0$. For the same symmetric majorant $u_{ij}\ge2|(R_p^2)_{ij}|$, the two-unit-vector Schur argument above gives $\|R_p\|^2\le\theta_k/2$. Consequently $2D^2\|Q_p\|^2\le2P\|R_p\|+H_p\le d+H_p=2k^2$, so $L_p/2-\|V^{pp}\|\ge L_p/2-k/D-\delta_{11}>T$. Strict row inequalities admit the finite polynomial certificate; weak inequalities are accepted directly. If $k<0$, this denominator has no nonnegative candidate; squaring cannot admit $d<0$, while $d=0$ is handled directly only in the degenerate case of a zero majorant.

Keep equality certificates: for $\mathsf U=\theta I$, every positive weight meets the weak row test, but every finite polynomial residual is zero. One failed step is inconclusive: $\mathsf U=\left(\begin{smallmatrix}0&4\\0&0\end{smallmatrix}\right)$, $\theta=1$ fails at $m=1$ and passes at $m=2$. Compare thresholds exactly before taking integer ceilings; $5/2<11/4$, whereas $\lceil5/2\rceil=3>11/4$. No finite detection of failure or faster computation is asserted.

A finite obstruction certificate is $y\ge0,y\ne0$ with $\mathsf U^Ty\ge\theta y$: a strictly feasible weight would give $y^T\mathsf Uw<\theta y^Tw$, but also $y^T\mathsf Uw=(\mathsf U^Ty)^Tw\ge\theta y^Tw$. The transpose is necessary for nonsymmetric matrices. Concretely, in dimension three take the Hermitian matrix $R=3I-J$, with $J$ the all-ones matrix. It vanishes on the all-ones direction and equals $3I$ on the sum-zero plane, so $\|R\|^2=9$, while $R^2=3R$ gives

$$
\mathsf U=2|R^2|=\begin{pmatrix}12&6&6\\6&12&6\\6&6&12\end{pmatrix},
\qquad \mathsf U\mathbf1=24\mathbf1.
$$

At $\theta=20$, $y=\mathbf1$ excludes every strict weight; at a minimum coordinate of any positive weight, the row ratio is at least $24$, excluding even the weak test, although the true norm square is $9<\theta/2=10$. Loss of signs in a majorant can prevent it from reaching a true norm target; this does not refute CM positivity. The criterion preserves the complete Gamma bound, coefficient error, ordered finite endpoints, weighted form domain and single common crossing debit, as well as every stronger published floor.

Use this $B$ in the preceding signed quartic test, retaining the original chord $H_p$. Both the complete residue supplier and the modulus ceiling for $R_p^2$ remain chord bounds. The least roots, with rejection at each preceding integer, are:

| $p$ | $B_0$ | $B_w$ | $H_p$ | $k_p$ |
| ---: | ---: | ---: | ---: | ---: |
| $913$ | $444923446729$ | $347210714090$ | $2336076620567$ | $10630819$ |
| $914$ | $449005785688$ | $337580863310$ | $2337402049979$ | $10557132$ |
| $915$ | $372135933016$ | $302030553045$ | $2336240142736$ | $10270540$ |
| $916$ | $370386538404$ | $295080147793$ | $2341009687799$ | $10211714$ |
| $917$ | $373668782666$ | $294584200647$ | $2337379174637$ | $10207380$ |
| $918$ | $353584002297$ | $281241075528$ | $2337110048474$ | $10091098$ |
| $919$ | $400568209996$ | $307605480084$ | $2341325411801$ | $10317212$ |
| $920$ | $366003716768$ | $283424273665$ | $2353557145247$ | $10110808$ |
| $921$ | $374626773447$ | $293512068759$ | $2344291037669$ | $10198354$ |
| $922$ | $365548046120$ | $298954369792$ | $2346573796689$ | $10244831$ |
| $923$ | $392564045293$ | $308853426189$ | $2338912089277$ | $10327487$ |
| $924$ | $415808087478$ | $315597422836$ | $2339831926186$ | $10382819$ |
| $925$ | $390476680851$ | $295147347168$ | $2341588944304$ | $10212303$ |
| $926$ | $368087885515$ | $287904776324$ | $2344995825176$ | $10149865$ |
| $927$ | $369418752686$ | $295869686589$ | $2336075035423$ | $10218341$ |
| $928$ | $401349364822$ | $340026351077$ | $2338811446213$ | $10576033$ |

At $p=913$, the weighted quartic, unweighted quartic, staged chord, uniform Hermitian and conservative roots are respectively $10630819,11303889,11303895,11346720,11385678$. All sixteen weighted roots strictly improve the same-matrix unweighted quartic roots. Weighting gains $673070/1048576$ at this carrier; removing intermediate rounding gains another $6/1048576$. The unweighted quartic band is separately minimized at $p=914$, with floor $274588706637319/43008000000000$, below $659/100$. The stronger weighted conclusion depends on the actual new row supplier.

Weighted row numerators use signed $128$-bit accumulators: before accumulation, the original complete conservative bound times the maximum weight is checked below $2^{126}$, and each ceiling is checked below $2^{61}$ before a signed $64$-bit cast. Every one of the $90112$ diagonal weights is independently reconstructed from the complete saved matrices. Separate arbitrary-precision products check $9680$ first-square entries and $80$ fourth-power entries, including both finite endpoints. The [original sources and exact receipts](https://github.com/the-omega-institute/trureturing-experiments/tree/554995f5dbe4498fb8f17391420a39dee00036e3/experiments/cm-eleven-sector/p913-928) preserve all $90112$ rows, $253800448$ upper-triangle entries, independently re-enclosed full Gamma endpoints and the distinct scope of the sampled checks. This is a manual integer certificate, without Lean verification or an independent complete numerical replay.

**An exact shifted-weight update cannot worsen the row bound.** For $929\le p\le944$, update the same positive integer weights on the same symmetric nonnegative majorant. Put $b=\max_i(\mathsf Uw)_i/w_i\ge0$, so $a\le bw$. Entrywise nonnegativity and finite summation give

$$
\begin{aligned}
\mathsf U&=(u_{ij}),\quad a=\mathsf Uw,\quad v=a+w>0,\\
\mathsf Uv&=\mathsf Ua+a\le ba+a\le ba+bw=bv,\\
B_v&=\max_i\left\lceil\frac{(\mathsf Uv)_i}{v_i}\right\rceil\le B_w,
\qquad B_*:=\min(B_0,B_w,B_v),\qquad \|R_p\|^2\le B_*/2.
\end{aligned}
$$

Thus both the exact ratio and its integer ceiling are nonincreasing; a zero row still has $v_i=w_i>0$. The update needs neither irreducibility nor a Perron eigenvector. Apply the preceding Schur proof separately with unit, $w$ and $v$ weights to obtain the minimum bound. Retain the unweighted fallback, since the initial diagonal weights can worsen it. The signed quartic test with $B=B_*$ and the original chord residue bound $H_p$ gives these least integer roots:

| $p$ | $B_0$ | $B_w$ | $B_v$ | $H_p$ | $k_p$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| $929$ | $392419081022$ | $308886867044$ | $243184954818$ | $2340681187408$ | $9735199$ |
| $930$ | $383102444526$ | $293714911573$ | $232550950941$ | $2335499944172$ | $9628192$ |
| $931$ | $427360552437$ | $324998522062$ | $259291114634$ | $2333521390603$ | $9890426$ |
| $932$ | $451948871885$ | $370845641776$ | $285670463251$ | $2341924620032$ | $10130264$ |
| $933$ | $377781895362$ | $311217676984$ | $254802128354$ | $2333882333788$ | $9847862$ |
| $934$ | $375647546089$ | $302448814023$ | $259357823661$ | $2339592155404$ | $9891208$ |
| $935$ | $406093567140$ | $311366904700$ | $252450812567$ | $2334413802988$ | $9825352$ |
| $936$ | $395795682552$ | $297649699916$ | $244407810197$ | $2336622621143$ | $9747159$ |
| $937$ | $397285036282$ | $295268450490$ | $245766994421$ | $2337280572100$ | $9760533$ |
| $938$ | $368305837318$ | $297646232219$ | $233270906475$ | $2336957589650$ | $9635579$ |
| $939$ | $433298831372$ | $342708337218$ | $270732656975$ | $2341231534910$ | $9996691$ |
| $940$ | $417586993346$ | $312596944039$ | $256571817225$ | $2346607805219$ | $9865034$ |
| $941$ | $389876495599$ | $316451606249$ | $261280267449$ | $2344756385195$ | $9909398$ |
| $942$ | $348929269269$ | $277391152613$ | $231611188672$ | $2338098482663$ | $9618640$ |
| $943$ | $405800891292$ | $321948138773$ | $260779321925$ | $2338354040225$ | $9904540$ |
| $944$ | $380699982592$ | $300464534934$ | $245892423242$ | $2338324969099$ | $9761790$ |

All sixteen updated roots are strictly smaller than their initial weighted roots. The update alone gains between $382928/1048576$ and $675350/1048576$, separately from initial weighting and removal of intermediate rounding. The uniform Hermitian and conservative estimates still use their original unweighted $B_0$; the earlier least-integer residue improvement is not transferred to this band.

Componentwise rounding cannot replace the exact update. Take $R=\begin{pmatrix}-12&-12\\-12&-9\end{pmatrix}$, $\mathsf U=2R^2$ and $w=(17,15)$, giving $a=(17352,15318)$. Replacing the update by $\lceil a/46\rceil+w=(395,348)$ raises the maximum row ratio from $5106/5$ to $29640/29$, and its integer ceiling from $1022$ to $1023$, even for this genuine Hermitian square. The implementation uses exact $a+w$.

**Two exact updates and the condition for strict decrease.** For $945\le p\le960$, keep the same $Q_p,R_p,H_p$ and apply the preceding update again. The condition $\mathsf U\ge0$ and positivity of the weights allow iteration. Apply the weighted Schur proof separately to each weight vector to obtain

$$
\begin{aligned}
z&=(\mathsf U+I)v=(\mathsf U+I)^2w>0,\qquad
B_z=\max_i\left\lceil\frac{(\mathsf Uz)_i}{z_i}\right\rceil\le B_v\le B_w,\\
B_{**}&:=\min(B_0,B_w,B_v,B_z),\qquad \|R_p\|^2\le B_{**}/2,\\
e&=bw-\mathsf Uw\ge0,\qquad
bz-\mathsf Uz=(\mathsf U+I)^2e=e+2\mathsf Ue+\mathsf U^2e.
\end{aligned}
$$

The last identity follows by finite-sum linearity and $\mathsf U(\mathsf U+I)=(\mathsf U+I)\mathsf U$, with $b=\max_i(\mathsf Uw)_i/w_i$. On a finite nonempty index set every summand is nonnegative. Coordinate $i$ is strictly positive exactly when row $i$ reaches some row $j$ with $e_j>0$ along a directed path of at most two entries satisfying $u_{ij}>0$, including zero steps. Thus the exact maximum ratio after two updates is strictly below $b$ exactly when every row satisfies this reachability condition. Irreducibility is unnecessary; for $\mathsf U=\operatorname{diag}(2,1)$ and $w=(1,1)$, the first saturated component never decreases. This criterion compares the initial and twice-updated exact ratios; strict integer-ceiling improvement and comparison with the once-updated least quartic root require separate checks. The following roots use the original chord residue $H_p$ and signed quartic test, retaining every fallback:

| $p$ | $B_0$ | $B_w$ | $B_v$ | $B_z$ | $H_p$ | $k_p$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $945$ | $379643342670$ | $298659585158$ | $243563070588$ | $236942438400$ | $2352037064691$ | $9673188$ |
| $946$ | $360787127413$ | $284163362784$ | $234450103989$ | $227765533958$ | $2338652752683$ | $9578985$ |
| $947$ | $424803021677$ | $328945888737$ | $252700826571$ | $242800007031$ | $2340731693912$ | $9731393$ |
| $948$ | $363322020761$ | $297697228668$ | $240241864763$ | $233035588522$ | $2340859785283$ | $9633280$ |
| $949$ | $377043515440$ | $294419403175$ | $241261645617$ | $236261819471$ | $2335686638084$ | $9665899$ |
| $950$ | $365107781034$ | $296824140925$ | $241589685399$ | $235438982626$ | $2338125939714$ | $9657640$ |
| $951$ | $375339838828$ | $281963780709$ | $228549749099$ | $222013325790$ | $2339705747248$ | $9518733$ |
| $952$ | $400173491232$ | $304615508250$ | $254164691210$ | $247253228277$ | $2337528471528$ | $9775082$ |
| $953$ | $397851779450$ | $308957560192$ | $253347392121$ | $245903095138$ | $2343653214460$ | $9762031$ |
| $954$ | $383784408042$ | $318370981846$ | $254027358574$ | $247091421776$ | $2337131492004$ | $9773492$ |
| $955$ | $383761873878$ | $284441958632$ | $232774033691$ | $227864993272$ | $2333261578548$ | $9579877$ |
| $956$ | $395513142268$ | $288090876750$ | $238360497402$ | $231128003766$ | $2332072866073$ | $9613526$ |
| $957$ | $380950165954$ | $292374259722$ | $242725792457$ | $235839863370$ | $2353343810583$ | $9662091$ |
| $958$ | $360705478992$ | $306075985899$ | $235316183288$ | $228546260006$ | $2337645277147$ | $9587053$ |
| $959$ | $388942753442$ | $304136376037$ | $242488525746$ | $234818041893$ | $2336951990590$ | $9651316$ |
| $960$ | $354886583620$ | $279080283827$ | $229132953711$ | $222452293703$ | $2343952920547$ | $9523486$ |

**The original unweighted bound already reaches the target.** For $961\le p\le1072$, first test the original $B_0=\max_i\sum_j u_{ij}$ against the fixed matching target $T_0=2057305236341/409600000000$. Put $K=\lceil D(L_p/2-\delta_{11}-T_0)\rceil-1$ and $d_K=2K^2-H_p$. Every block has $K\ge0$, $d_K>0$, and all $5632$ rows satisfy $2P^2\sum_j u_{ij}<d_K^2$. Thus $\mathsf U\mathbf1<\theta_K\mathbf1$: the preceding finite criterion holds at $m=1$ with weight $\mathbf1$, without constructing diagonal weights or applying shifted updates. With the same $B_0,H_p$, take the least nonnegative integer satisfying $d=2k_p^2-H_p\ge0$ and $d^2\ge2B_0P^2$. The preceding signed quartic proof gives $C_p=k_p/D+\delta_{11}$; adjacent integer rejection checks leastness. The [endpoint appendix](appendix-b-cm-endpoints.md) also gives strict and weak direct rational target criteria that avoid final integer rounding, retaining both the signs before squaring and the separate Gamma strictness.

**A shorter proof with common row bounds.** For $1025\le p\le1040$, use the complete common row bounds $B_*=430990965801$, $H_*=2359489123302$ and $L_*=L_{1025}$. The same root-free quartic comparison gives common mixed floor $284187469117129/43008000000000>33/5$. The [endpoint appendix](appendix-b-cm-endpoints.md) supplies the proof, a counterexample where the common envelope fails while individual targets pass, and the relocated weight-width guards. This shorter argument loses $27132199/2000000000$ against the individual minimum; all individual certificates and their stronger floor remain intact, with no new matrix supplier or independent replay claim. The fourth-power and residue suppliers can also be paired at each row. The [endpoint appendix](appendix-b-cm-endpoints.md) gives the complete manual proof through a finite Hermitian negative-eigenvalue contradiction. For $1041\le p\le1056$, the original floor $7071522087523/1075200000000>657/100$ is retained, while paired rows improve it to $28294447334467/4300800000000>3289/500$, an exact gain of $1019/524288$. Both minima occur at $p=1041$. This improvement adds no matrix rows and replaces neither original endpoints nor stronger historical bands. For $1057\le p\le1072$, the original floor is $283456131715243/43008000000000>659/100$ and the paired-row floor is $141775213318559/21504000000000>824/125$, an exact increase of $2299/1048576$; both minima occur at $p=1060$. The same appendix gives two exact relative-supplier brackets and the complete integer criterion, distinguishing headroom in the abstract supplier class from perturbation bounds for the actual fixed matrices.

The same argument covers any certified carrier set. For a nonempty finite set $I\subseteq\{2,\ldots,1088\}$ of certified positive carriers, put $m_I:=\min_{p\in I}(L_p/2-C_p)$ and $\ell_{11}:=1435648021/344064000$. The signed subspace $|p|\in I$ has dimension $2\lvert I\rvert\cdot5632$; conjugation covers negative carriers. Every nonzero $f$ retains the complete Gamma form, all arithmetic terms and all crossings, and satisfies $\frac{\mathfrak g(f)/2+\langle f,V_{10}f\rangle}{\|f\|^2}>m_I-\ell_{11}$. The complete integer receipts give a minimizing carrier $p_*$, its fourth-power integer parameters and both exact endpoints:

| $I$ | $p_*$ | $(B_{p_*},r_{p_*})$ | $m_I$ | $m_I-\ell_{11}$ |
| ---: | ---: | ---: | ---: | ---: |
| $17\le p\le32$ | $17$ | $(390093674892,441642)$ | $14053200080869/2048000000000$ | $115661199073249/43008000000000>5/2$ |
| $33\le p\le48$ | $33$ | $(410642098240,453124)$ | $7570177576967/1024000000000$ | $69245727803807/21504000000000>3$ |
| $49\le p\le64$ | $49$ | $(413575022225,454739)$ | $994504307471/128000000000$ | $19337180585657/5376000000000>7/2$ |
| $65\le p\le80$ | $67$ | $(395679085151,444792)$ | $4196807467611/512000000000$ | $43268956163581/10752000000000>4$ |
| $81\le p\le96$ | $96$ | $(492136023583,496053)$ | $16341638467299/2048000000000$ | $163718405188279/43008000000000>19/5$ |
| $97\le p\le112$ | $105$ | $(411021105952,453333)$ | $17505910261657/2048000000000$ | $188168112869797/43008000000000>35/8$ |
| $113\le p\le128$ | $121$ | $(449336671628,473992)$ | $17316710533291/2048000000000$ | $184194918574111/43008000000000>17/4$ |
| $129\le p\le144$ | $129$ | $(453199014698,476025)$ | $4350295203781/512000000000$ | $46492198623151/10752000000000>17/4$ |
| $145\le p\le160$ | $160$ | $(528143703482,513880)$ | $8495403695551/1024000000000$ | $88675476294071/21504000000000>4$ |
| $161\le p\le176$ | $170$ | $(446882388662,472696)$ | $9021416902229/1024000000000$ | $99721753634309/21504000000000>9/2$ |
| $177\le p\le192$ | $181$ | $(431686288720,464590)$ | $3671692245619/409600000000$ | $41214336632999/8601600000000>19/4$ |
| $193\le p\le208$ | $203$ | $(409364445629,452419)$ | $4719378026681/512000000000$ | $54242937904051/10752000000000>5$ |
| $209\le p\le224$ | $211$ | $(452066728512,475430)$ | $3684506609453/409600000000$ | $41483438273513/8601600000000>19/4$ |
| $225\le p\le240$ | $230$ | $(489791720368,494870)$ | $3631525927733/409600000000$ | $40370843957393/8601600000000>9/2$ |
| $241\le p\le256$ | $253$ | $(428893194607,463084)$ | $3815855602461/409600000000$ | $44241767126681/8601600000000>5$ |
| $257\le p\le272$ | $260$ | $(405181186096,450101)$ | $3887775089029/409600000000$ | $45752076344609/8601600000000>21/4$ |
| $273\le p\le288$ | $277$ | $(423431784549,460126)$ | $966685518201/102400000000$ | $11327595750971/2150400000000>21/4$ |
| $289\le p\le304$ | $295$ | $(414994579937,455519)$ | $978513652041/102400000000$ | $11575986561611/2150400000000>21/4$ |
| $305\le p\le320$ | $314$ | $(447445089671,472994)$ | $19292621924161/2048000000000$ | $225689057782381/43008000000000>5$ |
| $321\le p\le336$ | $333$ | $(474161211946,486910)$ | $9547623775001/1024000000000$ | $110772097962521/21504000000000>5$ |
| $337\le p\le352$ | $338$ | $(420633418744,458603)$ | $9888420018483/1024000000000$ | $117928819075643/21504000000000>21/4$ |
| $353\le p\le368$ | $368$ | $(468445680410,483966)$ | $9683380762503/1024000000000$ | $113622994700063/21504000000000>21/4$ |
| $369\le p\le384$ | $380$ | $(414283942407,455129)$ | $20097953002477/2048000000000$ | $242601010427017/43008000000000>11/2$ |
| $385\le p\le400$ | $392$ | $(425777453392,461399)$ | $20015220274653/2048000000000$ | $240863623142713/43008000000000>11/2$ |
| $401\le p\le416$ | $404$ | $(413024085977,454436)$ | $20239622135001/2048000000000$ | $245576062210021/43008000000000>11/2$ |
| $417\le p\le432$ | $424$ | $(405127069625,450071)$ | $20441160611947/2048000000000$ | $249808370225887/43008000000000>23/4$ |
| $433\le p\le448$ | $440$ | $(441046222559,469599)$ | $10030888497677/1024000000000$ | $120920657138717/21504000000000>11/2$ |
| $449\le p\le464$ | $452$ | $(435544603896,466661)$ | $20184776037223/2048000000000$ | $244424294156683/43008000000000>11/2$ |
| $465\le p\le480$ | $475$ | $(421520918287,459087)$ | $2557802224103/256000000000$ | $15640923189019/2688000000000>23/4$ |
| $481\le p\le496$ | $482$ | $(441188917374,469675)$ | $1265421124669/128000000000$ | $30715686907973/5376000000000>11/2$ |
| $497\le p\le512$ | $510$ | $(430734226576,464077)$ | $640372277033/64000000000$ | $31359270942647/5376000000000>23/4$ |
| $513\le p\le528$ | $522$ | $(525348549053,512518)$ | $4860661120233/512000000000$ | $57209882868643/10752000000000>21/4$ |
| $529\le p\le544$ | $529$ | $(427099610524,462115)$ | $20612404085069/2048000000000$ | $253404483161449/43008000000000>23/4$ |
| $545\le p\le560$ | $546$ | $(482446761702,491145)$ | $20012136564181/2048000000000$ | $240798865222801/43008000000000>11/2$ |
| $561\le p\le576$ | $563$ | $(495681685393,497837)$ | $9962184516813/1024000000000$ | $119477873540573/21504000000000>11/2$ |
| $577\le p\le592$ | $585$ | $(437116470695,467503)$ | $10346768740319/1024000000000$ | $127554142234199/21504000000000>23/4$ |
| $593\le p\le608$ | $594$ | $(445870479255,472161)$ | $80536547049/8000000000$ | $31688559288803/5376000000000>23/4$ |
| $609\le p\le624$ | $623$ | $(431414420529,464443)$ | $1044664939081/102400000000$ | $12965163589451/2150400000000>6$ |
| $625\le p\le640$ | $634$ | $(432060608133,464791)$ | $163445886383/16000000000$ | $32485817496563/5376000000000>6$ |
| $641\le p\le656$ | $647$ | $(408173970783,451760)$ | $21266921707243/2048000000000$ | $267149353227103/43008000000000>6$ |
| $657\le p\le672$ | $669$ | $(492096606412,496033)$ | $20318148344737/2048000000000$ | $247225112614477/43008000000000>11/2$ |
| $673\le p\le688$ | $675$ | $(422007760318,459352)$ | $21175899023751/2048000000000$ | $265237876873771/43008000000000>6$ |
| $689\le p\le704$ | $689$ | $(454971702431,476955)$ | $4162230498823/409600000000$ | $51515639950283/8601600000000>23/4$ |
| $705\le p\le720$ | $715$ | $(449607308184,474135)$ | $20951680986897/2048000000000$ | $260529298099837/43008000000000>6$ |
| $721\le p\le736$ | $735$ | $(431677727391,464585)$ | $10614294662467/1024000000000$ | $133172186599307/21504000000000>6$ |
| $737\le p\le752$ | $750$ | $(477797555605,488773)$ | $20715888298019/2048000000000$ | $255577651633399/43008000000000>23/4$ |
| $753\le p\le768$ | $758$ | $(403985702900,449437)$ | $1352867845171/128000000000$ | $34388449169057/5376000000000>25/4$ |
| $769\le p\le784$ | $771$ | $(414783475118,455403)$ | $4308106019507/409600000000$ | $54579025884647/8601600000000>25/4$ |
| $785\le p\le800$ | $785$ | $(433716779822,465681)$ | $669204217271/64000000000$ | $33781153922639/5376000000000>25/4$ |
| $801\le p\le816$ | $802$ | $(476190968419,487951)$ | $20946618205517/2048000000000$ | $260422979690857/43008000000000>6$ |
| $2\le p\le800$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $817\le p\le832$ | $822$ | $(422722424780,459741)$ | $1352961892387/128000000000$ | $34392399152129/5376000000000>25/4$ |
| $2\le p\le816$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $833\le p\le848$ | $841$ | $(472634803453,486125)$ | $10542694443831/1024000000000$ | $131668582007951/21504000000000>6$ |
| $2\le p\le832$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $2\le p\le848$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $849\le p\le864$ | $849$ | $(423526731283,460178)$ | $1089412942483/102400000000$ | $13904871660893/2150400000000>129/20$ |
| $2\le p\le864$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $865\le p\le880$ | $872$ | $(412564056857,454183)$ | $2198467034481/204800000000$ | $28222207461601/4300800000000>131/20$ |
| $2\le p\le880$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $881\le p\le896$ | $889$ | $(451385392633,475072)$ | $10768012621893/1024000000000$ | $136400263747253/21504000000000>63/10$ |
| $2\le p\le896$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $897\le p\le912$ | $910$ | $(414803222288,455414)$ | $5510601762877/512000000000$ | $70858636364167/10752000000000>659/100$ |
| $2\le p\le912$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $913\le p\le928$ | $913$ | $(444923446729,471659)$ | $22983590954371/2048000000000$ | $303199407416791/43008000000000>7$ |
| $2\le p\le928$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $929\le p\le944$ | $932$ | $(451948871885,475368)$ | $12001709979789/1024000000000$ | $162307908263069/21504000000000>15/2$ |
| $2\le p\le944$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $945\le p\le960$ | $952$ | $(400173491232,447311)$ | $193286081171/16000000000$ | $42512122945331/5376000000000>79/10$ |
| $2\le p\le960$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $961\le p\le976$ | $961$ | $(414875680011,455454)$ | $5538235869091/512000000000$ | $71438952594661/10752000000000>33/5$ |
| $2\le p\le976$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $977\le p\le992$ | $992$ | $(444941528005,471669)$ | $5459631827467/512000000000$ | $69788267720557/10752000000000>649/100$ |
| $2\le p\le992$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $993\le p\le1008$ | $995$ | $(427612779442,462393)$ | $22061022058983/2048000000000$ | $283825460613643/43008000000000>659/100$ |
| $2\le p\le1008$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $1009\le p\le1024$ | $1016$ | $(498871557048,499436)$ | $21253007301251/2048000000000$ | $266857150701271/43008000000000>31/5$ |
| $2\le p\le1024$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $1025\le p\le1040$ | $1039$ | $(430990965801,464215)$ | $884241757237/81920000000$ | $11390836796977/1720320000000>331/50$ |
| $2\le p\le1040$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $1041\le p\le1056$ | $1041$ | $(438666387468,468331)$ | $137594311347/12800000000$ | $7071522087523/1075200000000>657/100$ |
| $2\le p\le1056$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $1057\le p\le1072$ | $1060$ | $(439326110178,468683)$ | $22043434968583/2048000000000$ | $283456131715243/43008000000000>659/100$ |
| $2\le p\le1072$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $1073\le p\le1088$ | $1080$ | $(445005294635,471702)$ | $22012025050717/2048000000000$ | $282796523440057/43008000000000>657/100$ |
| $2\le p\le1088$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |
| $1089\le p\le1104$ | $1093$ | $(416420440119,456301)$ | $11198293177703/1024000000000$ | $145436155419263/21504000000000>169/25$ |
| $2\le p\le1104$ | $3$ | $(418788713682,457597)$ | $2057305236341/409600000000$ | $7312209438161/8601600000000>17/20$ |

The weakest matching endpoint can be interior: on $177\le|p|\le192$ it occurs at $p=181$, with strict margin $356736632999/8601600000000$ above $19/4$. The minimum for $193\le|p|\le208$ occurs at $p=203$, with strict margin $482937904051/10752000000000$ above $5$. The minimum for $209\le|p|\le224$ occurs at $p=211$, with strict margin $625838273513/8601600000000$ above $19/4$; its certificate floor is below the preceding subband's $5$. The minimum for $225\le|p|\le240$ occurs at $p=230$, with strict margin $1663643957393/8601600000000$ above $9/2$; its certificate floor is again below the preceding subband's $19/4$. The minimum for $241\le|p|\le256$ occurs at $p=253$, with strict margin $1233767126681/8601600000000$ above $5$. The minimum for $257\le|p|\le272$ occurs at $p=260$, with strict margin $593676344609/8601600000000$ above $21/4$. The minimum for $273\le|p|\le288$ occurs at $p=277$, with strict margin $37995750971/2150400000000$ above $21/4$. The minimum for $289\le|p|\le304$ occurs at $p=295$, with strict margin $286386561611/2150400000000$ above $21/4$. The minimum for $305\le|p|\le320$ occurs at $p=314$, with strict margin $10649057782381/43008000000000$ above $5$; this certificate floor is below $21/4$ by $102942217619/43008000000000$, which does not refute a stronger bound for the actual form. The minimum for $321\le|p|\le336$ occurs at $p=333$, with strict margin $3252097962521/21504000000000$ above $5$. The minimum for $337\le|p|\le352$ occurs at $p=338$, with strict margin $5032819075643/21504000000000$ above $21/4$. The minimum for $353\le|p|\le368$ occurs at $p=368$, with strict margin $726994700063/21504000000000$ above $21/4$. The minimum for $369\le|p|\le384$ occurs at $p=380$, with strict margin $6057010427017/43008000000000$ above $11/2$. The minimum for $385\le|p|\le400$ occurs at $p=392$, with strict margin $4319623142713/43008000000000$ above $11/2$. The minimum for $401\le|p|\le416$ occurs at $p=404$, with strict margin $9032062210021/43008000000000$ above $11/2$. The minimum for $417\le|p|\le432$ occurs at $p=424$, with strict margin $2512370225887/43008000000000$ above $23/4$. The minimum for $433\le|p|\le448$ occurs at $p=440$, with strict margin $2648657138717/21504000000000$ above $11/2$; this certificate floor is below the preceding subband's $23/4$ by $2727342861283/21504000000000$, which does not refute a stronger bound for the actual form. The minimum for $449\le|p|\le464$ occurs at $p=452$, with strict margin $7880294156683/43008000000000$ above $11/2$. The minimum for $465\le|p|\le480$ occurs at $p=475$, with strict margin $184923189019/2688000000000$ above $23/4$. The minimum for $481\le|p|\le496$ occurs at $p=482$, with strict margin $1147686907973/5376000000000$ above $11/2$; this certificate floor is below the preceding subband's $23/4$ by $196313092027/5376000000000$, which does not refute a stronger bound for the actual form. The minimum for $497\le|p|\le512$ occurs at $p=510$, with strict margin $447270942647/5376000000000$ above $23/4$. The minimum for $513\le|p|\le528$ occurs at $p=522$, with strict margin $761882868643/10752000000000$ above $21/4$; this certificate floor is below the preceding subband's $23/4$ by $4614117131357/10752000000000$, which does not refute a stronger bound for the actual form. The minimum for $529\le|p|\le544$ occurs at $p=529$, with strict margin $6108483161449/43008000000000$ above $23/4$. The minimum for $545\le|p|\le560$ occurs at $p=546$, with strict margin $4254865222801/43008000000000$ above $11/2$; this certificate floor is below the preceding subband's $23/4$ by $6497134777199/43008000000000$, which does not refute a stronger bound for the actual form. The minimum for $561\le|p|\le576$ occurs at $p=563$, with strict margin $1205873540573/21504000000000$ above $11/2$; this complete certificate floor is below the preceding subband's certificate by $17553506111/409600000000$, while both retain the shorthand $11/2$, which does not refute a stronger bound for the actual form. The minimum for $577\le|p|\le592$ occurs at $p=585$, with strict margin $3906142234199/21504000000000$ above $23/4$; this complete certificate floor exceeds the preceding subband's certificate by $192292111753/512000000000$. The minimum for $593\le|p|\le608$ occurs at $p=594$, with strict margin $776559288803/5376000000000$ above $23/4$; this complete certificate floor is below the preceding subband's certificate by $38090718047/1024000000000$, while both retain the shorthand $23/4$, which does not refute a stronger bound for the actual form. The minimum for $609\le|p|\le624$ occurs at $p=623$, with strict margin $62763589451/2150400000000$ above $6$. The minimum for $625\le|p|\le640$ occurs at $p=634$, with strict margin $229817496563/5376000000000$ above $6$; this complete certificate floor exceeds the preceding subband's certificate by $6943668851/512000000000$, while both retain the shorthand $6$. The minimum for $641\le|p|\le656$ occurs at $p=647$, with strict margin $9101353227103/43008000000000$ above $6$; this complete certificate floor exceeds the preceding subband's certificate by $345848250219/2048000000000$, while both retain the shorthand $6$. On $657\le|p|\le672$, the minimum occurs at $p=669$, with strict margin $10681112614477/43008000000000$ above $11/2$. This certificate floor is below the preceding complete subband certificate by $474386681253/1024000000000$ and below $23/4$ by $70887385523/43008000000000$. Compared with $p=647$, the Gamma endpoint increases by $66875531/1000000000$, but the arithmetic upper endpoint increases by $260417/524288$, more than half the Gamma increase. The preceding floor above $6$ therefore cannot be carried forward. This neither refutes a stronger true form bound nor supplies a negative vector; all earlier stronger subband floors remain intact. Gamma growth alone identifies neither the minimum nor monotonicity of the certified floor. The certificate for $81\le|p|\le96$ still gives only a floor above $19/5$; it neither establishes nor refutes the stronger floor $4$. Every $m_I$ for a $16$-carrier subband in the table strictly exceeds the $p=3$ matching endpoint. Joining bands takes the minimum matching endpoint and subtracts the complete crossing loss once; separate bands' lower bounds cannot be added.

On $673\le|p|\le688$, the weakest matching endpoint is the interior carrier $p=675$, $21175899023751/2048000000000$. After one complete crossing debit this gives $265237876873771/43008000000000>6$, with strict margin $7189876873771/43008000000000$. The certified floor is higher than the preceding band by $428875339507/1024000000000$: the Gamma endpoint rises by $17857261/1000000000$ from $p=669$, while the arithmetic norm endpoint falls by $214903/524288$. Thus this band retains the shorthand $>6$; it is still a certificate for sixteen complete blocks, not a continuous lower bound or a negative witness.

On $689\le|p|\le704$, the weakest matching endpoint is the boundary carrier $p=689$, $4162230498823/409600000000$. After one complete crossing debit this gives $51515639950283/8601600000000>23/4$, with strict margin $2056439950283/8601600000000$. This sufficient certificate is below $6$ by $93960049717/8601600000000$, and below the preceding band's complete certificate by $91186632409/512000000000$. Relative to $p=675$, the Gamma endpoint increases by $41057161/1000000000$, but the arithmetic norm upper endpoint increases by $52069/262144$, more than half the Gamma increase; the preceding $>6$ shorthand therefore cannot be carried forward. Every earlier band's endpoints and stronger floor remain intact. This is not a negative vector for the actual form and does not refute a stronger true lower bound.

On $705\le|p|\le720$, the weakest matching endpoint occurs at interior carrier $p=715$, $20951680986897/2048000000000$. After one complete crossing debit this gives $260529298099837/43008000000000>6$, with strict margin $2481298099837/43008000000000$. Relative to the preceding band's $p=689$, the Gamma lower endpoint increases by $74082543/1000000000$ and the arithmetic norm upper endpoint falls by $16555/524288$, so the complete certificate increases by $70264246391/1024000000000$. This compares matching endpoints; Gamma growth alone cannot transfer a preceding band's floor. Every earlier endpoint and individual band floor remains intact.

On $721\le|p|\le736$, the weakest matching endpoint is the interior carrier $p=735$, $10614294662467/1024000000000$. After one complete crossing debit this gives $133172186599307/21504000000000>6$, with strict margin $4148186599307/21504000000000$. Relative to the preceding band's $p=715$, the Gamma lower endpoint increases by $55175913/1000000000$ and the arithmetic norm upper endpoint falls by $112849/1048576$, so the complete certificate increases by $276908338037/2048000000000$. All sixteen original endpoint pairs and complete receipts are linked from the [endpoint table](appendix-b-cm-endpoints.md); every earlier endpoint and individual band floor remains intact.

On $737\le|p|\le752$, the weakest matching endpoint is the interior carrier $p=750$, $20715888298019/2048000000000$. After one complete crossing debit this gives $255577651633399/43008000000000>23/4$, with strict margin $8281651633399/43008000000000$. Relative to the preceding band's $p=735$, the Gamma lower endpoint increases by $8081083/200000000$, but the arithmetic norm upper endpoint increases by $283687/1048576$, more than half the Gamma increase, so the complete certificate decreases by $102540205383/409600000000$. This sufficient certificate is below $6$ by $2470348366601/43008000000000$; the preceding $>6$ shorthand cannot be carried forward. It neither supplies a negative vector nor refutes a stronger true lower bound. All sixteen original endpoint pairs and complete receipts are linked from the [endpoint table](appendix-b-cm-endpoints.md); every earlier endpoint and individual band floor remains intact.

On $753\le|p|\le768$, the weakest matching endpoint is the interior carrier $p=758$, $1352867845171/128000000000$. After one complete crossing debit this gives $34388449169057/5376000000000>25/4$, with strict margin $788449169057/5376000000000$. Relative to the preceding band's $p=750$, the Gamma lower endpoint increases by $10610179/500000000$, while the arithmetic norm upper endpoint decreases by $465033/1048576$, so the complete certificate increases by $929997224717/2048000000000$. This compares matching endpoints for the same carrier; Gamma growth alone does not justify inheriting a stronger floor. The [endpoint table](appendix-b-cm-endpoints.md) links all sixteen original pairs and complete receipts; every earlier endpoint and individual subband floor is preserved.

On $769\le|p|\le784$, the weakest matching endpoint is the interior carrier $p=771$, $4308106019507/409600000000$. After one complete crossing debit this gives $54579025884647/8601600000000>25/4$, with strict margin $819025884647/8601600000000$. Relative to the preceding band's $p=758$, the Gamma lower endpoint increases by $4251247/125000000$, but the arithmetic norm upper endpoint increases by $71773/1048576$, more than half the Gamma increase, so the complete certificate decreases by $105355425201/2048000000000$. Both bands retain the shorthand $>25/4$; Gamma growth does not imply monotonicity of the certificate floor. This neither refutes a stronger true form bound nor supplies a negative vector. The [endpoint table](appendix-b-cm-endpoints.md) links all sixteen original pairs and complete receipts; every earlier endpoint and individual subband floor is preserved.

On $785\le|p|\le800$, the weakest matching endpoint is the boundary carrier $p=785$, $669204217271/64000000000$. One complete crossing debit gives $33781153922639/5376000000000>25/4$, with strict margin $181153922639/5376000000000$. The original $B_{785}=433716779822$, $r_{785}=465681$ remain unchanged; the diagonal estimate above gives $k_{785}=11275786$, while the old conservative estimate gives $11314988$. The matching lower bound improves by exactly $19601/524288$. The old certificate is below $25/4$ by $79331575069/21504000000000$, so the stronger displayed floor rests on the new error proof, rather than Gamma growth or a changed target. Relative to the preceding band's $p=771$, the Gamma lower endpoint increases by $1124709/31250000$, but the arithmetic norm upper endpoint increases by $83379/1048576$, so the complete certificate decreases by $125995144863/2048000000000$; both bands still exceed $25/4$. This neither refutes a stronger true form bound nor supplies a negative vector. The [endpoint table](appendix-b-cm-endpoints.md) links all sixteen original pairs and complete receipts; every earlier endpoint and individual subband floor is preserved.

On $801\le|p|\le816$, the weakest matching endpoint is the interior carrier $p=802$, $20946618205517/2048000000000$. One complete crossing debit gives $260422979690857/43008000000000>6$, with strict margin $2374979690857/43008000000000$. The original $B_{802}=476190968419$, $r_{802}=487951$ and the diagonal estimate give $k_{802}=11537825$; the conservative estimate gives $11576140$, so the matching lower bound improves by exactly $38315/1048576$. Relative to the preceding band's $p=785$, the Gamma lower endpoint increases by $2142489/50000000$, but the arithmetic norm upper endpoint increases by $262039/1048576$. The complete certificate therefore decreases by $93583349431/409600000000$ and falls below the preceding $25/4$ shorthand by $8377020309143/43008000000000$. Even with the smaller Hermitian rounding debit, Gamma growth does not make certificate floors monotone. This is neither a negative vector for the actual form nor a refutation of a stronger true bound; every earlier endpoint and individual subband conclusion remains intact. The [original sources, receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/fb79aa1d26543b1fd59fc532b4acf314868441ea/experiments/cm-eleven-sector/p801-816) give all sixteen matching pairs, with separate scopes for complete row computation and sampled direct-product checks.

On $817\le|p|\le832$, the weakest matching endpoint is the interior carrier $p=822$, $1352961892387/128000000000$. One complete crossing debit gives $34392399152129/5376000000000>25/4$, with strict margin $792399152129/5376000000000$. The original $B_{822}=422722424780$, $r_{822}=459741$ and the diagonal estimate give $k_{822}=11204858$; the conservative estimate gives $11244308$, so the matching lower bound improves by exactly $19725/524288$. Relative to the preceding band's $p=802$, the Gamma lower endpoint increases by $1970543/40000000$ and the arithmetic norm upper endpoint decreases by $332967/1048576$, raising the complete certificate by $28030882907/81920000000$. This compares the two endpoints paired at each carrier; Gamma growth alone cannot determine the certificate floor. The [original sources, receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/16e0baa72b44d7ce24e13ca78b8e223817dd7406/experiments/cm-eleven-sector/p817-832) preserve all sixteen pairs and the separate scopes of complete row computation and direct-product checks; all earlier endpoints and subband conclusions remain intact.

On $833\le|p|\le848$, the weakest matching endpoint is the interior carrier $p=841$, $10542694443831/1024000000000$. One complete crossing debit gives $131668582007951/21504000000000>6$, with strict margin $2644582007951/21504000000000$. The original $B_{841}=472634803453$, $r_{841}=486125$ and the diagonal estimate give $k_{841}=11516564$; the conservative estimate gives $11554949$, so the matching lower bound improves by exactly $38385/1048576$. Relative to the preceding band's $p=822$, the Gamma lower endpoint increases by $4570253/100000000$, but the arithmetic norm upper endpoint increases by $155853/524288$, lowering the complete certificate by $56200139053/204800000000$. This sufficient certificate is below $25/4$ by $2731417992049/21504000000000$; the preceding stronger shorthand cannot be carried forward. It supplies neither a negative vector nor a refutation of a stronger true bound. The [original sources, receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/d587258882096b37006282057739d08e326fe7c9/experiments/cm-eleven-sector/p833-848) preserve all sixteen pairs and the homogeneous chord proof; every earlier endpoint and subband conclusion remains intact.

On $849\le|p|\le864$, the weakest matching endpoint is the boundary carrier $p=849$, $1089412942483/102400000000$. One complete crossing debit gives $13904871660893/2150400000000>129/20$, with strict margin $34791660893/2150400000000$. At this same carrier, using the complete residue row instead of the uniform Hermitian allowance improves the matching lower bound by exactly $43469/1048576$. The separately minimized uniform band floor is $55262905002947/8601600000000$, below $129/20$ by $217414997053/8601600000000$. Thus the sharper floor depends on the actual complete residue rows, not on Gamma growth alone. The weaker sufficient certificate supplies neither a negative vector nor a refutation of the stronger true bound. The [original sources, receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/8c75224b7b13daf80e86973101815b3b50d0eec4/experiments/cm-eleven-sector/p849-864) preserve all sixteen pairs, the two earlier norm estimates and the direct-row checks; every earlier endpoint and subband conclusion remains intact.

On $865\le|p|\le880$, the weakest matching endpoint is the interior carrier $p=872$, $2198467034481/204800000000$. One complete crossing debit gives $28222207461601/4300800000000>131/20$, with strict margin $51967461601/4300800000000$. At this same carrier, replacing the chord ceiling by the least integer residue ceiling improves the matching lower bound by exactly $373/1048576$. The separately minimized chord band floor is $56441355157577/8601600000000$, and the uniform Hermitian band floor is $1752610207561/268800000000$. These compare the same sixteen matrices and cannot be inferred from the preceding band's Gamma values; a weaker sufficient certificate is not a counterexample to a stronger true bound. The [original sources, receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/6af8312196a47709d0feab2b45141ad6bf33b706/experiments/cm-eleven-sector/p865-880) retain all sixteen pairs and four norm estimates; every earlier endpoint and subband conclusion remains intact.

On $881\le|p|\le896$, the weakest matching endpoint is the interior carrier $p=889$, $10768012621893/1024000000000$. One complete crossing debit gives $136400263747253/21504000000000>63/10$, with strict margin $925063747253/21504000000000$. The preceding $>131/20$ on $865\le|p|\le880$ cannot be inherited; Gamma growth does not make these sufficient certificate floors monotone, and a weaker certificate supplies no negative vector for the actual form. The [original sources, receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/73534af805958a4ec83d09460d5016ec3e52fea2/experiments/cm-eleven-sector/p881-896) retain all sixteen pairs and five same-matrix estimates; every earlier endpoint and subband conclusion remains intact.

On $897\le|p|\le912$, the weakest matching endpoint is the interior carrier $p=910$, $5510601762877/512000000000$. One complete crossing debit gives $70858636364167/10752000000000>659/100$, with strict margin $2956364167/10752000000000$. This conclusion uses this band's complete chord residue rows and staged integer square roots; it cannot be inferred from the preceding band's Gamma growth. The [original sources, receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/04fc2ed8192362bb0bbab5e6b7945fff098d312b/experiments/cm-eleven-sector/p897-912) retain all sixteen endpoint pairs; every earlier endpoint, the existing scope of all five norm estimates and every subband conclusion remain intact.

On $913\le|p|\le928$, the weakest matching endpoint is at boundary carrier $p=913$, $22983590954371/2048000000000$. One complete crossing debit gives $303199407416791/43008000000000>7$, with strict margin $2143407416791/43008000000000$. The [endpoint table](appendix-b-cm-endpoints.md) retains all sixteen exact pairs. This sharper sufficient certificate uses the weighted supplier above; Gamma growth alone neither determines its minimum nor makes band floors monotone. Every earlier endpoint and band conclusion remains intact.

On $929\le|p|\le944$, the weakest matching endpoint is at interior carrier $p=932$, $12001709979789/1024000000000$. Subtracting the complete crossing loss once gives $162307908263069/21504000000000>15/2$, with strict margin $1027908263069/21504000000000$. This improvement uses exact weight updates on the same matrices, rather than Gamma growth alone. The [endpoint table](appendix-b-cm-endpoints.md) preserves all sixteen exact pairs; every earlier endpoint and subband conclusion remains intact.

On $945\le|p|\le960$, the weakest matching endpoint is at interior carrier $p=952$, $193286081171/16000000000$. Subtracting the complete crossing loss once gives $42512122945331/5376000000000>79/10$, with strict margin $41722945331/5376000000000$. This is a two-update certificate on the same matrices; Gamma growth does not make the minimizing arithmetic carrier or historical subband floors monotone. The [endpoint table](appendix-b-cm-endpoints.md) preserves all sixteen exact pairs and every preceding result.

On $961\le|p|\le976$, the weakest matching endpoint is at boundary carrier $p=961$, $5538235869091/512000000000$. Subtracting the complete crossing loss once gives $71438952594661/10752000000000>33/5$, with strict margin $475752594661/10752000000000$. The earlier weighted floor $>79/10$ on $945\le|p|\le960$ remains intact; Gamma growth does not make certificate floors monotone. The [endpoint table](appendix-b-cm-endpoints.md) retains all sixteen new pairs and every earlier endpoint. On $977\le|p|\le992$, the weakest matching endpoint is at boundary carrier $p=992$, $5459631827467/512000000000$; one debit gives $69788267720557/10752000000000>649/100$, with strict margin $7787720557/10752000000000$. See the [endpoint appendix](appendix-b-cm-endpoints.md) for the weak target equivalence and all sixteen pairs.

On $993\le|p|\le1008$, the minimum is at interior carrier $p=995$, with matching endpoint $22061022058983/2048000000000$ and complete mixed floor $283825460613643/43008000000000>659/100$. The strict margin is $402740613643/43008000000000$. The [endpoint appendix](appendix-b-cm-endpoints.md) retains every new pair and original unweighted target receipt, alongside the stronger historical $>79/10$ band and the prefix $>17/20$. On $1009\le|p|\le1024$, interior carrier $p=1016$ gives the minimum matching endpoint $21253007301251/2048000000000$; one debit gives $266857150701271/43008000000000>31/5$, with strict margin $207550701271/43008000000000$. The same appendix retains all sixteen original pairs and the direct rational target proof; historical floors are not monotone in Gamma growth. For $1025\le|p|\le1040$, interior carrier $p=1039$ gives the minimum matching endpoint $884241757237/81920000000$ and, after one debit, $11390836796977/1720320000000>331/50$. These individual endpoints are stronger than the common envelope, while the complete prefix retains $>17/20$; all endpoints, row receipts and complete Gamma tails appear in the same appendix.

On $1073\le|p|\le1088$, all original unweighted target tests pass. The minimum is $p=1080$, with original mixed floor $282796523440057/43008000000000>657/100$. Applying the unified weighted paired gate gives $77599876465483/10752000000000>36/5$ after the same one crossing debit, an exact gain of $672987/1048576$. The [endpoint appendix](appendix-b-cm-endpoints.md) preserves all sixteen original pairs, both fixed paired witnesses, the complete proof and strict comparison-matrix reductions. Native weights are supplied before the same fourth-power pass; all original rows, full Gamma tails and integer guards remain. This is manual analysis, without a new Lean theorem or independent complete numerical replay.

On $1089\le|p|\le1104$, the original unweighted band is weakest at $p=1093$, giving $145436155419263/21504000000000>169/25$ after one debit. The weighted paired minimum moves to $p=1102$, giving $154035303691019/21504000000000>179/25$; the separately minimized exact gain is $102370812759/256000000000$. The preceding $>36/5$ remains; Gamma growth does not imply monotone certificate floors. The [endpoint appendix](appendix-b-cm-endpoints.md) retains all original endpoints and both paired witnesses, and gives the weak PSD criterion including singular boundaries; strict feasibility still requires positive definiteness. These are manual derivations, retaining all complete suppliers, cross-block couplings and form-domain obligations.

The final row takes $I=\{2,\ldots,1104\}$, comprising 2206 signed carriers, and proves positivity of the complete mixed form on dimension $12424192$, with strict margin $849438161/8601600000000$ above $17/20$. Orthogonal compression cannot increase the complete crossing-error operator norm, so subtract $\varepsilon_{11}/2+\eta_{11}$ only once. Each $16$-positive-carrier subband has dimension $180224$. Adding $p=\pm1$ leaves the unit carriers as the smallest matching lower bound, so the entire $12435456$-dimensional band $1\le|p|\le1104$ retains the preceding $-4/25$ floor. This still proves neither positivity of the enlarged band nor a negative witness.

The lowest carrier satisfies $L_1/2-C_1-149240179/125000000=5785096809621/2048000000000>14/5$, and all 1103 blocks in the table exceed the same target. Thus, on the exact weighted Gamma form domain, the carrier union $\mathcal P:=\{p:1\le|p|\le1104\}\cup\{p:|p|\ge150000\}$ admits the same complete crossing budget and the preceding common floor strictly above $-3$, retaining all coupling between low and high carriers.

$$
\mathcal D_{\mathcal P}=\left\{(c_p)_{p\in\mathcal P}:c_p\in\mathbb C^{5632},\quad\sum_{p\in\mathcal P}\tau_0(|p|T)\|c_p\|^2<\infty\right\}.
$$

The uniform two-sided Gamma comparison above, using the same finite positive index set $J$ on both sides, identifies this weighted diagonal domain with the full Gamma form domain by monotone convergence. The equivalent form topology makes finite carrier sums a core; bare $L^2$ convergence is insufficient. Let $m$ be a common lower bound for the chosen matching endpoints. For a nonzero family, fix $c_{p_0}\ne0$ and its actual surrogate-diagonal energy margin $g_0>0$ above $m\|c_{p_0}\|^2$. Every finite truncation containing $p_0$ has complete mixed energy at least $(m-\ell_{11})\|c_F\|^2+g_0$. Form convergence preserves this fixed margin even if the crossing estimate attains equality; no uniform positive margin over all carriers is needed.

For the corresponding floor on the entire eleven-sector space, a sufficient remaining obligation is to certify every complete matching block with $1105\le p\le149999$ by proving $L_p/2-\|V^{pp}\|>149240179/125000000$. These $148895$ positive blocks remain unresolved. Nine-sector certificates cannot replace these enlarged blocks. The other $1013$ phase sectors, the full continuous tail and the finite-rank-corrected $17/2$ Schur gap remain unresolved. These finite-band results are manual integer-certificate arguments, not Lean verification.

All results above are manual derivations (`ARGUED`). The reference baseline remains the $76{,}149$-line compact Dirichlet GRH proof (November 25, 2026) and the [Brox and Rubinstein simplifications](ch03-riemann-zeros-fejer-and-landau.md#sec-ou-3-1-1-rallis-bridge). Classical RH and Dirichlet GRH have existing frozen Lean proofs; general Dedekind, Hecke and Artin GRH, zero simplicity and an independent complete human-readable proof retain their separate outstanding obligations.
