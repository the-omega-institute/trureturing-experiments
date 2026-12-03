# Massive-vector contribution to the weak fundamental mass in the cubic locking model

For each of the six original Riemann zeros `11485–11490`, the $SU(5)\times SU(10)$ locking model gives
$$
0.436058866170 < \frac{\Delta_V m_{h,W}^2(\mu=v)}{v^2} < 0.436058866172 .
$$
Here $m_{h,W}^2$ denotes the coefficient of the weak scalar doublet norm in the potential, and $v$ is the locking scale. The result is the spin-one term in the Landau-gauge $\overline{\mathrm{MS}}$ one-loop potential at the fixed locking background. Its derivative with respect to $\log\mu$, divided by $v^2$, is exactly $-27g_5^4/(10\pi^2)$ at fixed tree parameters. The derivation is a written calculation with exact group checks and directed numerical enclosures. [Fixed locking action and normalization][locking] · [Fixed spectrum with the fundamental][spectrum] · [Replay](replay.py)

## Tree mass and vector response

Use $C\oplus W=\mathbb C^5$, with $\dim C=3$ and $\dim W=2$. Let $P$ project onto $\wedge^2 C$, $Q=I-P$, and take the locked matrices $X=vP, Y=vQ$. The five potential coefficients are $1,1,1,1,v^{-2}$. The source-space matrix $T$ is defined by
$$
\langle u,Tw\rangle=\sum_k\langle X(u\wedge e_k),X(w\wedge e_k)\rangle .
$$
At the lock $T=2v^2\Pi_C$. The published portal $h^\dagger T h/2$, with $h\sim(5,1)_2$, thus gives $m_{h,C}^2=v^2$ and $m_{h,W}^2=0$ at tree level. The subscript $2$ labels the external discrete charge. The continuous $U(1)$ in the locked group comes from the embedded hypercharge. [Published action and matching][locking] · [Higgs and hypercharge assignments][bridge]

Use Hermitian generators $t^a$ with $\operatorname{tr}_5(t^at^b)=\delta^{ab}/2$ and the same fundamental-trace normalization in the target. For $h=\sqrt{x}\,e_w$, where $e_w\in W$ is a unit vector, the canonical $|D_\mu h|^2$ adds
$$
xg_5^2\sum_{ab}A^a_\mu A^{b\mu}\,e_w^\dagger t^at^b e_w
=\tfrac{x}{2}\sum_{ab}A^a_\mu A^{b\mu}
          g_5^2 e_w^\dagger\{t^a,t^b\}e_w .
$$
Thus the derivative $\mathcal D=\partial_x M_V^2$ has entries $g_5^2 e_w^\dagger\{t^a,t^b\}e_w$ in the source block and zero in the mixed and target blocks. The factor of $1/2$ multiplying the vector mass matrix also occurs in the published $X,Y$ Hessian. For example, the target term is $v^2g_{10}^2\operatorname{tr}_{10}(b^2)=v^2g_{10}^2\sum_j(b^j)^2/2$. The differential $L=d(\wedge^2)$ has $\operatorname{tr}_{10}[(La)^2]=3\operatorname{tr}_5(a^2)$. These checks give the target and source diagonal mass entries $v^2g_{10}^2$ and $3v^2g_5^2$ in the very same convention. [Published mass quadratic form][vectors]

Write $A=3g_5^2$, $B=g_{10}^2$, $S=A+B$, and $D=\sqrt{(A-B)^2+4g_5^2g_{10}^2}$. Use the generator metric $2\operatorname{tr}$. On the unbroken source algebra $\mathfrak h=\mathfrak{s}(\mathfrak u(3)\oplus\mathfrak u(2))$, the map $La\mapsto PLaP+QLaQ$ retains the entire exterior-square image. On a color–weak matrix unit, $L$ gives three spectator terms of unit norm in the exterior-square basis. Two cross the $P,Q$ blocks and one stays inside $Q$. The surviving terms of distinct matrix units are orthogonal to each other and to $L\mathfrak h$. With an orthonormal target image paired to each source generator, the dimensionless Hessian blocks are
$$
B_s=\begin{pmatrix}A&-s g_5 g_{10}\\-s g_5 g_{10}&B\end{pmatrix},
\quad s=\sqrt3\text{ on }\mathfrak h,\quad s=1\text{ on its complement }\mathfrak m.
$$
The two source spaces both have dimension 12 and the unused target space has dimension $99-24=75$. For $s=\sqrt3$, the heavy projector is $B_{\sqrt3}/S$. For $s=1$, the upper projector is $(B_1-\lambda_-I)/D$ and the lower projector is its complement. The source diagonal entries are as follows. Here $\lambda=M^2/v^2$, and $p$ is the squared length of the source projection for any one normalized mode in that block.

| Block | Real multiplicity | $\lambda$ | $p$ |
| --- | ---: | ---: | ---: |
| Axial in $\mathfrak h$ | 12 | $S$ | $p_H=A/S$ |
| Upper in $\mathfrak m$ | 12 | $\lambda_+=(S+D)/2$ | $p_+=[1+(A-B)/D]/2$ |
| Lower in $\mathfrak m$ | 12 | $\lambda_-=(S-D)/2$ | $p_-=[1-(A-B)/D]/2$ |
| Pure target | 75 | $B$ | 0 |
| Massless in $\mathfrak h$ | 12 | 0 | $B/S$ |

For positive $g_5,g_{10}$, $0<\lambda_-<B<\lambda_+<S$. This follows from the mixed determinant $2g_5^2g_{10}^2$, the negative characteristic polynomial at $B$, and the sum $S$ of the two positive roots.

The total source contraction on a space of generators is the expectation of $2\sum_a(t^a)^2$. On $\mathfrak h$ the color contribution vanishes on $W$. The weak contribution is $2(3/4)=3/2$. The normalized abelian generator is $\operatorname{diag}(-2,-2,-2,3,3)/\sqrt{60}$, giving $2(3/\sqrt{60})^2=3/10$. Hence the contraction is $c_h=9/5$. On $\mathfrak m$ the real and imaginary generators of each color–weak pair have squares $(E_{ii}+E_{jj})/4$ apiece. Multiplying the sum by 2 gives the weak projector for that pair's weak coordinate. Summing over the three colors gives $c_m=3$ on $W$. The total $24/5$ agrees with $2C_F(SU(5))$. These contractions already sum over the 12 generators of their respective spaces. The quotient $B/S$ in the massless source projector also gives $g_5^2 B/S=g_{\rm low}^2$, as required by the tree matching. [Published group calculation and matching][vectors] · [Exact checks](replay.py)

## One-loop coefficient and scale

Put $r=\mu/v$ and $f(z)=z^2(\log(z/\mu^2)-5/6)$, continuously extended with $f(0)=0$. Differentiation of the spectral trace gives $\partial_x\operatorname{tr} f(M_V^2)=\operatorname{tr}[f'(M_V^2)\mathcal D]$, also on repeated eigenspaces. It follows by summing the first-order shifts from the restriction of $mathcal D$ to each eigenspace. Here $f'(z)=2z(\log(z/\mu^2)-1/3)$ for $z>0$, and $f'(0)=0$. The massless block therefore contributes zero at order $x$, even though some of its masses respond to $h$. The pure target block vanishes at this order because its source projection is zero. The three spin-one polarizations give $V_V^{(1)}=3\operatorname{tr} f(M_V^2)/(64\pi^2)$ in Landau gauge. [Landau-gauge effective potential][martin]

$$
\begin{aligned}
\frac{\Delta_V m_{h,W}^2(\mu)}{v^2}
 &=\frac{3g_5^2}{32\pi^2}
 \big[c_h p_H S\,\ell(S)+c_m p_+\lambda_+\,\ell(\lambda_+)
                          +c_m p_-\lambda_-\,\ell(\lambda_-)\big],\\
\ell(\lambda)&=\log(\lambda/r^2)-1/3 .
\end{aligned}
$$

The combinations $p_HS=A$ and $p_+\lambda_++p_-\lambda_-=A$ are the source diagonal entries of the two Hessian blocks reconstructed from their eigenprojectors. Thus
$$
\sum_{M_a^2>0} M_a^2\langle a|\mathcal D|a\rangle
  =v^2g_5^2(c_h+c_m)A=\frac{72}{5}g_5^4v^2 .
$$
In particular the finite threshold depends on both gauge couplings in general. Its explicit $\log\mu$ derivative is independent of $g_{10}$. The dependence on the zero and the cubic shell response is through the previously specified $v,g_5,g_{10}$. The bridge Yukawa couplings, the scalar potential coefficients and any additional scalar portal have no explicit role in this derivative of the vector determinant at fixed $X,Y$. For any positive $g_5,g_{10}$, the coefficient has one zero as a function of $r>0$. Positivity of the first moment makes it strictly decreasing in $\log r$. At one loop this gives
$$
\Delta_V m_{h,W}^2(\mu)=\Delta_V m_{h,W}^2(v)
                 -\frac{27g_5^4}{10\pi^2} v^2\log(\mu/v),
\quad
\frac{\mu_0}{v}=\exp\!\left(\frac{\Delta_V m_{h,W}^2(v)/v^2}{27g_5^4/(10\pi^2)}\right).
$$
Implicit running of the tree inputs in this one-loop term contributes beyond the order of this derivative.

## Six original zeros

For $\rho=1/2+i\gamma_n$, the pin uses $u=1-[2(\gamma_n^2+1/4)]^{-1}$, the 19-site shell's fixed cubic response $\epsilon=E_3(u)$, and the original central gauge inputs at 1 TeV. The original equal-coupling benchmark gives $g_5=g_{10}=2g_{\rm low}\simeq1.239280459242$ and $760578745020976<v/\mathrm{GeV}<760578745020977$ for all six indices. The replay evaluates each $\gamma_n$ and the rational response separately. It uses the original one-loop matching parameters without a new fit. The coupled light-flow update evaluates a gauge-matching residual at the same inputs and keeps the original high-side benchmark. [Cubic response and six indices][cubic] · [Magnetic-shell threshold test][bridge] · [Coupled light-flow update][light]

| Quantity across all six samples | Strict enclosure |
| --- | ---: |
| Axial contribution at $\mu=v$, divided by $v^2$ | $(0.179307564984,0.179307564987)$ |
| Upper mixed contribution at $\mu=v$, divided by $v^2$ | $(0.259283075751,0.259283075754)$ |
| Lower mixed contribution at $\mu=v$, divided by $v^2$ | $(-0.002531774568,-0.002531774565)$ |
| $\Delta_V m_{h,W}^2(v/2)/v^2$ | $(0.883326927774,0.883326927777)$ |
| $\Delta_V m_{h,W}^2(v)/v^2$ | $(0.436058866170,0.436058866172)$ |
| $\Delta_V m_{h,W}^2(2v)/v^2$ | $(-0.011209195434,-0.011209195432)$ |
| $27g_5^4/(10\pi^2)$ | $(0.645271414423,0.645271414426)$ |
| $\mu_0/v$ | $(1.965557446320,1.965557446323)$ |
| $\Delta_V m_{h,W}^2(v)/\mathrm{GeV}^2$ | $(2.52251344840,2.52251344842)\times10^{29}$ |

For scale only, $m_H=125.25\,\mathrm{GeV}$ would give $|m^2|=m_H^2/2\simeq7.84\times10^3\,\mathrm{GeV}^2$ in an electroweak tree potential $m^2 H^\dagger H+\lambda(H^\dagger H)^2$. The vector term at $\mu=v$ is about $3.2\times10^{25}$ times that reference magnitude at the two stated scales. The reference uses the tree relation at the electroweak scale.

## Matching and scope

In the sign convention $V\supset +m^2 H^\dagger H$, the zero-momentum matching includes $m^2_{\rm low}=m^2_{\rm full,W}+\Delta_V m_{h,W}^2+\cdots$, where $m^2_{\rm full,W}$ is the renormalized full-theory weak coefficient at the lock. The heavy logarithm requires the corresponding positive contribution $+27g_5^4v^2/(10\pi^2)$ to the high-side minus low-side running of the coefficient at fixed background. The gauge-invariant full-theory potential admits $h^\dagger h$ and scalar portals. The projected coefficient of their counterterms at the locking background must absorb the corresponding ultraviolet divergence. A matching boundary condition for the finite coefficient remains necessary. At $\mu=v$, a small matched coefficient requires the high-side coefficient and remaining thresholds together to offset the positive term displayed in the table. Changing $\mu$ also changes the running coefficients. Choosing $\mu_0$ merely zeros the contribution assigned to the vector determinant there.

The fixed portal is quadratic in $X(e_w\wedge e_k)$ for a weak background, and all these vectors vanish at the lock. Its derivative with respect to $X$ at order $x$ is therefore zero at this point. Its second derivatives with respect to scalar fluctuations can still change the scalar Hessian. Terms linear in both a color component of $h$ and a fluctuation of $X$ can occur at order $\sqrt{x}$ through the color–weak entries of $T$. The one-loop scalar threshold calculation must account for this mixing in the scalar Hessian. The full matching also needs the permitted scalar and Yukawa contributions, a renormalized vacuum and tadpole prescription, field normalization, and low-energy evolution. A physical Higgs pole requires the full momentum-dependent two-point function about the renormalized electroweak vacuum with a consistent tadpole and gauge prescription. The sign in the table refers to the running potential coefficient's vector part at its specified $\mu$.

This is a gauge-sector result for the Higgs matching part of Question 1. The common microscopic action still needs to supply the renormalized weak mass, quartic and electroweak vacuum, as well as the heavy thresholds and full two-loop gauge matching. The interacting chiral index and three-family count, the flavor and proton selection dynamics, and the spin-two continuum and vacuum energy remain separate requirements for Questions 2–4 of the same action. [Original four questions][questions]

## Replay

Run `python3 -B replay.py` with Python 3.12, SymPy 1.14 and python-flint 0.9. The replay downloads five fixed source files, verifies their SHA-256 digests and reruns the normalized generator, spectral projector and directed interval checks. Pass `--pins DIRECTORY` to supply those same files offline. The six indexed zero enclosures use Arb's `acb.zeta_zero`. The intervals cover arithmetic error in the prescribed one-loop calculation.

[locking]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#%E4%BF%9D%E7%95%99%E5%A3%B3%E4%B8%89%E9%87%8D%E7%9B%B8%E4%BD%8D%E7%9A%84%E8%89%B2%E5%BC%B1%E7%9C%9F%E7%A9%BA%E4%B8%8E%E5%85%AD%E6%AC%A1%E5%8A%BF
[vectors]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#%E4%BF%9D%E7%95%99%E4%B8%89%E9%87%8D%E7%9B%B8%E4%BD%8D%E7%9A%84%E7%9C%9F%E7%A9%BA%E4%B8%AD%E7%9A%84%E9%87%8D%E8%A7%84%E8%8C%83%E7%8E%BB%E8%89%B2%E5%AD%90
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[bridge]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[light]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py
[martin]: https://arxiv.org/abs/hep-ph/0111209
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/README.md#sec-ou-0-1
