# Cycle 13 · §39.10 mathematical analysis

The 256- and 320-bit runs agree on all 316 exact records. All 6,503 Arb ball pairs overlap, and every 320-bit ball is contained in its 256-bit counterpart. [Reproduction and benchmarks](verification.md)

## 1. Curvature and quadratic jets

Use the unweighted squared norm over all ordered tensor indices. In dimension $n\ge 3$, the Weyl, trace-free Ricci and scalar parts are orthogonal, so
$$
\|R-R^{(K)}\|^2=\|W\|^2+\frac{4}{n-2}\|\mathring{\mathrm{Ric}}\|^2
+\frac{2}{n(n-1)}\bigl(\mathrm{Scal}-n(n-1)K\bigr)^2.
$$
The unique minimizing sphere curvature is $K_*=\mathrm{Scal}/[n(n-1)]$. In dimension two the norm is $4(K_G-K)^2$. The rational Gram-matrix certificate checks bases of sizes $1,6,20,50$ in dimensions $2,3,4,5$. For the normal-coordinate quadratic coefficient $J_{ijkl}=-(R_{ikjl}+R_{iljk})/6$, Bianchi gives $R_{ikjl}-R_{iljk}=R_{ijkl}$ and permutations preserve the norm. The parallelogram identity gives $\|J\|^2=\|R\|^2/12$, also for $R-R^{(K)}$.

Cartan's equations give diagonal curvature on the ordered bivectors in each witness. With $a=\lambda^2$ for the Berger sphere and $b=m/r^3$ for Schwarzschild, the coefficients are exact.

| Witness | Sectional curvatures in lexicographic pair order | $K_*$ | Minimum squared defect |
|---|---|---:|---:|
| Berger sphere | $a,a,4-3a$ | $(4-a)/3$ | $128(a-1)^2/3$ |
| Spatial Schwarzschild $(r,\theta,\phi)$ | $b(-1,-1,2)$ | $0$ | $24b^2$ |
| Euclidean Schwarzschild $(\tau,r,\theta,\phi)$ | $b(2,-1,-1,-1,-1,2)$ | $0$ | $48b^2$ |

Euler's normal-curvature formula gives the extrinsic minimax defect $(\kappa_1-\kappa_2)/2$, attained at mean curvature $H=(\kappa_1+\kappa_2)/2$. The angular mean-square defect at comparison curvature $k$ is $(H-k)^2+(\kappa_1-\kappa_2)^2/8$. The unit cylinder therefore has minimax defect $1/2$ and matching radius $2$.

## 2. Cayley quartet and Toeplitz inertia

The images of $1/2\mp\delta+i\gamma$ under $s\mapsto 1-1/s$, together with their conjugates, are $e^{\pm\alpha\pm i\theta}$. For $A=\gamma^2+\delta^2+1/4$, one has $e^{2\alpha}=(A+\delta)/(A-\delta)$ and $\theta=\arg(A-\tfrac12+i\gamma)$. The Toeplitz kernel is $t_{j-k}=4\cosh((j-k)\alpha)\cos((j-k)\theta)$. With $V_{j,z}=z^j$, the exact factorization is $VJV^*$, where $J$ pairs $z$ with $1/\bar z$. For $\gamma>0$, $0<\delta<1/2$ and $N\ge3$, the first four Vandermonde rows give full column rank and the inertia is $(2,2,N-3)$.

For $L=N+1$, set $S_h=\sinh(L\alpha)/\sinh\alpha$, $S_c=\sin(L\theta)/\sin\theta$ and $C+iS=\sinh(L(\alpha+i\theta))/\sinh(\alpha+i\theta)$. Reversal of the coefficient order splits the matrix into even and odd rank-at-most-two blocks. On the two-dimensional spans the eigenvalues are
$$
\lambda_{\sigma,\pm}=(L+\sigma C)\pm\sqrt{(S_h+\sigma S_c)^2-S^2},
\qquad \sigma=+1\ {\rm(even)},\ -1\ {\rm(odd)}.
$$
At $\delta=0$, the two unit roots give $2(L\pm S_c)$ and rank two for $N\ge1$. At $N=2$, the even block for an off-circle Cayley quartet is the difference of two independent rank-one outer products and has a strictly negative eigenvalue $4+(t_2-\sqrt{t_2^2+8t_1^2})/2$. At $(\gamma_1,\delta=1/4)$ it is about $-2.08381\times10^{-8}$, while $N=1$ is positive definite. For the general four-distinct-image criterion, $\{2,1/2,i,-i\}$ has an off-circle pair and strictly positive $N=2$ eigenvalues $(41-\sqrt{881})/8,\ 7/4,\ (41+\sqrt{881})/8$. This realizes sharpness of the general $N\ge3$ threshold. [Quartet spectra](quartet-spectra.csv)

## 3. Prime powers and character energies

Write $G=(\mathbb Z/q\mathbb Z)^\times$, $\varphi=|G|$, $c_k(a)=|\{b\in G:b^k=a\}|$, and $\operatorname{Li}(t)=\operatorname{li}(t)-\operatorname{li}(2)$. The exact finite terms at $k=2,3$ are $\sum_{b^k=a}\theta(X^{1/k};q,b)$ in $\psi-\theta$, and $\frac1k\sum_{b^k=a}\pi(X^{1/k};q,b)$ in $\Pi-\pi$. The sieve checks the cube count independently by cubing prime bases and checks the cube log sum against the residue-preimage sum. It keeps the $k\ge4$ terms in the decomposition.

The coefficients $c_2/\varphi$ and $c_3/\varphi$ are exact rationals. Cubing permutes $G$ for $q=3,4,5,8,12$. For $q=7$, $c_3(1)=c_3(6)=3$ and the other four counts are zero. The certified two-term residuals are
$$
\begin{aligned}
R_3^{\psi-\theta}
 &=\frac{\psi-\theta}{\sqrt X}-\frac{c_2}{\varphi}
   -\frac{c_3}{\varphi}X^{-1/6},\\
R_3^{\Pi-\pi}
 &=\frac{\Pi-\pi}{\operatorname{Li}(\sqrt X)/2}-\frac{c_2}{\varphi}
   -\frac{c_3}{\varphi}\frac{2\operatorname{Li}(X^{1/3})}{3\operatorname{Li}(\sqrt X)}.
\end{aligned}
$$
Under Dirichlet GRH at fixed $q$, the square-term error in the first line is $O_q(X^{-1/4}\log^2 X)$, the cube-term error is $O_q(X^{-1/3}\log^2 X)$, and the $k\ge4$ terms contribute $O(X^{-1/4})$. The finite residuals contain all three effects. [Residue counts and interval data](channel-residues.csv)

Reindexing the Fourier sum by $a=b^2$ gives
$$
\widehat{c_2}(\chi)=\sum_{b\in G}\overline{\chi^2(b)}
=\varphi\,\mathbf 1_{\chi^2=\chi_0}.
$$
The condition $\chi^2=\chi_0$ is tested in exact product-group coordinates. For all 22 characters, both components of the Arb residual enclose zero. The principal coefficient is $\varphi$. The remaining $r_2=c_2(1)-1$ nonzero coefficients are precisely those of the nonprincipal real quadratic characters. For $\widehat F(\chi)=\sum_a F(a)\overline{\chi(a)}$, the directional energy is $\varphi^{-1}\sum_{\chi\ne\chi_0}|\widehat F(\chi)|^2$, and the radial term for center $M$ is $\varphi^{-1}|\widehat F(\chi_0)-M|^2$. The quadratic-bias profile $c_2(a)\sqrt X/\varphi$ therefore has directional energy $r_2X/\varphi$. The measured $\theta$ and $\psi$ energies include the observed character fluctuations. [Energy table](channel-energies.csv) · [QR/QNR gaps](channel-qr-qnr-gaps.csv)
