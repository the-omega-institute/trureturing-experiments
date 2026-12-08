# Joint trace and field covariance from the full pressure square

On the flat aligned expanding marked radiation slice, the centered vacuum column of the complete original quadratic for the unit spatial test has squared norm growing faster than \(R^{31}\) if the trace coordinate profile is almost surely absolutely Fourier summable with the three-derivative weight and the summed complementary variances in each adapted Fourier block are \(O(\langle k\rangle^{21/2})\). Allow arbitrary joint and cross-mode covariance in a centered regular quasifree state. Use the material spatial gauge \(Z_{\rm mat}=x\), the regular ADM Legendre chart with \(c_{13}=0\) and finitely many field species, and \(\hbar>0\). The background tilt, mediator covectors and their momenta vanish, the spatial metric is the flat \(\gamma_0=\ell^2 I\), and \(K_{ij}=h\gamma_{0,ij}\) with \(h>0\). Take the real canonical Fourier coordinates of the adapted chart, including both sine and cosine components. The high sector uses all modes outside one fixed finite radius, and the upper cutoff is radial. The constant test makes this quadratic Taylor row block diagonal in Fourier space. The covariance can have entries between distinct blocks. [Regular ADM chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Adapted canonical chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2031) · [Original quadratic coefficient](https://github.com/the-omega-institute/trureturing-experiments/pull/2103) · [Joint GNS comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/2114) · [Research issue #2115](https://github.com/the-omega-institute/trureturing-experiments/issues/2115)

## Positive terms of the density root

Let \(V_\gamma=\sqrt{\det\gamma}\), let \(m(D,V_\gamma)=C_{\rm mat}D^{1+w}V_\gamma^{-w}\) with \(w=1/3\), and write \(m_0=m(D_0,V_{\gamma,0})>0\). Denote the linearized other-sector momentum density by \(\mathcal C_i=\delta C_i^{\rm other}\), and \(S=\gamma^{ij}C_i^{\rm other}C_j^{\rm other}\). At material rest \(C^{\rm other}=0\), so \(\delta S=0\) and \(S_2=|\mathcal C|_{\gamma_0}^2\) for Taylor coefficients defined by \(x(\varepsilon)=x_0+\varepsilon x_1+\varepsilon^2 x_2+\cdots\). The pressure Legendre transform is smooth in \(S\) there and satisfies
\[
\mathcal E(D,S,V_\gamma)=m(D,V_\gamma)+
 \frac{S}{2(1+w)m(D,V_\gamma)}+O(S^2).
\]
Write \(h_D=\mathcal E_D|_0=(1+w)m_0/D_0\), \(h_{DD}=\mathcal E_{DD}|_0=w(1+w)m_0/D_0^2>0\), and \(h_{DV}=\mathcal E_{DV_\gamma}|_0\). The adapted trace coordinate and momentum are \(Q=\gamma_0^{ij}\delta\gamma_{ij}/3\) and \(P=\delta D_*/\kappa\) with \(\kappa=-2h/h_D\). In particular \(V_1/V_{\gamma,0}=3Q/2\) and \(D_1=\kappa P\). Evaluate the second Taylor coefficient on affine perturbations in the fixed adapted chart. Expanding \(\mathcal H_{\rm other}+\mathcal E(D_*,S,V_\gamma)=0\) and using \(-1/(\kappa h_D)=1/(2h)\) gives
\[
 F_2=\frac{D_2}{\kappa}
  =\frac{\mathcal H_{{\rm other},2}+m_2}{2h}
     +s\,|\mathcal C|_{\gamma_0}^2+\alpha P^2+\rho PQ,
\qquad
 s=\frac{1}{4h(1+w)m_0}>0,\quad
 \alpha=\frac{h_{DD}\kappa^2}{4h}
        =\frac{wh}{(1+w)m_0}>0 .
\]
Here \(m_2\) is the second coefficient of \(m(D_0,V_\gamma)\) and is algebraic in the metric perturbation. Also \(\rho=3h_{DV}V_{\gamma,0}\kappa/(4h)\) is constant. The sign of \(\alpha\) uses the root normalization by the negative \(\kappa\). For radiation the coefficient is \(\alpha=h/(4m_0)\). The \(P^2\) contribution of the old trace Hamiltonian alone is \(-h/(2m_0)\) when \(Q\) and the adapted complement are zero. Keeping both pressure contributions then recovers \( |\nabla P|_{\gamma_0}^2/(12hm_0)-hP^2/(4m_0)\) on that restriction. [Pressure root](https://github.com/the-omega-institute/trureturing-experiments/pull/2007) · [Trace normalization and signs](https://github.com/the-omega-institute/trureturing-experiments/pull/2103)

## The old trace momentum in the linearized momentum row

Use \(T=\gamma_{0,ij}\delta\pi^{ij}_\gamma\) for the old trace momentum perturbation and \(Z\) for the adapted complementary canonical fields. The other-sector spatial generator is the canonical action of spatial Lie derivatives on the metric and on the other spatial fields. Its metric term has the coordinate density
\[
 C_i^{\rm metric}=\pi^{ab}_\gamma\partial_i\gamma_{ab}
                   -2\partial_j(\pi^{ja}_\gamma\gamma_{ia}).
\]
Every nonmetric moment map term starts at quadratic order because its configuration and momentum vanish at the background. The metric and its background momentum are spatially constant. Consequently
\[
 \mathcal C_i=-2\gamma_{0,ia}\partial_j\delta\pi^{ja}_\gamma
   +\pi_{\gamma,0}^{ab}\partial_i\delta\gamma_{ab}
   -2\pi_{\gamma,0}^{ja}\partial_j\delta\gamma_{ia}.
\]
The trace part of the first term is exactly \(-2\partial_iT/3\). In a real nonzero Fourier block this gives a map \(M_k\) from the real trace pair of sine and cosine labels to the longitudinal momentum density. With the \(\gamma_0^{-1}\) norm in the target, \(M_k^*M_k=(4/9)|k|_{\gamma_0}^2 I\). Its real Moore–Penrose left inverse \(M_k^+=(M_k^*M_k)^{-1}M_k^*\) has norm \(O(|k|^{-1})\). [Spatial gauge and canonical momentum generator](https://github.com/the-omega-institute/trureturing-experiments/pull/2003) · [Trace restriction of the spatial row](https://github.com/the-omega-institute/trureturing-experiments/pull/2103)

The derivative orders of the inverse adaptation can be checked directly before using this left inverse. In the shifted-velocity ADM Hamiltonian of #2027 the Einstein spatial curvature is the only term with second spatial jets. It depends only on \(\gamma\). The pointwise Legendre transform \(\mathcal H_0\) uses configuration first jets and undifferentiated momenta. Smooth inversion of the regular finite velocity Hessian preserves these jet variables. Its quadratic Taylor expansion has at most two first jets in each product. The lapse term \(\partial_i(\Gamma p_a^i+\sum_X c_X^{\rm normal} p_{b_X}^i)\) is linear plus terms of degree at least three at this background, since \(\Gamma-1=O(a^2)\) and \(c_X^{\rm normal}=O(a b_X)\). For the unit test its spatial integral also vanishes. Its linear density \(\partial_i p_a^i\) must still be retained in the local linear row defining \(P\). The derivative with respect to the metric momentum there is \(2h\gamma_{0,ij}\) and has zero trace-free part. The pressure energy at rest has zero first derivative in the material momentum. Therefore the linear map from the old to the adapted complementary fields leaves the metric and mediator configurations unchanged. It shifts the old æther configuration by at most one derivative of \(Q\), and all old complementary momenta by at most two derivatives of \(Q\). These bounds follow by taking the canonical brackets with the linear row. The old trace momentum has the form \(T=P-L_Q Q-R(Z)\), with \(L_Q\) and \(R\) of order at most two. The possible composed shift in \(R\) cancels because \(L_Q\) is self-adjoint and the linear scalar rows commute, so their complementary linear parts \(R_j\) commute. [Lapse-linear Legendre Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Adapted linear row](https://github.com/the-omega-institute/trureturing-experiments/pull/2031)

For the present estimate solve through the momentum density for \(T\) itself. The formula for \(\mathcal C_i\) uses only first jets of metric coordinates and momenta. The unchanged old metric configuration is algebraic in \(Q,Z\), and the old trace-free metric momentum uses \(Z\) and a shift of order at most two in \(Q\). Thus
\[
 \mathcal C_k=M_k T_k+D_k^Z Z_k+D_k^Q Q_k,\qquad
 \|D_k^Z\|=O(r),\quad \|D_k^Q\|=O(r^3),
 \qquad r=\langle k\rangle .
\]
In particular \(T_k=M_k^+\mathcal C_k+O(1)Z_k+O(r^2)Q_k\) at high modes. This identity only rewrites the quadratic form, so the original adapted commutation relations stay in force. After the substitution each old momentum carries \(Z\) at order zero and \(Q\) at order at most two. Each configuration first jet carries \(Z\) at order at most one and \(Q\) at order at most two. Only \(T\) carries \(\mathcal C\), at order \(-1\). The curvature contribution is quadratic in metric perturbations with a total of two derivatives. In particular it obeys the derivative bounds below.

The coefficient of the pure old trace momentum square in \(\mathcal H_{{\rm other},2}/(2h)\) is \(-h/(2m_0)\), as seen by varying that momentum alone in the fixed spatial metric. Thus, after the substitution for \(T\), all quadratic terms with two \(\mathcal C\) legs can be combined with the original pressure square as \(\mathcal C_k^{\mathsf T}S_k\mathcal C_k\), where the real matrices \(S_k=sI-(h/(2m_0))(M_k^+)^*M_k^+\) are written using the \(\gamma_0^{-1}\) inner product on \(\mathcal C_k\). They are uniformly bounded and uniformly positive for sufficiently large \(r\). The remaining terms in \((\mathcal H_{{\rm other},2}+m_2)/(2h)\) have the following maximum orders in \(r\).

| Legs | \(\mathcal C Z\) | \(\mathcal C Q\) | \(ZZ\) | \(ZQ\) | \(QQ\) |
|---|---:|---:|---:|---:|---:|
| Order | 0 | 1 | 2 | 3 | 4 |

Indeed, a trace momentum leg carries at most one derivative on the other leg in the pointwise Legendre part. After substitution that other leg has \(Z\) degree at most one and \(Q\) degree at most two. Without trace momentum a product has at most the sum of the orders of two old momenta or two configuration first jets. Metric curvature only contributes to \(ZZ,ZQ,QQ\), with degree at most two. The root term \(\rho P Q\) remains algebraic. This shows why keeping the full pressure square and the positive root \(P^2\) term improves the covariance bound.

## The leading tensor and its complex Gram matrix

Let \(q_j=Q_j\Omega\), \(\sigma_j=\|q_j\|\), and \(d_j=\langle k_j\rangle^3\sigma_j\). For the trace coordinate marginal, the Gaussian absolute sum condition implies \(\sum_j d_j<\infty\). For a finite partial sum \(X_n\) of the weighted absolute coordinates, its first moment is \(\sqrt{2/\pi}\sum_{j\le n}d_j\) and its second moment is at most \((\sum_{j\le n}d_j)^2\). If the width sum diverged, the Paley–Zygmund bound on \(X_n\ge \mathbb E X_n/2\) would give probability at least \(1/(2\pi)\) of an infinite coordinate sum. Define \(\delta_R=\sum_{R/2<|k_j|\le R}d_j\) for the final annulus. It tends to zero, and the number of real trace oscillators in that annulus is comparable to \(R^3\). [Quasifree trace bound](https://github.com/the-omega-institute/trureturing-experiments/pull/2112)

For large modes in the cutoff take all one-particle columns \(v_\nu\) of the real fields \(S_k^{1/2}\mathcal C_k\) and \(\sqrt\alpha P_k\), and set \(L_R^2=\sum_\nu\|v_\nu\|^2\). Here the linear canonical fields act on the cyclic Gaussian vector \(\Omega\), and the one-particle space is the complex span of their linear field vectors. In each block \([Q_{k,j},(M_k^+\mathcal C_k)_j]=i\hbar\) because \(\mathcal C_k=M_k P_k+\text{terms in }Q_k,Z_k\) in the adapted chart. The canonical two-point bound and \(\|M_k^+\|=O(r^{-1})\) imply
\[
 \sum_\nu\|v_{\nu,k}\|^2\ge c r^2\sum_{j\ {\rm in\ block}}\sigma_j^{-2}.
\]
On the final annulus the right side is bounded below by a constant times \(R^8\sum d_j^{-2}\), summing over its real oscillators. Thus Jensen's inequality gives \(L_R\ge cR^{17/2}/\delta_R\).

Write \(G_{\nu\mu}=\langle v_\nu,v_\mu\rangle\) and \(Y_R=\sum_\nu v_\nu\otimes v_\nu\). The tensor norm is
\[
 \|Y_R\|^2=\sum_{\nu,\mu}G_{\nu\mu}^{\,2}
          =\|\operatorname{Re}G\|_{\mathrm{HS}}^2
             -\|\operatorname{Im}G\|_{\mathrm{HS}}^2.
\]
The imaginary cross term cancels because the real part is symmetric and the imaginary part is antisymmetric. The real part is positive semidefinite as a real matrix. Its trace is \(L_R^2\), so its squared Hilbert–Schmidt norm is at least \(L_R^4/N_R\) for \(N_R=O(R^3)\) total leading columns. The imaginary part is state independent, fixed by the CCR. The linearized \(\mathcal C\) rows commute because the old spatial generator is an exact canonical momentum map with zero value at the background. The \(P\) rows commute as well. The cross bracket of \(P\) with \(\mathcal C\) has a direct expression. In the convention \(\{q,C^{\rm other}[b]\}=\mathcal L_bq\), the old other-sector Hamiltonian density transforms as a weight-one density. Its background value is \(-m_0\), so its linearization contributes \(-m_0\int f\operatorname{div}b\) to the smeared cross bracket. The material energy at fixed \(D_0\) contributes \(-w m_0\int f\operatorname{div}b\) because its first variation is \(-w m_0\delta\log V_\gamma\), with \(\delta S=0\). Since \(P=\delta H_{\rm red}^{D_0}/(2h)\), the two resulting linear brackets are
\[
 \{P[f],\mathcal C[b]\}=-\frac{(1+w)m_0}{2h}\int f\operatorname{div}b,
 \qquad
 \{Q[f],\mathcal C[b]\}=\frac23\int f\operatorname{div}b .
\]
The second one also follows by taking the trace of \(\mathcal L_b\gamma_0\). Thus the imaginary entries occur only within each Fourier block and are of order at most one. The weights \(S_k^{1/2}\) and \(\sqrt\alpha\) are uniformly bounded, so \(\|\operatorname{Im}G\|_{\rm HS}^2=O(R^5)\). It follows that for large \(R\)
\[
 \|Y_R\|\ge c\frac{L_R^2}{\sqrt{N_R}},\qquad
 \|Y_R\|^2\ge c'\frac{R^{31}}{\delta_R^4}.
\]
The tensor formula works in the mixed quasifree GNS space, where Wick's identity makes the norm squared of a centered Weyl quadratic equal to twice its symmetric two-tensor norm squared. [Quasifree covariance and Wick identity](https://arxiv.org/pdf/math-ph/0511030#page=39)

## Bounds on the full centered vacuum column

Put \(z_{k,a}=Z_{k,a}\Omega\). Suppose \(\sum_a\|z_{k,a}\|^2=O(r^p)\) for \(0\le p\le21/2\). All fixed low modes contribute a bounded centered vector, since the quadratic for the unit test pairs only within Fourier blocks. The leading matrices \(S_k^{1/2}\) and \(\sqrt\alpha\) can be inverted with uniform bounds on the high sector. Applying the Cauchy–Schwarz inequality to the Hilbert–Schmidt column sums and contracting under symmetrization gives a mixed tensor bound
\[
 C L_R\left[
      1+\left(\sum_{|k|\le R}\sum_a\|z_{k,a}\|^2\right)^{1/2}
      \right]=O(L_R(1+R^{(p+3)/2})).
\]
This covers the \(\mathcal C Z\) term of order zero, the \(\mathcal C Q\) term of order one and the \(P Q\) term of order zero. The \(Q\) columns satisfy \(\sum_k r^2\sum_j\sigma_j^2<\infty\) because \(\sum_j d_j<\infty\). The ratio to \(Y_R\) is \(O(\delta_R R^{(p-11)/2})+o(1)\).

For terms with no \(\mathcal C\) or \(P\) legs, the \(ZZ\) tensor is bounded in norm by \(C\sum_{|k|\le R}r^2\sum_a\|z_{k,a}\|^2=O(R^{p+5})\). The \(ZQ\) tensor is \(O(R^{p/2}\sum_j d_j)\) using its order-three coefficient and the fixed block dimension. The \(QQ\) tensor is bounded by \(C\sum_j \langle k_j\rangle^4\sigma_j^2<\infty\). Their combined ratio to \(Y_R\) is \(O(\delta_R^2 R^{p-21/2})+o(1)\). Both relative bounds tend to zero at \(p=21/2\), including the endpoint. More generally, let \(S_0(R)=\sum_{|k|\le R,a}\|z_{k,a}\|^2\) and \(S_2(R)=\sum_{|k|\le R,a}\langle k\rangle^2\|z_{k,a}\|^2\). The mixed estimate above holds with \(C L_R(1+\sqrt{S_0(R)})\). The terms with no \(\mathcal C\) or \(P\) leg have norm \(O(1+S_2(R))\), using Cauchy–Schwarz for the \(ZQ\) term with weights \(\langle k\rangle\) and \(\langle k\rangle^2\). Thus the pointwise assumption may also be replaced by the two cumulative conditions \(\delta_R^2 S_0(R)=o(R^{14})\) and \(\delta_R^2 S_2(R)=o(R^{31/2})\).

The triangle inequality in the full joint tensor space now gives the claimed divergence. Subtracting a scalar acts only on the cyclic vacuum component. The conclusion concerns the centered vector of the original quadratic for the unit spatial test in this regular aligned radiation chart. Other spatial tests and the nonlinear constraint operators require separate arguments.

## Replay

    python3 -B ch39-pressure-square-vacuum.py

The rational replay checks absorption of the negative old-momentum square, the nonzero cross commutator in the leading columns, and the resulting complex Gram identity in a joint covariance. The continuum bound follows from the displayed estimates.
