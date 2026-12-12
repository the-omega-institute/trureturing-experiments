# First-order tensor scattering with a nonzero classical outgoing wave

Take the low-curvature radiation branch with fixed incoming conformal vacuum. Write \(t\) for conformal time, \(a_0(t)=At\), \(A>0\), \(W=\partial_t^2-\Delta\), and \(\kappa=8\pi G_{\mathrm N}\). Assume the external classical mixed TT stress is smooth, real and supported in \([a,b]\times\overline B_R\) with \(0<a<b\), and take zero incoming data before \(a\). A first-order change of this external stress may also have compact time support. The tensor convention is \(g_{ij}=a^2(\delta_{ij}+h_{ij})\), so the classical source is \(2\kappa a^2\Pi\). The net local \(\Box R\) anomaly coefficient is zero and the finite Weyl-squared coefficient is arbitrary and fixed at the subtraction scale. The calculation concerns the first coefficient \(h_1\) of \(h=h_0+\epsilon h_1+\cdots\). [Compact-history calculation](https://github.com/the-omega-institute/trureturing-experiments/blob/517e98774af5bb334c96e7881104873268f0d2e4/experiments/quantum-geometry/radiation-first-order-scattering/README.md#the-first-order-field-after-forcing)

Use the unitary spatial Fourier transform, \(q\in\mathbb R^3\), \(k=|q|\), and a prime for a conformal-time derivative. In formulas at fixed \(q\), a field denotes its spatial transform. For any real \(s\) let
\[
 \|B\|_{\mathcal X_s}=\|B\|_{H^s}+\||D|^{-1}B\|_{H^s},
 \qquad |D|=\sqrt{-\Delta}.
\]
Fix a reference time length \(\ell>0\) and write \(\lambda_t=\log(t/\ell)\). The coefficient of \(\lambda_t\) is independent of \(\ell\).

## Outgoing profiles, frequency envelopes and moment cancellation

Since \(t(W+2t^{-1}\partial_t)h_0=W(th_0)\), the field \(w_0=th_0\) is a free wave after \(b\). Choose \(t_b>b\) with \(f=w_0(t_b)\), \(g=w_0'(t_b)\). Finite wave speed makes \(f,g\) smooth and spatially compact. Transversality implies \(q_i\widehat f_{ij}(q)=q_i\widehat g_{ij}(q)=0\). Differentiating at \(q=0\) gives \(\widehat f(0)=\widehat g(0)=0\). For \(k>0\) define
\[
 A_\sigma(q)=\tfrac12 e^{-\sigma ikt_b}
       \left(\widehat f(q)+\frac{\widehat g(q)}{\sigma i k}\right),
 \qquad H(t,q)=\sum_{\sigma=\pm1}e^{\sigma ikt}A_\sigma(q).
 \tag{1}
\]
Then \(h_0(t,q)=H(t,q)/t\) after \(b\). Each \(A_\sigma\) is bounded by \(C_L\langle q\rangle^{-L}\) for every \(L\), with no differentiability at \(q=0\) required. Below, \(E_L(q)=C_L\langle q\rangle^{-L}\) denotes an envelope whose constant can increase between estimates. Any fixed polynomial in \(q\) can be absorbed by starting with a larger \(L\). Define \(m(k)=\min(k,1)\).

The exit data formula \(H=\cos(k(t-t_b))\widehat f+\sin(k(t-t_b))\widehat g/k\), together with (1), gives
\[
 |H|\le E_L\min(1,k(1+t)),\qquad
 |\partial_t^j H|\le k^jE_L\quad(j\ge1).
 \tag{2}
\]
In particular \(h_0=O(E_Lt^{-1})\) and \(h_0=O(m(k)E_L)\) at the same time. Every spacetime derivative of positive fixed order is \(O(m(k)E_Lt^{-1})\) for large \(t\). On any bounded time interval the Fourier transforms of \(h_0\) and of its spacetime derivatives have \(m(k)E_L\) bounds by compact support, smoothness and transversality at each time. The same holds after extending by zero before the incoming time.

Set \(P=W^2 h_0\), \(C_\sigma=-8k^2A_\sigma\), and \(\mathcal C(t,q)=\sum_\sigma e^{\sigma ikt}C_\sigma(q)\). The free equation for \(H\) gives
\[
 \begin{split}
 Wh_0&=-2t^{-2}H'+2t^{-3}H,\\
 P&=-8k^2t^{-3}H-24t^{-4}H'+24t^{-5}H\\
  &=\sum_\sigma e^{\sigma ikt}A_\sigma
          \big(-8k^2t^{-3}-24\sigma ikt^{-4}+24t^{-5}\big).
 \end{split}
 \tag{3}
\]
Thus \(P,P'=O(m(k)E_Lt^{-3})\), and \((Wh_0)'=O(m(k)E_Lt^{-2})\). For each \(k>0\) the full resonant moments satisfy
\[
 \int_{\mathbb R}u^j e^{-\sigma iku}P(u,q)\,du=0,
 \qquad j=0,1,\quad \sigma=\pm1.
 \tag{4}
\]
Indeed let \(\varphi=u^j e^{-\sigma iku}\) and use the scalar time operator \(W_k=\partial_u^2+k^2\). Two integrations by parts give an integral of \((W_k^2\varphi)h_0=0\) and the boundary expression
\[
 \big[\varphi(Wh_0)'-\varphi'Wh_0
      +(W_k\varphi)h_0'-(W_k\varphi)'h_0\big] .
\]
There is no incoming boundary term. At the outgoing endpoint the first two terms are \(O(u^{j-2})\), and the last two are \(O(u^{-1})\) since \(W_k\varphi\) is zero for \(j=0\) and a multiple of \(e^{-\sigma iku}\) for \(j=1\). The integrals converge absolutely, also as \(\mathcal X_s\)-valued integrals, by (2)–(3).

## The two endpoints of the retarded logarithm

In the conventions of Anderson, Molina-París and Mottola, use the retarded kernel \(K_{\mu,k}\) in Eq. (3.5). Its finite part on the zero-incoming input is
\[
 (K_{\mu,k}*P)(t,q)
  =-2\lim_{\delta\downarrow0}
   \left[(\log(\mu\delta)+\gamma_{\mathrm E})P(t,q)
        +\int_{-\infty}^{t-\delta}
              \frac{\cos(k(t-u))P(u,q)}{t-u}\,du\right].
 \tag{5}
\]
The lower endpoint can be any time before the forcing. The exponential test in Eq. (A17) gives \(\log((z^2+k^2)/\mu^2)\) for a real \(z>0\), which also fixes the sign and the Euler constant in (5). At fixed \(t\), subtracting \(P(t)\) inside a fixed interval at the diagonal bounds the integral by first time derivatives of \(P\) plus \(k|P(t)|\). In particular the causal finite part is smooth over finite positive time intervals and has a rapidly decreasing spatial envelope with the factor \(m(k)\). [AMM Eq. (3.5)](https://arxiv.org/pdf/0907.0823#page=16) · [AMM Eqs. (A6)–(A9) and (A17)](https://arxiv.org/pdf/0907.0823#page=52)

Write \(I=-\tfrac12 K_{\mu,k}*P\), and take \(t\) larger than \(2t_b,2\ell\). Split \(I\) into \(u\le t/2\), \(\ell\le t-u\le t/2\), and \(0\le t-u\le\ell\), with the contact in the last part. The last part is exactly
\[
 (\log(\mu\ell)+\gamma_{\mathrm E})P(t,q)
   +\int_0^\ell
       \frac{\cos(k\tau)P(t-\tau,q)-P(t,q)}{\tau}\,d\tau.
 \tag{6}
\]
It is \(O(m(k)E_Lt^{-3})\) by (3), the mean-value estimate for \(P\), and \(|\cos(k\tau)-1|\le k\tau\).

For \(u\le t/2\) use
\[
 \frac1{t-u}=\frac1t+\frac{u}{t^2}+\frac{u^2}{t^3}
                   +\frac{u^3}{t^3(t-u)} .
\]
The last term contributes \(O(m(k)E_Lt^{-3})\), since \(\int_{-\infty}^{t/2} u^3|P(u,q)|\,du=O(m(k)E_Lt)\) on the positive-time causal support. After splitting the cosine into \(\tfrac12\sum_\sigma e^{\sigma ikt}e^{-\sigma iku}\), the \(j=0,1\) terms are bounded by \(t^{-j-1}\int_{t/2}^\infty u^j |P(u,q)|\,du=O(m(k)E_Lt^{-3})\) by (4). For the \(j=2\) term,
\[
 \int_{-\infty}^{t/2}u^2e^{-\sigma iku}P(u,q)\,du
       = C_\sigma(q)\lambda_t+O(m(k)E_L).
 \tag{7}
\]
To see the error uniformity, fix \(d>t_b\). The time integral up to \(d\) has the stated frequency bound. On \([d,t/2]\), (3) leaves the resonant \(C_\sigma/u\) and the crossed \(C_{-\sigma}e^{-2\sigma iku}/u\), since the \(u^2\)-weighted terms \(-24t^{-4}H'+24t^{-5}H\) in (3) have an integrable \(O(m(k)E_Lu^{-2})\) bound. The resonant integral is \(\lambda_t+\log(\ell/(2d))\). For any fixed \(d>0\), \(\left|\int_d^z e^{-2\sigma iku}\,du/u\right|\le C_d(1+\log_+(1/k))\) uniformly in \(z\ge d\) when time and frequency are expressed in fixed units. Integrate absolutely up to \(\max(d,1/k)\) and integrate by parts on the part above \(1/k\). The factor \(k^2\) of \(C_{-\sigma}\) gives \(k^2(1+\log_+(1/k))\le Ck\) for \(k\le1\). Hence the early part of \(I\) equals \(\tfrac12 t^{-3}\lambda_t\mathcal C+O(m(k)E_Lt^{-3})\).

On the remaining interval \(\ell\le \tau=t-u\le t/2\), the two terms involving \(u^{-4}H'\) and \(u^{-5}H\) in (3) are \(O(m(k)E_Lt^{-4})\) and integrate to \(O(m(k)E_Lt^{-4}\log(t/\ell))\). Replacing \((t-\tau)^{-3}\) by \(t^{-3}\) in the leading term costs \(O(m(k)E_Lt^{-3})\) since \(|(t-\tau)^{-3}-t^{-3}|\le Ct^{-4}\tau\). The product
\[
 e^{\sigma ik(t-\tau)}\cos(k\tau)
       =\tfrac12 e^{\sigma ikt}(1+e^{-2\sigma ik\tau})
\]
gives a second \(\tfrac12t^{-3}\lambda_t\mathcal C\), with the same crossed integral bound starting at \(\ell\). Combining the pieces yields
\[
 K_{\mu,k}*P=-2t^{-3}\lambda_t\mathcal C
                  +O\!\left(m(k)E_Lt^{-3}\right).
 \tag{8}
\]
The estimate applies at every nonzero \(k\) with constants independent of \(q\). In particular it implies the remainder in \(\mathcal X_s\) for every real \(s\). The \(k\) factor in the envelope also permits two inverse powers in the \(H^s\) estimate, because \(k^{-2}m(k)\) is square integrable near zero with radial measure \(k^2\,dk\). Even without that factor a logarithmic low-frequency envelope \((1+\log_+(1/k))E_L\) would permit one inverse power. These statements use the continuum field in three spatial dimensions. Changing \(\ell\) in (8) changes only the \(t^{-3}\) term. Changing \(\mu\) to \(e^\rho\mu\) adds \(-2\rho P\) to (5); the shift \(+2b_0\rho\) of \(\alpha_R(\mu^2)\) cancels it in the physical stress. [AMM Eqs. (2.7a), (2.8) and (A9)](https://arxiv.org/pdf/0907.0823#page=12)

## Local terms and the physical stress

Use \(b_0=1/(1920\pi^2)\) in the one-scalar convention of the compact-history calculation, or \(b_0=\hbar/(1920\pi^2)\) if \(\hbar\) is retained in the stress. The Euler coefficient is \(b'_0=-b_0/3\). Set \(\bar g=\eta+h_0\) in the notation of AMM Eq. (3.8), and use signature \((-+++)\). All expressions here are linearized in \(h_0\). With spatial indices identified by \(\delta_{ij}\), Eqs. (2.18b), (3.6), (3.7) and (4.19) give the mixed-index TT response
\[
 \begin{split}
 a_0^4\Pi_{\rm vac}
  ={}&-b_0 K_{\mu,k}*P-\alpha_R(\mu^2)P\\
     &-8b_0\partial_c\partial_d
           [(\log a_0)\,\delta\bar C_i{}^c{}_j{}^d]
       -2b'_0 a_0^4\delta({}^{(3)}H^i{}_j) .
 \end{split}
 \tag{9}
\]
Spatial Fourier transformation is understood where appropriate. The Weyl counterterm is included in \(\Pi_{\rm vac}\) on the right of Einstein's equation. The net \(R^2\) coefficient has been set to zero in this scheme. Variation of an inverse metric used to raise the first index of a background covariant stress gives an algebraic term of size \(O(t^{-8}|h_0|)\) in mixed components, and is included in the mixed Euler variation in (9). The vacuum state is kept fixed in the incoming region and propagated on the varied geometry, as in the state-independent response of AMM Eq. (3.6). [AMM Eqs. (2.11), (2.18b), (2.19a)](https://arxiv.org/pdf/0907.0823#page=14) · [AMM Eqs. (3.2)–(3.9) and (4.18)–(4.19)](https://arxiv.org/pdf/0907.0823#page=16)

For completeness the conformal curvature identities underlying the leading sign are
\[
 \delta\bar C_{i0j0}=-\tfrac14(h_{ij}''+\Delta h_{ij}),\qquad
 \delta\bar C_{i0j\ell}=\tfrac12\partial_t
                   (\partial_jh_{i\ell}-\partial_\ell h_{ij}).
 \tag{10}
\]
They follow from \(\delta\bar R_{i0j0}=-h''_{ij}/2\), \(\delta\bar R_{ij}=Wh_{ij}/2\), zero scalar variation and spatial transversality. Thus \(\partial^d\delta\bar C_{i0jd}=\tfrac14(Wh_{ij})'\), whose sign changes when the displayed \(0\) is raised. The full double divergence is \(-W^2h_{ij}/4\). For the latter identity the double divergence of \(\delta\bar R_i{}^c{}_j{}^d\) is \(-W^2h/2\) by transversality, and Ricci subtraction contributes \(+W^2h/4\). Consequently the local Weyl anomaly in (9) is exactly
\[
 2b_0(\log a_0)P
    +4b_0(\log a_0)'(Wh_0)'
    -8b_0(\log a_0)''\delta\bar C_{i0j0}.
 \tag{11}
\]
This is \(2b_0t^{-3}\lambda_t\mathcal C+O(m(k)E_Lt^{-3})\). The two differentiated products in (11) use \((Wh_0)'=O(m(k)E_Lt^{-2})\) and \(\delta\bar C_{i0j0}=O(m(k)E_Lt^{-1})\), respectively. Also \(\log a_0=\lambda_t+\log(A\ell)\). [AMM curvature convention and conformal transform, Eqs. (3.9), (4.18), (4.19)](https://arxiv.org/pdf/0907.0823#page=17)

The Euler contribution contains only algebraic products of physical curvatures. Explicitly Eq. (3.3) gives
\[
 {}^{(3)}H_{ab}=-R_a{}^cR_{cb}+\tfrac23 R R_{ab}
          +\tfrac12(R_{cd}R^{cd})g_{ab}
          -\tfrac14R^2g_{ab}-2C_{acbd}R^{cd}.
\]
The background Ricci eigenvalues in mixed components are \((-3,1,1,1)H_{\rm phys}^2\), where \(H_{\rm phys}=a_0'/a_0^2\). Its scalar curvature and Weyl tensor vanish. After the forcing, \(\delta R^i{}_j=(Wh_0+2t^{-1}h_0')/(2a_0^2)=0\) in the tensor sector. The other mixed Ricci variations vanish by transversality and zero trace. It follows that all Ricci-only terms in the mixed Euler variation vanish there. In an orthonormal frame \(R^{\hat 0\hat 0}=3H_{\rm phys}^2\), and the three spatial diagonal components are \(H_{\rm phys}^2\). Weyl tracelessness gives \(\sum_e\delta C_{\hat i\hat e\hat j\hat e}=\delta C_{\hat i\hat 0\hat j\hat 0}\), where the sum is over spatial \(e\). Since \(\delta C_{\hat i\hat 0\hat j\hat 0}=a_0^{-2}\delta\bar C_{i0j0}\), (9) uses the exact late identity
\[
 a_0^4\delta({}^{(3)}H^i{}_j)=-8t^{-2}\delta\bar C_{i0j0}.
\]
Its bound is \(O(m(k)E_Lt^{-3})\) by (10). The finite Weyl counterterm has the same order by (3). [AMM Eqs. (3.2)–(3.3)](https://arxiv.org/pdf/0907.0823#page=16)

Adding the retarded term and the local Weyl anomaly gives
\[
 a_0^4\Pi_{\rm vac}
    =4b_0t^{-3}\lambda_t\mathcal C
            +O\!\left(m(k)E_Lt^{-3}\right).
 \tag{12}
\]
In particular the leading normalized symbol is \(-32b_0k^2H\,t^{-3}\lambda_t\), and the physical stress is \(O_{\mathcal X_s}(t^{-7}\lambda_t)\). A finite Weyl coefficient or a change of subtraction scale affects the physical stress at order \(t^{-7}\). When \(H\equiv0\), the compact-history moments in the companion calculation determine the leading tail.

## Scattering of the first-order field

Let \(v_1=th_1\) and write \(Wv_1=F_1\). Put \(\beta=-2\kappa b'_0\). The fixed radiation normalization and the conformal vacuum give \(\rho_{\rm vac}=-6b'_0 H_{\rm phys}^4\), so Friedmann reads \(H_{\rm phys}^2-\epsilon\beta H_{\rm phys}^4=A^2/a_\epsilon^4\). As \(H_{\rm phys}=a_\epsilon'/a_\epsilon^2\), differentiation at \(\epsilon=0\) gives \(2A a_1'=\beta t^{-4}\). The conformal-time origin in the compact-history calculation fixes the primitive as \(a_1=-\beta/(6At^3)\). Therefore \(\mathcal H_1=(a_1/a_0)'=2\beta/(3A^2t^5)\). After the external force has stopped,
\[
 F_1=2\kappa t a_0^2\Pi_{\rm vac}-2t\mathcal H_1 h_0' .
\]
The background correction term is \(O(m(k)E_Lt^{-5})\). Set \(D_\sigma=(8\kappa b_0/A^2)C_\sigma=-64\kappa b_0 k^2A_\sigma/A^2\). Then
\[
 F_1(t,q)=t^{-4}\lambda_t\sum_{\sigma=\pm1}e^{\sigma ikt}D_\sigma(q)
                    +O\!\left(m(k)E_Lt^{-4}\right).
 \tag{13}
\]
In particular \(\|F_1(t)\|_{\mathcal X_s}=O(t^{-4}\lambda_t)\) for every real \(s\). [Low-curvature radiation branch](https://github.com/the-omega-institute/trureturing-experiments/blob/67b742017742393aace6a7346c0afe0bcc6469d3/experiments/quantum-geometry/anomaly-radiation-tt-return/README.md) · [Parker and Simon on order reduction](https://arxiv.org/abs/gr-qc/9211002)

Define \(v_{\rm sc}\) as the free wave obtained from the retarded Duhamel formula for \(v_1\) by extending its upper source-integration limit to infinity with \(t\) left fixed in the sine kernel. The \(H^s\) bound on \(F_1/k\) and the finite-time bounds following (5) make this construction converge. The two free-wave coefficients belong to \(\mathcal X_s\) in spatial Fourier norm. Their source integrals have one \(1/k\) and \(F_1\) has the factor \(m(k)\), including on bounded intervals. Within this class \(v_{\rm sc}\) is unique because the interference of the positive and negative frequency profiles in the squared norm tends to zero by radial Riemann–Lebesgue. Indeed the cross product is \(L^1(d^3q)\) by Cauchy–Schwarz, and integration in the angles gives an \(L^1(dk)\) function. The same argument applies with Sobolev or inverse-frequency weights whenever the profiles belong to that space.

The difference and its time derivative are
\[
 R_1=v_1-v_{\rm sc}=\int_t^\infty \frac{\sin(k(u-t))}{k}F_1(u,q)\,du,
 \qquad
 R_1'=-\int_t^\infty\cos(k(u-t))F_1(u,q)\,du .
 \tag{14}
\]
In particular \(\|R_1\|_{H^s}+\|R_1'\|_{H^s}+\|\nabla R_1\|_{H^s}=O(t^{-3}\lambda_t)\) by (13). The same bound holds with \(|D|^{-1}\) applied to each term, using the \(O(m(k)E_Lt^{-4})\) frequency envelope and \(D_\sigma=O(k^2E_L)\). For an unweighted bound that uses no inverse-frequency estimate on the source, \(|\sin(k(u-t))/k|\le u-t\) instead gives \(\|R_1\|_{H^s}=O(t^{-2}\lambda_t)\).

An expansion of (14) gives the coefficient of the scattering tail. For the sine, the resonant multiplier on \(e^{\sigma iku}\) is \(-\sigma e^{\sigma ikt}/(2ik)\), and for the negative cosine it is \(-e^{\sigma ikt}/2\). Use \(\int_t^\infty u^{-4}\lambda_u\,du=t^{-3}(\lambda_t/3+1/9)\). One integration by parts bounds the crossed time integral by \(O(t^{-4}\lambda_t/k)\). This costs \(D_\sigma/k^2\) for \(R_1\) and \(D_\sigma/k\) for \(R_1'\), both in \(\mathcal X_s\). The remainder in (13) contributes \(O_{\mathcal X_s}(t^{-3})\) by the \(m(k)E_L\) bound, allowing \(1/k\) from the sine plus one more inverse frequency in the norm. It follows that
\[
 \begin{split}
 R_1(t,q)
   &=t^{-3}\lambda_t\sum_\sigma
          \frac{-\sigma D_\sigma(q)}{6ik}e^{\sigma ikt}
             +O_{\mathcal X_s}(t^{-3}),\\
 R_1'(t,q)
   &=-\tfrac16t^{-3}\lambda_t\sum_\sigma D_\sigma(q)e^{\sigma ikt}
             +O_{\mathcal X_s}(t^{-3}).
 \end{split}
 \tag{15}
\]
Since the estimate holds for every \(s\), it also gives the spatial derivative with its Fourier multiplier. Thus \(h_1-v_{\rm sc}/t\) and its time derivative have leading \(t^{-4}\lambda_t\) tails. Radial Riemann–Lebesgue yields
\[
 \begin{split}
 \lim_{t\to\infty}\frac{t^4}{\lambda_t}
       \|h_1-v_{\rm sc}/t\|_{H^s}
   &=\frac16\left(\sum_\sigma\|D_\sigma/k\|_{H^s}^2\right)^{1/2},\\
 \lim_{t\to\infty}\frac{t^4}{\lambda_t}
       \|\partial_t(h_1-v_{\rm sc}/t)\|_{H^s}
   &=\frac16\left(\sum_\sigma\|D_\sigma\|_{H^s}^2\right)^{1/2},
 \end{split}
\]
where the norms of the coefficients use the spatial Fourier \(H^s\) weight. Both limits are positive if the classical outgoing wave is nonzero. The formulas concern the order-reduced first-order coefficient from compact forcing on the fixed conformal-vacuum radiation branch.

## Replay

Run the script from this directory.

    python3 ch39-radiation-outgoing-log-tail.py

The fixture switches a single outgoing Fourier row from zero to \(e^{ikt}/t\) using a compact polynomial transition with five continuous derivatives at its endpoints. It evaluates the exact causal finite part at two frequencies. The first two early-history moments are evaluated as wave-operator boundary terms to preserve their cancellation before quadrature. Two panel widths check numerical convergence. The slopes of the demodulated normalized stress separately resolve the early and near-current logarithms, the bounded contact contribution, and their sum with the local Weyl anomaly. Removing either endpoint reduces the combined predicted slope from \(-32k^2\) to \(-24k^2\). Reversing the local Weyl-anomaly sign makes the predicted slope zero. The continuum estimates and their low-frequency bounds follow from the proof.
