# Quantitative bounds on the late-slab retarded TT response

Fix a positive loop coefficient \(\epsilon\), a fixed finite Weyl coefficient \(\alpha\in\mathbb R\), and one massless conformal scalar in its fixed incoming conformal vacuum. Use the expanding low-curvature flat radiation background with the net local \(R^2\) counterterm chosen to cancel the \(\Box R\) trace term. Put \(\kappa=8\pi G_{\mathrm N}\) and let \(b>0\) and \(b'\) be the Weyl and Euler anomaly coefficients. Consider the unreduced linear tensor equation. Use \(f\) for the external TT source after normalization as a source for the wave equation.

There is a real compact smooth TT pulse in fixed locally normalized coordinates and a \(\sigma>0\) with the following property. For all sufficiently large proper start times \(T\) and all \(L_0\le L\le c_0T\) with \(c_0>0\) fixed, let \(h\) be a distributional solution on \((-1,L)\) of this pulse. Require that the full distribution \(h\) be the zero extension to the past of a field in \(L^2(0,L;H^s_y)\). Then
\[
 \|h\|_{L^2(0,L;H^s_y)}
     \ge \frac{c_s}{e^{-\sigma L}+T^{-1}} .
 \tag{1}
\]
Time and frequency are expressed in fixed units. Here \(s\in\mathbb R\) is arbitrary and \(c_s>0\) is independent of \(L,T\). The statement applies to each solution in the stated norm. In particular slabs of length \(\sigma^{-1}\log T+O(1)\) already require a response of order \(T\), while each fixed sufficiently long slab has a lower bound of order \(e^{\sigma L}\) as \(T\to\infty\). The pulse has a bounded norm in any fixed spatial Sobolev space and is independent of the duration and start. Existence and uniqueness of a radiation solution map are unnecessary for (1).

## Radiation normalization and the flat operator

Write \(\eta_T\) for the conformal coordinate of the start, \(a_T=a(\eta_T)\), \(\tau=a_T(\eta-\eta_T)\) and \(y=a_T x\). Define \(r(\tau)=a(\eta_T+\tau/a_T)/a_T\). The coordinate \(\tau\) is elapsed proper time at the start to first order. Actual elapsed proper time is \(\int_0^\tau r(v)\,dv\). The radiation-scale factor obeys \(a'=A+O(a^{-4})\) and \(a_T^2\sim 2AT\) for \(A>0\). Its exact expanding ODE gives
\[
 \begin{split}
  &1\le r\le C,\qquad |r-1|\le C\tau/T,\qquad
   |\partial_\tau^j r|\le C_j/T\quad(j\ge1),\\
  & |r^{-2}-1|+|\log r|\le C\tau/T,\qquad
   |\partial_\tau^j(r^{-2})|+|\partial_\tau^j\log r|
      \le C_j/T\quad(j\ge1)
 \end{split}
 \tag{2}
\]
on \(0\le\tau\le c_0T\). For the first derivative use \(a'/a_T^2\). Differentiating the smooth branch \(a'=F(a)\), whose derivatives in \(a\) are bounded for sufficiently large \(a\), supplies all the other estimates using \(a_T^{-j-1}\). The physical orthonormal curvature is \(O(T^{-2})\) on the slab, with the same bound after any fixed number of normalized time derivatives. On logarithmic slabs the difference between \(\tau\) and elapsed proper time is \(O(L^2/T)\) and their \(L^2\) time norms are uniformly equivalent. Use the spatial Sobolev norm in \(y\), the coordinates normalized by the orthonormal spatial frame at the start. [Corrected radiation branch](https://github.com/the-omega-institute/trureturing-experiments/blob/67b742017742393aace6a7346c0afe0bcc6469d3/experiments/quantum-geometry/anomaly-radiation-tt-return/README.md)

For \(W=\partial_\tau^2-\Delta_y\) and \(k=|q|\), the retarded logarithm is \(K_{\mu,k}\) of AMM Eq. (3.5) in the normalized coordinates. The original \((\eta,x)\) logarithm after changing coordinates is \(K_{\mu,k}+2\log(a_T)\delta_0\), since the argument of the logarithm has the factor \(a_T^2\). The added contact in the physical stress cancels the constant part of its local Weyl term. Indeed the normalized mixed stress uses \(-bKW^2h\) and \(-8b\,\partial_c\partial_d[(\log a)\bar C_i{}^c{}_j{}^d(h)]\), with \(\partial_c\partial_d\bar C_i{}^c{}_j{}^d=-W^2h_{ij}/4\). This leaves \(\log r\) exactly in the Weyl curvature product after normalization. For a given zero-incoming history this identity is between causal distributions, so there is no additional finite-start term. [AMM Eqs. (2.18b), (3.5)–(3.9), (4.18) and (A9)](https://arxiv.org/pdf/0907.0823)

With the Weyl coefficient \(\alpha\) on the same side as \(bK\), the normalized equation is \(\mathcal D_T h=f\), where
\[
 \mathcal D_T h
 = Wh+2r'/r\,\partial_\tau h
    +2\kappa\epsilon\,r^{-2}
      \left[bK_{\mu,k}*W^2h+\alpha W^2h
         +8b\,\partial_c\partial_d[(\log r)\bar C_i{}^c{}_j{}^d(h)]
         +2b' r^4\delta({}^{(3)}H^i{}_j)(h)\right] .
 \tag{3}
\]
Only the causal term in brackets is interpreted as a Fourier multiplier in space. In the other terms one may equally work mode by mode. The curvature \(\bar C(h)\) is the linear flat Weyl tensor. The exact normalizations in (3) use tensor amplitude \(g_{ij}=r^2(\delta_{ij}+h_{ij})\), normalized external source \(2\kappa r^2\Pi_{\mathrm{ext}}\), and the mixed-index \(\delta{}^{(3)}H\) for the background \(r^2\eta_{\mu\nu}\). In AMM Eq. (3.3) every Euler term varies into a background-curvature multiple of a metric jet of order at most two, or an algebraic metric term with two background curvatures. On any fixed compact proper-frequency shell those coefficients and all the derivatives needed to transpose them are \(O(T^{-2})\). This follows from (2) and the fact that contractions in these coordinates have uniformly bounded \(r\) and \(r^{-1}\) factors. Each local Einstein or Weyl coefficient difference from its flat value and every finite number of its time derivatives are bounded by \(C(1+\tau)/T\). In particular the only nonlocal difference from the flat operator is its \(r^{-2}-1\) multiplier. [AMM Eqs. (3.3), (3.6)–(3.7) and (4.19)](https://arxiv.org/pdf/0907.0823)

For the flat causal operator \(\mathcal D_\infty\), the Laplace symbol is
\[
 D_k(z)=p\big[1+\lambda p\log(p/\nu^2)\big],\qquad
 p=z^2+k^2,\quad \lambda=2\kappa\epsilon b,\quad
 \nu^2=\mu^2e^{-\alpha/b}.
 \tag{4}
\]
The logarithm is principal and \(\Re z>0\). A nonzero root \(p_*\) of the bracket can always be found off the negative real axis. If \(c=(\lambda\nu^2)^{-1}\le 1/e\), choose a real \(w\le-1\) with \(we^w=-c\) and take \(p_*=\nu^2e^w>0\). If \(c>1/e\), take \(w=-v\cot v+iv\), where \(0<v<\pi\) is chosen so that \(v e^{-v\cot v}/\sin v=c\). This last function is continuous with limits \(1/e\) and \(+\infty\), and the displayed \(w\) gives \(we^w=-c\) on the principal branch. Choose a compact shell \(\mathcal K\) of nonzero frequencies sufficiently small in the real-root case. Then one may use \(z(k)=\sqrt{p_*-k^2}\) with positive real part, smooth on a neighborhood of the shell, and \(\sigma=\min_\mathcal K\Re z(k)>0\). This selection works also at the coincident root \(w=-1\), since it only requires a smooth square-root branch as a function of \(k\) on the chosen interval. [AMM Eq. (2.19a)](https://arxiv.org/pdf/0907.0823#page=14) · [AMM Eq. (A17)](https://arxiv.org/pdf/0907.0823#page=54)

## Testing the translated equation against a decaying adjoint solution

Use the bilinear distributional pairing, with spatial Fourier modes \(q\) and \(-q\) paired. Thus the transpose acts on \(e^{-z(k)\tau}\) with symbol \(D_k(z(k))\). Let \(\rho\in C^\infty(\mathbb R)\) equal one on \((-\infty,-1]\) and zero on \([-1/2,\infty)\). Choose a fixed left cutoff equal to one on \([0,\infty)\) and vanishing below \(-1\). With an even real smooth TT Fourier amplitude \(E(q)\) supported in \(\mathcal K\), the test on \(\tau\ge0\) is
\[
 \Phi_L(\tau,q)=E(q)\rho(\tau-L)e^{-z(k)\tau} .
 \tag{5}
\]
The left cutoff extends it to a compact time test. A causal transpose at \(\tau\ge0\) uses only future test values, so the left cutoff has no effect on that part of the test after transposition. Zero past history makes the pairing with the solution depend only on \(\tau\ge0\). A spatially Schwartz test with compact frequency support is valid here by approximating it in the Schwartz topology with spatially compact tests. On bounded time lags the retarded distribution, its transpose and all local operators act continuously on time tests with spatial Schwartz values. One sees this directly from the finite part and the spatial cosine multiplier, with fixed spatial derivatives costing at most polynomial factors in \(k\).

The transpose of \(K_{\mu,k}\) acts by the finite part of the advanced kernel. For a smooth future-decaying \(g\) its action is
\[
 K_{\mu,k}^{\mathrm{tr}}g(\tau)
    =-2\left[(\log\mu+\gamma_{\rm E})g(\tau)
       +\int_0^1\!\frac{\cos(kv)g(\tau+v)-g(\tau)}{v}\,dv
       +\int_1^\infty\!\frac{\cos(kv)g(\tau+v)}{v}\,dv\right]
 \tag{6}
\]
in time units where the splitting length is one. An arbitrary positive splitting length yields the same operator, with the corresponding contact correction. This formula gives \(K_{\mu,k}^{\mathrm{tr}}e^{-z\tau}=\log((z^2+k^2)/\mu^2)e^{-z\tau}\) for \(\Re z>0\). The equality extends from real \(z>0\) by absolute convergence after subtraction and analyticity in the right half-plane. Thus \(\mathcal D_\infty^{\mathrm{tr}} e^{-z(k)\tau}=0\). [AMM Eqs. (A9) and (A17)](https://arxiv.org/pdf/0907.0823#page=52)

For \(0\le\tau\le L-2\) the localized flat residual can be applied to \(d(\tau)=(\rho(\tau-L)-1)e^{-z(k)\tau}\), since the unrestricted exponential is an exact adjoint solution. Its local derivatives vanish in this region. The memory term can be evaluated on \(W^2d\), using commutation of the flat operator and convolution. For its entire nonzero part the gap \(v=L-1-\tau\) is at least one, so (6) gives
\[
 \left|\mathcal D_\infty^{\mathrm{tr}}
       \big(\rho(\tau-L)e^{-z(k)\tau}\big)\right|
       \le {C e^{-\sigma L}\over L-1-\tau}.
 \tag{7}
\]
In fact derivatives of \(d\) through order four are bounded by \(C e^{-\sigma u}\) for \(u\ge L-1\), uniformly on the shell. Integrating this bound over \(u\ge L-1\) with the denominator \((u-\tau)\) gives (7). Its \(L^2(0,L-2)\) norm is \(O(e^{-\sigma L})\), since the integral of \((L-1-\tau)^{-2}\) is bounded by one. On \([L-2,L]\) use (6) directly, with \(g=W^2(\rho e^{-z\tau})\). Its derivatives through order one have \(O(e^{-\sigma L})\) bounds for all \(\tau\ge L-2\). The first-order difference at \(v=0\) and the future exponential decay on \(v\ge1\) give the same bound for the residual there. All constants are uniform in \(q\) on the fixed shell, allowing multiplication by \(E(q)\) and integration in \(H^{-s}_y\).

For the curved part in (3), after transposition the memory contribution can be estimated by (6) on
\[
 g=W^2[(r^{-2}-1)\rho(\tau-L)e^{-z(k)\tau}] .
\]
Moving \(W^2\) across \(K_{\mu,k}^{\mathrm{tr}}\) is valid for the time-compact test and fixed \(k\). For \(j\le1\),
\[
 |\partial_\tau^j g(\tau)|\le C T^{-1}(1+\tau)e^{-\sigma\tau}
 \qquad(\tau\ge0)
 \tag{8}
\]
by (2), including on the transition region at the right cutoff. Extend the product by zero where the test vanishes. For \(0<v<1\) use the first derivative bound and \(|\cos(kv)-1|\le k v\). For \(v\ge1\) the integral of \((1+\tau+v)e^{-\sigma(\tau+v)}/v\) is bounded by \(C(1+\tau)e^{-\sigma\tau}\). The bound (8) therefore applies to the undifferentiated advanced memory as well. The local difference in (3), evaluated after transposition on the test, is bounded by the same function of \(\tau\) using (2) and the curvature bound. The resulting \(L^2(0,L;H^{-s}_y)\) estimate is
\[
 \|\mathcal D_T^{\mathrm{tr}}\Phi_L\|_{L^2(0,L;H^{-s}_y)}
       \le C_s(e^{-\sigma L}+T^{-1}).
 \tag{9}
\]
All the local terms and the advanced kernel vanish for \(\tau\ge L\), so only the claimed observation interval enters this inequality.

To choose an actual compact real source, let \(e\) be a fixed spatial unit vector and put \(u=|q|^2e-(q\cdot e)q\). The real even polynomial tensor
\[
 H(q)=u\otimes u-\frac{|q|^2-(q\cdot e)^2}{2}
                       (|q|^2I-q\otimes q)
\]
is TT and is nonzero away from \(q\) parallel to \(e\) and \(q=0\). Use \(E(q)=\theta(q)H(q)\), with \(\theta\) even, smooth and nonnegative in the fixed shell, positive on a small set where \(H\ne0\). Let \(f(\tau,y)=j(\tau)H(-i\nabla_y)\psi(y)\), where \(\psi\) is a real even nonnegative compact smooth spatial bump with small enough support that its Fourier transform is positive on the shell. Take \(j\) a nonzero nonnegative smooth bump supported in a fixed interval of positive time. We can arrange that \(e^{-z(k)\tau}\) lies in a common open phase sector of width less than \(\pi\) for all \(\tau\in\operatorname{supp}j\) and all \(k\) in the fixed shell. For instance start the pulse sufficiently close to zero, where the phases are uniformly small. Choose \(L_0\) so the right cutoff equals one throughout this support for any \(L\ge L_0\). The real source then satisfies \(|\langle f,\Phi_L\rangle|=c_*>0\), independently of \(T,L\), because in Fourier variables the nonoscillatory factors of the integrand are \(j\,\theta|H|^2\widehat\psi\) and its phases belong to this sector. Distributional transposition and Cauchy–Schwarz give \(c_*\le \|h\|_{L^2H^s}\|\mathcal D_T^{\mathrm{tr}}\Phi_L\|_{L^2H^{-s}}\). This proves (1) including for solutions with only the stated norm and no control of their time derivatives. The physical compact TT stress is \(f/(2\kappa r^2)\) in the locally normalized coordinates.

The proof uses the unreduced linear equation at one fixed loop coefficient and zero past history. The shell depends on the finite counterterm and on that coefficient. It makes a uniform-in-duration stable causal solution map impossible under these hypotheses. Well-posedness for a fixed physical preparation, an effective equation with a specified ultraviolet restriction, and nonlinear stability remain open here. [First-order scattering on the same radiation branch](https://github.com/the-omega-institute/trureturing-experiments/blob/d5ec255ce5be0d599c44dc1dacd410404bb569ab/experiments/quantum-geometry/radiation-outgoing-log-tail/README.md) · [Flat semiclassical modes in Flanagan and Wald, Appendix A](https://arxiv.org/abs/gr-qc/9602052)

## Replay

Run the script from this directory.

    python3 ch39-radiation-finite-loop.py

It evaluates the principal-log roots for the positive-real, double and conjugate-pair cases. It checks the exact subtraction-scale cancellation and compares two quadrature resolutions for the separated advanced cutoff integral. The uniform bound for exact radiation solutions follows from the adjoint proof.

