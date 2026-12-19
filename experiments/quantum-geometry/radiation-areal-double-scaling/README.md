# Critical double scaling in the sound-polarized reciprocal areal model

The exact finite-mode logarithmic areal Hamiltonian has a nontrivial vacuum-energy limit at the joint scale \(\hbar_N N^3\to\lambda>0\), with the sound oscillator polarization held at one reference reading. The linear high-frequency contributions to the exact signed momentum slope cancel. The first nonlinear contribution is a product of the log-radius fluctuation and its spatial derivative. The resulting constitutive average changes the scalar limit of the reciprocal coherent operator on every fixed finite occupation code.

## Fixed reference and exact symbol

Use the homogeneous material areal reduction with smooth fixed-rest-law radiation on a circle of length \(2\pi\). Retain both real Fourier modes \(\cos kx/\sqrt{\pi}\), \(\sin kx/\sqrt{\pi}\) for \(1\le k\le N\), with both logarithmic canonical profile means zero. Write \(q=\log(R/R_*)\), \(P=Ru\), \(R=R_*e^q\), and \(s=P/R_*\), so that \(u=se^{-q}\). The expanding reference value \(R_*=-W_0>0\) is fixed at one chosen reference reading, denoted by a subscript \(*\). In particular \(\mathcal H_*>0\), \(a_*>0\) and
\[
 C_*=\sqrt{3}Ma_*\mathcal H_*,\qquad
 R_*=3M^2a_*^2\mathcal H_* .
\]
At this fixed reading the linear canonical transfer from the radiation sound oscillator \((q_c,P_c)\) to the homogeneous areal slice has
\[
 w/W_0=\frac{3P_c/2-2\mathcal H_*q_c}{C_*},\qquad
 u=\frac{P_c-2\mathcal H_*q_c}{C_*}.
\]
The tangent at \(q=P=0\) of the logarithmic chart gives \(q=w/W_0\), \(s=u\). The transfer used here is its linear symplectic map, extended linearly over the entire finite coefficient space to specify the coherent polarization. The exact Hamiltonian still uses the nonlinear \(u=se^{-q}\). [Homogeneous areal quadratic and sound polarization](https://github.com/the-omega-institute/trureturing-experiments/blob/8392eeee898d58a640595f5fb1c647dd8b69165f/experiments/quantum-geometry/radiation-homogeneous-areal-quadratic/README.md)

For the exact constitutive relation put \(m_*=C_{\rm mat}D_0^{4/3}>0\) and
\[
 L=\frac23 q_x-u_x,\qquad
 \alpha=\frac{R_*}{m_*},\qquad
 E_*(d)=(1+v^2/3)(1-v^2)^{-1/3},\quad
 d=\frac43 v(1-v^2)^{-1/3},\quad |v|<1 .
\]
The subscript of \(E_*(d)\) denotes the dimensionless constitutive function, which is independent of the reference reading. The prescribed area scale at an expanding time \(t\) is \(a(t)>0\) with \(\mathcal H(t)>0\). The exact normal material energy is \(\mathcal E=m_0 E_*(j/m_0)\), where \(m_0=m_*a^{-1}e^{-u/2}\), and
\[
 V=a^3 e^{3u/2},\qquad
 j=\frac{R}{ae^{3u/2}}L,\qquad
 \frac{j}{m_0}=\alpha e^{q-u} L.
\]
It follows that the exact finite-mode symbol is
\[
 H_N(t)=\mathcal H(t)\int_0^{2\pi}
   \left[R_* e^q+\frac{3M^2m_*a(t)^2}{R_*}e^{u-q}
                            E_*(\alpha e^{q-u} L)\right]dx .       \tag{1}
\]
From the constitutive expressions, \(E_*(0)=1\), \(d\mapsto v\) is strictly increasing and \(E_*'(d)=v(d)\). Thus \(E_*\) is even, globally \(1\)-Lipschitz, and strictly increasing for \(d>0\). The inequality \(1+v^2/3\ge4|v|/3\) also gives
\[
                 |d|\le E_*(d)\le 1+|d|.                        \tag{2}
\]
These exact identities include all slopes of the finite Fourier profiles. [Reciprocal coherent quantization](https://github.com/the-omega-institute/trureturing-experiments/blob/6a9350b4a37145fc26ba1f180a3faa0146b39dca/experiments/quantum-geometry/radiation-areal-reciprocal-quantization/README.md)

## Coherent vacuum and the cancellation

For each \(N\), let \(\hbar_N>0\). In the sound-normalized canonical coordinates \((Q_c,P_f)=(\sqrt{\omega_k}q_c,P_c/\sqrt{\omega_k})\) with \(\omega_k=k/\sqrt3\), the vacuum probability law of the coherent-state phase-space readout is independent centered real Gaussians of variance \(\hbar_N\) in each coordinate, in each real Fourier mode. This variance includes the vacuum covariance and the coherent probe covariance, each \(\hbar_N/2\). In the fixed physical Fourier coefficients this gives
\[
 \begin{aligned}
 q_k&=\frac{3\sqrt{\omega_k}P_f/2-
                          2\mathcal H_*Q_c/\sqrt{\omega_k}}{C_*},\\
 s_k&=\frac{\sqrt{\omega_k}P_f-
                          2\mathcal H_*Q_c/\sqrt{\omega_k}}{C_*},\\
 \ell_k&=\frac23 q_k-s_k
                 =\frac{2\mathcal H_* Q_c}{3C_*\sqrt{\omega_k}}.
 \end{aligned}                                                     \tag{3}
\]
We use this notation for both sine and cosine coefficients, with independent vacuum normals. Formula (3) is an exact linear relation on the coherent samples. Its suppressed \(\ell\)-variance is critical for the limit.

Let \(h=\hbar_N\), \(a_N=\sqrt h\,N\) and \(r_N=hN^3\). Assume
\[
                         hN^2\log N\longrightarrow0.              \tag{4}
\]
This covers every finite limit of \(r_N\), including zero. All probability statements below refer to the \(N\)-dependent vacuum distributions. The exact variances and orthogonality of the Fourier basis imply
\[
 \begin{aligned}
 \|q\|_{L^2_x}+\|s\|_{L^2_x}&=O_{\mathbb P}(a_N),&
 \|q_x\|_{L^2_x}+\|s_x\|_{L^2_x}&=O_{\mathbb P}(a_NN),\\
 \|\ell\|_{L^2_x}&=O_{\mathbb P}(\sqrt{h\log N}),&
 \|\ell_x\|_{L^2_x}&=O_{\mathbb P}(a_N).
 \end{aligned}                                                     \tag{5}
\]
At every spatial point the variances of \(q,s\) are \(O(hN^2)\). The trigonometric Bernstein inequality \(\|q_x\|_\infty\le N\|q\|_\infty\) and a uniform grid of \(O(N)\) points with spacing at most \(1/(2N)\) imply that \(\|q\|_\infty\) is at most twice the grid maximum of \(|q|\). The Gaussian tail bound at the grid points and a union bound give \(\|q\|_\infty=O_{\mathbb P}(a_N\sqrt{\log N})\), and the same holds for \(s\). Therefore \(q,s,u\) tend uniformly to zero in probability under (4).

The exact signed slope can now be expanded at small profile amplitudes while retaining the large derivatives. Its identity is
\[
 L=\ell_x+(1-e^{-q})s_x+e^{-q}s q_x .
\]
Using \(s=2q/3-\ell\) and the ordinary exponential remainders gives
\[
 L=\tfrac43 q q_x+\ell_x-q\ell_x-\ell q_x+\mathcal R_N,\qquad
 \|\mathcal R_N\|_{L^1_x}
 \le C e^{\|q\|_\infty}\|q\|_\infty\|q\|_2
                      \big(\|s_x\|_2+\|q_x\|_2\big)
    + C e^{\|q\|_\infty}\|q\|_\infty\|s\|_2\|q_x\|_2 .           \tag{6}
\]
For example the \((1-e^{-q})s_x\) error after its linear term is bounded by \(C e^{\|q\|_\infty}|q|^2|s_x|\), and the \(e^{-q}s q_x\) error by \(C e^{\|q\|_\infty}|q||s||q_x|\). The displayed slightly enlarged bound follows by Cauchy–Schwarz. In (5) the two mixed terms \(q\ell_x,\ell q_x\) have \(L^1_x\) sizes \(O_{\mathbb P}(hN^2)\), \(O_{\mathbb P}(hN^2\sqrt{\log N})\), respectively. The remainder is \(O_{\mathbb P}(r_N a_N\sqrt{\log N})=o_{\mathbb P}(r_N)\).

If \(r_N\) is bounded below by a positive constant, \(a_N/r_N=1/(\sqrt h\,N^2)\to0\), and hence
\[
                \|L-\tfrac43 q q_x\|_{L^1_x}
                              =o_{\mathbb P}(r_N).                \tag{7}
\]
If \(r_N\to0\), all terms in (6) vanish in \(L^1_x\) in probability, including \(q q_x=O_{\mathbb P}(r_N)\) there. The cancellation therefore shifts the first nonzero critical scale to \(hN^3\).

## Spatial mean of the nonlinear product

Define the dimensionless stationary Gaussian fields
\[
                    Y_N=\frac q{\sqrt h\,N},\qquad
                    Z_N=\frac {q_x}{\sqrt h\,N^2}.
\]
Because both real Fourier modes are retained, the variance \(v_k\) of \(q_k\) contributes \(v_k/\pi\) to the pointwise variance of \(q\). The same convention gives \(k^2v_k/\pi\) for the derivative. From (3),
\[
 \frac {v_k}h=\frac1{C_*^2}
                  \left(\frac94\omega_k+\frac{4\mathcal H_*^2}{\omega_k}\right).
\]
The sums of \(k\) and \(k^3\) over \(1\le k\le N\) yield
\[
 \operatorname{Var}(Y_N)\to A=\frac9{8\sqrt3\,\pi C_*^2},\qquad
 \operatorname{Var}(Z_N)\to A/2,\qquad
 \operatorname{Cov}(Y_N(x),Z_N(x))=0 .                            \tag{8}
\]
The last relation is exact by sine-cosine cancellation. Thus \(Y_N(x),Z_N(x)\) are independent real Gaussians at any single point.

For clarity, the nonlinear spatial average obeys a law of large numbers despite the correlations between different positions. Write \(F_N(x)=(Y_N(x),Z_N(x))\) and its lagged cross-covariance matrix \(C_N(\theta)=\mathbb E[F_N(x)F_N(x+\theta)^{\mathsf T}]\). All Fourier coefficients of each entry of \(C_N\) are \(O(1/N)\), uniformly in \(k\le N\), by dividing the variance weights \(v_k\), \(kv_k\), \(k^2v_k\) by their respective scales \(hN^2,hN^3,hN^4\). Parseval thus gives
\[
                 \int_0^{2\pi}\|C_N(\theta)\|_{\mathrm{HS}}^2d\theta
                                                  =O(1/N).
\]
For a fixed continuous real test \(f(y,z)\) bounded by \(C(1+|yz|)\), its square and fourth power have uniformly bounded Gaussian expectations. At lag vectors where \(\|C_N(\theta)\|\to0\), the joint Gaussian law of \(F_N(x),F_N(x+\theta)\) tends to the product of two independent copies with the limiting diagonal covariance (8). The fourth moment bound gives uniform integrability of the product of the tests. Equivalently, on the set \(\|C_N(\theta)\|\le\varepsilon\) the covariance of the test approaches zero uniformly when first \(N\to\infty\) and then \(\varepsilon\downarrow0\). This follows by compactness of the covariance matrices and the same Gaussian convergence. The remaining set of lags has length \(O(1/(N\varepsilon^2))\) and bounded test covariance. Integrating the test covariance over the two spatial coordinates proves
\[
 \frac1{2\pi}\int_0^{2\pi} f(Y_N(x),Z_N(x))dx
       \longrightarrow
        \mathbb E f(\sqrt A\,X,\sqrt{A/2}\,Y)
                     \quad\text{in }L^2(\mathbb P),              \tag{9}
\]
where \(X,Y\) are independent real standard normals. The means converge by (8) and Gaussian uniform integrability.

## Exact energy at the critical scale

For \(\lambda\ge0\) define
\[
 d_\lambda=\alpha\,\frac{4\lambda A}{3\sqrt2},\qquad
 H_\lambda(t)=2\pi\mathcal H(t)\left[
     R_*+\frac{3M^2m_*a(t)^2}{R_*}\,
                    \mathbb E E_*(d_\lambda XY)\right].          \tag{10}
\]
Suppose \(r_N\to\lambda<\infty\). The linear-scale contribution of (1) tends to \(2\pi R_*\mathcal H(t)\) in probability by uniform convergence of \(q\). For \(\lambda>0\), (7) and tightness of \(\|L\|_{L^1_x}\) show that the constitutive argument \(\alpha e^{q-u}L\) can be replaced in \(L^1_x\) in probability by \(\alpha(4/3)r_NY_NZ_N\). Since \(E_*\) is \(1\)-Lipschitz and has the growth bound (2), the prefactor \(e^{u-q}\) can be replaced by one in the spatial integral in probability. The limit of \(r_N\) can likewise be inserted into the product, since \(\int|Y_NZ_N|dx=O_{\mathbb P}(1)\). Use (9) with \(f(y,z)=E_*(\alpha(4/3)\lambda yz)\). When \(\lambda=0\), the entire \(L\) slope vanishes in \(L^1_x\) in probability, which gives the same limit by (2). These arguments give
\[
                        H_N(t)\longrightarrow H_\lambda(t)
                               \quad\text{in probability}.      \tag{11}
\]
They are uniform for \(t\) on any compact expanding reference interval, since in (1) the time dependence consists of the smooth coefficients \(\mathcal H(t),a(t)\), while \(L\) and \(j/m_0\) are independent of the evolving scale. The physical phase-space sampling uses the single fixed reference polarization and \(R_*\). Equation (10) is the homogeneous background energy when \(\lambda=0\), and is strictly above it for \(\lambda>0\) because \(E_*(d)>1\) at every nonzero \(d\).

Under (4) with \(r_N\to\infty\), divide (1) by \(r_N\) and use (2). The two factors \(e^{u-q}\) and \(e^{q-u}\) cancel in the leading absolute slope contribution. Equation (7), followed by (9) for \(f(y,z)=|yz|\), gives the strictly positive limit
\[
 \frac{H_N(t)}{r_N}\ \longrightarrow\
 2\pi\mathcal H(t)\frac{3M^2m_*a(t)^2}{R_*}\,
                                \frac{4\alpha A}{3\sqrt2}\frac2\pi
             \qquad\text{in probability},                        \tag{12}
\]
using \(\mathbb E|XY|=2/\pi\). Thus in the small-profile regime (4) the nonlinear spatial product yields background, finite excess energy, or divergence according to the scale \(hN^3\).

The convergence of raw classical energy in (11) and (12) is a probability statement. Its vacuum expectation need not exist: at each fixed nonzero \(h\) the double-exponential cone of the logarithmic symbol makes the direct coherent energy form infinite even on the vacuum. The bounded reciprocal is the quantum observable used for this limit. [Direct anti-Wick obstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/8f349eb22c7ef9fac2db68d9ac01d32f4aa7c38b/experiments/quantum-geometry/radiation-areal-anti-wick-obstruction/README.md)

## Strong reciprocal convergence on fixed occupation inputs

Identify all oscillator spaces by their normalized sound occupation labels. Embed the finite cutoff \(N\) into their countable bosonic Fock space by taking the orthogonal high modes in their vacuum for each input in a fixed finite occupation span. In comparing operators, extend the finite reciprocal operator by the identity on those high-mode tensor factors. Let
\[
 b_N(t,z)=(1+H_N(t,z))^{-1},\qquad
 B_N(t)=\mathcal C_{\hbar_N}^*b_N(t)\mathcal C_{\hbar_N},\qquad
 K_N(t)=B_N(t)^{-1}-1 .
\]
For finite \(\lambda\) in (11), \(b_N\to b_\lambda(t)=(1+H_\lambda(t))^{-1}\) in every finite \(L^p\) vacuum probability norm by boundedness, uniformly on compact expanding time intervals. In (12), \(b_N\to0\) in the same sense.

For a fixed finite Hermite superposition \(\psi\) in the normalized sound representation its coherent density, relative to the vacuum probability law, is \(|p_\psi(\zeta)|^2\) for a fixed polynomial in finitely many normalized complex coordinates \(\zeta\). This polynomial has moments independent of \(N,\hbar_N\) when all those modes are retained. The coherent isometry and Cauchy–Schwarz give
\[
 \|(B_N-b_\lambda)\psi\|^2
 \le \int|b_N-b_\lambda|^2 |p_\psi|^2d\mathbb P_N
 \le \left(\mathbb E_N|b_N-b_\lambda|^4\right)^{1/2}
                          \left(\mathbb E_N|p_\psi|^4\right)^{1/2}.
\]
This proves the strong limit uniformly in time on the finite occupation span. The same argument applies with zero in place of \(b_\lambda\) in the diverging case. Norms of the reciprocal operators are at most one. Density extends strong convergence to every fixed Fock input, and gives uniform operator convergence after restricting the input to a fixed finite occupation code.

For finite \(\lambda\), continuous functional calculus of the bounded reciprocal operators gives strong-resolvent convergence \(K_N(t)\to H_\lambda(t)1\), uniformly on compact expanding time intervals, through
\[
             (K_N-i)^{-1}=B_N[1-(1+i)B_N]^{-1}.
\]
This expression also gives a zero strong-resolvent limit in the diverging regime, with the resolvent at \(i\) tending to the zero operator. These are reciprocal and frozen spectral results in the dimensionless sound occupation identification. The propagation on time scales involving the diverging generator factor \(\hbar_N^{-1}\) requires further estimates.

## Replay

The NumPy companion checks the pinned canonical and reciprocal sources, the exact cancellation in (3), and the constitutive normalization. It samples the two independent Gaussian quadratures of every sine and cosine coefficient, evaluates the exact fields and signed slope on a spatial grid by discrete Fourier transforms, and computes the normalized nonlinear constitutive energy. It compares the empirical critical and supercritical limits with the one-point independent-normal constitutive integral. The numerical samples diagnose the finite-cutoff approximation. Equations (5)–(12) give the asymptotic proof.

For the fixture \(C_*=\mathcal H_*=R_*=m_*=a_*=1\), \(M^2=1/3\), and \(a(t)=1\), the critical target at \(\lambda=16\) is approximately \(H_{16}/(2\pi\mathcal H)=3.36972\). The supercritical target of \(H_N/(2\pi\mathcal H hN^3)\) is approximately \(0.12409\). The subcritical fixture has \(h=N^{-4}\), and the supercritical fixture has \(h=N^{-5/2}\). The replay reports medians of 256 independently sampled configurations at each cutoff. Its critical median at \(N=2048\) is approximately \(3.37633\), and the supercritical normalized median is \(0.15081\). The finite-resolution supercritical value still includes the decaying contribution of the background. Grid refinement and quadrature refinement are checked separately.

~~~sh
python3 -B ch39-radiation-areal-double-scaling.py
~~~

Use `--sources` for the directory of pinned predecessor experiments when it is outside the sibling layout.
