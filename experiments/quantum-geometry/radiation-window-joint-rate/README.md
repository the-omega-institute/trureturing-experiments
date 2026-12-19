# Simultaneous shrinking of the observation scale and the gap between radiation windows

Consider the flat torus of unit coordinate volume with exact radiation scale factor \(a(t)=a_0\sqrt{t}\). Take the minimally coupled massless scalar with the conformal plane-wave vacuum on the nonzero modes and a fixed Gaussian reference on the homogeneous canonical mode. The conformal mode equation is free because the radiation scale factor is linear in conformal time. Use the minimally coupled energy density. Center its spatial and temporal average \(Y_\varepsilon(g)\) in the reference state and put \(X_\varepsilon(g)=2\varepsilon^4\sqrt{\mathcal L_\varepsilon}Y_\varepsilon(g)/\hbar\), with \(\mathcal L_\varepsilon=(a(\varepsilon)/\varepsilon)^3\). The radial momentum is \(P=h|n|\) for \(n\in\mathbb Z^3\setminus\{0\}\) and \(h=2\pi\varepsilon/a(\varepsilon)\).

Fix \(z_0>R>0\) in the coordinate \(z=4\sqrt{t/\varepsilon}\). Place positive windows on opposite sides of \(z_0\) at distances in \([d/2,R]\). Denote by \(S_h(d)\) the supremum of their absolute imaginary ordered vacuum covariance divided by their two vacuum standard deviations. Along any \(d=d(h)\downarrow0\) with \(h\log^2(2R/d)\to0\),
\[
 \lim_{h\downarrow0}\log^2(2R/d)[1-S_h(d)]=\pi^4/2 .
 \tag{1}
\]
For \(d=h^\beta\) and \(0<\beta\le3/2\), an explicit family of positive smooth windows realizes this rate and has an ordered Gaussian limit in every fixed normal state. In vacuum the ordered characteristic products are approximated by the Gaussian formula with their current continuum covariance up to \(o(\log^{-2}(1/h))\).

## Uniform transfer from the lattice covariance

Use \(q_g(z)=g(\sigma)/(4\sigma^2)\), where \(\sigma=t/\varepsilon\), and \(b_g=q_g'+q_g/z\) extended by zero. The exact rescaled nonzero modes are \(e^{-2iP\sqrt{\sigma}}/\sqrt{2P\sigma}\), up to a phase common to all windows. Their pair coefficient satisfies \(P B_g(P)=\widehat b_g(P)\) with \(\widehat b(P)=\int e^{-iPz}b(z)\,dz\). Their ordered covariance is
\[
 K_h^{\ne0}(g,k)=\frac{2h^3}{(2\pi)^3}\sum_{n\ne0}
   \frac{F(h|n|)}{h^2|n|^2},\qquad
 F(r)=\widehat b_g(r)\overline{\widehat b_k(r)} .
\]
Counting the full reciprocal lattice accounts for both real sine and cosine modes. Let \(M_0=\|b_g\|_2\|b_k\|_2\). For every fixed \(j\ge0\), \(\|F^{(j)}\|_\infty+\|F^{(j)}\|_1\le C_j M_0\). Differentiation of a transform gives the transform of a power of \(-iz\) times its profile. The bounds then follow from the common compact support, Plancherel and Cauchy–Schwarz. They require no uniform control of derivatives of the windows.

Apply the midpoint cubature rule to \(f(x)=F(|x|)/|x|^2\) on cubes of side \(h\). The cubes centered at \(|hn|\le2h\) and their lattice samples contribute \(O(h M_0)\), using the integrable singularity and omitting the zero sample. The linear Taylor term integrates to zero on the remaining cubes. For \(2h<|hn|\le1\), each local Hessian bound is \(C M_0|hn|^{-4}\). Their combined error is at most \(C h^5 M_0\sum_{|hn|>2h}|hn|^{-4}=O(h M_0)\). Group the centers farther out into shells of unit width. The shell with radii \(m\le|hn|<m+1\) has at most \(C m^2 h^{-3}\) centers by the volumes of the centered cubes. Its Hessian bound is at most \(C m^{-2}\sum_{j=0}^2\sup_{[m-1,m+2]}|F^{(j)}|\). Use the Hessian bound away from the origin on the first shell. The sum of these suprema over shells is bounded by the \(W^{1,1}\) norms of \(F^{(j)}\), by the fundamental theorem of calculus on intervals of length three with bounded overlap. Thus the outer cubature error is \(O(h^2 M_0)\). This gives
\[
 |K_h^{\ne0}(g,k)-K(g,k)|\le C h M_0,\qquad
 K(g,k)=\pi^{-2}\int_0^\infty F(r)\,dr .
 \tag{2}
\]
The same \(O(h M_0)\) error bound holds for the absolute cutoff \(|x|>P_*\ge1\). The cubes meeting its boundary lie in a shell of volume \(O(h P_*^2)\), within which \(|f(x)|\le C M_0/P_*^2\). Sum the midpoint errors on the remaining cubes as before.

For the homogeneous mode \(X_\varepsilon(g)\) is a centered multiple of its squared conserved momentum. The physical energy is proportional to \(a(t)^{-6}\) on that mode, so the coefficient scales as \(h^{1/2}\int g(\sigma)\sigma^{-3}d\sigma\) up to a fixed constant. On the common compact support, \(q_g(z)=z^{-1}\int_{z_0-R}^z s b_g(s)\,ds\) bounds \(\int |g|\,d\sigma\) by \(C\|b_g\|_2\). The homogeneous ordered covariance is real and \(O(h M_0)\). Hence (2) holds for the full covariance \(K_h\) as well. Since \(K(g,g)=\pi^{-1}\|b_g\|_2^2\), dividing by the standard deviations gives an \(O(h)\) error in the covariance ratio, uniformly over all admissible pairs. Thus \(|S_h(d)-S(d)|\le Ch\). Equation (1) follows from the compressed Carleman rate.

## Smooth positive windows attaining the rate

Write \(L'=\log(R/d)\). Multiply the normalized positive sine \(\sqrt2\sin(\pi s)\) on \((0,1)\) by \(\xi(s\sqrt{L'})\xi((1-s)\sqrt{L'})\), where \(\xi\) is smooth, takes values in \([0,1]\), vanishes on \((-\infty,1]\) and equals one on \([2,\infty)\). Normalize the result \(u_{L'}\) in \(L^2\). This converges in \(H^1_0(0,1)\) to the sine. On the cutoff layers the sine has magnitude \(O((L')^{-1/2})\), so the derivative error is \(O((L')^{-1/4})\) in \(L^2\).

Set
\[
 v_d(x)=(xL')^{-1/2}u_{L'}\big(\log(2x/d)/L'\big)
\]
on \((d/2,R/2)\) and extend by zero. Its norm is one. Its support lies in \([(d/2)e^{\sqrt{L'}},(R/2)e^{-\sqrt{L'}}]\). Differentiating the formula and using the uniformly bounded \(H^1\) norms gives \(\|v_d'\|_2\le C d^{-1}e^{-\sqrt{L'}}\). Put \(c_d=\int v_d\,dx\) and \(Q_d(x)=\int_0^x(v_d-c_d r)\,dy\) with a fixed nonnegative smooth unit-integral bump \(r\) in \((R/2,R)\). This primitive is nonnegative and compactly supported. The profiles \(q_g(z_0-x)=Q_d(x)\) and \(q_k(z_0+x)=Q_d(x)\) produce the desired windows. Their \(b\) profiles equal the reflected \(-v_d,v_d\) up to \(O(c_d)\) in \(L^2\). Also \(\|b'\|_2\le C(d^{-1}e^{-\sqrt{L'}}+1)\) on either window. Here the compensation bump and the derivative of \(q/z\) contribute \(O(1)\). Keep these windows at their current masses for the estimates. The covariance ratio and standardized observables are invariant under positive rescalings.

The scaled Carleman deficit has the same limit on \(u_{L'}\) as on the sine. Its Fourier quadratic form has multiplier bounded by \(C\xi^2\) at Fourier argument \(\xi\). By Cauchy–Schwarz the difference of the two quadratic forms is at most \(C\|u_{L'}-\sqrt2\sin(\pi\cdot)\|_{H^1}\). The corrections from the bump and \(q/z\) are \(O(c_d)=O(e^{-\sqrt{L'}/2})\) in the unscaled ratio, because the Carleman operator is bounded. Therefore this family realizes the coefficient in (1).

## Ordered laws along power paths

Take \(d=h^\beta\) with \(0<\beta\le3/2\) and keep nonzero modes through \(P_*=d^{-1}e^{-\sqrt{L'}/2}\). The discarded vacuum variance is \(O(e^{-\sqrt{L'}}+h)\) from the tail version of (2) and Plancherel for \(b'\). By the spectral theorem, the discarded exponential differs from the identity on the vacuum by at most its parameter times the discarded standard deviation. Telescoping gives the corresponding bound for an ordered product with any fixed finite number of factors. The homogeneous factor also has vanishing vacuum effect at order \(h^{1/2}\).

Write \(\lambda=\mathcal L_\varepsilon^{-1/2}=(h/(2\pi))^{3/2}\). A kept oscillator quadratic has the form \(Q_g=2D_g a^\dagger a+B_g a^2+\overline B_g(a^\dagger)^2\) and contributes \(\lambda Q_g\) to \(X_\varepsilon(g)\). For the massless radiation modes,
\[
 D_g(P)=\int g(\sigma)\left(P\sigma^{-2}+(8P\sigma^3)^{-1}\right)d\sigma .
\]
The window mass bound and \(|B_g|\le D_g\) give
\[
 \sup_{h\le P\le P_*}\lambda D_g(P)
 \le C(h^{1/2}+h^{3/2}d^{-1}e^{-\sqrt{L'}/2}) .
 \tag{3}
\]
Both terms are \(o(\log^{-N}(1/h))\) for every fixed \(N\) along the stated power paths.

The per-mode ordered characteristic product admits a second-order expansion whose error is controlled by its pair amplitudes. For a factor \(I+A_j=e^{is_j\lambda Q_j}\) let \(\Omega\) be the oscillator vacuum. Then \(\|A_j\Omega\|\le C\lambda|B_j|\), and \(\|A_j\Omega-is_j\lambda Q_j\Omega\|\le C\lambda^2D_j|B_j|\). The adjoints have the same estimates with opposite signs. These follow from the spectral calculus and the finite occupation sectors reached by \(Q_j^2\Omega\). For each single-factor expectation, the scalar Taylor remainder is \(O(\lambda^3D_j|B_j|^2)\). In spectral form it is bounded by \(C\lambda^3\langle\Omega,|Q_j|^3\Omega\rangle \le C\lambda^3\|Q_j\Omega\|\|Q_j^2\Omega\|\). For two ordered increments \(A_i A_j\), replace each vacuum vector by its linear term. Their errors are bounded by \(C\lambda^3(D_i+D_j)|B_i B_j|\) using the bounds for the exact and linear vectors. For three or more increments, first replace the rightmost vacuum vector by its linear term at the same cost, using \(\|A_j\|\le2\) for the intermediate factors and the vacuum bound at the left end. Apply the adjacent increment to the linear vector using its norm bound by \(|s_j|\lambda\|Q_j Q_{\rm right}\Omega\|\) times the rightmost parameter and \(\lambda\). Since \(Q_{\rm right}\Omega\) is in the two-particle sector, the resulting bound is \(C\lambda^3D_j|B_{\rm left}B_{\rm right}|\). This accounts for every term in the finite ordered expansion.

The sum of all these errors over kept modes is bounded by a constant times the right side of (3) times \(\sum_{P\le P_*}\lambda^2\sum_j|B_j|^2\). The latter sum is uniformly bounded by (2). The maximum absolute quadratic contribution of any factor is \(O(h)\) since \(|B_j|\le C/P\). The sum of absolute quadratic contributions is bounded by Cauchy–Schwarz. Taking the logarithm of the scalar product over the modes therefore adds at most \(O(h)\) plus the Taylor error. The quadratic term is the Gaussian exponent of the ordered characteristic formula with the discrete ordered covariances. Replacing those covariances by (2), and restoring the discarded modes, gives total error \(o(\log^{-2}(1/h))\) in vacuum, uniformly on compact sets of characteristic parameters.

After dividing by their vacuum standard deviations, the left and right centered observables have continuum diagonal covariances one. Their continuum cross covariance is purely imaginary and tends to \(-i\), by the reflected \(-v_d,v_d\) profiles. Their finite-scale normalized covariance deficit has the coefficient in (1). The ordered formula has the same weak limit in every fixed normal state of the reference representation. Approximate that state in trace norm by a fixed finite head tensored with the vacuum tail, and then by bounded occupation in that head and a finite-dimensional Schwartz approximation on the homogeneous factor. On the fixed head the centered coefficients tend to zero at order \(h^{1/2}\) on each of these fixed subspaces. Each head exponential converges strongly to the identity there by the spectral estimate. The tail has the vacuum limit. Products have norm one, so trace-norm approximation removes the finite-head restriction.

## Unit variance with a degenerate weak limit

Window width alone does not imply the ordered central limit. Fix a nonnegative nonzero \(\phi\in C_c^\infty((-1,1))\) and a center \(z_c>0\) in the interior of the time interval. With \(p_h=h^{-5}\), use
\[
 q_h(z)=h^{-1}\phi((z-z_c)/h)\bigl[1+h^3\cos(p_h(z-z_c))\bigr].
\]
This gives a nonnegative window, with mass bounded above and below by positive constants. It may be divided by its mass without changing its standardized observable. The leading term in \(b_h=q_h'+q_h/z\) has amplitude \(h^{-3}\) and is proportional to \(\phi((z-z_c)/h)\sin(p_h(z-z_c))\). Its \(L^2\) norm is asymptotic to \(h^{-5/2}\|\phi\|_2/\sqrt2\), by oscillatory averaging. The derivative of the unmodulated envelope is \(O(h^{-3/2})\) in \(L^2\). The other terms are smaller. The positive-frequency \(L^2\) Fourier mass of \(b_h/\|b_h\|_2\) outside \([p_h/2,3p_h/2]\) tends to zero. The two modulated Fourier packets are shifted to \(\pm p_h\), have width of order \(h^{-1}\), and have Schwartz tails in the shifted and rescaled variable. Estimate (2), with the cutoff at both band edges, transfers this concentration to the normalized lattice variance.

Write \(Z_h=X_\varepsilon(g_h)/\|b_h\|_2\). In the frequency band each real oscillator contributes \(2d_n a^\dagger a+e_n a^2+\overline e_n(a^\dagger)^2\), with \(d_n=\lambda D_{g_h}(P)/\|b_h\|_2\) and \(e_n=\lambda B_{g_h}(P)/\|b_h\|_2\). Since \(D_{g_h}(P)\ge cP\) on the band, \(d_n\ge c' h^{-1}\). The scalar quadratic has spectral bottom
\[
 -s_n=\sqrt{d_n^2-|e_n|^2}-d_n,\qquad
 0\le s_n\le |e_n|^2/d_n .
\]
Indeed a phase rotation makes the pair coefficient real and nonnegative. In canonical position and momentum with \([x,p]=i\), the quadratic is \((d_n+|e_n|)x^2+(d_n-|e_n|)p^2-d_n\). The oscillator ground energy gives the bottom. The upper bound for \(s_n\) follows by rationalizing the difference. The band is finite at each \(h>0\). Its total centered observable \(Z_h^{\rm band}\) has vacuum mean zero and spectrum bounded below by \(-S_h^{\rm band}\), where \(S_h^{\rm band}=\sum_n s_n\le C h\sum_n|e_n|^2=O(h)\) by (2). For any fixed \(\eta>0\) and small \(h\), its vacuum probability of \(|Z_h^{\rm band}|>\eta\) is bounded by \(S_h^{\rm band}/\eta\) by Markov's inequality applied to the nonnegative shift. The outside modes have vacuum variance tending to zero and commute with the band. Thus the full vacuum law of \(Z_h\) converges weakly to the point mass at zero, although its variance converges to \(1/\pi\) by (2). Dividing by its true standard deviation gives the same weak limit with unit variance for every \(h\).

## Replay

The companion verifies both pinned inputs and evaluates singular lattice quadrature, squeezed oscillator ground probabilities and modulated Fourier packet integrals. Its packet fixture uses a Gaussian envelope with an explicit transform. The compact-support argument in the proof uses rapid Fourier decay. [Fixed-window ordered covariance](https://github.com/the-omega-institute/trureturing-experiments/blob/f89db38f6f54375d3be22911d515251ac690d82a/experiments/quantum-geometry/radiation-log-endpoint-window-variance/README.md) · [Sharp continuum gap rate](https://github.com/the-omega-institute/trureturing-experiments/blob/cb2559750c560b714b32870fde58f4b9f6d67dcb/experiments/quantum-geometry/radiation-window-gap-rate/README.md)

~~~sh
python3 -B ch39-radiation-window-joint-rate.py
~~~
