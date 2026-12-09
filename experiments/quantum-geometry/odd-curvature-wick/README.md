# A spacetime Wick square of the local odd metric curl

On the marked LRS background, the linear \(y\)-independent odd metric curl has a spacetime-smeared Wick square in a regular pure quasifree state. The centered Fourier-cutoff operators converge in Hilbert norm on finite-particle vectors of finite Fourier support. The construction uses the full cylindrical field, including the two coordinate axes, and a constant covariance for the conserved material momentum. [Research issue #1944](https://github.com/the-omega-institute/trureturing-experiments/issues/1944) · [Odd linear causal algebra](https://github.com/the-omega-institute/trureturing-experiments/pull/1943)

## The canonical pairs at a fixed epoch

Use the aligned positive-density \(c_{13}=0\) model with zero background mediator. Work on a compact proper-time interval with strictly positive smooth diagonal metric weights \(I_j=\gamma^{jj}\), and write \(Y=\gamma_{yy}=\gamma_{xx}\), \(m=M_P^2\), \(\kappa=mvY/2\), \(M=\kappa I_x I_z\) and \(H_j=\partial_t\log\gamma_{jj}/2\). Set \(\sigma=H_x-H_z\) and \(r=I_x k_x^2+I_z k_z^2\). For \(k=(k_x,0,k_z)\ne0\), the magnetic curl \(F=\partial_z b_x-\partial_x b_z\) satisfies
\[
 \ddot F+(\dot\mu/\mu)\dot F+rF=S_k p,\qquad
 \mu=M/r,\qquad S_k=2\sigma k_xk_z/(\kappa r),\qquad \dot p=0 .
\]
Here \(b_j\) is the invariant spatial connection minus the gradient of the material displacement. Gauss gives \(p=\partial_j D_j\). The electric momenta are
\[
 D_x=-i I_x k_xp/r-ik_z\mu\dot F,\qquad
 D_z=-i I_z k_zp/r+ik_x\mu\dot F .
\]
Consequently the reduced canonical one-form \(\sum_j\overline{D_j}\,\delta b_j\) is \(\overline{\mu\dot F}\,\delta F+\overline p\,\delta Q\), where \(Q=i(I_xk_x b_x+I_zk_z b_z)/r\). These formulas at the reference epoch identify two canonical pairs, with conjugate modes combined into real sine and cosine phases. The material variables are \(Q,p\). The radiation variables are \(F,\mu\dot F\), with no shift in these initial data from \(p\). Choose independent pure quasifree covariances for the two pairs at each mode. Use \(\operatorname{Var}p=\operatorname{Var}Q=1/2\) in units with \(\hbar=1\). The radiation covariance is specified below. Each pair and its inverse conversion have polynomial bounds in the wave number, giving distributional two-point functions and a regular state on the smooth linear algebra. The homogeneous connection and electric pairs may be placed in any pure Gaussian state with finite covariance. They have \(F=0\). The axial modes satisfy \(S_k=0\) and retain their radiation pairs. [Curl evolution](https://github.com/the-omega-institute/trureturing-experiments/pull/1939)

## Smoothing of the material source

Let \(K=|k|\), so \(r\) is comparable to \(K^2\) uniformly on the slab. The coefficient \(S_k\) and any fixed number of time derivatives are uniformly bounded. Write \(F_p\) for the coefficient of \(p\) in \(F\) with zero radiation data at the reference epoch. Set \(U_k=S_k/r\). Its value and each fixed-order time derivative are \(O(K^{-2})\). The remainder \(F_p-U_k\) has forcing \(-\ddot U_k-(\dot\mu/\mu)\dot U_k=O(K^{-2})\) and initial value and velocity \(O(K^{-2})\). In the energy norm \((|\dot F|^2+r|F|^2)^{1/2}\) the initial remainder has size \(O(K^{-1})\). Uniform bounds on \(\dot r/r\) and \(\dot\mu/\mu\) give a Gronwall estimate of the same order throughout the compact slab. Thus
\[
  |F_p(t,k)|\le C K^{-2}.
\]
The same estimate works forward and backward from the reference epoch. This yields a two-power improvement of the conserved momentum's contribution to the curvature.

## The radiative pair

For the homogeneous equation set \(u=\sqrt\mu F\), \(\omega=\sqrt r\) and \(U=-\tfrac12(\log\mu)''-\tfrac14((\log\mu)')^2\). Then \(\ddot u+(\omega^2+U)u=0\). With fixed \(k\), all time derivatives of \(\omega\) are \(O(K)\) and those of \(U\) are bounded. For large \(K\) define
\[
 W=\omega+\frac{U-\omega''/(2\omega)+3(\omega'/\omega)^2/4}{2\omega},
 \qquad u_*(t)=\frac{\exp(-i\int_{t_0}^t W)}{\sqrt{2W}} .
\]
Here \(W>0\) and \(W\) is comparable to \(K\). Substitution gives a residual \(O(K^{-5/2})\) for \(u_*\). Indeed \(W^2-\omega^2\) matches the order-zero correction in the numerator, and replacing \(W\) by \(\omega\) in the logarithmic derivative terms changes them by \(O(K^{-2})\). Take the exact solution \(u\) with the initial \(u_*,\dot u_*\). Their Wronskian fixes the canonical normalization. The same energy estimate gives \(|u-u_*|=O(K^{-7/2})\). The exact normalized curvature mode therefore has a leading oscillation of size \(O(K^{1/2})\) and a uniform remainder \(O(K^{-5/2})\). The time derivatives of the leading amplitude are \(O(K^{1/2})\) at every fixed order. Choose any normalized radiation data at the finitely many low modes.

## Norm convergence of the quadratic

For \(h(t,x,z)\) smooth with compact time support in the slab, expand the Wick-ordered curvature square in the two sets of creation and annihilation operators. The spatial Fourier coefficient in the pair-creation matrix is evaluated at \(k+l\). For all fixed time derivatives it decays faster than any power of \(k+l\). For two leading radiation legs, the time phase is the sum of the two \(W\) phases, with derivative \(\gtrsim |k|+|l|\). Three integrations by parts give a factor \(O((|k|+|l|)^{-3})\) multiplying the amplitudes \(O(|k|^{1/2}|l|^{1/2})\). One exact radiation remainder costs \(O(|k|^{-5/2}|l|^{1/2})\), or its transpose. A mixed radiation–material leg is bounded by \(O(|k|^{1/2}|l|^{-2})\). Two material legs are bounded by \(O(|k|^{-2}|l|^{-2})\).

Squaring and summing at comparable momenta gives respective diagonal weights \(O(K^{-4})\), \(O(K^{-4})\), \(O(K^{-3})\) and \(O(K^{-8})\), after summing the rapidly decaying factor in \(k+l\). All are summable on the two-dimensional wave lattice. Noncomparable momenta are summable directly from the arbitrary spatial decay, since then \(|k+l|\) grows with the larger mode. Thus the full pair-creation kernel is Hilbert–Schmidt, and pair annihilation uses the adjoint of the creation kernel for the conjugate test function. Both converge when acting between each fixed pair of finite particle sectors.

The number-preserving kernel uses the spatial coefficient at \(k-l\). For each fixed input \(l\) the output column is square summable, by rapid spatial decay and the polynomial bounds on the mode functions. For finite-mode, finite-particle inputs its sum converges in norm. The number-preserving kernel can grow linearly on the diagonal for a spatially uniform positive time smearing. The resulting Wick square for real \(h\) is symmetric on this dense domain and therefore closable. The construction gives a quadratic for the local curvature, while the instantaneous joint strain–vorticity density has the two-window variance obstruction. Self-adjointness, an invariant common domain, and interacting products are open here. [Two-window variance obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/1916)

## Replay

The script checks the canonical Fourier coefficients and sums exact upper bounds on the dyadic wave-number shells. It also integrates the material-driven oscillator for a smooth anisotropic coefficient fixture, comparing two step sizes and showing the bounded scaled \(K^2|F_p|\) envelope. The proof of the uniform bound uses the energy estimate.

~~~sh
python3 -B ch39-odd-curvature-wick.py
~~~
