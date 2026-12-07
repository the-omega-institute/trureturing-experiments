# Frozen-volume Fock comparison for tensor and covector modes

Identifying the bare canonical fields at two distinct volumes gives a mode-independent tensor Bogoliubov coefficient. The tensor vacua then have vanishing overlap as the torus cutoff is removed. The same identification gives a square-summable coefficient for a massive covector with vanishing acceleration coupling. A mode-independent canonical rescaling can cancel the tensor coefficient, while the covector requires a different rescaling at unequal volumes. [Canonical volume dependence](https://github.com/the-omega-institute/trureturing-experiments/pull/1773)

## Canonical widths on the marked torus

Use the flat marked torus of coordinate side \(L\), metric scale \(s_i=e^{2a_i}\) at each frozen log volume, and \(c_{13}=0\). Compare all nonzero Fourier modes \(k=(2\pi/L)n\), \(n\in\mathbb Z^3\setminus\{0\}\). Fix the same mode labels, spatial polarizations, canonical coordinates, and momentum units at both volumes. Use unit trace norm \(\operatorname{tr}(E^\dagger E)=1\) for a tensor polarization and unit coordinate norm for a spatial covector polarization. There are two tensor polarizations and three covector components. Take the independent covector to have squared speed \(c^2>0\), mass squared \(M^2>0\), and zero acceleration coupling. Its projected curl and divergence terms at the flat frozen metric combine into the scalar spatial stiffness in every polarization.

For a real oscillator with constraint energy \(H=(A p^2+B q^2)/2\), let \(\Omega=\sqrt{AB}\) and \(\rho=\Omega/A\). The annihilator is \(\alpha=\sqrt{\rho/2}\,q+i p/\sqrt{2\rho}\). The quadratic constraint after multiplication by \(e^{3a_i}\) gives
\[
\begin{aligned}
A_T&=M_P^{-2}, & B_T&=M_P^2s_i^2|k|^2,
& \rho_{T,i}&=M_P^2s_i|k|,\\
A_X&=s_i, & B_X&=s_i c^2|k|^2+M^2s_i^2,
& \rho_{X,i}&=\sqrt{c^2|k|^2+M^2s_i}.
\end{aligned}
\]
These coefficients use the covariant spatial components of \(X\). The homogeneous tensor shape pair and the other zero modes are excluded from the positive-oscillator comparison. [Homogeneous shape sector](https://github.com/the-omega-institute/trureturing-experiments/pull/1728)

## The identity map and cutoff overlap

Under the canonical identity, the Bogoliubov coefficients are the hyperbolic cosine and sine of \(u(k)=\frac12\log(\rho_1/\rho_0)\). In particular
\[
\beta_T=\sinh(a_1-a_0),\qquad
\beta_X(k)=\sinh\!\left[\frac14\log
       \frac{c^2|k|^2+M^2s_1}{c^2|k|^2+M^2s_0}\right].
\]
The tensor coefficient is a nonzero constant when the volumes differ. For the covector, writing \(\delta=M^2(s_1-s_0)\) and \(s_{\max}=\max(s_0,s_1)\), the exact square gives the bounds
\[
\frac{\delta^2}{16(c^2|k|^2+M^2s_{\max})^2}
\ \le\
|\beta_X(k)|^2=\frac{\delta^2}{4\rho_{X,0}\rho_{X,1}(\rho_{X,0}+\rho_{X,1})^2}
\ \le\
\frac{\delta^2}{16c^4|k|^4}.
\]
In particular \(\beta_X(k)=\delta/(4c^2|k|^2)+O(|k|^{-4})\). The shell \(\|n\|_\infty=N\) has exactly \(24N^2+2\) points. Thus the tensor sum diverges, while the covector sum converges with a squared Hilbert–Schmidt tail of order \(N^{-1}\) at unequal volumes. The symplectic map is bounded in the oscillator one-particle coordinates, since the width ratios are uniformly bounded above and below over the nonzero modes. Shale's criterion gives inequivalent tensor Fock representations under the canonical identity and implementable identity comparison for the covector. [Shale, Theorem 4.1](https://doi.org/10.1090/S0002-9947-1962-0137504-6)

For the cube \(\|n\|_\infty\le N\), put \(L_N=(2N+1)^3-1\). Each opposite-momentum pair gives two real oscillators per polarization. There are \(2L_N\) real tensor oscillators and \(3L_N\) real covector oscillators. With the vacua identified in the oscillator Schrödinger representation at finite cutoff, their tensor overlap amplitude and its square are
\[
\big|\langle 0_0,0_1\rangle\big|=(\cosh(a_1-a_0))^{-L_N},
\qquad
\big|\langle 0_0,0_1\rangle\big|^2=(\cosh(a_1-a_0))^{-2L_N}.
\]
This follows by integrating the two normalized Gaussians in each real oscillator, giving overlap \((\cosh u)^{-1/2}\). The reference-mode particle number in the second tensor vacuum is \(2L_N\sinh^2(a_1-a_0)\). For \(a_1-a_0=\log 2\) the overlap is exactly \((4/5)^{L_N}\) and the particle number is \(9L_N/8\). The infinite covector product \(\prod_{n\ne0}(\cosh u_X(k))^{-3/2}\) is strictly positive by the summable square bound.

## Mode-independent canonical scales and shears

For a chosen sector let \(q_1=r q_0\), \(p_1=r^{-1}p_0+\sigma q_0\), with \(r>0\) and real \(\sigma\) constant over wave numbers. Direct substitution of the oscillator creation and annihilation operators gives
\[
\beta(k)=\frac12\left(r\sqrt{\rho_1/\rho_0}-r^{-1}\sqrt{\rho_0/\rho_1}\right)
          +\frac{i\sigma}{2\sqrt{\rho_0\rho_1}} .
\]
These transformations are bounded in the corresponding normalized one-particle coordinates. The real part must tend to zero for summability. For the tensor this forces \(r=e^{a_0-a_1}\) exactly, while for the covector it forces \(r=1\). Each sector has \(\sqrt{\rho_0\rho_1}\) comparable to \(|k|\) at high wave number. A nonzero \(\sigma\) gives an imaginary part of order \(|k|^{-1}\). Its squared sum diverges by the shell count, and its square adds to the real contribution. Hence the necessary and sufficient choices in this map family are \((r,\sigma)=(e^{a_0-a_1},0)\) for tensors and \((1,0)\) for covectors. Allowing \(r<0\) adds simultaneous sign reversal of the two canonical variables to these choices.

At unequal volumes no single positive \(r\) with a common shear implements the comparison of both sectors. Applying their respective scales with zero shear gives an implementable direct sum. This classification concerns the same marked torus and the specified family of canonical maps at two frozen volumes. In particular, evaluating the tensor rescaling \(\widetilde Q=e^aQ,\ \widetilde\Pi=e^{-a}\Pi\) while varying the clock changes the canonical one-form. Substitution gives \(\widetilde p_a=p_a-\int\widetilde\Pi\,\widetilde Q\), so a time-dependent change of canonical coordinates requires transforming the clock generator as well. The frozen comparison does not determine implementability of the covariant evolution or the interacting constraint dynamics.

## Replay

The standard-library replay verifies the exact cube and shell counts, the squeeze and overlap at \(a_1-a_0=\log 2\), the finite covector fixture with rational ratios, and the separate scale and shear contributions.

~~~sh
python3 -B ch39-frozen-volume-fock.py
~~~
