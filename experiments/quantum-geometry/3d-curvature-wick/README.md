# A sharp covariance threshold for the three-dimensional curvature Wick square

The three-dimensional horizontal-curl observable \(F_3\) has a spacetime-smeared Wick square on finite-particle, finite-mode vectors in a regular pure product quasifree state. For the reference-slice split with zero initial curvature response to conserved material momentum, momentum covariance of order \(|k|^{-s}\) suffices for \(s>8\). If the reference shear is nonzero and this covariance is of that order on an open oblique cone, the vacuum cutoff for a nonzero, nonnegative time test constant in space diverges for \(s\le8\), including constant covariance. [Research issue #1950](https://github.com/the-omega-institute/trureturing-experiments/issues/1950) · [Three-dimensional curvature channel](https://github.com/the-omega-institute/trureturing-experiments/pull/1949)

## Size of the full differential readout

Use the linear marked LRS model and its compact proper-time slab. For \(k=(k_h,k_z)\) with \(k_h\ne0\), set \(K=|k|\), \(r=I_h|k_h|^2+I_z k_z^2\), \(\mu=M/r\), and \(\sigma=H_x-H_z\). The gauge-invariant local observable has the modal form \(F_3=-|k_h|^2 F\), where \(F\) is the metric curl in the odd frame for the conjugate pair. Its planar oscillator law is
\[
 F''+(\mu'/\mu)F'+rF=S_k p,\qquad S_k=\frac{2\sigma |k_h| k_z}{\kappa r}
\]
on the positive member in the chosen frame. The sign on the conjugate member uses the same frame, so \(|k_h| k_z\) in the numerator means the signed \(k_n k_z\). Its value is unchanged between conjugate members. The modes with zero horizontal momentum have \(F_3=0\) by the differential symbol. The horizontal modes \(k_z=0\) retain their radiation and have \(S_k=0\).

At the reference time \(t_0\), split the data into the canonical radiation pair \((F,\mu F')\) and the material pair \((Q,p)\). The relevant curvature coefficient \(F_p\) of \(p\) in \(F\) has zero initial value and velocity. Uniformly over directions, \(F_p=O(K^{-2})\) by subtracting the instantaneous particular function \(S_k/r\) and using the oscillator energy estimate. The coefficient of \(p\) in \(F_3\) is thus \(O(1)\). For \(\operatorname{Var}p=K^{-s}/2\), choose \(\operatorname{Var}Q=K^s/2\) and zero cross covariance. These are pure independent material pairs with polynomial bounds. Take independent radiative pairs in their normalized oscillatory states. Other physical modes, which do not enter this readout, may be assigned any regular pure decoupled quasifree covariance. [Canonical split and sourced estimate](https://github.com/the-omega-institute/trureturing-experiments/pull/1945)

For the homogeneous normalized oscillator \(u=\sqrt\mu F\), use three of the frequency corrections
\[
 W_{j+1}=W_j+\frac{\omega^2+U-W_j^2-W_j''/(2W_j)+3(W_j'/W_j)^2/4}{2W_j},
 \qquad W_0=\omega=\sqrt r ,
\]
where \(U=-(\log\mu)''/2-((\log\mu)')^2/4\). At large \(K\), each step gains two powers in the scalar residual, including fixed time derivatives. The approximate normalized wave \((2W_3)^{-1/2} e^{-i\int_{t_0}^t W_3}\) has residual \(O(K^{-13/2})\). With its initial data, the exact normalized wave has error \(O(K^{-15/2})\) by the zero-data energy estimate. Undoing \(\sqrt\mu\) and applying the horizontal factor give an \(O(K^{-9/2})\) error in \(F_3\) and a leading amplitude \(O(K^{5/2})\). The finitely many small modes may use arbitrary normalized data.

## Existence above the threshold

For a smooth compactly supported spacetime test the spatial Fourier factor in the pair kernel decays arbitrarily in \(k+l\). At comparable momenta seven integrations by parts in the sum of the two radiative phases give leading pair amplitude \(O(K^{5-7})\). A radiative remainder times another radiation mode is \(O(K^{-9/2+5/2})\). Its product with a material leg is smaller for \(s>8\). The mixed and material pair amplitudes are \(O(K^{(5-s)/2})\) and \(O(K^{-s})\). Thus the diagonal squared weights are \(O(K^{-4}),O(K^{5-s}),O(K^{-2s})\). They are summable on the three-dimensional lattice if \(s>8\). For noncomparable momenta the decay in \(k+l\) controls every polynomial factor. The pair kernels are Hilbert–Schmidt. Each fixed number-preserving column likewise lies in \(\ell^2\) from spatial decay in \(k-l\). These two facts give strong Fourier-cutoff convergence on the common dense finite-particle, finite-mode domain. Real smearings give symmetric closable operators on that domain.

## Divergence from the material transient

Suppose \(\sigma(t_0)\ne0\). Fix a closed angular sector inside an open set where both horizontal and vertical components are nonzero and the state has momentum covariance comparable to \(K^{-s}\). Put \(w(t,k)=K^2S_k/r\), with a strictly nonzero absolute lower bound on \(|w(t_0,k)|\) there. Let \(a(t,\widehat k)=(r/K^2)^{1/4}/\sqrt{2M}\), and \(\varphi(t,k)=\int_{t_0}^t W_3\). The radiative mode of \(F\) has leading form \(K^{1/2}a(t,\widehat k)e^{-i\varphi(t,k)}\), with a relative error \(O(K^{-2})\) from its frequency amplitude and a smaller exact-solution error.

After subtracting \(K^{-2}w\), the forced remainder starts at \(-K^{-2}w(t_0,k)\). The homogeneous solution starting at unit displacement and zero velocity is \(a(t,\widehat k)\cos\varphi/a(t_0,\widehat k)+O(K^{-1})\), from the normalized modes. The independent initial velocity and the remaining source affect the curvature only by \(O(K^{-3})\). Therefore
\[
 F_p(t,k)=K^{-2}\left(w(t,k)-w(t_0,k)\frac{a(t,\widehat k)}{a(t_0,\widehat k)}
                                  \cos\varphi(t,k)\right)+O(K^{-3}).
\]
The estimates are uniform in the sector. Choose a nonzero smooth, nonnegative time test \(h\) constant in space. In the mixed radiative–material creation coefficient for opposite momenta, the product of \(\cos\varphi\) and \(e^{i\varphi}\) contributes \(1/2\) at zero phase. The other term oscillates at \(2\varphi\) and the instantaneous term at \(\varphi\). One integration by parts makes either oscillating integral \(O(K^{-1})\). Applying the horizontal factor to both fields gives, up to a harmless fixed phase and pair normalization, a mixed coefficient proportional to
\[
 -\sqrt{\operatorname{Var}p_k}\, K^{5/2}
  \frac{|\widehat k_h|^4 w(t_0,k)}{2a(t_0,\widehat k)}
    \int h(t)a(t,\widehat k)^2\,dt
  + O\bigl(\sqrt{\operatorname{Var}p_k}\,K^{3/2}\bigr).
\]
Its absolute leading coefficient is bounded below in the sector. The orthogonal mixed two-particle channel therefore has squared weight bounded below by a positive constant times \(K^{5-s}\) per mode. A fixed solid cone contains order \(K^3\) integer modes per dyadic shell. The vacuum norm diverges for \(s\le8\); at \(s=8\) its square grows at least logarithmically in the cutoff. This necessity applies to the specified product and initial-data split. The more general choice of correlations, self-adjoint closures in three spatial dimensions, and interacting observables remain open.

## Replay

The script checks the mixed transient by exact phase orthogonality in a frozen-coefficient oscillator control with a prescribed nonzero source. It also checks rational three-dimensional shell bounds below, at, and above the threshold. The control isolates the constant term in the analytic proof on the time-dependent background.

~~~sh
python3 -B ch39-3d-curvature-wick.py
~~~
