# Fock equivalence and scalar renormalization of isotropic time windows

On the exact isotropic radiation solution, take two nonzero smooth nonnegative compactly supported time windows uniform in space. The first differently normalized material coefficient determines both the equivalence of their pure oscillator grounds and the cutoff ground energy of the second Wick operator ordered in the first ground. With first mismatch at degrees \(d=0,1,2\) in \(|k|^{-2}\), the ground-energy defect has sharp order \(R^9,R^5,R\), respectively. When \(d=1,2\), the same Fock representation admits a positive strong resolvent limit after subtracting the exact cutoff ground energy. When \(d=0\), every scalar-shifted sequence of cutoff resolvents converges strongly to zero in the first ground representation. [Research issue #1985](https://github.com/the-omega-institute/trureturing-experiments/issues/1985) · [Material moment comparison](https://github.com/the-omega-institute/trureturing-experiments/tree/5ab7ec111619476490190d3fbd432095dc09b3be/experiments/quantum-geometry/3d-window-isotropic-order)

## Relative squeezing and the ground-energy scalar

Use the three-torus with the active horizontal-curl modes \(k_h\ne0\). For each real canonical phase of a conjugate mode pair, the isotropic material quadratic of window \(h_i\) is \(G_i(k)=w_i(k)P_i(\epsilon)\), where \(\epsilon=|k|^{-2}\), \(w_i(k)=|k_h|^2|k|^4\int h_i I^2dt\), and \(I=a^{-2}\). The normalized matrix \(P_i\) is polynomial of degree at most two in \(\epsilon\), with first diagonal entry one. Set \(\mu_i=(P_i)_{12}\) and \(s_i^2=(P_i)_{22}-\mu_i^2\). Positivity of the time Gram on the compact interval \(0\le\epsilon\le1\) bounds both \(s_i\) above and away from zero. In the canonical coordinates

\[
 X_i=(Q+\mu_i p)/\sqrt{s_i},\qquad Y_i=\sqrt{s_i}\,p,
 \qquad a_i=(X_i+iY_i)/\sqrt{2},
\]

the quadratic is \(\nu_i(X_i^2+Y_i^2)\), with \(\nu_i=w_i s_i\). The change from \(a_1\) to \(a_2\) has antilinear coefficient

\[
 \beta_k=\frac{s_1-s_2+i(\mu_2-\mu_1)}{2\sqrt{s_1s_2}}.
\]

The map \((\mu,s)\mapsto P\) and its inverse have uniform Lipschitz bounds here. Accordingly \(|\beta_k|\asymp |k|^{-2d}\) at a first mismatch of degree \(d\). Every material coefficient matches exactly when \(\beta_k=0\) at every radius. For the radiation sector use the exact uniform oscillator ground for each window. Its squeeze relative to the conformal ground decreases faster than any power of \(|k|\), because the anomalous Fourier integral does so while the number integral is positive. Relative radiation squeezing and its energy correction are summable. The inactive modes may have the same vacuum in both states.

The Shale criterion for the relative symplectic change is \(\sum_k|\beta_k|^2<\infty\), counting the independent real oscillator phases. In dimension three it holds for \(d=1,2\) and for exact matching. A degree-zero mismatch gives inequivalent pure oscillator ground representations of the same CCR. [Shale's implementability theorem](https://doi.org/10.1090/S0002-9947-1962-0137504-6)

For the second quadratic normal ordered in the first ground, each real oscillator contributes

\[
 2\nu_2\bigl(N_2-|\beta_k|^2\bigr).
\]

Indeed \(\langle N_2\rangle_1=|\beta_k|^2\). The total cutoff ground energy \(e_R\) is the sum of these negative scalar terms, including the summable radiation terms. On an oblique solid cone \(\nu_2\asymp |k|^6\), and \(\nu_2\lesssim |k|^6\) everywhere. Summing gives \(-e_R\asymp R^{9-4d}\) for each mismatch. Exact material matching leaves a finite limit for \(e_R\). These are ground-energy powers. The cutoff variance instead contains the square of the oscillator weight and has powers \(R^{15-4d}\).

## Resolvent limits in the first ground representation

When the relative antilinear part is square-summable, choose each one-mode implementer with positive vacuum overlap. The modulus of this overlap is \((1+|\beta_k|^2)^{-1/4}\). The product of the cutoff tail overlaps tends to one by summability, so the products of the local implementers and their adjoints converge strongly on finite-mode vectors and then on Fock space. Let \(U_R\) denote the finite product in the direction giving

\[
 H_R=U_R^*D_R U_R+e_R,
 \qquad D_R=d\Gamma(2\nu_2\,p_R),
\]

where \(p_R\) retains the modes of radius at most \(R\). The number cutoffs \(D_R\) converge in strong resolvent sense to \(D=d\Gamma(2\nu_2)\). Therefore \(H_R-e_R\) converges in strong resolvent sense to the positive conjugated generator \(U^*DU\). If the material matrices exactly match, the original cutoff operators also have a strong resolvent limit with the finite ordering scalar. When \(d=1,2\), the negative scalar \(e_R\) tends to minus infinity. On fixed finite occupation vectors the unshifted diagonal resolvents converge to zero, and their uniform norm bound extends this to every vector. Conjugating by \(U_R\) gives the same zero limit in the first ground representation. The first vacuum lies outside the form domain of the positive shifted limit in these two cases, since its \(2\nu_2\)-weighted expected occupations sum to \(\lim(-e_R)=\infty\).

For equivalent grounds, a general scalar subtraction \(c_R\) has a self-adjoint strong resolvent limit exactly if \(e_R-c_R\) tends to a finite number. Sufficiency follows from the shifted limit just proved. For necessity, conjugate by the strongly converging implementers and test the resolvents on the diagonal vacuum. Its limit must be a nonzero scalar multiple of the vacuum because a self-adjoint resolvent is injective. Thus \((e_R-c_R-z)^{-1}\) must converge to a nonzero number, which forces \(e_R-c_R\) to converge in \(\mathbb R\).

If \(d=0\), consider a fixed solid annular cone inside the cutoff. The first vacuum there is a product over order \(R^3\) real oscillators, with \(\nu_2\asymp R^6\) and relative squeezing bounded above and away from zero. Under the second number measurement, each such oscillator has variance \(2|\beta|^2(1+|\beta|^2)\) and uniformly bounded third absolute centered moment. For the latter bound, its even number law has generating function \((\cosh r)^{-1}(1-\tanh^2 r\,z^2)^{-1/2}\) with \(\sinh r=|\beta|\). Bounded \(r\) gives a common exponential moment near \(z=1\). Thus the sum of the centered annular energies has variance of order \(R^{15}\), and the sum of third moments divided by the variance to the three-halves power is \(O(R^{-3/2})\). The Lyapunov central limit theorem gives a continuous normal limit for the standardized energy.

The annular energy then has vanishing maximal probability in intervals of any fixed length. This follows from convergence of the standardized distribution functions uniformly to the continuous normal distribution and the growth of the standard deviation. On any fixed finite-mode initial vector, the annulus eventually lies in a separate product vacuum factor. The remaining cutoff energy adds an independent spectral variable, whose convolution cannot increase the maximal interval probability. Thus for any real scalars \(c_R\) and fixed nonreal \(z\), the norm of \((H_R-c_R-z)^{-1}\) applied to that vector tends to zero. Split its squared spectral integral into an interval of fixed radius about \(c_R+\Re z\) and the complement, and then send the radius to infinity. Density and the uniform resolvent bound give strong convergence to zero. Since the resolvent of a self-adjoint operator is injective, no scalar renormalization of this cutoff sequence gives a self-adjoint strong resolvent limit in the first ground representation at a degree-zero mismatch.

The classification uses spatially uniform temporal windows in the stipulated linear model. It leaves spatially varying time profiles and nonlinear gravity open.

## Replay

```sh
python3 -B ch39-temporal-wick-energy.py
```

The rational oscillator controls verify the antilinear coefficient and the exact normal-ordering scalar for three mismatch rates. Discrete cubic shells verify the weight exponents and the distinction between the Shale sum, the ground-energy scalar, and the second moment.
