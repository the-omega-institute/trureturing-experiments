# A mixed Wick density on the marked Fourier ray

For the clock-smeared strain and static vorticity on the marked reference, there is a regular quasifree state in which their two ordinary squares diverge separately. Their equal-weight sum converges on a dense domain for each smooth real spatial smearing. It gives a second-quantized number density on the projected circle with a zero commutator on the smooth finite-particle core for disjoint supports. [Marked gravitating state](https://github.com/the-omega-institute/trureturing-experiments/tree/7c568d0885a6857bc942c826c4b3f68965918439/experiments/quantum-geometry/marked-horizontal-state) · [Research issue #1889](https://github.com/the-omega-institute/trureturing-experiments/issues/1889)

## The chosen covariance of the two marked readouts

Use the fixed compact clock density and transverse spatial average of the marked strain–vorticity calculation. Normalize Haar measure on the surviving circle as \(dx/(2\pi)\), use the associated real orthonormal modes, and absorb any common spatial normalization into the positive bracket scale \(b\). With the zero mode omitted, write \(A_j,V_j\) for each real sine or cosine mode at wave number \(n\ge1\). They satisfy
\[
 [A_j,V_l]=-i b n^2\delta_{jl},\qquad [A_j,A_l]=[V_j,V_l]=0 .
\]
The equal-frequency strain brackets vanish by the spatial and material half-turn, and the cross-frequency brackets vanish by translation covariance. The vorticity variables here are the transported transverse Noether charges multiplied by their spatial curl. [Peierls pairing of marked strain and vorticity](https://github.com/the-omega-institute/trureturing-experiments/tree/28a4ae8d03f9c4996f9ec965cdb4b3d04a2c314e/experiments/quantum-geometry/gravitating-vorticity) · [Joint square cutoff obstruction](https://github.com/the-omega-institute/trureturing-experiments/tree/1254df5374b8eccdf8fd89283e6e84257836db08/experiments/quantum-geometry/marked-wick-obstruction)

Choose the centered product Gaussian of these pairs with \(\operatorname{Var}(A_j)=\operatorname{Var}(V_j)=bn^2/2\) and vanishing symmetric cross covariance. This covariance extends to the full marked linear algebra. At each of the selected nonzero Fourier modes, the normalized readout pair spans a nondegenerate symplectic plane. Its symplectic projection is expressed by the two normalized linear readouts and their symplectic dual vectors. The full marked Fourier phase space has canonical coordinates and smooth time evolution on a compact slab with polynomial symbol bounds. The fixed-clock average and the curl readout therefore have polynomial bounds as linear forms on the Cauchy data, and so do their dual vectors and the modewise symplectic projections. These modewise maps preserve smooth Fourier data. The direct sum splits the full smooth phase space into the selected canonical pairs and their symplectic complement. Take the prescribed Gaussian on the first factor and the restriction of the constructed marked state on the complement. The two factors commute. Their product gives a positive regular quasifree state with polynomially bounded covariances on smooth tests.

In this state let \(\psi=(A-iV)/\sqrt2\). After the unitary change from the real sine and cosine modes to complex modes, the cutoff field is
\[
 \psi_N(x)=\sqrt b\sum_{0<|n|\le N}|n|a_n e^{inx}.
\]
The \(a_n\) obey \([a_n,a_m^\dagger]=\delta_{nm}\) and annihilate the cyclic vector on this factor. The field is a distribution, with its commutator kernel \(-b\partial_x^2\delta(x-y)\).

## Divergence of the individual squares

For a real smooth \(f\), smear with normalized Haar measure. Acting on the cyclic vector, the only term in the scalar-subtracted square \(:A_N^2:(f)\) is \((\psi_N^\dagger)^2(f)/2\). In \(:V_N^2:(f)\) it has the opposite sign. The squared norm of either vector is
\[
 \frac{b^2}{2}\sum_{0<|n|,|m|\le N} n^2m^2\,|\widehat f(n+m)|^2 .
\]
The factor two from the two creation-operator contractions is included. For each fixed \(p=n+m\), the sum of \(n^2(p-n)^2\) over the retained pairs, divided by \(N^5\), tends to \(\int_{-1}^1 x^4\,dx=2/5\). Its normalized value is bounded by a constant independent of \(p,N\), since there are at most \(2N\) summands and each is at most \(N^4\). Dominated convergence and Parseval give
\[
 \lim_{N\to\infty}N^{-5}\|:A_N^2:(f)\Omega\|^2
 =\lim_{N\to\infty}N^{-5}\|:V_N^2:(f)\Omega\|^2
 =\frac{b^2}{5}\|f\|_2^2 .
\]
Any scalar subtraction affects only the orthogonal vacuum component. In the chosen state, a real linear combination with unequal weights has the same two-particle divergence multiplied by the square of the difference of those weights.

## The convergent sum

The two creation terms cancel at every cutoff in the equal-weight sum. Its exact expression is
\[
 :A_N^2:(f)+:V_N^2:(f)=2\int f\,\psi_N^\dagger\psi_N\,\frac{dx}{2\pi}
  =2b\,d\Gamma(P_N|D|M_f|D|P_N).
\]
Here \(|D|e^{inx}=|n|e^{inx}\), \(M_f\) multiplies by \(f\), and \(P_N\) is the nonzero-frequency cutoff. Consider the dense core of finite-particle vectors with smooth wave functions on the corresponding Cartesian powers of the circle. The truncated one-particle operators converge on smooth vectors in every Sobolev order, since \(P_N\) converges there and \(M_f\) and \(|D|\) preserve smoothness. On every finite particle sector this gives norm convergence of the cutoff sums to \(2b\,d\Gamma(|D| M_f |D|)\). The resulting symmetric operator is closable for real \(f\) and preserves the smooth core. The other marked degrees of freedom enter as an identity factor. For \(f=1\) the result is a nonzero weighted number observable with one-particle eigenvalues \(2bn^2\).

For two smooth \(f,g\) with disjoint supports, the one-particle commutator on that core is
\[
 |D|\bigl(M_f(-\partial_x^2)M_g-M_g(-\partial_x^2)M_f\bigr)|D|=0.
\]
The products vanish because the central operator is differential. The same statement holds after second quantization on the smooth finite-particle core. These support statements concern the projected spatial coordinate after the chosen fixed clock and transverse smearings. The construction leaves open nonlinear local renormalization for the full spacetime observables.

## Replay

The standard-library replay tests creation-term cancellation, the sharp divergence coefficient for a nonconstant smooth \(f\), and the differential-support commutator formula on a pair of test jets.

~~~sh
python3 -B ch39-mixed-wick-density.py
~~~
