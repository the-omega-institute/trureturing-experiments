# From finite real readouts to a flat Gram

Let \(C\succeq0\) be a real symmetric matrix on \(\mathbb R^5\otimes\mathbb R^5\) with raw trace 25. Write \(C^\Gamma\) for the complex second partial transpose. The physical trace-one state is \(C/25\). The exact real product-flat model has product readouts \(\|x\|^2\|y\|^2\). Use the five vectors \(e_i\) and the ten sums \(e_i+e_j\) in each factor as in the existing octonion replay. [Test vectors](https://github.com/the-omega-institute/trureturing-experiments/blob/8e3d320a0ad0f593151a8922dc7c5f804353b2f6/experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py#L449) · [225-product loop](https://github.com/the-omega-institute/trureturing-experiments/blob/8e3d320a0ad0f593151a8922dc7c5f804353b2f6/experiments/quantum-geometry/replay/klein64-rebit-throat-tomography.py#L1009)

For unit-vector settings use \(e_i\) and \((e_i+e_j)/\sqrt2\). Let \(m=1\) for the unnormalized sums and \(m=2\) for the unit-vector settings. In either case the axis test projector is \(T_i=E_{ii}\), and the pair test is \(T_{ij}=(e_i+e_j)(e_i+e_j)^{\mathsf T}/m\), where \(E_{ij}=e_ie_j^{\mathsf T}\). Let \(d_{ab}=\langle C-I,T_a\otimes T_b\rangle_{\rm F}\) and assume \(|d_{ab}|\le\epsilon\) for all 225 settings. With unit settings these errors are 25 times the discrepancies in trace-one product expectations.

## How the finite settings control the even part

Set \(V=(C+C^\Gamma)/2-I\) and \(X=(C-C^\Gamma)/2\). Total symmetry and the two partial-transpose parities give \(V\in\operatorname{Sym}_5\otimes\operatorname{Sym}_5\) and \(X\in\operatorname{Skew}_5\otimes\operatorname{Skew}_5\). The real test data come entirely from \(V\). The dual matrices for the 15 local tests are
\[
R_i=E_{ii}-\frac12\sum_{j\ne i}(E_{ij}+E_{ji}),\qquad
R_{ij}=\frac m2(E_{ij}+E_{ji}).
\]
Indeed, \(\langle R_a,T_b\rangle_{\rm F}\) is one when \(a=b\) and zero otherwise. Hence \(V=\sum_{a,b}d_{ab}R_a\otimes R_b\). The absolute entry matrix of \(V\) is bounded entry by entry by \(\epsilon M\otimes M\), where \(M\) has diagonal one and off-diagonal entries \(h=1+m/2\). The maximum absolute row sum bounds the operator norm for a real symmetric matrix. The bound on each entry also gives a Frobenius estimate:
\[
\|V\|_{\rm op}\le(1+4h)^2\epsilon=:\eta,\qquad
\|V\|_{\rm F}\le(5+20h^2)\epsilon=:\xi.
\]
For \(m=1\) the constants are 49 and 50. For \(m=2\) they are 81 and 85.

Coordinate tests alone leave even off-diagonal entries undetected. For \(B=E_{12}+E_{21}\), the Gram \(I+\tfrac12 B\otimes B\) is PPT and has raw trace 25. Each coordinate product reads one. Using \((e_1+e_2)/\sqrt2\) in both factors gives readout \(3/2\). The two partial traces also agree with those of \(I\).

## Positivity, purity and negativity after rounding

Since \(I+X=C-V\succeq-\eta I\), the matrix \(\widehat C=I+X/(1+\eta)\) is positive semidefinite. It has trace 25 and exact real product flatness. If the input is PPT, then \(I-X=C^\Gamma-V\succeq-\eta I\) also, so \(\widehat C^\Gamma\succeq0\).

The two parity spaces are Frobenius-orthogonal, and \(V,X\) have zero trace. Thus
\[
\operatorname{tr}(C^2)=25+(1+\eta)^2\bigl(\operatorname{tr}(\widehat C^2)-25\bigr)+\|V\|_{\rm F}^2.
\]
For PPT input the exact-flat bound \(\operatorname{tr}(\widehat C^2)<(469+6\sqrt{11})/10<48.89\) gives
\[
\operatorname{tr}(C^2)<25+(1+\eta)^2(2389/100)+\xi^2.
\]
This is below 49 when the common error on the raw settings is at most \(1/22000\), or when the common error on the unit-vector settings is at most \(1/36000\). Divide by 625 for trace-one purity. The replay certifies these sufficient thresholds with rational arithmetic. [Exact-flat PPT proof](flat-product-ppt-strict-gap.md)

For positive semidefinite input, \(C^\Gamma=(1+\eta)\widehat C^\Gamma-(\eta I-V)\) and the last subtracted matrix is positive semidefinite of trace \(25\eta\). For a Hermitian matrix \(H\), the sum of absolute negative eigenvalues is \(\max_{0\preceq W\preceq I}-\operatorname{tr}(WH)\) by the spectral theorem. Applying this formula and dividing by 25 gives
\[
\mathcal N(C/25)\le(1+\eta)\mathcal N(\widehat C/25)+\eta.
\]
The upper bound \((401+60\sqrt2)/1250\) applies to \(\mathcal N(\widehat C/25)\). [Exact-flat negativity proof](flat-gram-negativity.md)

The standard-library replay checks the dual basis, the coefficient norms, the coordinate-only example and the two calibration thresholds.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-calibration.py
~~~
