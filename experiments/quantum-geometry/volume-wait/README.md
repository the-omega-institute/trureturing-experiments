# Explicit hold bounds for quadratic volume-clock pinching

For the eight square radiative energies in the tensor code, complete pinching can be realized by a common normalized shape packet supported in \(0<e<1\) at every dimensionless hold \(t\ge515\,200\,000\). At any odd multiple of \(\pi/2\) above that bound, the same energy interval allows every positive pinching fraction with the controlled-controlled sign, after the three local phase calibrations. Complete pinching is impossible for \(0<t\le113\,000\) on this energy interval. These are bounds on the quadratic model's hold, in units \(t=\Delta a/\sqrt b\). [Eight-word code](https://github.com/the-omega-institute/trureturing-experiments/pull/1756) · [Exact shape-packet construction](https://github.com/the-omega-institute/trureturing-experiments/pull/1763) · [Research issue #1764](https://github.com/the-omega-institute/trureturing-experiments/issues/1764)

## A finite set of oscillatory estimates

In bit-mask order the positive radiative square roots are \(r=(120,348,664,740,705,777,961,1015)\). A common shape-energy density averages the off-diagonal correlation mask of the phases \(\exp(-it\sqrt{r_j^2+e})\). Write \(X(e)\in\mathbb R^{56}\) for the real and imaginary parts on the 28 unordered pairs. Thus \(\|X(e)\|=\sqrt{28}\).

For the first two moments of a real linear functional on \(X\), the torus frequencies needed are the differences of two coordinate vectors and the sums of two such differences. Every nonzero character has phase \(t g_n(e)\), where \(g_n(e)=\sum_j n_j\sqrt{r_j^2+e}\). Exact rational enumeration gives 868 distinct signed nonzero frequencies and
\[
\min_n |g'_n(0)|=\frac1{730380}.
\]
The total positive multiplicity of \(n\) equals the negative multiplicity and is at most two. Each summand of \(4g_n''(e)\) has absolute factor \((r_j^2+e)^{-3/2}\le 120^{-3}\). Its signed sum lies between the two unsigned sums, so \(|g_n''(e)|<3\cdot10^{-7}\) throughout \([0,1]\). Consequently \(|g_n'(e)|>10^{-6}\). Integration by parts against the uniform probability on \([0,1]\) gives
\[
\left|\int_0^1e^{it g_n(e)}\,de\right|\le
\frac{2\cdot10^6+3\cdot10^5}{|t|}.
\]
The first term bounds the two boundary evaluations and the second bounds the integral of \(g_n''/(g_n')^2\). At \(|t|\ge515\,200\,000\) each nonconstant moment is bounded by \(\delta=1/224\).

## Turning the estimates into exact masks

For a unit real functional, set \(Z(e)=\langle u,X(e)\rangle\) and \(R=\sqrt{28}\). Combining the sine and cosine coefficients on each unordered pair gives a Fourier coefficient sum of absolute values at most \(R\). The squared functional then has a coefficient sum at most \(28\). Its constant term is \(1/2\), by orthogonality of distinct signed frequencies, and the functional itself has no constant term. Thus the auxiliary uniform energy law satisfies
\[
|\mathbb E Z|\le R\delta,\qquad \mathbb E Z^2\ge\tfrac12-28\delta.
\]
Let \(h=\sup_{0<e<1} Z(e)\). If \(h\le0\), then \(Z^2\le-RZ\), inconsistent with these moment bounds. Hence \(0<h\le R\). From \(\mathbb E[(h-Z)(Z+R)]\ge0\) we obtain
\[
h\ge\frac{\mathbb E Z^2-R|\mathbb E Z|}{R}
\ge\frac1{4R}.
\]
In every real direction the support of the closed convex hull of the phase curve therefore reaches at least this far. The hull contains the centered ball of radius \(1/(4R)\). Its center is the identity correlation mask, which gives full pinching. The fixed-hold interior construction supplies smooth disjoint shape subpackets and exact convex weights for this mask. The uniform law in the oscillatory estimate only certifies the support margin.

The three pair-phase coefficients are \(-152,-156,-288\), and the cubic coefficient is \(134\). At every odd multiple of \(\pi/2\) the pair factors are \(+1\) and the cubic factor is \(-1\). Calibrate the three linear phases at \(e=0\) by local diagonal gates, a rotation of the real mask coordinates that preserves the centered ball. The limiting mask \(vv^*\), for \(v=(1,1,1,1,1,1,1,-1)\), belongs to the closed hull because \(e\downarrow0\) is allowed. For \(0<\eta\le1\), its mixture with the identity,
\[
(1-\eta)vv^*+\eta I,
\]
lies in the interior with radius at least \(\eta/(4R)\). The smooth packet construction attains it exactly, with at most 57 nonzero subpackets. This proves the exact signed Schur channel on arbitrary logical input. The packet may depend on both the chosen hold and \(\eta\).

## An obstruction at shorter holds

For the words of radiative roots \(961\) and \(1015\), the derivative of their relative square-root energy has absolute value at most \(27/975415\) on \((0,1)\). At a positive hold \(t\) the phase therefore spans an arc of length at most \(27t/975415\). If this is at most \(\pi\), a rotation places all the interior phases in the open right half-plane. Their absolutely continuous packet average is nonzero, so complete pinching cannot occur. In particular \(113\,000\cdot27/975415<157/50<\pi\). The earliest hold and an efficient clock preparation remain open.

## Replay

This standard-library script enumerates the signed frequencies, checks the derivative and arclength bounds with exact fractions, and checks the integer phase calibrations.

~~~sh
python3 -B ch39-volume-wait.py
~~~
