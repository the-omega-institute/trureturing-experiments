# Finite differences of the full affine-weighted observable

Keep the preparation, normalization, and exact common affine label
\(\zeta\in[1,2]\) in the [matched-ratio comparison](oblique-compact-monotonicity.md).
Use the same cutoff \(R\), with \(1\le p_1<p_2\le2\) where \(p_j=\ell_jR\).
For each charge choose its own inverse slice at the common label and
its positive ray momentum so that \(b_c=1\). Both slices remain
inside the slow windows. Write \(h=p_2-p_1\).

Let \(i=I(1)/\pi,\ i_L=I_L(1)/\pi\) be the two Hankel integrals in the
[borderline proof](oblique-borderline.md). The same hypotheses give
\(0<i_L<i\) and \(i\ge4/3\). Set
\(Y=1+(\sqrt2-1)\zeta,\ B_0=Y/(1+Y),\ w_0=1-Y^{-2}\).
The full weight divided by \(R^2\) has the profile
\[
  M_*(p,\zeta)=B_0^2[1+p(i-w_0i_L)].
\]
The leading plane term \(B_0^2\) cancels from the difference. The
remaining coefficient is
\[
  s(\zeta)=B_0^2(i-w_0i_L)
           =\frac{(i-i_L)Y^2+i_L}{(1+Y)^2}\ge\frac16 .
\]
Indeed \(i-w_0i_L\ge i/Y^2\) and \((1+Y)^2\le8\) on the stated label
interval. The derivative with respect to \(Y\) equals
\(2[(i-i_L)Y-i_L]/(1+Y)^3\). Thus the exact minimum on the interval
occurs at \(Y=i_L/(i-i_L)\) clipped to its two endpoints.

Apply the [compact remainder estimate](oblique-compact-remainder.md)
at each endpoint with reference product \(\eta=p_j\) and \(b_*=b_c=1\).
For \(R\ge\max(256,R_0)\) it gives endpoint errors
\[
 E_j=C_M[R^{-1/5}+p_j R^{-1+\alpha_j}\log^2(2+R)
                   +(1+p_j)(\ell_j+x_{+,j}^{2/3})].
\]
The common constant \(C_M\) and threshold \(R_0\) come from the compact
estimate. The difference differs from \(h\,s(\zeta)\) by at most
\(E_1+E_2\). The endpoint errors alone guarantee nondecrease exactly
when their sum is at most \(h\,s(\zeta)\), and guarantee strict increase
when their sum is smaller.

On these product intervals \(R^{\alpha_j}<2\) and
\(\ell_j+x_{+,j}^{2/3}\le3/R\) for \(R\ge256\).
The function \(\log^2(2R)/R^{4/5}\) decreases there and is at most \(81/64\).
This yields \(E_j\le7C_M R^{-1/5}\). In particular, if
\(h\ge168C_M R^{-1/5}\), the normalized full weight increases by at least
\(h/12\) uniformly over the exact common labels. The unnormalized
increase is at least \(R^2h/12\).
When the two products also satisfy the matched-ratio separation
condition, the matched ratio decreases at the same cutoff and labels.

For fixed products, or convergent products with a positive limiting
gap, the normalized full-weight difference tends uniformly to the
limiting gap times \(s(\zeta)\).

The arithmetic replay verifies the error simplification, the exact
rational charge fixture, and 243 endpoint error boxes.

~~~sh
python3 -IB oblique-affine-weight-difference-check.py
~~~
