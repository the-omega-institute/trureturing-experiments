# A Lorentz edge from geodesic interval probes

In a smooth Lorentzian geometry, the signed geodesic intervals between nearby probes and marked tangent frames determine an edge isometry. Its short-edge error relative to Levi-Civita transport is of order \(h^5\). A vacuum plane wave with varying polarization attains that order. This supplies one kind of edge data for the endpoint-mark obstruction. [Research issue #1159](https://github.com/the-omega-institute/trureturing-experiments/issues/1159) · [Endpoint-mark obstruction](../endpoint-frame-marks/README.md)

## The edge rule

Work in a convex normal neighborhood. At \(x,y\) use independent marked Lorentz frames. The world function \(\sigma(x,y)\) is half the signed squared geodesic interval. The first variation gives \(-\operatorname{grad}_x\sigma(x,y)=\log_x y\), where \(\log_x\) is the local inverse of the exponential map. Let \(A_{xy}=-g_x^{-1}d_xd_y\sigma=d_y\log_x\), a map from \(T_y\) to \(T_x\). Here \(\dagger\) denotes the adjoint for the two Lorentz metrics. Symmetry of the world function gives \(A_{yx}=A_{xy}^\dagger\). [Poisson, Pound and Vega, §§3–5](https://arxiv.org/abs/1102.0529)

For small separation define
\[
Q_{xy}=A_{xy}(A_{xy}^\dagger A_{xy})^{-1/2}.
\]
Use the principal square root. In parallel frames the squared factor tends to identity, so the real binomial series in the deviation from identity defines the root locally. Similarity gives the same branch in other frames. The square root is metric-self-adjoint and invertible, which yields \(Q_{xy}^\dagger Q_{xy}=I\). Continuity puts the factor in the proper orthochronous component relative to parallel transport. Replacing the two frame coordinates independently by \(L_x,L_y\) sends \(A_{xy}\) to \(L_xA_{xy}L_y^{-1}\). Its squared factor changes by similarity with \(L_y\), so \(Q_{xy}\) becomes \(L_xQ_{xy}L_y^{-1}\). The principal matrix function also obeys \(f(AA^\dagger)=Af(A^\dagger A)A^{-1}\) for invertible \(A\). Applying this identity to the reversed edge gives \(Q_{yx}=Q_{xy}^\dagger=Q_{xy}^{-1}\). [Higham, Mehl and Tisseur](https://doi.org/10.1137/090765018)

## Leading error along the edge

Fix \(w\in T_x\). Put \(y=\exp_x(hw)\), \(\gamma(t)=\exp_x(thw)\) for \(0\le t\le1\), and identify the tangent spaces along \(\gamma\) by parallel transport. Write \(K_t\) for the metric-self-adjoint tidal operator in the Jacobi equation
\[
J''(t)=h^2 K_tJ(t),\qquad J(0)=0,\qquad J'(0)=I .
\]
This convention includes the minus sign of the curvature term in the usual Jacobi equation on the right-hand side. Locally, smoothness gives \(K_t=K_0+htK_1+O(h^2)\), with \(K_1\) the derivative in direction \(w\) in the same parallel frame. The exponential differential is \(P_{yx}J(1)\), where \(P_{yx}\) is parallel transport from \(x\) to \(y\). Thus \(A_{xy}=J(1)^{-1}P_{xy}\).

Iterating the integral equation for \(J\) gives
\[
J(1)=I+h^2\int_0^1(1-t)tK_t\,dt
+h^4\int_{0<s<t<1}(1-t)(t-s)sK_tK_s\,ds\,dt+O(h^6).
\]
The bound on the remaining terms follows from the bounded tidal operator and three or more applications of the integral operator, each with its factor \(h^2\). The linear integral is self-adjoint. The skew part of the next term uses \([K_t,K_s]=h(s-t)[K_0,K_1]+O(h^2)\), so
\[
\frac{J(1)-J(1)^\dagger}{2}=-\frac{h^5}{720}[K_0,K_1]+O(h^6).
\]
Indeed \(\int_{0<s<t<1}(1-t)(t-s)^2s\,ds\,dt=1/360\).

To pass to the polar factor, write \(J(1)=S+D\) with \(S\) self-adjoint and \(D\) skew-adjoint. Then \(S=I+O(h^2)\) and \(D=O(h^5)\). Its squared factor differs from \(S^2\) by \([S,D]-D^2=O(h^7)\). The analytic inverse square root therefore differs from \(S^{-1}\) by \(O(h^7)\), which gives the polar factor \(I+D+O(h^7)\). Inversion inverts the polar isometry. In the parallel identification, the short-edge estimate for the direction from \(y\) to \(x\) is
\[
Q_{xy}P_{yx}=I+\frac{h^5}{720}[K_0,K_1]+O(h^6).
\]
The bounds use a fixed auxiliary norm in smooth marked frames. The formula is an operator identity after identifying the endpoint tangent spaces by the true transport.

## Finite interval readings and loop curvature

Let \(e_i\) and \(f_j\) be the four marked basis vectors at \(x\) and \(y\). For a probe displacement \(r>0\) sample the four intervals between \(\exp_x(\pm r e_i)\) and \(\exp_y(\pm r f_j)\) for each pair of directions. The alternating sum divided by \(4r^2\) is the average mixed derivative of \(\sigma\) over the symmetric probe rectangle in the two parameters. Smoothness cancels the first-order errors, and uniform bounds on fourth derivatives give an \(O(r^2)\) error in each entry. Thus at most 64 exact interval readings with \(r=h^3\) estimate the mixed derivative and its polar edge to \(O(h^6)\). For a uniformly timelike edge the perturbed intervals remain timelike for small \(h\), so the readings can be obtained from squared proper times of the corresponding geodesics. If the same physical probes are expressed in new frame coordinates, the reconstructed bilinear form changes by the usual basis rule. Choosing new physical probes in uniformly bounded frames preserves the stated accuracy. Interchanging the two endpoint probe sets transposes the measured form. If every world-function reading has absolute error at most \(\varepsilon\), the mixed-difference error becomes \(O(r^2+\varepsilon/r^2)\). Taking \(r=\varepsilon^{1/4}\) for positive noise gives edge error \(O(h^5+\sqrt{\varepsilon})\) in the regime \(\varepsilon=o(h^4)\), which keeps the timelike probes within their allowed cone.

From a base point take adjacent vertices with displacements $hv$ and $hw$ in normal coordinates, and one common far vertex with displacement $h(v+w)+O(h^2)$. Join these vertices by geodesic edges of size \(O(h)\). Replacing their parallel transports by these polar edges changes the composed return map by \(O(h^5)\) in bounded frames. The coefficient at order \(h^2\) therefore agrees with the curvature action of Levi-Civita holonomy on the oriented bivector of the loop. With two future timelike directions and small enough \(h\), the two broken paths to the far corner are both future timelike. Reversing one transport in the comparison uses the inverse map on its measured edge. The interval measurements and calibration of the tangent probes are inputs. Deriving those readings and their continuum geometry from the world operator remains open.

## Rational plane-wave certificate

In the vacuum Brinkmann metric take the transverse profile
\[
K(u)=\begin{pmatrix}1&0\\0&-1\end{pmatrix}
+u\begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]
Along the central timelike geodesic \(x=0\), with affine \(u\) and linear \(v\), the adapted null frames are parallel. The nontrivial Jacobi part on the screen is obtained from \(Y''=K(u)Y\), \(Y(0)=0\), \(Y'(0)=I\), with \(J(1)=Y(h)/h\) on a segment \(0\le u\le h\). The two profile matrices do not commute. The recurrence
\[
(n+2)(n+1)Y_{n+2}=K(0)Y_n+K'(0)Y_{n-1}
\]
for Taylor coefficients yields the first polar screen entry \(h^5/360\) in row 1 column 2 for the edge from \(y\) to \(x\). The complementary screen entry has the opposite sign. Each profile matrix has row-sum norm one, so the recurrence bounds every \(Y_n\) by one in that norm. This bounds the skew tail of \(Y(h)/h\) after order five by \(2h^6/(1-h)\) entrywise. At \(h=1/1000\) the leading skew term exceeds that bound. A nonzero skew in \(J\) precludes identity for its polar factor near identity. A constant profile gives a self-adjoint Jacobi map and no correction.

Run from the repository root.

~~~sh
python3 experiments/quantum-geometry/geodesic-interval-edge/ch39-geodesic-interval-edge.py
~~~

The replay computes the inverse and principal polar series with exact rational coefficients in the four-dimensional null frame. It confirms the nonzero fifth-order coefficient, the analytic tail bound, and the covariance and reversal identities through that order with distinct rational Lorentz changes at the two endpoints. [Rational frame library](../world-operator-holonomy-markings/README.md)
