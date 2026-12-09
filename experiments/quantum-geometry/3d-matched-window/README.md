# Matched material time moments reduce the joint Wick cutoff growth

The two-window \(R^{15}\) joint variance order applies whenever the limiting material time Gram matrices of two nonnegative spatially uniform profiles are nonproportional in one nonvertical direction. Distinct overlapping time profiles can instead match nine weighted moments and make their leading material matrices agree in every direction. In this case one regular pure quasifree state gives a joint cutoff upper bound of order \(R^{11}\) for the same two combined curvature–strain probes. [Research issue #1962](https://github.com/the-omega-institute/trureturing-experiments/issues/1962) · [Strictly ordered window obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/1961)

## Leading material Grams and a finite matching criterion

On the compact marked LRS slab let \(h_1,h_2\) be nonzero smooth nonnegative time tests with constant spatial factor. Use the fixed material coordinate \(\theta(t)=\int_{t_0}^t f^{-1}\). For \(K=|k|\), \(\lambda=|k_h|>0\), put
\[
 R_{\widehat k}(t)=I_h(t)|\widehat k_h|^2+I_z(t)\widehat k_z^2,\qquad
 N_j(\widehat k)=\int h_j(t)R_{\widehat k}(t)^2
        \begin{pmatrix}1&\theta(t)\\\theta(t)&\theta(t)^2\end{pmatrix}dt .
\]
The leading material block of the unscaled combined positive matrix is \(\lambda^2K^4 N_j\). Each \(N_j\) is uniformly positive definite on the sphere because \(R_{\widehat k}\) is uniformly positive and \(\theta\) strictly increases on the support of a nonzero test. If \(N_1,N_2\) fail to be proportional at any nonvertical direction, continuity gives a closed solid cone away from zero horizontal momentum on which they remain nonproportional. The high-mode covariance compactness argument then gives the same state-independent \(R^{15}\) lower bound as for strictly ordered windows. The upper bound from an unscaled regular product covariance is unchanged. The time ordering in the earlier proof was a sufficient test for nonproportionality.

Equality of the nine real moments
\[
 \int h_1(t) I_h(t)^a I_z(t)^{2-a}\theta(t)^b\,dt
  =\int h_2(t)I_h(t)^a I_z(t)^{2-a}\theta(t)^b\,dt ,
 \qquad a,b\in\{0,1,2\},
\]
ensures \(N_1=N_2\) in all directions, by expanding \(R_{\widehat k}^2\). Such distinct nonnegative smooth profiles exist on any open time interval inside the slab. Start with a nonnegative smooth test \(h_0\) positive on a smaller interval. Choose ten nonzero smooth bumps with disjoint supports inside that smaller interval. Their nine moment vectors have a nonzero linear relation. The corresponding sum \(g\) is a nonzero smooth function with all nine moments zero because the bumps have disjoint supports. Choose \(\epsilon>0\) small enough that \(h_0\pm\epsilon g\) stay nonnegative. Both profiles have the same moments as \(h_0\) and they are distinct. The construction can use a support on which the shear is bounded away from zero.

## A common preparation with smaller growth

Assume \(N_1,N_2\) are proportional for each nonvertical direction. The matching condition above is one sufficient case. On every nonzero horizontal mode choose the pure material ground covariance for \(N_1(\widehat k)\). It is also the ground covariance for \(N_2(\widehat k)\) because positive scalar weights do not change that covariance. The covariance and its inverse are uniformly bounded. Use independent radiative oscillator coordinates with the three-frequency-correction vacuum from the three-dimensional curvature construction. This gives a single regular pure product state because its Fourier covariances and their coordinate changes have polynomial bounds. Exactly vertical modes contribute neither readout. [Radiative WKB estimate](https://github.com/the-omega-institute/trureturing-experiments/pull/1951)

In that state the leading material block \(\lambda^2 K^4 N_j\) has no centered vacuum pair-creation contribution. The coefficient \(\theta+O(K^{-2})\) of \(p\) in \(q\) changes the strain material matrix by \(O(K^4)\) using \(\lambda\le K\). The strain's radiative displacement has size \(O(K^{-5/2})\) per unit canonical amplitude, so strain's mixed block is \(O(K^{7/2})\) and its pure radiative block is \(O(K)\). The material curvature has size \(O(1)\) per unit momentum after the horizontal derivatives, so it contributes \(O(1)\) to the pure material matrix and \(O(K^{5/2})\) to the mixed block.

The radiation-only curvature pair coefficients have size \(O(K^{-2})\) after seven time integrations by parts on the sum phase and the third-correction WKB error estimate. The number-preserving radiative component can remain of order \(K^5\). Since the covariance in each spatial mode is the product pure state just specified, the vacuum variance of its centered quadratic depends only on the pair-creation coefficients. All surviving pair blocks are \(O(K^4)\), so the mode variance is \(O(K^8)\). Summing over \(K\le R\) in the three-dimensional lattice, with no intermode covariance in this state, yields \(O(R^{11})\) for the sum of the two variances. The result is an upper bound for matched leading material Grams. Convergence and the optimal remaining cutoff power in this case are open.

## Replay

The rational control uses affine inverse metric coefficients and a linear material clock. Two different positive mixtures of the same six translated polynomial bumps match all nine moments by a fifth finite difference. It also checks several Gram matrices and the three-dimensional shell power. The smooth existence proof on general backgrounds uses the ten bump functions above.

~~~sh
python3 -B ch39-3d-matched-window.py
~~~
