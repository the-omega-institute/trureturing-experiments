# Ricci recovery from ten marked Jacobi volume coefficients

Ten fixed directional Jacobi volume coefficients determine all ten Ricci components and are necessary for this scalar linear measurement. Each coefficient can also be obtained from three finite-spacing spacelike interval pairs in the supplied normal coordinates. Run `python3 ch39-timelike-ricci-volume.py` for the exact rational reconstruction and interval controls. [Experiment #1240](https://github.com/the-omega-institute/trureturing-experiments/issues/1240)

## Jacobi volume coefficient

Supply a smooth Lorentzian metric in a convex normal neighborhood of \(p\), a marked tangent frame with metric \(\eta=\operatorname{diag}(-1,1,1,1)\), and a future unit timelike direction \(u\). The screen is the positive definite space \(u^\perp\). Fix an orthonormal basis \(e_i\) of the screen and transport it parallel along \(\gamma(h)=\exp_p(hu)\). Mark a geodesic bundle through \(p\) by the three initial velocity variations \(e_i\). Let \(J(h)\) be their transverse Jacobi matrix in the transported screen, with \(J(0)=0\) and \(J'(0)=I\).

In the curvature convention \(R_{abcd}=g(R(e_c,e_d)e_b,e_a)\) of #1176, the Jacobi equation is \(J''=-\mathcal R(h)J\), where \(\mathcal R_{ij}(0)=R(e_i,u,e_j,u)\). It gives \(J(h)=hI-h^3\mathcal R(0)/6+O(h^4)\). The flat-normalized transverse volume is therefore
\[
\det\!\bigl(J(h)/h\bigr)=1-\tfrac16 h^2\operatorname{Ric}(u,u)+O(h^3).
\]
The contraction follows by taking the screen trace, because the time direction drops out by antisymmetry. The radial derivative of the exponential is the unit tangent, so this normalized screen determinant is also the inverse van Vleck determinant along the geodesic. The coefficient agrees with its expansion in this sign convention. [Poisson, Pound and Vega, §7 and Eq. (7.4)](https://arxiv.org/abs/1102.0529) · [Curvature convention #1176](https://github.com/the-omega-institute/trureturing-experiments/pull/1176)

## Ten rational directions

Take the ten spatial stereographic parameters \(b=0,\ \pm e_i^{\rm std}/3,\ (e_i^{\rm std}+e_j^{\rm std})/3\) for \(i<j\), where \(e_i^{\rm std}\) are the standard spatial axes of the marked frame. Put
\[
\gamma=\frac{1+|b|^2}{1-|b|^2},\qquad
w=\frac{2b}{1-|b|^2},\qquad u=(\gamma,w).
\]
These are rational unit timelike vectors. The canonical boost supplies the rational orthonormal screen vectors \(e_i=(w_i,e_i^{\rm std}+w_i w/(\gamma+1))\).

Write \(q(u)=\operatorname{Ric}(u,u)\), obtained from the volume coefficient by multiplication by \(-6\). The initial direction gives \(\operatorname{Ric}_{00}\). For each spatial axis, adding and subtracting the two signed-velocity results at \((\gamma,|w|)=(5/4,3/4)\) gives \(\operatorname{Ric}_{ii}\) and \(\operatorname{Ric}_{0i}\). The three directions with two nonzero spatial coordinates, \(\gamma=11/7\) and \(w_i=w_j=6/7\), then give the three \(\operatorname{Ric}_{ij}\). The exact replay uses the lexicographic upper triangle of the four-dimensional Ricci matrix and certifies determinant \(1793613375/60236288\) and inverse infinity norm \(41/9\) for the matrix of \(q\) readings. In the fixed model each coefficient is one real linear functional on the ten-dimensional space of symmetric Ricci tensors, so fewer than ten have a kernel. Every symmetric Ricci tensor occurs in the algebraic curvature model, for example from the metric and its Schouten tensor. [Ricci contraction and algebraic setup #1189](https://github.com/the-omega-institute/trureturing-experiments/pull/1189)

## Three spacelike interval pairs per direction

Fix \(0<r<1\). For each \(u,e_i\), mark the endpoints \(\exp_p(h(u+r e_i))\) and \(\exp_p(h(u-r e_i))\). Both radial directions are future timelike of squared norm \(-1+r^2\). Their separation is spacelike for small \(h>0\), since its leading direction is \(2r e_i\). Supply their squared spacelike geodesic interval \(D_i(h)=2\sigma\) in the convex normal neighborhood. This instrument uses a calibrated spacelike interval measurement for each pair. Both endpoints are supplied in normal coordinates, and the bundle-volume instrument supplies its own calibrated orthogonal volume measurement.

The signed interval expansion of #1176 gives, for \(K_i=R(u,e_i,u,e_i)\),
\[
D_i(h)=4r^2h^2-\tfrac43r^2K_i h^4+b_i h^5+O(h^6).
\]
Here \((u+r e_i)\wedge(u-r e_i)=-2r\,u\wedge e_i\), giving the quartic factor. The product of the three normalized lengths has the same quadratic coefficient as the infinitesimal Jacobi volume,
\[
\prod_{i=1}^3\sqrt{D_i(h)/(4r^2h^2)}
=1-\tfrac16\operatorname{Ric}(u,u)h^2+O(h^3).
\]
The summation uses \(K_1+K_2+K_3=\operatorname{Ric}(u,u)\) and cancels the independent Weyl parts of the leading terms. [Signed two-point expansion #1176](https://github.com/the-omega-institute/trureturing-experiments/pull/1176) · [Brewin, Eq. (11.21)](https://arxiv.org/abs/0903.2087)

For additive absolute squared-interval error at most \(\varepsilon\) in each measurement, use the linear directional estimator
\[
Q(h)=\frac{3}{4r^2h^4}\sum_i\bigl(4r^2h^2-\widetilde D_i(h)\bigr).
\]
The noiseless result is \(q(u)+a h+O(h^2)\). Taking \(2Q(h/2)-Q(h)\) cancels the linear term. Its directional error is at most \(C h^2+297\varepsilon/(4r^2h^4)\), since the three input errors sum to at most \(3\varepsilon\) and the scale weights contribute \(2\cdot16+1\). Smoothness and the finite collection of directions allow one remainder constant \(C\). The Ricci component error is at most \(41/9\) times this bound. The exact replay uses \(r=1/2\) and certifies the noise factor for independently perturbed squared-interval inputs.

The aggregate-instrument minimum counts ten scalar volume coefficients. The stated interval realization uses thirty distinct spacelike pairs at one scale or sixty interval readings at two scales. The sixteen-pair minimum in #1231 counts strictly timelike sectional pairs. [Landed strictly timelike sectional minimum](https://github.com/the-omega-institute/trureturing-experiments/tree/e1312d45d6faa1b39eb460a80d450bdc638dbdd8/experiments/quantum-geometry/timelike-ricci-optimal)

## Exact curved control

In unit de Sitter spacetime, \(R(u,e_i,u,e_i)=-1\). Each Jacobi screen column is \(\sinh(h)\) times its parallel direction, so the normalized volume starts with \(1+h^2/2\). For the boosted screen endpoints, the unit de Sitter hyperboloid formula for the ambient inner product gives the cosine of their spacelike geodesic length,
\[
\cos\sqrt{D_i(h)}=1-\frac{2r^2}{1-r^2}\sinh^2\!\bigl(h\sqrt{1-r^2}\bigr).
\]
The exact series gives \(D_i(h)=4r^2h^2+(4r^2/3)h^4+O(h^6)\), and the product of normalized interval lengths also starts with \(1+h^2/2\). [Hyperboloid interval convention #1176](https://github.com/the-omega-institute/trureturing-experiments/pull/1176)
