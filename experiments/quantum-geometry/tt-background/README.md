# TT characteristic speeds on a scalar standing wave

In the reduced transverse-traceless (TT) and two-scalar theory, the mixed spatial Ricci vertex gives a second-order principal mixing on a one-species standing wave. The mixing is set by the transverse trace-free part of the background spatial Hessian. A nonzero projection splits the squared characteristic speeds above and below one. [Vacuum emission from the same vertex](https://github.com/the-omega-institute/trureturing-experiments/pull/1541)

## Exact background and quadratic symbol

Use the clock rest frame and the flat spatial metric. The free gradient and time kinetic coefficients are one for each canonical matter field and each unit Frobenius-norm TT polarization of \(h_{ij}\). The prescribed cubic is
\[
 \mathcal L_{\rm int}
 = -\frac{\lambda_{\rm can}}2(\Delta h_{ij})
               \partial_i\phi_h\,\partial_j\phi_l .
\]
The background \(h=\phi_l=0\), \(\phi_h=\Phi\) is an exact solution of this model whenever
\[
 (\partial_t^2-\Delta+m_h^2)\Phi=0 .
\]
Every first variation of the cubic contains a vanishing background factor. In particular, on the \(2\pi\)-periodic torus, \(\Phi=\epsilon\cos(qx)\cos(\sqrt{q^2+m_h^2}\,t)\) is admissible for integer \(q\).

The light scalar perturbation \(\chi\) and TT metric perturbation keep the quadratic interaction indicated below. Integrate the first expression in \(x^j\), using \(\partial_j\Delta h_{ij}=0\). Then integrate the Laplacian once.
\[
\begin{aligned}
 -\tfrac{\lambda_{\rm can}}2\Delta h_{ij}\,\partial_i\Phi\,\partial_j\chi
 &\ \equiv\ \tfrac{\lambda_{\rm can}}2\chi\,\Delta h_{ij}\,S_{ij}\\
 &\ \equiv\ -\tfrac{\lambda_{\rm can}}2 S_{ij}
                    \partial_\ell h_{ij}\,\partial_\ell\chi
            -\tfrac{\lambda_{\rm can}}2\chi\,\partial_\ell h_{ij}\,\partial_\ell S_{ij},
 \qquad S_{ij}=\partial_i\partial_j\Phi .
\end{aligned}
\]
The equivalences hold in the integrated action for periodic fields or compactly supported variations. The first line cancels the apparent third-order term. The last term in the second line gives at most one derivative on perturbations in the equations.

For probe direction \(n\), use an orthonormal TT basis \(e^{(1)},e^{(2)}\) in the plane normal to \(n\). At a frozen point the gradient matrix on the two TT coordinates and \(\chi\) is
\[
 C(n)=
 \begin{pmatrix}
  1&0&d_1\\
  0&1&d_2\\
  d_1&d_2&1
 \end{pmatrix},
 \qquad
 d_a=\frac{\lambda_{\rm can}}2\,e^{(a)}_{ij}S_{ij}.
\]
The kinetic matrix is the identity, and the heavy perturbation retains its independent unit-speed principal mode. The other squared characteristic speeds are
\[
 1,\qquad 1\pm\frac{|\lambda_{\rm can}|}{2}
            \|\operatorname{TT}_{n}S\|_{\mathrm F}.
\]
For a sufficiently small standing wave the matrix is positive in all directions. Wherever \(S\) has a nonzero transverse trace-free projection, the fastest squared speed exceeds one.

## Directions with unit speed

For nonzero coupling the squared speeds all equal one in a direction \(n\) precisely when \(\operatorname{TT}_{n}S=0\). A standing wave along \(x\) has this property for probes along \(x\). At a point where its Hessian is nonzero, probes along \(y\) split the speeds.

Vanishing in every direction at a point requires \(S\) to be a scalar multiple of the identity. To see this, choose each eigenvector of \(S\) in turn as \(n\). The other two eigenvalues must agree. If this holds everywhere on a smooth slice, \(\partial_j S_{ii}=\partial_i S_{ij}\) for \(i\ne j\) makes the common eigenvalue spatially constant. On the flat torus its integral is zero by periodicity. Thus unit speeds in all directions throughout that slice are equivalent to a spatially constant background profile.

There is a local exception to the torus-wide criterion. Take smooth one-species initial data equal to an affine spatial function on a ball, with zero initial velocity. The free Klein–Gordon domain of dependence gives the local solution \(\Phi(t,x)=(a+b\cdot x)\cos(m_ht)\) on the shrinking interior. Its Hessian vanishes there while its gradient can be nonzero. This again gives a unit principal symbol in that region. The statements here concern the frozen principal symbol of the reduced TT model and the specified cubic. The full metric and clock constraint system contains additional variables. [Clock trace calculation](https://github.com/the-omega-institute/trureturing-experiments/issues/1532)

## Exact replay

Use \(m_h=3\), \(m_l=2\), \(q=\lambda_{\rm can}=1\), \(\epsilon=1/2\), and freeze at \(t=0\) where \((\cos x,\sin x)=(3/5,4/5)\). The gradient and Hessian entries are \(-2/5\) and \(-3/10\). For the transverse probe the squared speeds are \(1,1\pm 3/(20\sqrt2)\), together with the independent heavy mode. The replay checks the characteristic polynomial using rational, unnormalized polarization tensors, the aligned and oblique projections, and the nonzero vacuum amplitude for the same cubic.

~~~sh
python3 ch39-tt-background.py
~~~
