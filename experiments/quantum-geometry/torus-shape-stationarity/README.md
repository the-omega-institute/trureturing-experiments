# Homogeneous torus shapes, quantum stationarity and nonlinear constraints

For a marked flat three-torus in the finite modified mediator theory with \(c_{13}=0\), the homogeneous traceless spatial metric perturbations have free-particle linear dynamics. Their Weyl algebra rules out a regular state invariant under any fixed nonzero time step. Nonlinear integrability of the same linear data has a separate restriction. With the æther aligned and mediators zero, a nonzero homogeneous shear velocity must be accompanied by a precisely related volume velocity. [Linear Peierls algebra](https://github.com/the-omega-institute/trureturing-experiments/pull/1726) · [Conrady, linearized torus modes in GR](https://arxiv.org/abs/gr-qc/0409036) · [Research issue #1727](https://github.com/the-omega-institute/trureturing-experiments/issues/1727)

## The homogeneous shape algebra

At the flat vacuum use \(u=\partial_t\), \(X_j=0\), and spatial volume \(V_0\). A spatial average of \(h^{\rm TF}_{ij}\) is invariant under every infinitesimal periodic diffeomorphism. The spatial metric gauge variation is a symmetrized spatial gradient with vanishing average. We use the marking of the torus and the gauge group connected to the identity. Write an averaged shape amplitude as \(h^{\rm TF}=2q(t)E\), with \(E\) a real constant symmetric traceless matrix and \(\operatorname{tr} E^2=1\).

The Einstein quadratic kinetic term on this amplitude is \(M_P^2 V_0\dot q^2/2\). There are no spatial gradient terms, the æther shear coefficient \(c_{13}\) vanishes, and neither the trace expansion nor the acceleration has a first-order variation on this pure shape sector. Thus the other field equations and the linear metric constraints are satisfied on this sector, and the quadratic action there is that of a free particle with inertia \(\mathcal M=M_P^2V_0\). Its canonical momentum is \(p=\mathcal M\dot q\). Equivalently the spatially averaged Peierls response in this component inverts \(-\mathcal M\partial_t^2\). Compact temporal smears with independent constant and first moments realize both canonical generators. The same calculation applies to each of the five independent traceless shape directions.

Set \(\hbar=1\) and write \(W(a,b)=\exp i(aq+bp)\) for the Weyl generators of a single such canonical pair. The free evolution acts by
\[
\alpha_t W(a,b)=W(a,b+t a/\mathcal M).
\]
Let \(\varphi(a,b)=\omega(W(a,b))\). Suppose the state is regular, so both coordinate Weyl groups are strongly continuous in its GNS representation. The Weyl multiplication rule then gives continuity of \(\varphi(a,b)\) as \(a\to0\) at each fixed \(b\).

Already invariance under a single \(t_0\ne0\) is impossible. Put \(\tau=t_0/\mathcal M\). With \(a_n=b/(n\tau)\), applying the discrete invariance \(n\) times gives \(\varphi(a_n,b)=\varphi(a_n,0)\). Passing to the limit forces \(\varphi(0,b)=1\) for all \(b\). Hence the unitary \(W(0,b)\) fixes the state vector. Conjugation by this unitary multiplies \(W(a,0)\) by the Weyl phase \(e^{iab}\) up to the convention for its sign. For \(a\ne0\), choose \(b\) with a nontrivial phase. The fixed vector forces \(\varphi(a,0)=0\). That contradicts continuity at zero and \(\varphi(0,0)=1\).

An invariant nonregular state on the single-pair Weyl algebra is \(\varphi(a,b)=1\) for \(a=0\) and \(0\) otherwise. It is the vector state of \(\lvert0\rangle\) in the momentum representation with discrete orthonormal basis indexed by real \(p\), where \(W(a,b)\lvert p\rangle=e^{ib(p+a/2)}\lvert p+a\rangle\). This provides positivity directly. Its discontinuity is on the shape-coordinate Weyl subgroup. Every regular stationary state of the full free linear torus algebra would restrict to a regular stationary state of the invariant single-pair subalgebra, so it is excluded.

## Which linear velocities integrate

For an aligned homogeneous field configuration set \(X_j=0\), take lapse \(N(t)\), no shift, and a spatially constant positive metric \(\gamma(t)\). Write \(v=\sqrt{\det\gamma}\), \(K=(2N)^{-1}\gamma^{-1}\dot\gamma\) and \(T=\operatorname{tr}K\). The acceleration and twist vanish, and the expansion equals \(T\). With the Einstein boundary term removed, the homogeneous action at \(c_{13}=0\) is proportional to
\[
\int N v \bigl[\operatorname{tr}K^2-(1+c_2)T^2\bigr]\,dt .
\]
The potential mediator source is proportional to the acceleration and vanishes, so \(X=0\) satisfies its equation. The tangential æther variation is proportional to the spatial derivative of the expansion and also vanishes. Its normal equation fixes the unit multiplier. Homogeneity gives the momentum equations. Lapse variation gives the exact vacuum constraint
\[
\|K^{\rm TF}\|^2=(2/3+c_2)T^2 .
\]
At the flat slice \(K=0\) its linearization is zero. The second variation along a smooth exact family gives \(\operatorname{tr}V^2=(1+c_2)(\operatorname{tr}V)^2\) for the first-order mixed curvature velocity \(V\). Hence a nonzero pure traceless shape velocity with zero trace cannot be integrated to an aligned homogeneous exact solution. [Brill and Deser, periodic vacuum linearization stability in GR](https://doi.org/10.1007/BF01645610) · [Carruthers and Jacobson, Bianchi I æther dynamics](https://arxiv.org/abs/1011.6466)

The obstruction for a pure homogeneous shape first variation also holds if second-order corrections are spatially dependent. Integrate the lapse equation over the flat torus and expand to second order. Its linearized lapse row about the vacuum is entirely a spatial divergence. The Einstein contribution is the linear spatial scalar curvature. The æther acceleration contribution and the term proportional to \(\beta_j X_j\) arise by varying a spatial gradient of the lapse, and give divergences. The other quadratic matter terms have zero linear lapse row at the vacuum. Thus the spatially integrated linear row annihilates any periodic second-order correction. The quadratic source for the specified homogeneous first variation is precisely the nonzero shape term in the displayed lapse constraint.

The homogeneous cone condition is sufficient within the aligned homogeneous sector. At \(N=1\) metric variation on the constraint gives
\[
\partial_t\{v[K-(1+c_2)T I]\}=0 .
\]
For symmetric initial linear data \(Q,V\) with \(\theta=\operatorname{tr}V\ne0\) satisfying the cone, define the exact family
\[
\gamma_\epsilon(t)=e^{\epsilon Q}\,
(1+\epsilon\theta t)^{2V/\theta}\, e^{\epsilon Q}.
\]
The matrix power is defined by the real symmetric \(V\) for \(1+\epsilon\theta t>0\). One has \(v=e^{\epsilon\operatorname{tr}Q}(1+\epsilon\theta t)\), \(K=\epsilon e^{-\epsilon Q} V e^{\epsilon Q}/(1+\epsilon\theta t)\), and hence \(vK,vT\) constant. Both the lapse and metric evolution equations follow. The eigenvalues of \(V/\theta\) obey the generalized Kasner sums \(\sum p_i=1\) and \(\sum p_i^2=1+c_2\). At \(\epsilon=0\) the first variation is \(2Q+2tV\). If \(\theta=0\), the cone gives \(V=0\), and a static metric family realizes the constant \(Q\).

The free algebra contains the homogeneous shape and momentum generators. The integrable aligned homogeneous velocities lie on the quadratic cone set by the lapse equation.

## Replay

The rational replay checks the discrete shear identity at the approaching arguments, a rational generalized Kasner family, and the nonzero quadratic obstruction for a pure traceless velocity. The GNS argument supplies the regular-state obstruction.

```text
python3 ch39-torus-shape-stationarity.py
```
