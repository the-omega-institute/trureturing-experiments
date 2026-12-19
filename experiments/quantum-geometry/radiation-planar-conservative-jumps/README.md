# Conservative jump obstruction in the planar marked radiation model

The viscosity corner of the exact planar radiation constraint cannot persist as a planar jump of a bounded perfect radiation fluid across a regular spacetime interface with continuous nondegenerate Lipschitz metric. Its two limiting stress tensors violate the normal flux condition for every nonzero planar conormal. More generally, the fixed marked rest law admits no nontrivial planar jump conserving both material current and stress energy between positive states.

Use signature \((-+++ )\), future-directed unit timelike fluid velocity \(U\), rest material density \(n>0\), and a fixed constant \(C_{\rm mat}>0\). The marked rest law is \(\rho=C_{\rm mat}n^{4/3}\) with \(p=\rho/3\). Its stress tensor and material current are
\[
 T^{\mu\nu}=(\rho+p)U^\mu U^\nu+p g^{\mu\nu},
 \qquad J^\mu=nU^\mu .
\]
The current is the Hodge dual of the pulled-back material volume form. In a regular material chart, its densitized version is the identically conserved exterior-product current of the labels. The fixed rest law and the relation between \(n\) and the slice-frame velocity are those used in the exact constraint. [Marked radiation stress and rest law](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md) · [Material spatial gauge](https://github.com/the-omega-institute/trureturing-experiments/pull/2003)

## Jump condition at the actual reflection corner

Suppose the discontinuity is carried by a regular hypersurface with a nonzero conormal \(\xi\), and the bounded stress tensor has one-sided traces with sufficient regularity for integration by parts, for example piecewise \(W^{1,1}\). A continuous locally Lipschitz nondegenerate metric has locally bounded Christoffel symbols. The derivative of the densitized stress gives an interface term proportional to \(\xi_\mu[T^{\mu\nu}]\). A bounded connection times the bounded stress has no interface measure. Hence distributional conservation requires \(\xi_\mu[T^{\mu\nu}]=0\). The material current analogously requires \(\xi_\mu[J^\mu]=0\) when it too is conserved and has the indicated traces. Brackets denote the second one-sided value minus the first. [Relativistic jump conditions](https://doi.org/10.1103/PhysRev.74.328) · [Weak jump conditions with Lipschitz metrics](https://arxiv.org/abs/1506.04081)

At either forced reflection corner of the exact slice, the two fluid speeds have identical positive absolute value \(v\) and opposite sign. Let \(N\) be the future unit normal to the spacelike slice and \(E\) the unit planar spatial vector. The side labels can be chosen so that \(U_\pm=\gamma(N\pm vE)\), where \(\gamma=(1-v^2)^{-1/2}\). At fixed material source \(D_0\) and spatial volume density \(V_{\rm vol}\), the exact rest density is \(n=(D_0/V_{\rm vol})/\gamma\). It therefore agrees on both sides, as do \(\rho\) and \(p\). Continuity of the spacetime metric makes its pressure contribution to the jump zero. Thus
\[
 [T]=2(\rho+p)\gamma^2 v (N\otimes E+E\otimes N),\qquad
 \xi_\mu[T^{\mu\nu}]=2(\rho+p)\gamma^2 v
                  \big(\xi(N) E^\nu+\xi(E) N^\nu\big).
\]
The two vectors are independent and the coefficient is strictly positive. A nonzero planar conormal has at least one nonzero evaluation on \(N,E\), so its stress flux jump cannot vanish. In particular a choice of planar interface velocity cannot give conservation for these two traces. This conclusion uses the one-sided traces on the spacetime interface. Initial data with this corner could require a different weak development in which the states reorganize immediately. [Exact corner and opposite speeds](https://github.com/the-omega-institute/trureturing-experiments/blob/6eac954e87377024386d1aba8e2e33e41fad3fa5/experiments/quantum-geometry/radiation-four-standing-weak-reflection/README.md)

## The fixed rest law and general planar jumps

There is also a restriction independent of reflection symmetry. Consider any two strictly positive states of the same marked rest law. Define the enthalpy per material particle \(f=(\rho+p)/n=(4C_{\rm mat}/3)n^{1/3}\). The conserved signed current flux is \(j=n_-\xi(U_-)=n_+\xi(U_+)\). The stress condition is
\[
                j[fU]+[p]\xi^\sharp=0 .
\]
If \(j\ne0\), contract with \(f_+U_++f_-U_-\) and use \(g(U_\pm,U_\pm)=-1\). The two cross terms cancel. Dividing by \(j\) gives the Taub relation
\[
                [f^2]=[p](f_+/n_++f_-/n_-) .
\]
This derivation does not require a choice of interface rest frame or any normalization of \(\xi\). With \(x=(n_+/n_-)^{2/3}>0\) and the exact fixed rest law, division by \((4C_{\rm mat}^2/9)n_-^{2/3}\) gives
\[
           4(x-1)=(x^2-1)(1+1/x),
 \qquad (x-1)^3=0 .
\]
Thus \(n_+=n_-\), and the stress equation then gives \(U_+=U_-\).

If \(j=0\), the same stress equation gives \([p]=0\) because \(\xi\ne0\). The rest density again agrees. In the planar case, both velocities lie in the same two-dimensional Lorentzian plane and the nonzero planar conormal annihilates both. Its kernel in that plane is a single line, which has at most one future unit timelike vector. Hence the velocities agree in this case as well. For normal current flux zero in higher dimensions this last argument allows tangential motion. The planar restriction assumes a strictly positive state on each side and a single fixed \(C_{\rm mat}\). An entropy-dependent rest law, a vacuum boundary or a separate measure on an interface has additional data and requires its own conservation analysis.

## Replay

The standard-library replay checks the exact rational rest-law factorization for positive density powers and the stress-flux rank on finite subluminal reflection fixtures. The analytic argument covers every nonzero planar conormal and every pair of positive states of the fixed rest law.

`python3 ch39-radiation-planar-conservative-jumps.py`
