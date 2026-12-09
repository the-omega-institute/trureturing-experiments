# Commuting scalar constraints in the marked pressure chart

An invertible material spatial gauge leaves one scalar row. On the branch where the energy available to the marked fluid exceeds its momentum norm, the row can be expressed as a constraint on a positive particle density. Under the parent hypersurface-deformation algebra, these density constraints Poisson commute at every phase point on that branch, including away from their zero set. [Research issue #2006](https://github.com/the-omega-institute/trureturing-experiments/issues/2006) · [Parent and reduced bracket conventions](https://github.com/the-omega-institute/trureturing-experiments/pull/2003)

## The positive root

Use the spatial gauge \(Z=x\) in the regular marked chart of #2003, with symplectic coordinates given by the other canonical fields. Set \(V_\gamma=\sqrt{\det\gamma}\), \(E=-\mathcal H_{\rm other}\) and \(P=(\gamma^{ij}C_i^{\rm other}C_j^{\rm other})^{1/2}\). Let \(D(Z)d^3Z\) be a prescribed smooth positive volume form on material space. At fixed \(D\), all remaining fields and brackets use the same canonical chart. In spatial gauge the profile has value \(D(x)\) and the material momentum norm is \(P\). For rest-energy law \(\rho(n)=C n^{1+w}\) with \(C>0\) and \(0\le w<1\), put
\[
q=(1+w)/2,\qquad m=C D^{1+w}V_\gamma^{-w}.
\]
The Legendre material energy for fixed \(P\) has the form
\[
\mathcal E(D,P,V_\gamma)=P u+m(1-u^2)^q
   =m(1+w u^2)(1-u^2)^{q-1},
\qquad
P=(1+w)m u(1-u^2)^{q-1},
\]
where \(0\le u<1\) is the magnitude of the normal velocity. The momentum is strictly increasing with \(u\), since its derivative is \((1+w)m(1-u^2)^{q-2}(1-wu^2)>0\), and the range is \([0,\infty)\). The derivative at fixed \(P,V_\gamma\) follows from the stationary point in the Legendre transform.
\[
\mathcal E_D=(1+w)m(1-u^2)^q/D>0.
\]
Since \(\mathcal E\) is the supremum of \(P u+m(1-u^2)^q\), it lies between \(P\) and \(P+m\), and it is at least \(m\). The strict upper endpoint \(u<1\) at the Legendre solution also gives \(\mathcal E>P\), since
\[
\mathcal E^2-P^2=m^2(1-u^2)^w(1-w^2u^2)>0.
\]
Thus \(\mathcal E\) increases from \(P\) to infinity as \(D\) increases from zero to infinity. The condition \(E>P\) exactly characterizes existence of a positive root \(D_*\) of \(\mathcal E(D_*,P,V_\gamma)=E\).

The ratio \(P/E=(1+w)u/(1+w u^2)\) determines its speed and gives a stable formula at \(P=0\).
\[
u_*=\frac{2P}{(1+w)E+\sqrt{(1+w)^2E^2-4wP^2}},
\qquad
D_*=\left[\frac{(E-Pu_*)V_\gamma^w}{C(1-u_*^2)^q}\right]^{1/(1+w)} .
\]
In particular \(u_*^2\) and \(P u_*\) are smooth functions of \(E,P^2\) across \(P=0\) when \(E>0\). If the physical action has the original fixed profile \(D_0\), its remaining scalar row vanishes exactly when \(D_*=D_0\).

## Strong Poisson commutativity

The hypothesis is that the regular parent hypersurface-deformation identities of #2003 hold for the family of fixed external profiles. Then the material spatial Dirac reduction gives
\[
\{H^D[N],H^D[M]\}_{\rm red}
   =H^D[v\cdot(M\nabla N-N\nabla M)],
\qquad
H^D[N]=\int N(\mathcal H_{\rm other}+\mathcal E(D,P,V_\gamma)).
\]
The pressure action realizes external profiles by canonical label relabeling of the corresponding constant normalizations. On a unit-period three-torus let \(\bar D=\int D\), \(d=D/\bar D\), \(d_{12}=\int_0^1d\,dz^3\), and \(d_1=\int_0^1d_{12}\,dz^2\). Choose the three relabeling coordinates as the integrals from zero to the corresponding \(z^i\) of \(d_1\), \(d_{12}/d_1\), and \(d/d_{12}\) in that coordinate. Each diagonal derivative is positive and has integral one in its own coordinate, so this is a smooth invertible identity-winding triangular map \(\psi\) with \(\det D\psi=d\). The form \(\bar D\,d^3(\psi(Z))\) is then \(D(Z)d^3Z\). The canonical change of label momenta \(\Pi=(D\psi)^\top\bar\Pi\) preserves both the label contribution to the canonical one-form and \(F^\top\Pi\). It relates the fixed-profile parent action to its constant-normalization version when the labels enter other terms only through the pulled-back material form. Thus it suffices to verify the parent algebra for all corresponding constant normalizations in that case. This argument uses the parent algebra as a hypothesis for the complete coupled theory.

At any phase point \(z_0\) with \(E(x)>P(x)\) everywhere, choose the smooth profile \(D(x)=D_*(z_0)(x)\) and hold it fixed in varying the canonical fields. At \(z_0\) the density of \(H^D\) is identically zero, so the displayed bracket vanishes for every pair of fixed lapses. Differentiating the root identity with \(D_*\) varying, then comparing to the fixed-profile variation, gives
\[
\mathrm d H^D[N]\big|_{z_0}
   =-\int N\,\mathcal E_D(z_0)\,\mathrm dD_*\big|_{z_0}.
\]
For prescribed smooth \(f,g\) choose the fixed lapses \(N=f/\mathcal E_D(z_0)\), \(M=g/\mathcal E_D(z_0)\). The Poisson bracket at a point is bilinear in these differentials, so
\[
\left\{\int f(D_*-D_0),\int g(D_*-D_0)\right\}_{\rm red}(z_0)=0 .
\]
The point \(z_0\) was arbitrary in the open positive branch. On the physical zero set the same differential comparison relates the Hamiltonian gauge directions by an invertible lapse rescaling. This construction uses external profiles to prove a statement about the original fixed-profile phase space. The material model here supplies spatial labels and a constraint on density. A choice of physical time and a self-adjoint quantum constraint family remain open.

## Check against the pure ADM criterion

For the pure ADM other sector write \(e=E/V_\gamma\), \(t=P^2/V_\gamma^2\) and \(W=D_*/V_\gamma\). This is a weight-one case of Markopoulou's scalar-density construction. In terms of \(p=\sqrt t\) and \(u=u_*\), the implicit derivative of the Legendre root gives
\[
W_e=\frac{W}{(1+w)(e-pu)},\qquad W_t=-\frac{u W_e}{2p}\quad(p>0).
\]
From the momentum equation, \((1+w)(e-pu)u/p=1-u^2\). Substitution gives
\[
\tfrac12 W W_t=t W_t^2-\tfrac14 W_e^2.
\]
This is equation (28) with density weight one. The sign change \(h=-e\) leaves the squared derivative invariant, and smoothness in \(t\) extends the identity to \(t=0\). The fixed-profile proof also applies when an independent derivation supplies the parent bracket assumptions for additional fields. [Markopoulou's weight-dependent criterion, equation (28)](https://arxiv.org/pdf/gr-qc/9601038#page=6)

## Radiation and the edge of the chart

For \(w=1/3\), put \(y=e/(1+u^2/3)\). Then \(p=(4/3)y u\) and \(W^4=y^3(1-u^2)/C^3\). For \(e=13/12\), \(p=2/3\), \(C=1\) the unique speed is \(u=1/2\) and \(W^4=3/4\).

At a fixed \(p>0\), the derivative of \(p/e=(1+w)u/(1+w u^2)\) tends to \((1-w)/(1+w)\) as \(u\to1\). Thus as \(e\downarrow p\) one has
\[
1-u^2\sim\frac{2(1+w)}{(1-w)p}(e-p),\qquad
W=\left[\frac{p}{(1+w)C}(1-u^2)^{(1-w)/2}\frac1u\right]^{1/(1+w)} .
\]
The density goes to zero as a positive constant times \((e-p)^{(1-w)/(2(1+w))}\). The exponent is \(1/4\) for radiation. At positive momentum the derivative \(W_e\) diverges there, so this density has no differentiable extension through the null edge of the branch.

## Exact replay

    python3 -B ch39-pressure-abelian-density.py

The rational fixtures invert the velocity and reconstruct \(W^4\) for radiation, including zero momentum. They check the weight-one equation using normalized implicit derivatives and verify the exact rational ratio underlying the radiation boundary power. The continuum strong-bracket statement uses the displayed variation argument.
