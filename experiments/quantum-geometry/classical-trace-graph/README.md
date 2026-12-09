# The full classical scalar row as a trace-momentum graph

Near the aligned expanding marked radiation slice, the complete classical constraints can be solved for the material label momenta and the metric trace momentum. After the regular spatial gauge, a normally attracting characteristic graph gives a unique small solution of the remaining scalar equation for each sufficiently small set of other ADM fields. The solution has controlled finite differentiability. [Research issue #2128](https://github.com/the-omega-institute/trureturing-experiments/issues/2128) · [Regular material spatial gauge](https://github.com/the-omega-institute/trureturing-experiments/pull/2003)

## The local scalar equation

Keep the physical material profile \(D_0\) fixed and positive. Use the regular parent ADM chart near the homogeneous comoving expanding solution with \(K_{0,ij}=h\gamma_{0,ij}\), \(h>0\), and constant reference trace momentum \(T_0\). After solving the material spatial constraints with \(Z=x\), write
\[
 \pi_\gamma^{ij}=\pi_{\rm tf}^{ij}+\tfrac13 T\gamma^{ij},\qquad
 \gamma_{ij}\pi_{\rm tf}^{ij}=0,\qquad u=T-T_0 .
\]
The other data consist of the configurations and all other momenta, including \(\pi_{\rm tf}\) in this decomposition. They are treated as prescribed in solving the scalar row. There are finitely many smooth field species.

The metric spatial momentum density is
\[
 \pi_\gamma^{ab}\partial_i\gamma_{ab}
       -2\partial_j(\pi_\gamma^{ja}\gamma_{ia}).
\]
Its trace contribution is exactly
\[
 -\tfrac23\bigl(\partial_iT-T\partial_i\log V_\gamma\bigr),
 \qquad V_\gamma=\sqrt{\det\gamma}.
\]
The pressure Legendre term therefore sees only \(T\) and its first spatial derivative through \(S=\gamma^{ij}C_i^{\rm other}C_j^{\rm other}\). The other scalar density depends algebraically on \(T\). Its lapse-divergence vector is independent of the metric momentum. Thus the full scalar row can be written as a smooth local function \(\mathscr H(x,u,p)=0\) with \(p=\partial_x u\). Smoothness at comoving material rest uses \(S\), on which the pressure term is smooth, rather than the square root momentum norm. [Regular ADM Legendre chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Positive material density root](https://github.com/the-omega-institute/trureturing-experiments/pull/2007)

At the background \(\mathscr H(x,0,0)=0\). The metric momentum derivative of the other scalar is \(2K_{ij}\), so \(\mathscr H_u(x,0,0)=2h\). The material momentum density vanishes there, which gives \(\mathrm dS=0\) and hence \(\mathscr H_p(x,0,0)=0\). The compact torus and the implicit function theorem give a uniform neighborhood in \((u,p)\) and one local branch
\[
                       u=F(x,p).
\]
For the background \(F_0\) is independent of \(x\), with \(F_0(0)=0\) and \(F_{0,p}(0)=0\). For each fixed integer \(m\ge1\), sufficient smallness of the prescribed data in \(C^{m+3}\) gives \(F\) close to \(F_0\) in \(C^{m+1}\) on a fixed smaller \(p\)-ball. The two extra derivatives account for spatial curvature. All neighborhoods can be chosen inside the regular chart.

## The attracting graph is exact

Use the contact Hamiltonian \(H_c=u-F(x,p)\) and \(\theta=du-p\cdot dx\). With the convention \(\theta(X)=-H_c\) and \(\iota_Xd\theta=dH_c-\theta\), its equations are
\[
 \dot x=-F_p,\qquad
 \dot p=F_x-p,\qquad
 \dot u=-p\cdot F_p-u+F .
\]
The hypersurface \(u=F(x,p)\) is invariant, since \(\dot H_c=-H_c\). The base and fibre variables therefore evolve by the first two equations. The flow of the lifted system scales the contact form by \(e^{-t}\), because \(\mathcal L_X\theta=-\theta\).

In the homogeneous base system the zero section \(p=0\) is a compact manifold of equilibria. Its linearization is
\[
 \delta\dot x=-F_{0,pp}(0)\,\delta p,\qquad
 \delta\dot p=-\delta p .
\]
The stable subspace consists of the vectors \((F_{0,pp}(0)v,v)\), with exponent \(-1\). The tangent dynamics is the identity. Normal attraction therefore dominates the tangent dynamics to every fixed finite order at the reference. For a given \(m\), sufficiently small \(C^m\) perturbations of this vector field give a nearby \(C^m\) invariant manifold by normal hyperbolic persistence. This applies when \(F\) is sufficiently \(C^{m+1}\)-close to \(F_0\). A smooth fibre cutoff can make the vector field complete and leave it unchanged near the zero section and the persistent manifold. The nearby manifold is a graph \(p=p_*(x)\), by projection onto the torus and its \(C^1\) closeness to the zero section. The smallness threshold may depend on \(m\). [Persistence of normally hyperbolic invariant manifolds](https://iumj.org/article/2158/)

Set \(u_*(x)=F(x,p_*(x))\) and let \(\varphi_t\) be the resulting flow of \(\dot x=-F_p(x,p_*(x))\) on the torus. By \(C^1\) closeness, the derivative of this base vector field has norm less than some \(\delta<1\). Hence \(\|D\varphi_{-t}\|\le e^{\delta t}\) for \(t\ge0\). The lifted graph is invariant, so the pulled-back contact form \(\lambda=du_*-p_*\cdot dx\) satisfies \(\varphi_t^*\lambda=e^{-t}\lambda\). Thus
\[
 \|\lambda\|_\infty
   =\|e^{-t}\varphi_{-t}^*\lambda\|_\infty
   \le e^{-(1-\delta)t}\|\lambda\|_\infty .
\]
It follows that \(du_*=p_*\), and in turn \(u_*\) has class \(C^{m+1}\). This graph solves \(u_*=F(x,\partial_xu_*)\) and hence the original fixed-profile scalar constraint.

If \(u,v\) are \(C^1\) solutions in the implicit neighborhood, their gradients agree at each extremum of \(u-v\) on the torus. The graph equation then gives the same value for \(u\) and \(v\) there. Their difference is zero. Thus the small solution is unique. In particular its trace momentum combines with the algebraically solved label momenta to give full classical constrained initial data. This construction concerns initial constraints in the specified regular chart. Quantizing the resulting graph and constructing interacting quantum dynamics remain open.

## Replay

    python3 -B ch39-classical-trace-graph.py

The replay solves a nonconstant conformal-metric radiation fixture using the exact pressure Legendre energy and the expanding trace branch. It compares modes and residuals on different spatial grids. The existence proof above applies to the prescribed general small ADM data.
