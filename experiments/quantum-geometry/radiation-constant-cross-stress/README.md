# Constant-slot ambiguity in one-event radiation stress

Consider the flat radiation metric \(g_0=(At)^2(-dt^2+dx^2)\), \(A>0\), and the massless minimally coupled scalar. For two centered quasifree Hadamard states, denote their smooth symmetric conformal covariance difference by \(C\). It solves \(P_0=\partial_t^2-\Delta\) in each slot. Fix \(X=(T,0)\), \(0<s_*<T\), and let \(\mathcal D\) be the closed past cone of \(X\) restricted to \(s_*<t\le T\). Transport both states from the background before each compact prescribed conformal metric pulse \(a=At(1+\lambda u+\mu w)\), where \(u,w\in C_c^\infty((s_*,T)\times\mathbb R^3)\). Let \(W(Y,Z)=C(Y,Z)/(A^2ss')\) for \(Y=(s,y),Z=(s',z)\).

The mixed second amplitude derivatives of the comoving energy density difference at \(X\) vanish for all such pulse directions exactly when, on \(\mathcal D\times\mathcal D\),
\[
  W(Y,Z)=h(Y)+h(Z)
 \tag{1}
\]
for some smooth solution \(h\) of the background physical scalar equation. Condition (1) gives equality of the full renormalized mean stress at \(X\) for every finite pulse of positive conformal factor. Conversely, equality of the finite comoving energy readings for all small pulses gives the mixed second condition. In the converse it suffices to test pairs of spacelike separated collar supports. [Comoving energy with compact metric directions](https://github.com/the-omega-institute/trureturing-experiments/blob/25b75ed4b8111994b6ddaf494541cd9945d15e46/experiments/quantum-geometry/radiation-one-event-energy-inverse/README.md)

## Spacelike separated patches isolate the covariance

On the truncated cone surface \(\Gamma\) away from its vertex use \(Y=(s,(T-s)\omega)\), \(r=T-s\), and \(v=T-s-|y|\) in a collar. For \(u=v^2 b\), the first potential \(V_u=s^{-1}P_0(su)\) has zero cone trace and normal derivative
\[
 j_u(s,\omega)=-\frac{4}{sr}\partial_s[sr\,b(s,r\omega)].
 \tag{2}
\]
Here \(\partial_s\) differentiates along the generator, and \(b\) is a smooth compact collar function. Take \(w=v^2 d\) in a second collar. For distinct directions \(\omega,\omega'\) the spatial separations of the cone points satisfy
\[
 |r\omega-r'\omega'|^2-(s-s')^2=2rr'(1-\omega\cdot\omega')>0.
\]
The two collar closures can therefore be chosen spacelike separated. The term \(-uV_w-wV_u\) from the mixed derivative of the potential vanishes everywhere because the supports are disjoint. The two time-ordered terms with both insertions in a covariance slot vanish in a neighborhood of the observation event because the retarded kernel cannot connect the two supports. Hence this probe pair requires no first energy measurements or symmetry of the states beyond that of the covariance.

At \(X\) the energy difference is obtained by applying
\[
 \frac{(\partial_t-t^{-1})(\partial_{t'}-(t')^{-1})+
       \nabla_x\cdot\nabla_{x'}}{2a_0(T)^4}
\]
to the evolved conformal covariance and taking coincidence. Common local geometric subtractions cancel. For the two cross-slot terms the retarded factors are cone deltas. Any contribution with one undifferentiated cone delta vanishes by the zero traces of \(V_u,V_w\). Each time derivative of the cone argument is \(1\), and each spatial derivative is the corresponding source angle at \(X\). The two normal derivative delta pairings each contribute a minus sign. Accounting for both slot orders and the cone areas gives
\[
 \partial_\lambda\partial_\mu \Delta\rho_X|_0
 =\frac{1}{16\pi^2a_0(T)^4}\iint_{\Gamma^2}
  rr'(1+\omega\cdot\omega') C(Y,Z)\,j_u(s,\omega)j_w(s',\omega')\,
  ds\,d\omega\,ds'\,d\omega' .
 \tag{3}
\]
This calculation uses separate distributions in the two source variables.

Substitute (2) and integrate by parts in \(s,s'\). The factors \(sr\,b|_\Gamma\) and \(s'r'\,d|_\Gamma\) are arbitrary smooth compact tests within their respective patches. The angular factor is independent of both times. By localization of the two tests, vanishing of (3) forces
\[
 (1+\omega\cdot\omega')\,\partial_s\partial_{s'}
  \left[\frac{C(Y,Z)}{ss'}\right]=0
\]
at each patch pair. The coefficient is positive for each nonantipodal pair. The spacelike argument applies for distinct directions, and continuity supplies the parallel and antipodal cases. For all pairs of directions the mixed derivative of \(C/(ss')\) therefore vanishes on \((s_*,T)^2\).

## Integrate the mixed difference at the vertex

Integrating over a time rectangle yields a zero four-term mixed difference. Let its two anchor times tend to \(T\) at fixed angles. The covariance is smooth at \(X\), so for every \(Y,Z\in\Gamma\) this gives
\[
 \frac{C(Y,Z)}{ss'}
 =\frac{C(Y,X)}{sT}+\frac{C(X,Z)}{Ts'}
     -\frac{C(X,X)}{T^2}.
 \tag{4}
\]
The conformal kernel represented by the right side after multiplication by \(ss'\) is a free bisolution. The function \(t\) is a free solution, so it multiplies the free covariances \(C(\cdot,X)\) and \(C(X,\cdot)\) in the opposite slot. Their difference from \(C\) vanishes on \(\Gamma\times\Gamma\). Smooth characteristic uniqueness on the backwards cone extends this equality to \(\mathcal D\times\mathcal D\) by applying the characteristic energy identity in each slot. Dividing by \(A^2 ss'\) gives (1) with \(h(Y)=W(Y,X)-\tfrac12 W(X,X)\). This \(h\) is a smooth physical wave solution since the physical constant is a wave solution. [Characteristic energy uniqueness in both slots](https://github.com/the-omega-institute/trureturing-experiments/blob/4e784396590e7cc1ff4659b8e07c37cb08000aa2/experiments/quantum-geometry/radiation-general-cone-wick/README.md)

## Finite stress and Hadamard realizations

The physical constant \(1\) transports to itself for every finite pulse. Thus the global model kernel \(h(Y)+h(Z)\) transports to \(h_a(Y)+h_a(Z)\), where \(h_a\) is the common trial wave evolution of \(h\). This kernel contributes zero to every derivative with a derivative in each physical field argument. The smooth part of the minimally coupled massless stress difference uses exactly these derivatives. A zero-order mass term or a curvature improvement would change the calculation.

When (1) holds on \(\mathcal D^2\), subtract the global model kernel defined by the displayed \(h\). The remainder vanishes on \(\mathcal D^2\). For observation arguments in the open interior of \(\mathcal D\), every retarded insertion after \(s_*\) stays in \(\mathcal D\) by the background causal order. The exact two-slot retarded evolution therefore still gives zero on the product of these interiors. The evolved remainder is smooth, so all its derivatives at \((X,X)\) vanish by continuity as the two arguments approach the vertex from the interior independently. This supplies the coincidence derivatives for finite stress equality.

For real \(h\) and a nonzero real constant \(c\), add the positive smooth rank-one kernel \((h+c)^{\otimes2}\) to one centered quasifree Hadamard state and \((h-c)^{\otimes2}\) to the other, starting from the same reference state. Their difference is \(2c[h(Y)+h(Z)]\), preserving the common antisymmetric commutator and the Hadamard wavefront condition. Taking a nonconstant wave gives a nonconstant ambiguity even for all finite stress readings. The Wick-square difference at \(X\) under these pulses generally changes because \(h_a(X)\) can change. Thus the Wick data and the stress data measure different parts of the covariance.

## Replay

The standard-library replay checks the spacelike and angular coefficients, exact integration of weighted cone entries, and a nonconstant positive rank-one example. Supply the pinned energy and general-cone Wick READMEs in that order if their neighboring copies have changed.

`python3 ch39-radiation-constant-cross-stress.py energy.md wick.md`
