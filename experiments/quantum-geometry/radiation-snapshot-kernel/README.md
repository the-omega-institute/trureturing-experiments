# Identifiability from late radiation stress snapshots

Use the flat radiation metric \(g_0=(At)^2(-dt^2+dx^2)\) and the incoming conformal vacuum of a massless minimally coupled scalar. Fix a nonempty finite list of positive observation times \(T_i\), and a nonnegative integer \(m\). In any open source cylinder \((a,b)\times U\) with \(0<a<b<\min_i T_i\) and \(U\subset\mathbb R^3\) nonempty and open, there is an infinite-dimensional space of real smooth compact conformal metric directions with vanishing first variation of the full stress and of its time derivatives through order \(m\) at every \((T_i,x)\), for all \(x\). The finite conformal factors \(At(1+\lambda u)\) return exactly to \(At\) outside the support of each direction. The invisible stress jets are first derivatives in \(\lambda\). An infinite set of distinct late times determines the compact direction from the first variation of either the trace or the comoving energy on the corresponding all-space slices. Any bounded accumulation is allowed, and an unbounded set also suffices.

## Cancel the denominators in the late kernel

Write \(P=\partial_t^2-\Delta\), \(V=t^{-1}P(tu)\) for the first conformal potential, and \(F\) for the variation of the normalized Wick square \(a^2\langle\phi^2\rangle_{\mathrm{ren}}\). For \(t>b\) the spatial Fourier transform of \(F\) is a fixed nonzero constant times
\[
 \int_a^b \frac{\cos(|k|(t-s))}{t-s}\widehat V(s,k)\,ds .
\]
At each \(T_i\), the off-pulse full stress variation is a local operator of order at most two in \(F\). Therefore it suffices to kill the time jets of \(F\) through order \(M=m+2\) on each full spatial slice. All spatial derivatives of any such zero slice are zero as well. [Spatial Wick response](https://github.com/the-omega-institute/trureturing-experiments/blob/e652d76e7ae783eb45db4a7e7ca7ca4c3b5db351/experiments/quantum-geometry/radiation-spatial-conformal-wick/README.md) · [Off-pulse stress](https://github.com/the-omega-institute/trureturing-experiments/blob/4d84d8b5de4e728574f04f97b228f5ef14745f0b/experiments/quantum-geometry/radiation-off-pulse-stress/README.md)

Set \(p(s)=\prod_i(T_i-s)^{M+1}\) and choose an integer \(N>\deg(sp)\). For any real \(h\in C_c^\infty((a,b)\times U)\), use \(V=pP^Nh\). After multiplication by \(p\), every term in the time derivative of the late kernel through order \(M\) at \(T_i\) has polynomial coefficient times \(\cos(|k|(T_i-s))\) or \(\sin(|k|(T_i-s))\). Each denominator was \((T_i-s)^{j+1}\) for \(j\le M\). The resulting polynomial degrees are at most \(\deg p-1\). Acting by \(\partial_s^2+|k|^2\) on either exponential \(e^{\pm i|k|s}\) times a polynomial gives the same exponential times a polynomial of lower degree. This remains true at \(k=0\). Integration by parts in \(s\) moves \((\partial_s^2+|k|^2)^N\) from \(\widehat h\) to this test and kills it. The compact source eliminates boundary terms. Thus all the required derivatives of \(\widehat F\) vanish.

## Realize the potential by a compact metric direction

Let \(L\) be multiplication by \(sp(s)\). With \(\mathrm{ad}_P(L)=PL-LP\), iterated commutators of \(P\) with \(L\) involve constant multiples of time derivatives of \(sp(s)\) and powers of \(\partial_s\). Indeed \([P,f(s)\partial_s^j]=f''(s)\partial_s^j+2f'(s)\partial_s^{j+1}\). Thus \(\mathrm{ad}_P^{d+1}(L)=0\) for \(d=\deg(sp)\). The finite identity
\[
 P\sum_{j=0}^{d}(-1)^j\mathrm{ad}_P^j(L)P^{N-1-j}
   =LP^N
\]
follows by moving \(P\) past each commutator and canceling adjacent terms. Apply the sum to \(h\) to define \(su\). Its support lies in \(\operatorname{supp}h\), so dividing by \(s>0\) gives the required smooth compact real \(u\) with \(sV=P(su)\).

The map from \(h\) to \(u\) is injective. If \(u=0\), then \(pP^Nh=0\), hence \(P^Nh=0\) since \(p>0\) on the support. The free wave operator is injective on compact spacetime functions by zero incoming Cauchy data, so iteration gives \(h=0\). As the source cylinder contains infinitely many linearly independent compact smooth functions, the invisible linear space is infinite-dimensional. This works within a fixed source cylinder. The all-space observation on an open late time interval is injective for either the trace or comoving energy. [Open-interval obstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/211258ab7fcd215e8c2845cf6e4fc2af85d90bd7/experiments/quantum-geometry/radiation-spatial-trace-return/README.md)

## Infinitely many late slices determine the linearized pulse

Let \(\mathcal S\subset(b,\infty)\) be an infinite set. Suppose the first-order trace vanishes at every spatial point for each \(T\in\mathcal S\), or impose the analogous condition for the comoving energy. Write \(B(t,k)=\widehat F(t,k)/t\). By the late stress formulas, the vanishing conditions in spatial Fourier variables are respectively
\[
  \partial_t^2 B(T,k)+|k|^2B(T,k)=0,\qquad
  \partial_t B(T,k)+\tfrac{T}{3}|k|^2B(T,k)=0 .
\]
The zero of the relevant expression is known on every measured slice. The functions of \(k\) can be differentiated at zero because the late response has compact spatial support on each finite time strip.

Induct on the order \(|\alpha|\) of the spatial multi-index. Suppose \(\partial_k^\gamma \widehat V(s,0)=0\) for every \(s\) and \(|\gamma|<|\alpha|\). This condition is vacuous at order zero. The factor \(\cos(|k|(t-s))\) is analytic at \(k=0\), as seen by its power series in \(k_1^2+k_2^2+k_3^2\). The product rule therefore gives, up to the fixed Wick normalization,
\[
  B_\alpha(t)=\partial_k^\alpha B(t,0)
    =\frac1t\int_a^b\frac{w_\alpha(s)}{t-s}\,ds,\qquad
  w_\alpha(s)=\partial_k^\alpha\widehat V(s,0).
\]
The terms with \(|k|^2B\) in the slice equations involve only lower-order \(k\) derivatives of \(B\), which vanish by the induction hypothesis and the response formula. Thus the required time derivative of \(B_\alpha\), of order two for the trace and order one for the energy, vanishes at every \(T\in\mathcal S\).

The Cauchy integral is analytic on a real interval containing \([b,\infty)\) since the source support ends strictly before \(b\). An infinite bounded sequence of distinct measured times has an accumulation there. The identity theorem supplies the zero time derivative everywhere on \((b,\infty)\). For an unbounded sequence use \(z=1/t\). There
\[
 B_\alpha(1/z)=z^2\int_a^b\frac{w_\alpha(s)}{1-sz}\,ds
\]
is holomorphic near \(z=0\). Time differentiation corresponds to \(-z^2\partial_z\), so its relevant derivative is also holomorphic there. Its infinitely many zeros approaching \(z=0\) give the same conclusion on \((b,\infty)\) by analytic continuation. In either case \(B_\alpha\) is constant or affine on the entire late half-line. Since \(B_\alpha=O(t^{-2})\), it is zero. The Cauchy jump from the open-interval proof now gives \(w_\alpha(s)=0\) for every source time. This proves the inductive step.

For each fixed \(s\), \(\widehat V(s,k)\) is entire in \(k\) by compact spatial support. Its vanishing Taylor series at zero gives \(\widehat V(s,k)=0\) for every real \(k\). Fourier injectivity and zero incoming data for \(P(tu)=0\) give \(u=0\). The argument determines the linear response for any infinite set of distinct slices strictly beyond the source with the stated time margin.

## Replay

The standard-library replay checks the finite commutator and the removal of all late denominators in exact rational arithmetic. It uses two late times, zero and nonzero spatial frequencies, and a Cauchy moment fixture for the expansion at infinite time. The proof gives the continuum construction for all frequencies, source cylinders and prescribed finite sets.

`python3 ch39-radiation-snapshot-kernel.py return.md`
