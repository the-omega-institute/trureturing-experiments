# A covariant retarded inverse for the frozen radiation logarithm

Let \(P=-\Box_g\) on a prescribed smooth globally hyperbolic spacetime, with the sign for which \(P=\partial_t^2-\Delta\) in Minkowski coordinates. The frozen radiation denominator has the scalar form \(D(z)=\tfrac12 z\operatorname{Log}(z/\mu^2)-C\), with \(C,\mu>0\). On smooth retarded sources on a finite time slab, define \(\log(P/\mu^2)\) by massive causal resolvents. The signed Klein–Gordon mass distribution of the flat calculation gives a two-sided inverse for \(D(P)=\tfrac12 P\log(P/\mu^2)-C\) on this space. The construction depends covariantly on the prescribed metric and propagates inside its causal cones. It supplies a scalar model operator. [Frozen symbol and its signed mass distribution](https://github.com/the-omega-institute/trureturing-experiments/blob/55e51aa64641bc93ef715344ac8fd2655d914a32/experiments/quantum-geometry/radiation-frozen-spacetime-response/README.md)

## Retarded sources and uniform bounds

Use a compact time interval lying in an open Cauchy slab and fix an incoming Cauchy slice at its lower end. Work with smooth functions vanishing near that slice and supported in the future of a compact subset of the incoming slice. The finite slab can have compact Cauchy slices. For noncompact Cauchy slices, fix a compact incoming set and require that its causal future intersected with the closed slab is contained in a compact corridor in an open globally hyperbolic extension. Take the geometry bounds on this corridor. This condition holds in the flat example and whenever the future footprints satisfy a uniform finite coordinate-speed bound on the slab. The estimates also apply on each smaller compact causal prefix. No condition at the outgoing slice is imposed. Write \(G_s\) for the zero-incoming inverse of \(P+s\). Normally hyperbolic Cauchy evolution gives a unique smooth solution and \(\operatorname{supp}G_s f\subset J_g^+(\operatorname{supp}f)\) for each real \(s\). This retarded source space is preserved by both \(P\) and \(G_s\). In particular \(G_s(P+s)=(P+s)G_s=I\) there, by zero-incoming uniqueness. [Normally hyperbolic Cauchy evolution, §3.2](https://arxiv.org/abs/0806.1036)

The following bounds hold for every finite local \(C^j\) seminorm of \(G_s f\), uniformly in \(s\ge -x\) for fixed \(x>0\). Constants can depend on the slab and the corridor. For \(s\ge0\), start with spatial energy equivalent to
\[
 \|n u\|_2^2+\|\nabla_\Sigma u\|_2^2+(1+s)\|u\|_2^2,
 \qquad u=G_s f,
\]
where \(n\) is the unit slice normal. The current for the massive wave energy contains \((1+s)|u|^2\). Its deformation terms are bounded by a geometry constant times the energy, uniformly in \(s\). The extra unit mass is absorbed into the source term \(f+u\). The energy inequality and zero incoming data therefore control the energy square root by \(C\|f\|_{L^1_tL^2}\).

For higher seminorms, covariantly differentiate the equation through order \(r\). The rough wave operator on \(\nabla^j u\) has a commutator with \(\nabla^j\) that consists of curvature and its derivatives multiplying covariant derivatives of \(u\) of order at most \(j\). This follows inductively by the curvature identity for commuting two covariant derivatives. In contrast, \(s\) is constant and commutes exactly. Use on these covariant tensors a positive fiber metric induced by the unit time normal and the spatial metric. Integrating by parts with this fiber metric yields the same derivative energy and mass term. Derivatives of the auxiliary fiber metric and of the slice geometry yield terms bounded by the energies with geometry constants, including those multiplying \((1+s)|\nabla^j u|^2\). Lower-order curvature commutators are bounded by the sum of the energies through order \(r\). Add the energy inequalities and apply Grönwall to obtain
\[
 \sum_{j\le r}\sup_t (1+s)^{1/2}\|\nabla^j u(t)\|_2
 \le C_r\sum_{j\le r}\int \|\nabla^j f(t)\|_2dt .
\]
The first derivative energies satisfy the corresponding estimate without the mass factor. The same argument for \(-x\le s\le0\) uses unit mass in the energy and absorbs the bounded actual mass as a lower-order term. Compact support in the corridor permits integration with no spatial boundary term. Slice Sobolev embedding and spatially uniform geometry on this corridor bound each fixed \(C^j\) seminorm by finitely many of these energies. This also controls time derivatives, since the tensors \(\nabla^j u\) contain all time and spatial derivatives through order \(j\), up to smooth lower-order terms.

Let \(F_j(f)\) denote a finite collection of sufficiently high source seminorms on the same corridor. The identity
\[
 G_s f=s^{-1}f-s^{-1}G_s Pf,\qquad s>0,
\]
upgrades these estimates to \(\|G_s f\|_{C^j}\le C_j(1+s_+)^{-1}F_j(f)\), where \(s_+=\max(s,0)\). It holds because \(f\) is in the preserved retarded space. When composing estimates one chooses successively more source seminorms, giving \(\|G_sG_t f\|_{C^j}\le C_j(1+s_+)^{-1}(1+t_+)^{-1}F'_j(f)\). The ordinary resolvent identity
\[
 G_s-G_t=(t-s)G_sG_t
\]
follows by applying \(P+s\) and using the same incoming condition. It gives commutation, continuity in the real mass parameter including at \(-x\) from above, and \(dG_s/ds=-G_s^2\) in all finite seminorms. The support bound passes to each convergent mass integral on the slab.

## Logarithm and factors

The limit
\[
 L(P)f=\int_0^\infty\left[\frac{f}{\mu^2+t}-G_t f\right]dt
\]
exists in each smooth seminorm. At large \(t\) the expansion above makes the combined integrand \(O(t^{-2})\). At zero the weight and the resolvent stay bounded. The operator commutes with \(P\) and every retarded resolvent. Its scalar symbol is \(\operatorname{Log}(z/\mu^2)\) on the slit plane. Define \(D(P)=\tfrac12P L(P)-C\).

Let \(x=m^2>0\) be the positive root of \(D(x)=0\), and write \(a=1/D'(x)>0\). Use \(\sigma(s)\) from the signed spectral representation of \(H(z)=1/D(z)\) in the frozen calculation. It satisfies \(\int_0^\infty\sigma(s)ds=a\), \(\sigma(s)=O(s)\) at zero and \(\sigma(s)=O(1/[s\log^2s])\) at infinity. For the trial metric define
\[
 \mathcal R=aG_{-x}-\int_0^\infty\sigma(s)G_s ds,
 \qquad B(P)=\int_0^\infty(s+x)\sigma(s) G_s ds.
\]
The seminorm estimates give convergence of both integrals. The Green identity and the mass sum show \((P-x)\mathcal R=B(P)\). Set
\[
 J(z)=\frac{D(z)}{z-x}
     =\frac12\log(x/\mu^2)+\frac12\int_0^\infty
                        \frac{z}{(z+t)(x+t)}dt .
\]
On the retarded space, the corresponding operator is
\[
 J(P)=\tfrac12\log(x/\mu^2) I
       +\tfrac12\int_0^\infty \frac{P G_t}{x+t}dt.
\]
Here \(P G_t=G_tP\), giving the required decay for convergence. For the factorization \(D(P)=(P-x)J(P)\), use \((P-x)P G_t/(x+t)=P[(x+t)^{-1}I-G_t]\) under the integral and \(x\log(x/\mu^2)/2=C\). The same large-mass cancellation that defines \(L(P)\) justifies each passage.

## The exact product of the two factors

Introduce the positive measures on \([-x,\infty)\)
\[
 d\alpha=J(x)\,\delta_{-x}+\frac{t}{2(x+t)^2}\mathbf1_{t>0}dt,
 \qquad d\beta=(s+x)\sigma(s)\mathbf1_{s>0}ds .
\]
Their Stieltjes transforms for real \(z>x\) are \(A(z)=J(z)/(z-x)\) and \(B(z)=(z-x)H(z)\). For the first, subtract \(J(x)\) in its displayed integral. For the second, use \(\int\sigma=a\) in the frozen spectral representation. The scalar product is \(A(z)B(z)=1/(z-x)\). Define \(A(P)=\int G_t\,d\alpha(t)\). The large-mass estimate gives convergence and \((P-x)A(P)=J(P)\) by the resolvent identity. In particular the atom at \(-x\) is a finite retarded operator.

The differentiable resolvent identity gives
\[
 G_sG_t=\int_0^1G_{(1-u)s+ut}^2du
\]
by integrating \(dG_r/dr=-G_r^2\), including when \(s=t\). Let \(\nu\) be the pushforward of \(\alpha\otimes\beta\otimes du\) under \((s,t,u)\mapsto (1-u)s+ut\). It is positive. The same scalar identity gives
\[
 \int_{-x}^\infty(z+r)^{-2}d\nu(r)=A(z)B(z)=\frac{1}{z-x}
      =\int_{-x}^\infty(z+r)^{-2}dr,\qquad z>x.
\]
This weighted finiteness makes \(\nu\) locally finite. To identify it, translate \(r\) to \(y=r+x\ge0\) in both measures, multiply each measure by \((1+y)^{-2}\), and push the resulting finite measures to \([0,1]\) by \(w=(1+y)^{-1}\). Equality of the two transforms near \(z=x+1\) is equality of integrals against \((1+(z-x-1)w)^{-2}\). Differentiation at \(z=x+1\) gives equality of all polynomial moments since the derivative of order \(j\) is \((-1)^j(j+1)!w^j\). The derivatives are uniformly bounded on \([0,1]\) for \(z\) in a smaller interval about \(x+1\). Polynomial approximation on the compact interval identifies the finite measures. Undo the map and weight on \(w>0\) to obtain \(d\nu(r)=\mathbf1_{[-x,\infty)}dr\).

The iterated product integral defining \(A(P)B(P)\) is absolutely convergent in every seminorm by the separated \(G_sG_t\) bound. After inserting the parameter integral it is again absolutely convergent, since \(\|G_r^2 f\|_{C^j}\le C_j(1+r_+)^{-2}F'_j(f)\) and the scalar transform bounds its integral against \(\nu\). Thus Fubini gives
\[
 A(P)B(P)=\int_{-x}^\infty G_r^2dr=G_{-x}.
\]
The last equality integrates the resolvent derivative and uses \(G_r f\to0\). Multiplying by \(P-x\) yields \(J(P)B(P)=I\). All resolvents commute on the same smooth retarded space, and the integrals commute by the same bounds, so \(B(P)J(P)=I\). It follows that \(D(P)\mathcal R=\mathcal R D(P)=I\). Every step uses zero-incoming resolvents of the same metric. Time-oriented isometries that carry the incoming slice and source along preserve the construction by uniqueness. It is also local with respect to restrictions containing the relevant past causal footprints. On Minkowski spacetime its signed representation transforms to \(H(p^2+|k|^2)\) for \(\operatorname{Re}p>m\), as in the frozen model. The geometry-dependent operator here is defined by its scalar resolvents. Deriving the full nonlocal semiclassical stress response on an inhomogeneous evolving state is a separate problem.

## Replay

Run `python3 -B ch39-radiation-covariant-frozen-inverse.py`. The companion checks exact rational causal resolvent identities, then compares the signed mass integral and the logarithmic inverse on a finite lower-triangular operator with a nontrivial nilpotent part. For an immutable source pass the frozen spacetime response README path as the sole argument.
