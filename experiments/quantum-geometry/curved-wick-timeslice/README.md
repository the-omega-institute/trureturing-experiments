# Time-slice transfer for curved local curl polynomials

This scratch proves the compact-cutoff transfer for the normalized local curl
sector of the curved LRS state. It uses the exact two-field operator of #1788
and the nonaxial projector \(\Pi=1-\operatorname{avg}_{x,y}\). The transfer
acts on compact test sections and on the axial-free physical solution quotient.
It is a free, linear result. Nonlinear gauge invariance and interacting
time-slice maps remain outside the claim.

## Operator and curl sector

Write \(q=(A,Y)^{\mathsf T}\) for the normalized covariant æther curl and
mediator curl. The local fields are
\[
 j=s\,\operatorname{diag}(M_P\sqrt\alpha,1)\operatorname{curl}_{xy}(w,X_y),
 \qquad W_j=(-\Delta_\perp)W_q .
\]
After the fixed gauge and the Legendre reduction of #1788, each nonaxial
Fourier mode obeys the same formally self-adjoint two-field equation
\[
 Pq=-\partial_t^2q+\mathsf A(t,D)q+\mathsf B(t,D)\partial_tq
       +\partial_t\!\bigl(\mathsf B(t,D)^{\mathsf T}q\bigr).
\]
The coefficient matrices are the real form of
\[
 \tfrac12(|\dot q|^2-q^{\mathsf T}Vq)-\beta Y(\dot A-hA)
\]
with spatial terms \(s|\mathcal C\nabla_\perp q|^2+s^{-4}|\mathcal C\partial_zq|^2\).
The canonical momentum is \(p=\dot q+Lq\), where \(L_{12}=\beta\). The
operator is formally self-adjoint for the \(v=s\) density after the displayed
normalization and time boundary term. Its retarded and advanced inverses obey
\[
 G_{\rm ret}^{*}=G_{\rm adv},\qquad E^*=-E,\qquad
 E=G_{\rm ret}-G_{\rm adv}.
\]
The projector \(\Pi\) commutes with \(P,G_{\rm ret},G_{\rm adv}\), because all
coefficients are spatially homogeneous. Axial modes are removed exactly.
The projector is a torus Fourier projection and is therefore not a
support-preserving operation in the horizontal variables. This causes no
locality claim here: a local horizontal curl source is already in
\(\operatorname{im}\Pi\), since its horizontal average is zero. Arbitrary
compact test sections are used only for the algebraic transfer identity.

## Cutoff transfer

Choose a real \(\chi(t)\), equal to zero before the target slab and one after
it, with \(d\chi\) supported inside the slab. For a compact test section \(f\),
set
\[
 T f=[P,\chi]E\Pi f,\qquad [P,\chi]=P\chi-\chi P .
\]
The commutator has compact support even when \(E\Pi f\) is a global solution.
The adjoint on test sections is
\[
 T^*=\Pi E[P,\chi].
\]
Both \(E\) and \([P,\chi]\) are skew-adjoint in the relevant pairing. If
\(u\) is any smooth physical solution in the axial-free sector, then
\[
 [P,\chi]u=P(\chi u),\quad
 G_{\rm ret}[P,\chi]u=\chi u,\quad
 G_{\rm adv}[P,\chi]u=(\chi-1)u .
\]
Consequently
\[
 T^*u=\Pi E[P,\chi]u=\Pi u=u .
\]
Thus \(T^*\) sends every smooth field to an axial-free physical solution and
is the identity on the physical solution quotient.

For a compact source \(f\), write \(u=G_{\rm ret}f\) and \(v=G_{\rm adv}f\).
Directly using \(Pu=Pv=f\) gives the exact identity
\[
 f-Tf
 =P\bigl[(1-\chi)G_{\rm ret}f+\chi G_{\rm adv}f\bigr].
\]
For the physical source \(\Pi f\), insert \(\Pi\) in every term. This formula
shows that the transferred representative differs from the original source
by a compactly supported equation term. It is the usual free time-slice map,
with the additional exact axial projection.

The same algebra works when \(f\) is a compact invariant linear source for
the covariant Peierls form. The known source construction identifies the
reduced canonical \(E\) with the covariant retarded-minus-advanced response
on that quotient. The Fourier gauge used to define the state is only a
calculation of the representative. It is not part of the locality map.

## Tensor-slot wavefront condition

Let \(C_+\) be the common slow acoustic future cone from #1793 and
\(C_-=-C_+\). For compact polynomial kernels \(F_n\), require
\[
 \operatorname{WF}(F_n)\cap(C_+^n\cup C_-^n)=\varnothing .
\]
The transfer \(T\) is a differential-operator/causal solution composition on
compact supports after restricting to the local curl image of \(\Pi\). Its output has the same signed
propagation relation as \(E\), while \(P\) and \([P,\chi]\) only add
polynomial covector factors. Hence each tensor slot is carried to the same
closed cone, with no new zero-free cancellation. Products and contractions
may therefore be checked slot by slot. Applying \(T^*\) to every slot of a
polynomial kernel gives the same contraction value on physical solutions,
because \(T^*u=u\). The finite Wick expansion is unchanged by this transfer.

The normal-wavefront statement is weaker than a claim that arbitrary
metric-microcausal kernels are valid. For the compact kernels used here,
choose a slightly enlarged closed cone still disjoint from \(C_+^n\cup
C_-^n\). Smooth compact regularization in finitely many charts converges in
the corresponding Hörmander topology. The transfer factors have uniform
symbol bounds on that enlarged cone, so their contractions and pushforwards
converge. This gives the polynomial time-slice map on the fixed free
readout algebra. General nonpolynomial functionals require equicausal
control beyond this argument.

## Exact variable-coefficient fixture

The replay uses the self-adjoint two-component equation
\[
 Pq=-(q''+\mathsf A(t)q),\qquad
 \mathsf A(t)=\begin{pmatrix}1+t^2&t/5\\t/5&2+t\end{pmatrix}.
\]
It integrates the retarded and advanced equations for a compact source
\(P(\chi u)\), where \(u\) is a homogeneous solution and \(\chi\) is a
quintic cutoff. The result checks \(E\,P(\chi u)=u\), then checks
\(\Pi E[P,\chi]u=\Pi u\) for a nonaxial two-component mode. It also checks
the exact algebraic source identity on a separate compact source by applying
the first-order system and comparing the residual to machine precision.
The numerical fixture is independent of the curved proof and only tests the
cutoff signs.

~~~sh
python3 -B ch39-curved-wick-timeslice.py
~~~

[Local curl state](https://github.com/the-omega-institute/trureturing-experiments/pull/1788)
[Polynomial Wick cone](https://github.com/the-omega-institute/trureturing-experiments/issues/1793)
[Metric-local Peierls form](https://github.com/the-omega-institute/trureturing-experiments/pull/1726)
[Hawkins, Rejzner and Visser](https://arxiv.org/abs/2312.15203)
