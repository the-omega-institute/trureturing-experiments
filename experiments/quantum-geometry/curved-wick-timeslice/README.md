# Time-slice transfer for curved local curl polynomials

The compact-cutoff transfer gives the time-slice isomorphism for the normalized local curl
sector of the curved LRS state. It uses the exact two-field operator of #1788
and the nonaxial projector \(\Pi=1-\operatorname{avg}_{x,y}\). The transfer
acts on compact test sections and on the axial-free physical solution quotient.
It is a free, linear result. Nonlinear gauge invariance and interacting
time-slice maps remain outside the claim.

## Operator and curl sector

Write \(q=(A,Y)^{\mathsf T}\) for the auxiliary normalized covector pair of
the local curl sector. The normalized local readouts are
\[
 j=s\,\operatorname{diag}(M_P\sqrt\alpha,1)
 \begin{pmatrix}\partial_{x_1}w_2-\partial_{x_2}w_1\\
                 \partial_{x_1}X_2-\partial_{x_2}X_1\end{pmatrix},
 \qquad W_j=(-\Delta_\perp)W_q .
\]
For \(s=1+\varepsilon t>0\), \(\varepsilon>0\), set \(h=\varepsilon/s\),
\(\mathcal C=\operatorname{diag}(c_A,c_X)\), and take distinct
\(0<c_A,c_X<1\) as in the local curl construction. In the canonical
coordinate pairing \(dt\,d^3x\) the action density is
\[
 \tfrac12\bigl(|\dot q|^2-s|\mathcal C\nabla_\perp q|^2
        -s^{-4}|\mathcal C\partial_zq|^2-U_A A^2-U_Y Y^2\bigr)
        +\beta Y(\dot A-hA),
 \qquad U_A=\frac{c_2\varepsilon^2}{\alpha s^2},\quad U_Y=M^2 .
\]
With \(L_{12}=\beta\) and its other entries zero, the momentum is
\(p=\dot q+Lq\). Write \(V\) for the symmetric potential with diagonal
\(U_A,U_Y\) and off-diagonal \(\beta h\). The Hessian is
\[
 P=-\partial_t^2+s\mathcal C^2\Delta_\perp
      +s^{-4}\mathcal C^2\partial_z^2+(L^{\mathsf T}-L)\partial_t-V.
\]
The derivative term is formally self-adjoint because \(L^{\mathsf T}-L\)
is constant and skew. The operator commutes with the local differential
factor \(-\Delta_\perp\), so \(W_j\) is a bisolution. Its retarded and advanced inverses obey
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

For any compact source \(f\) the exact identity is
\[
 f-Tf=(I-\Pi)f+
 P\bigl[(1-\chi)G_{\rm ret}\Pi f+\chi G_{\rm adv}\Pi f\bigr].
\]
Indeed, applying \(P\) to the two bracketed terms gives
\(\Pi f-[P,\chi](G_{\rm ret}-G_{\rm adv})\Pi f\).
The bracketed section is compactly supported in time by the Green
supports and the two constant values of \(\chi\). The spatial torus is
compact. The degree-one null terms displayed in this identity annihilate
every axial-free solution and are annihilated by \(W_j\) in either
source slot. In particular \(W_j(Tf,Tg)=W_j(f,g)\).

## Tensor-slot time-slice map

Let \(C_+=\{(\tau,\xi):\tau\le-c_{\min}|\xi|_\gamma\}\), where
\(c_{\min}=\min(c_A,c_X)\), and \(C_-=-C_+\). The compact polynomial kernels
of degree \(n\) avoid \(C_+^n\cup C_-^n\), including the zero covectors in
individual slots. The signed kernel \(E\) has its wavefront set on the
signed acoustic relations by the exact two-point construction and its
antisymmetrization. Use the primed relation, so that the input covector
has its dual sign reversed. To treat the projector, write
\(E\Pi=E-E\operatorname{avg}_{x,y}\). The second kernel is the axial
\(1+1\) propagator lifted to be constant in both horizontal endpoints.
Its signed propagation follows from the axial Fourier ODE of the same
operator, with frequencies \(c_j s^{-2}|k_z|\). Its wavefront legs have
zero horizontal covectors. The horizontal base points of that relation
are unrestricted.

In each of these two relations a singular pair has identical nonzero
spatial covector \(k\) and the same temporal sign at both endpoints.
The temporal magnitudes are \(c_j|\xi|_\gamma\) at their respective
endpoints. On compact input and output times both full covector norms
are uniformly comparable to \(|k|\). Applying \([P,\chi]\) preserves
these inclusions. Thus each leg vanishes in a limit exactly when its
partner vanishes. Add the simultaneous zero pairs for smooth factors
and take the product of the resulting relations over the slots. For
an input kernel choose a fixed compact-base closed cone containing its
wavefront set and disjoint from the forbidden product cones. In the
output of the relation, normalize the total covector norm to one.
The input joint norm then lies between two positive constants. This
gives a closed output cone by compactness. If an output tuple belonged
entirely to one signed forbidden cone, each nonzero input slot would
belong to that same cone and every other input slot would vanish.
That contradicts the input condition.

For \(F(u)=\sum_n\langle F_n,u^{\otimes n}\rangle\), define
\(S F=F\circ T^*\). The transferred distributional coefficient is
\(T^{\otimes n}F_n\), by duality. It can be computed by the product
of the tensor kernel of \(T\) with the pulled-back \(F_n\) and by
proper pushforward to the slab. The kernel has no one-sided-zero
singular pairs, so the product is defined, and the closed-cone
calculation above gives the bound for the pushforward. Fixed supports
and these fixed cones give sequential continuity in the normal
Hörmander topology. [Distributional continuity](https://arxiv.org/abs/1409.7662)

For smooth polynomial kernels \(S\) is a unital star homomorphism:
the identity \(W_j(Tf,Tg)=W_j(f,g)\) preserves every Wick contraction.
One can first check it for finite sums of tensor products and pass
to smooth kernels by their smooth tensor-product approximation.
Fixed-support smooth regularization in the admissible closed cones
then extends the identity to the distributional polynomials. The
normal-topology product bounds for the finite contraction graphs
apply throughout this passage. [Smooth density](https://arxiv.org/abs/1308.1061) · [Multicone Wick contractions](https://github.com/the-omega-institute/trureturing-experiments/pull/1795)

The range of \(T^*\) on smooth configurations equals the space of
smooth axial-free solutions, and it fixes those solutions. Hence
\(\ker S\) is exactly the set of polynomial functionals vanishing there.
As the kernel of a star homomorphism it is a two-sided star ideal.
The slab quotient maps into the full quotient by extending its compact
kernels and using the restricted \(W_j\). This map is injective because
every smooth axial-free solution on a global Cauchy slab extends
uniquely, by its Cauchy data, to the larger interval. It is surjective
by \(S\), whose coefficients have support in the slab and agree on
the physical solutions. The resulting time-slice isomorphism is for
the free finite-degree polynomial algebra.

The Fourier projector spreads horizontal support. Metric locality is
inherited for the original local curl readouts from their already
constructed differential Peierls kernel. The representative transfer
on a global time slab is an algebraic map and has that global spatial
support. [Local curl state and its causal kernel](https://github.com/the-omega-institute/trureturing-experiments/pull/1788)

## Numerical variable-coefficient fixture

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
