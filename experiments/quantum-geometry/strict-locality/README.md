# A locality obstruction for the strict-CFL staggered action

At spacings \(a=(1,2,4,4)\), the massless staggered scalar–coframe model cannot have both first- and second-order gauge corrections of uniformly bounded range on all sufficiently large periodic boxes. The obstruction uses the second-order action identity for one constant time label. The second-order action may have arbitrary range. [Research issue #1422](https://github.com/the-omega-institute/trureturing-experiments/issues/1422)

## Prescribed action and constant label

Use the staggered coframe \(e\), its symmetric metric projection \(h=\pi e\), and a vertex scalar \(\phi\). Write the action and gauge variation as \(S_0+\kappa S_1+\kappa^2S_2\) and \(X_\xi+\kappa Y_\xi+\kappa^2 Z_\xi\). Here \(S_0\) is the sum of the quadratic Pauli–Fierz action of \(h\) and the massless free scalar action. The cubic is \(S_1=\langle h,T'[\phi]\rangle/2\), where \(T'\) is the staggered point-split stress with the trace correction proportional to the free scalar residual. The flat coframe shift in \(X_\xi\) is \((\delta_\mu\xi^\nu)_\mu{}^\nu\) and the flat scalar shift is zero. The scalar component of \(Y_c\) for the constant unit time label \(c\) is prescribed by the scalar Ward transformation. On a scalar wave of vertex angle \(\theta\), it multiplies by \(i\sin\theta_0/a_0\). The coframe components of \(Y_\xi\) and \(Z_\xi\) are available for the correction. [Staggered scalar Ward coupling](../offshell-staggered-ward/README.md) · [Staggered stress and field placements](../staggered-point-split-source/README.md)

Assume the relevant Taylor coefficients of \(Y_\xi,Z_\xi\) at the zero fields exist. Uniform range means that these coefficients at a component location use field inputs at bounded distances in lattice steps, with a common bound independent of all four periods. Coefficients may depend on the periods. Smooth transformation formulas of uniformly bounded range satisfy this condition. The argument uses only action invariance and allows coframe corrections outside the symmetric metric components.

For the constant label, \(X_c=0\) everywhere. The first- and second-order Noether conditions on a periodic box give
\[
 dS_0[Y_c]=0,\qquad dS_1[Y_c]+dS_0[Z_c]=0.
\]
The terms \(dS_1[X_c]\) and \(dS_2[X_c]\) vanish. Average the two corrections by conjugating with every full-cell translation of that box. The two displayed conditions are linear in the corrections because the actions in them are fixed and translation invariant. Averaging preserves the scalar generator and the range bound. We may therefore use translation-invariant corrections on each box.

Let \(A\) be the coframe-to-coframe linear part of \(Y_c\) and let \(G\) be the free coframe Hessian. Polarizing the pure coframe quadratic coefficient of the first condition gives
\[
 G A+A^{\mathsf T}G=0 .
\]
Here the transpose uses the bilinear counting pairing, with the signature signs included in the action. Since \(\pi\) is onto, \(G=\pi^{\mathsf T}G_{\rm PF}\pi\) has kernel \(\pi^{-1}(\ker G_{\rm PF})\). Thus \(A\) sends free coframes to free coframes. The \(e\phi^2\) coefficient of the second condition contains \(dS_1[Y_c]\) from the linear parts and \(dS_0[Z_c]\) from the quadratic parts. On the joint free shell the latter term vanishes because both free Euler residuals vanish.

## Finite grids and complex modes

We first extend the two polarized identities from a box to arbitrary nonzero complex characters. Index each staggered component by the integer cell of its fixed half-offset. A full-cell shift acts on its character by a monomial with integer exponents in these coordinates. The polarized pure coframe quadratic identity is a Laurent polynomial in one character \(z\in(\mathbb C^\times)^4\), taking the second coframe character to be \(z^{-1}\). For the \(e\phi^2\) identity, take the two scalar characters to be \(z,w\in(\mathbb C^\times)^4\) and the coframe character to be \((zw)^{-1}\). Each coefficient of the polarized identity in fixed component amplitudes is then a Laurent polynomial in the eight independent coordinates of \(z,w\).

Locality and the fixed free and cubic stencils bound all the exponents in a common interval \([-B,B]\), independent of the box. For the action identities, the sum over base cells contributes only the box volume once the characters multiply to one. Division by that volume leaves the same Laurent coefficient at every base cell. The original identities on real fields imply the same polarized identities on complex amplitudes by polynomial extension. Both Laurent polynomials therefore vanish at all independent roots of unity for the given periods. If each period \(N_\mu>2B\), multiplying by monomials clears all negative exponents and leaves coordinate degrees at most \(2B\). Univariate interpolation in each coordinate forces every coefficient to vanish. This deduction holds on each box separately, including when its coefficients depend on its periods.

The two identities consequently hold for complex characters, with their original finite-box stencil coefficients. In particular, the first identity still makes \(A\) preserve the free coframe kernel mode by mode. To evaluate the staggered symbols, restore each component's half-offset phase using the chosen unwrapped angles. This is an invertible change of component amplitudes. The following two pairs use the same unwrapped total angle, so they use the same metric phase convention.

## Two scalar pairs with one null output

Write \(p,q\) for the scalar half-angles, so the vertex angles are \(2p,2q\). The free shell is
\[
 \frac{\sin^2 p_0}{a_0^2}=\sum_{j=1}^3\frac{\sin^2 p_j}{a_j^2},
\]
and likewise for \(q\). The CFL sum for the chosen spacings is \(3/8<1\). Let \(\rho=\pi/6,\ s=\pi/2\) and set
\[
 \begin{aligned}
 p&=(\rho/2+u,\ s/2+v,\ \beta,\ 0),\\
 q&=(\rho/2-u,\ s/2-v,\ -\beta,\ 0),\\
 \sin 2u&=\tfrac12\sin 2v,\qquad
 \sin^2\beta=16\left(\sin^2(\rho/2+u)-\tfrac14\sin^2(s/2+v)\right).
 \end{aligned}
\]
The last equation places \(p\) on shell. Subtracting the \(q\) shell residual from the \(p\) residual gives \(\sin\rho\,\sin 2u-\tfrac14\sin s\,\sin 2v=0\), so \(q\) is also on shell. The output covector \(R_\mu=2\sin(p_\mu+q_\mu)/a_\mu\) is \((1,1,0,0)\), hence nonzero and null for signature \((-+++)\).

Use first \(u=v=0\). Use next \(v=\pi/12\) and the positive \(2u\) in \((0,\pi/2)\) with \(\sin 2u=1/4\). In the two cases the equation for \(\sin^2\beta\) gives \(6-4\sqrt3\) and \(6-3\sqrt5\). Both are strictly negative, so a nonzero purely imaginary \(\beta\) solves each equation. The pair multiplier of the constant time scalar variation is
\[
 \lambda=i\bigl[\sin(\rho+2u)+\sin(\rho-2u)\bigr]
        =i\,2\sin\rho\,\cos 2u .
\]
Its two values are \(i\) and \(i\sqrt{15}/4\).

## Incompatible metric responses

On the scalar shell \(T'=T\). Its polarized stress kernel at the chosen total angle is
\[
 T_{\mu\nu}=B_\mu B_\nu-\tfrac14(R_\mu R_\nu-\eta_{\mu\nu}R^2),
 \qquad B_\mu=\frac{\sin(p_\mu-q_\mu)}{a_\mu}.
\]
The condition on \(u,v\) gives \(B=(b,b,d,0)=bR+d\,e_y\), where \(e_y\) is the unit \(y\) covector and \(d=\sin(2\beta)/4\ne0\). At the opposite angle, a free metric \(k\) has \(R^\mu(k_{\mu\nu}-\eta_{\mu\nu}\operatorname{tr}_\eta k/2)=0\). Indeed, at nonzero null \(R\) the trace-reversed free equation in terms of this contraction \(C\) is \(R_\mu C_\nu+R_\nu C_\mu-\eta_{\mu\nu}R^\alpha C_\alpha=0\), up to an overall sign. Its trace gives \(R^\alpha C_\alpha=0\), and then the symmetric product with \(R\) forces \(C=0\). It follows that the terms in the stress containing \(R\) pair to zero with \(k\), since \(R^2=0\) and \(R\cdot e_y=0\). The entire stress pairing with \(k\) is therefore \(d^2 k_{yy}\).

Fix one opposite-angle coframe mode whose metric has \(h_{yy}=1,\ h_{zz}=-1\) and every other component zero. This is a free transverse traceless mode. Let \(m=\pi(Ae)\) at that mode. It is free by the first identity, so the same stress pairing formula applies to \(m\). In the polarized \(e\phi^2\) second-order identity, the metric variation contributes \(d^2m_{yy}\) and the scalar variation contributes \(d^2\lambda h_{yy}\), with the same nonzero normalization. Since the free Hessian term vanishes, \(m_{yy}=-\lambda\). The coframe input and its momentum were fixed across both tests. The two distinct values of \(\lambda\) impose incompatible values on its one metric response.

On real strict-CFL grids the nonzero null stress of two massless scalar inputs vanishes. The contradiction uses a complex pair only after extending the finite-range identities from large periodic grids. The strict-CFL second-order existence construction uses inverses on the full periodic box and a global label mean. Those operators are available when arbitrary range is allowed. [Strict-CFL existence construction #1417](https://github.com/the-omega-institute/trureturing-experiments/issues/1417)

## Exact replay

The standard-library replay checks both scalar shell residuals, the common null output, the exact nonzero \(y\)-screen factors and the distinct translation multipliers in \(\mathbb Q(\sqrt3,\sqrt5)\). It also checks coefficient recovery in a two-variable modular interpolation example and the alias at the degree boundary.

~~~sh
python3 experiments/quantum-geometry/strict-locality/ch39-strict-locality.py
~~~
