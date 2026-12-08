# The first nonlinear Weyl consistency of the marked density

The first nonlinear Taylor terms of the local marked density admit a common cubic generator on each finite Fourier restriction that keeps the conjugates of the tested rows. Their Weyl quantizations obey the first nonlinear commutation identity on a common Schwartz core. The next Taylor degree can detect the discarded canonical pairs. [Research issue #2032](https://github.com/the-omega-institute/trureturing-experiments/issues/2032) · [Density rows and the adapted Fourier chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2031)

## Quadratic Taylor terms of the actual rows

Use the expanding homogeneous background of the linearized construction. Translate the background to the origin in the canonical chart, normalize the chosen density rows to have linear terms \(P_i\), and let \(Q_i\) be their actual linear conjugates. This translation and linear canonical change also apply to nearby nonlinear configurations. Write the scaled Taylor expansion of a row as
\[
C_i(s)=P_i+sF_i+s^2T_i+O(s^3),
\]
where \(s^{-1}\) times the full row evaluated at amplitude \(s\) gives \(C_i(s)\), and \(F_i,T_i\) have degrees two and three in the perturbations. The normalization uses the same constant as in the linearized construction. Since the unscaled rows strongly Poisson commute in these canonical variables, the order-\(s\) equation is
\[
\partial_{Q_i}F_j=\partial_{Q_j}F_i .
\]
For any finite restriction retaining both \(Q_i,P_i\) for the tested rows and a finite set of other canonical pairs, derivatives along these \(Q_i\)'s commute with setting all discarded variables to zero. The displayed equality therefore still holds for the restricted quadratic polynomials. [Strong classical density bracket](https://github.com/the-omega-institute/trureturing-experiments/pull/2007) · [Parent algebra on the regular chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2030)

Write \(Q\) for just the trace coordinates conjugate to the tested rows, holding all other retained coordinates fixed. On the retained space define
\[
G(Q,P,z)=\int_0^1 \sum_i Q_i F_i(tQ,P,z)\,dt .
\]
This is cubic, including for monomials in \(F_i\) that contain no \(Q\). Differentiating gives an integrand \(F_j(tQ)+t\,d_t F_j(tQ)\), by the mixed derivative equation. Its integral is \(F_j(Q,P,z)\). Equivalently \(\{G,P_j\}=F_j\). In a polynomial implementation, each monomial of \(F_i\) with total degree \(m\) in the tested \(Q\)'s is multiplied by \(Q_i/(m+1)\).

## Weyl ordering on the retained modes

Use finite-dimensional Schrödinger Weyl ordering, with all real polynomials acting on the same Schwartz core. For every polynomial \(G\) one has \([\widehat G,\widehat P_j]=i\hbar\,\widehat{\partial_{Q_j}G}\). This follows by commuting the momentum through a Weyl symmetrized monomial. Thus the actual quadratic terms satisfy
\[
[\widehat P_i,\widehat F_j]+[\widehat F_i,\widehat P_j]=0 .
\]
The formal conjugation of the linear rows by \(\exp(s\,\mathrm{ad}_{\widehat G}/(i\hbar))\) supplies these first corrections. This is a power-series identity on the polynomial core, with no use of a self-adjoint realization of \(\widehat G\). In particular, one possible retained cubic correction is \(\widetilde T_i=\{G,F_i\}_{\rm ret}/2\), where the bracket only uses retained pairs. The Weyl commutator with a quadratic symbol is its Poisson bracket exactly, since all higher odd derivatives of that quadratic symbol vanish in the Weyl product. The corrected rows with \(\widetilde T_i\) commute through order \(s^2\) by expansion of the formal conjugation. Whether those cubic terms agree with the true restricted Taylor terms is a separate comparison. [Weyl commutators for quadratic symbols](https://arxiv.org/pdf/2207.08798#page=3)

## The discarded bracket at the next degree

With the true cubic terms, the full order-\(s^2\) identity includes \(\{F_i,F_j\}\). At the finite restriction, the two terms that use the linear rows still commute with restriction. The finite residual is therefore exactly
\[
\left.\{P_i,T_j\}+\{T_i,P_j\}\right|_{\rm ret}
+\{F_i|_{\rm ret},F_j|_{\rm ret}\}_{\rm ret}
=-\left.\{F_i,F_j\}_{\rm discarded}\right|_{\rm ret}.
\]
The discarded term consists of the canonical brackets in the omitted pairs, evaluated after differentiating. On finite Fourier data the relevant derivatives of the local quadratic rows have finite Fourier support, so the split is well defined for the calculation. At this Taylor degree all Weyl commutators here have one factor of degree at most two, so the same residual holds on the Schwartz core after Weyl ordering.

A polynomial fixture shows that this residual can occur in a strongly commuting system. Take retained pairs \((Q_1,P_1),(Q_2,P_2)\), one discarded pair \((x,y)\) with \(\{x,y\}=1\), and generator
\[
G=Q_1Q_2x+\tfrac12Q_2^2y.
\]
Conjugating the linear rows by its formal canonical flow gives
\(F_1=Q_2x\), \(F_2=Q_1x+Q_2y\), \(T_1=-Q_2^3/4\) and \(T_2=Q_1Q_2^2/4\). The series stops at this degree since \(T_i\) depend only on \(Q\). Both restricted quadratic terms vanish at \(x=y=0\), but the cubic terms give residual \(-Q_2^2\). Here the discarded quadratic bracket is \(Q_2^2\). This is an exact general obstruction to inferring preservation of the second nonlinear identity from restriction alone. Evaluating that specific discarded term for the marked model and proving nonlinear operator closure in the continuum remain open.

## Replay

    python3 -B ch39-quadratic-density-normal-form.py

The rational replay implements formal polynomial Poisson brackets, reconstructs the generator from its quadratic rows, checks the full cancellation, and reproduces the exact residual when the extra pair is discarded.
