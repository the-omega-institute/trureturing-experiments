# A relative formal repair of the finite Weyl constraints

A finite Fourier restriction of the marked scalar density can lose the contribution of discarded canonical pairs. At each order in the perturbation parameter there is a polynomial Weyl correction that cancels the residual while preserving the prescribed row symbols on the slice of zero trace coordinates. The construction uses the exact linear trace momenta as the leading rows. [First nonlinear Fourier calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2033) · [Discarded mediator pair in the marked model](https://github.com/the-omega-institute/trureturing-experiments/pull/2036)

## The first uncanceled commutator

For finitely many tested rows use the adapted coordinates \((Q_i,P_i,z)\), where \(z\) includes all other retained canonical pairs. Fix \(\hbar>0\). Start from formal real polynomial Weyl symbols
\[
C_i(s)=P_i+\sum_{n\ge1}s^n C_{i,n}.
\]
Here \(s\) counts perturbation order, and \([A,B]_{\rm W}\) denotes the Weyl symbol of \([\widehat A,\widehat B]/(i\hbar)\). On polynomials the Weyl product terminates coefficient by coefficient. The normalized commutator obeys Jacobi, and \([P_i,A]_{\rm W}=-\partial_{Q_i}A\).

Suppose the brackets vanish at all orders below \(n\), and let \(R_{ij}(Q,P,z)\) be the coefficient of \(s^n\) in \([C_i,C_j]_{\rm W}\). At this order the nested Jacobi identity uses only the leading \(P_k\) in each outer bracket. It gives
\[
\partial_{Q_k}R_{ij}+\partial_{Q_i}R_{jk}+\partial_{Q_j}R_{ki}=0 .
\]
Thus \(R\) is a closed polynomial two-form in the trace coordinates, with \(P,z\) as parameters. [Weyl product and polynomial commutators](https://arxiv.org/pdf/2207.08798#page=5)

## The radial correction

Define a polynomial correction to the coefficient of \(s^n\) by
\[
\Delta_j(Q,P,z)=\int_0^1 t\sum_i Q_i R_{ij}(tQ,P,z)\,dt .
\]
It vanishes on the full slice \(Q=0\). Taking \(\partial_{Q_i}\Delta_j-\partial_{Q_j}\Delta_i\) gives the integral of \(2t R_{ij}(tQ)+t^2 \frac{d}{dt}R_{ij}(tQ)\), which equals \(R_{ij}(Q)\). Adding \(s^n\Delta_i\) to each row then changes its order-\(s^n\) bracket by \(-(\partial_{Q_i}\Delta_j-\partial_{Q_j}\Delta_i)\). It cancels the first residual.

This procedure iterates for all \(n\) and leaves every prescribed row symbol on \(Q=0\) intact. Each coefficient is a real polynomial, since the normalized Weyl commutator preserves reality. In particular, the procedure keeps the actual quadratic correction from the marked rows, whose order-\(s\) identity already holds. The resulting rows commute as formal differential operators on the common finite-mode Schwartz core. This statement concerns the formal coefficients at a fixed cutoff. Summation of the series, self-adjointness and a limit as the spatial cutoff is removed remain separate.

On a monomial \(R_{ij}\) of total trace-coordinate degree \(m\), the rule multiplies it by \(Q_i/(m+2)\). It therefore gives an explicit finite operation at each order. At order \(s^2\) the residual of the original restricted Taylor rows is the negative of the discarded quadratic bracket. The formula adds its negative radial integral, preserving the cubic row values at \(Q=0\). In the marked mediator example the residual on that slice is already nonzero. Its value fixes the first skew trace derivative of the correction there.

## Two exact controls

In the discarded-pair polynomial control, the uncorrected bracket at order \(s^2\) has \(R_{12}=-Q_2^2\). The radial formula gives \(\Delta_1=Q_2^3/4\) and \(\Delta_2=-Q_1Q_2^2/4\), which exactly undo the restricted cubic terms with zero slice values.

The first possible Moyal contribution in the Taylor degree counting is at order \(s^4\), with two cubic symbols. For an independent retained pair \((x,y)\) with \(\{x,y\}=1\), take the two rows \(P_1+s^2x^3\) and \(P_2+s^2y^3\). Their first nonzero bracket coefficient is
\[
R_{12}=9x^2y^2-\tfrac32\hbar^2 .
\]
The second term is the third-derivative contribution to the Weyl product. The relative repair has \(\Delta_1=-Q_2R_{12}/2\) and \(\Delta_2=Q_1R_{12}/2\) in this coefficient. These two formal rows commute through order \(s^4\) with their original values on the trace slice. The control demonstrates the quantum correction in a polynomial fixture.

## Replay

    python3 -B ch39-relative-weyl-repair.py

The rational replay checks the trace homotopy with the omitted-pair residual, evaluates the classical and third-derivative Weyl terms of the cubic fixture, and verifies the order-four cancellation. A separate three-row polynomial checks the cyclic closedness and the relative normalization.

[Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2038)
