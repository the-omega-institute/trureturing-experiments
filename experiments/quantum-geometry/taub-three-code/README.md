# A three-code controlled sign in quadratic volume time

Three momentum-neutral tensor pair codes give a physical mode encoding of an eight-component unpinched world-operator seed. In the expanding quadratic volume-clock model a single hold with equal code gaps cannot implement an exact controlled-controlled sign at a positive rational ratio of baseline energy to gap. An explicit family of allowed torus modes nevertheless approaches this sign operation on normalizable shape packets. [Quadratic Taub clock and physical norm](https://github.com/the-omega-institute/trureturing-experiments/pull/1742) · [Research issue #1743](https://github.com/the-omega-institute/trureturing-experiments/issues/1743)

## Exact single-hold criterion

Work in the fixed-volume physical Hilbert space of the quadratic model with the prescribed normal ordering. Retain one fixed positive radiative baseline energy \(E_0\), three code gaps of size \(d>0\), and a shape momentum with energy \(e\). For a code basis word \(z\in\{0,1\}^3\) let \(m=\sum_i z_i\). Write \(x=(E_0+e)/d>0\) and let \(t=s\sqrt{d/b}\), where \(s\) is the increment of logarithmic volume and \(b\) is its canonical coefficient. The conditional phase is \(\exp(-it r_m)\) with \(r_j=\sqrt{x+j}\). At fixed \(x\), multiplying by independent one-code diagonal phases removes the linear coefficient and a global phase removes \(r_0\). The two remaining coefficients are
\[
A=r_2-2r_1+r_0,\qquad B=r_3-3r_2+3r_1-r_0 .
\]
They multiply \(\sum_{i<j}z_i z_j\) and \(z_1z_2z_3\), respectively. Thus the controlled-controlled sign requires \(tA\in2\pi\mathbb Z\) and \(tB\in\pi+2\pi\mathbb Z\). Integrating derivatives of the square root over unit cubes gives \(A<0\) and \(B>0\). The shifted second difference \(A+B\) is still negative. Consequently \(q=B/A\in(-1,0)\). An exact nonzero hold would require \(q\) rational.

Suppose that \(x>0\) is rational and \(q\) rational. Then
\[
r_3-(3+q)r_2+(3+2q)r_1-(1+q)r_0=0.
\]
Write each \(r_j\) as a positive rational multiple of the square root of a squarefree integer, allowing the integer \(1\). Distinct such radicals are linearly independent over the rationals. A singleton square class cannot occur in the displayed relation because every coefficient is nonzero. If there are exactly two classes they must split the four terms into pairs. For the pair containing \(r_0\), pairing it with \(r_2\) gives two negative terms. Pairing it with \(r_1\) gives a positive term strictly larger than \((1+q)r_0\), since \(3+2q>1+q>0\) and \(r_1>r_0\). Pairing it with \(r_3\) gives the same strict inequality since \(r_3>r_0\) and \(1+q<1\). Therefore all four roots would lie in one square class. Dividing the four squared energies by the common squarefree integer would give four distinct rational squares in arithmetic progression, excluded by the theorem of Fermat and Euler. This proves \(B/A\) irrational. [Independence of squarefree radicals](https://arxiv.org/abs/math/0703522) · [Four squares in arithmetic progression](https://arxiv.org/abs/0712.3850)

At a fixed rational \(x\), holds \(t=2\pi n/|A|\) cancel every quadratic phase exactly. Since \(B/|A|\) is irrational, the third phase of these holds is dense modulo \(2\pi\). This statement is about a fixed energy fiber. In a normalizable shape packet \(x\) varies continuously. At a fixed nonzero hold \(t\), \(A(x)\) is strictly increasing by the integral of the positive third derivative of the square root. The energies at which \(tA(x)\) is a multiple of \(2\pi\) have zero measure for the shape packet. Tracing shape therefore cannot produce the exact controlled-controlled-sign channel, since an average of unitary channels can equal a unitary channel only if their Choi projectors coincide almost everywhere.

## An explicit sequence of physical codes

Take a cubic torus of side length \(8\pi\) in the same units as the quadratic clock. The momentum lattice spacing is \(1/4\). Use the tensor pairs at \(\pm\tfrac12 e_i\) for the three codes, choosing one polarization for each pair. An occupied pair has zero momentum and contributes one unit of energy. All eight code words thus satisfy the three spatial charges independently of their amplitudes. A fixed additional tensor pair at \(\pm\tfrac14 e_3\), with occupation \(6N+3\) in each mode, contributes \(x_N=3N+3/2\) to the energy. This pair has separate mode labels and zero momentum. Take the normalized shape state in the fixed-volume Hilbert space supported at \(0\le e\le 1/x_N^2\).

For \(x=x_N\), \(d=1\), choose \(t=(8\pi/3)x^{5/2}\) and calibrate the one-code phases using the linear coefficient of the cubic expansion of \(t\sqrt{x+m}\) at \(m=0\). Taylor's theorem gives
\[
t\sqrt{x+m}=t\sqrt x+\frac{t}{2\sqrt x}m-\frac{\pi x}{3}m^2+\frac{\pi}{6}m^3+\epsilon_m .
\]
Using \(z_i^2=z_i\), the two-code coefficient is \(\pi-(2\pi/3)x=-2\pi N\) and the three-code coefficient is \(\pi\). The calibration removes the resulting one-code coefficient \(t/(2\sqrt x)-\pi x/3+\pi/6\). The fourth derivative bound gives
\[
|\epsilon_m|\le \frac{5\pi m^4}{48x}\le \frac{135\pi}{16x}.
\]
An added shape energy \(e\) changes the relative phase at occupation \(m\), after subtracting the \(m=0\) phase, by at most \(tme/(4x^{3/2})\le 2\pi x e\). This follows by integrating the mixed derivative of \(\sqrt{x+m+e}\). The extra shape error is at most \(2\pi/x\).

The Taylor remainder and the shape-induced relative phase shift are both nonpositive, by the fourth and mixed derivatives respectively. The total residual phases lie in an interval of length \(167\pi/(16x_N)\). Centering this interval by a common phase bounds the operator norm error between the diagonal unitaries by \(167\pi/(32x_N)\), which also bounds half the diamond distance between their channels. Convexity preserves the bound after tracing the shape packet. Acting on three code plus states approaches the unpinched normalized seed \((1,1,1,1,1,1,1,-1)/\sqrt8\) of \(\mathbf\Omega(\boldsymbol\psi,0)\). This seed has squared Schmidt coefficients \(3/4,1/4\) across every single-code cut. The two conditional four-component vectors have inner product \(1/2\). For an independently supplied pinching fraction \(\eta\), its ideal pinched operator stays entangled across each such cut for \(\eta<2\sqrt3/(1+2\sqrt3)\), when its partially transposed eigenvalue \(\eta/8-(1-\eta)\sqrt3/4\) is negative. This uses increasing baseline occupation and long volume-time holds in the quadratic model. Control of higher-order constraint effects over those holds and a spacetime-local realization of the logical readouts remain open.

## Replay

The rational replay checks the mode energies and charges, the coefficients of the cubic expansion on the three-bit Boolean cube, and the stated Taylor and shape-energy error bounds. Radical independence and the Fermat–Euler theorem give the exact obstruction.

~~~text
python3 ch39-taub-three-code.py
~~~
