# A Bell bound for two inherited native reset cells

Work in \(X=j,Y=k,Z=i\) coordinates with a complex two-qubit tensor product and the [native inherited-lift calibration](ch39-native-affine-endpoints.md). Each cell acts on a product input using its own unit Hopf lift. Its terminal branch in the initial lift frame is \(\tau(-ci+d\sigma x_b)\), where \(c=7/25\), \(d=24/25\), \(x_0=j\), and \(x_1=cj+dk\). Allow arbitrary correlation between the two histories, depending on both full lifts. Impose joint fairness of the second signs, and require the terminal density to agree at all independent choices of lifts representing the same product ray.

We consider a common linear transport \(\Lambda\) on input Hermitian matrices that has these terminal densities on product rays. The setting choices are independent of the source, the transport record, and the herald. A supplied conditional singlet is an additional input of \(\Lambda\) in those same Pauli frames. Product projectors span the Hermitian space because \((I+\sigma_a)/2\) and \((I-\sigma_a)/2\) span \(I,\sigma_a\) on each cell. Thus a consistent product prescription determines at most one such transport. This linearity requirement also applies to any normalized conditional CPTP map. With a CP success map and input-dependent success probabilities, the normalized conditional rule can be nonlinear. The following bound concerns a common linear rule.

## Bound from product readouts

Put \(R=72/125\). In each initial tangent plane the unit vector \(e=(3j-4k)/5\) satisfies
\[
 \langle e,d x_0\rangle=R,\qquad
 \langle e,d x_1\rangle=-R.
\]
Any unit physical tangent direction can be aligned with \(e\) by choosing a representative of the fixed ray. Independent choices align any pair of transverse readouts. Each pair product in those representatives has absolute value \(R^2\). Hence the terminal direction-product expectation has absolute value at most \(R^2\), using agreement of the terminal density at all representatives. For two radial readouts the product is a fixed sign times \(c^2\tau_A\tau_B\), whose average is zero by joint fairness.

For \(a\in\{X,Y,Z\}\), let \(M_a^-=(I_4-\sigma_a\otimes\sigma_a)/4\), the equal mixture of the opposite pure product preparations on axis \(a\). The singlet obeys \(\rho_-=\sum_a M_a^--2I_4/4\). For \(F_i(M)=\operatorname{tr}[(\sigma_i\otimes\sigma_i)\Lambda(M)]\), the radial observation gives \(F_i(M_i^-)=0\). The same observation gives \(F_i(I_4/4)=0\) by expressing the maximally mixed input as the average of four product preparations on axis \(i\). Each \(M_a^-\) for \(a\ne i\) uses two transverse readouts, so \(|F_i(M_a^-)|\le R^2\). Therefore the output correlation matrix \(C\) of the singlet satisfies
\[
 |C_{ii}|\le2R^2=10368/15625 .
\]

For \(A_0=-X\), \(A_1=-Y\), \(B_0=(3X+4Y)/5\), and \(B_1=(3X-4Y)/5\), the CHSH expression is \(-(6 C_{XX}+8 C_{YY})/5\). Its absolute value is at most \(145152/78125 < 2\). The singlet fidelity is at most \((1+6R^2)/4=46729/62500\). These bounds permit arbitrary correlated first histories and use joint second-sign fairness.

## Calibrated Pauli comparison

Take the supplied singlet with correlated Pauli labels in order \(I,X,Y,Z\), with common marginals \((83/150,9/50,9/50,13/150)\). Set each of the two symmetric entries joining \(I\) and another label to \(1/32\), put the remaining mass of each label on its diagonal, and set all other entries to zero. The unequal-label mass is then \(3/16\), divided equally among the three nontrivial relative labels. The output Bell weights are \((13/16,1/16,1/16,1/16)\). Its correlation matrix is \(-3I_3/4\), so those same settings give \(21/10\). The normalized table is obtained in a model with these correlated Pauli operations. Realizing the operations with the two folded regions remains an open construction.

Run the exact replay from the repository root.

    python3 -IBS experiments/ch39-omega-research/replay/ch39-native-folded-bell-bound.py
