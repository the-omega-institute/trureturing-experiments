# Carried-clock distortion and exact Walsh whitening

In the eight-label Walsh model, write $a=(s,t)$ for the true spin and spectator labels. The specimen input is $\rho_a=(1-\eta)|a\rangle\langle a|+\eta I_8/8$ in the supplied common basis, with $0<\eta<1$. The preparation also supplies an independent full-rank side state $\sigma_s$. Put $P=1-\eta/2$, $Q=\eta/2$, and $L=P/Q$. The input's true-spin mass is $P$ and its opposite-spin mass is $Q$. The target $\tau_a$ balances these two masses while retaining each spin's conditional spectator distribution. Success means that the normalized specimen output of a CP trace-nonincreasing map is exactly $\tau_a$, with positive success for all eight labels. [Research issue #1087](https://github.com/the-omega-institute/trureturing-experiments/issues/1087) · [Whitening targets](../walsh-state-selected-clock/README.md)

Let $\ell,h$ be the smallest and largest eigenvalues of $\sigma_1^{-1/2}\sigma_0\sigma_1^{-1/2}$. Exact whitening is feasible if and only if $h/\ell\geq L^2$. This applies both to arbitrary joint operations on the specimen and side register and to a fixed side POVM measured first. Their positive success probabilities can differ. [Quantum side-register example](../walsh-quantum-side-clock/README.md)

## Feasibility from generalized eigenvalues

The reduction for arbitrary joint success maps applies in any finite side dimension. Dephase the output, compress the adjoint of the success map to the diagonal specimen blocks, and average over spectator permutations. These operations preserve exactness and positive success. Each resulting transition is represented by a positive side-register effect, with the sum over outputs bounded by the identity for each measured specimen label. The target's same-spin wrong-spectator fraction equals the input's within the true spin. Any transition from the opposite spin has wrong-spectator fraction $3/4$, strictly larger, and changing the true-spin signal spectator also strictly increases the wrong-spectator mass. Exactness forces zero expectation on every label-changing transition. Full rank then makes each corresponding positive effect zero. The surviving maps retain the measured label, with acceptance effects $F_0,F_1$ depending only on its measured spin. [Compression and positivity argument](../walsh-quantum-side-clock/README.md)

Write $x_j=\operatorname{Tr}(\sigma_0F_j)$ and $y_j=\operatorname{Tr}(\sigma_1 F_j)$. Exact balance means $x_1=Lx_0$ and $y_0=Ly_1$. Since the target assigns positive mass to each spin and success is positive, all four numbers are positive. The ratios obey $x_1/y_1=L^2x_0/y_0$. For any nonzero positive $F$, the quotient $\operatorname{Tr}(\sigma_0 F)/\operatorname{Tr}(\sigma_1 F)$ lies in $[\ell,h]$ by the inequalities $\ell\sigma_1\leq\sigma_0\leq h\sigma_1$. Hence $h/\ell\geq L^2$ is necessary.

For sufficiency, take positive rank-one operators supported on extremal generalized eigenvectors and normalize each to have $\sigma_1$ expectation one. They have respective $\sigma_0$ expectations $\ell$ and $h$. Use the lower one as $F_0$ before rescaling. Set $F_1$ to $1/L$ times a convex combination of these operators whose ratio is $L^2\ell$. This gives the required balances. A common positive scaling makes $F_0+F_1\leq I$. The fixed side POVM $\{F_0,F_1,I-F_0-F_1\}$ can therefore be measured even before the specimen. After measuring the Walsh label on the specimen, accept only if the side outcome matches the measured spin, and output the measured label. The spin balances give the target and every label has positive success.

The logarithm of $h/\ell$ is Hilbert's projective distance on positive matrices. Its use for probabilistic transformations of two states and for postselected hypothesis testing is established. Here the two required quotients follow from exact whitening of all eight labels, and the same threshold gives an explicit retaining instrument. [Reeb, Kastoryano and Wolf, Theorem 21](https://arxiv.org/abs/1102.5170) · [Regula, Lami and Wilde](https://arxiv.org/abs/2209.10550)

## Encoding two carried clocks

In one marked spin frame let $g>0$ be the base clock and $S_0,S_1$ its determinant-one spin transports. Write $g_s=S_s^{-\dagger}gS_s^{-1}$ for the two carried forms. The preparation model stipulates the side state $\sigma_s=g_s/\operatorname{Tr}g_s$ in these coordinates. The ratio $h/\ell$ is invariant under independent positive scalings of its two arguments and a common invertible congruence applied before trace normalization. Indeed, multiplying either form by a positive scalar rescales all generalized eigenvalues by the same factor, and a common congruence leaves the generalized eigenvalues unchanged.

Thus we can compute the ratio directly from the two unnormalized forms. Congruence by $S_0$ gives the pair $g$ and $(S_0^{-1}S_1)^{-\dagger}g(S_0^{-1}S_1)^{-1}$. The ratio is the same in either order. Their determinant ratio is one, so the two generalized eigenvalues in the latter order are $u,u^{-1}$ with $u\geq1$. Let $q=\operatorname{Tr}(g_0^{-1}g_1)-2=u+u^{-1}-2$. The ratio is $u^2$, and the return defect, the maximum absolute relative squared-norm change on a common ray, is $\Delta=u-1$. Thus the whitening condition is equivalently
$$
u\geq L,\qquad q\geq L+L^{-1}-2,\qquad \Delta\geq L-1.
$$
This statement uses the stipulated preparation in the common coordinates. A dynamical model for supplying that register is a separate question. [Carried clock and return defect](../null-holonomy-clock/README.md)

For same-line null shears $S_s=N(z_s)=I+z_s E_{12}$, the relative shear is $N(z_1-z_0)$. The null-clock formula gives $q=c|z_1-z_0|^2$ with $c=g_{11}^2/\det g$. At $\eta=1/2$ we have $L=3$ and the threshold is $q=4/3$. Choosing $g=\operatorname{diag}(1,1/3)$ and real shear differences $1/3,2/3,1$ gives $q=1/3,4/3,3$, respectively. An equality example also reproduces the side states of the earlier efficiency separation. Take $g=\operatorname{diag}(1,3/16)$, $z_0=-1/4$ and $z_1=1/4$. Trace normalization gives the two earlier side matrices with diagonal $(4/5,1/5)$ and off-diagonals $\pm1/5$. Here $q=4/3$. [Quantum side-register efficiency separation](../walsh-quantum-side-clock/README.md)

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-carried-clock/walsh_carried_clock.py
~~~

The rational replay checks the relative pencils and a common frame change for the three shear profiles, then verifies legal fixed POVMs and the resulting normalized outputs on all eight labels at and above threshold. It also checks a dimension-three diagonal side-register example and reproduces the two equality-case side matrices of the efficiency separation.
