# How strongly can an eight-record clock select a radial mass preparation?

Assign four records the sign $X=+1$ and four the sign $X=-1$. Suppose a classical flag $S=\pm1$ chooses which of two calibrated radial preparations accompanies the clock. A bound on $C=\mathbb E[XS]$ follows from two coherent clock projections. For the uniform clock at half pinching its sharp value is $|C|\le3/4$. If the flag accounts for all dependence of the mass mean on the record, the largest observed difference between the two record groups is then three quarters of the independently calibrated difference between the two preparations. [Radial mass response](radial-flux-mass.md)

## Two probabilities in a common measurement basis

Choose a phase reference $u_j=e^{i\theta_j}/\sqrt8$, and put $v=Xu$. The balanced sign pattern ensures $u\perp v$ for arbitrary fixed phases. Prepare the same flagged ensemble for all measurement settings. The subnormalized positive clock operators $A_+,A_-$ sum to the density matrix $\Omega$, their traces give the flag probabilities, and $C=\operatorname{Tr}X(A_+-A_-)$. Record $p_u=\langle u|\Omega|u\rangle$ and $p_v=\langle v|\Omega|v\rangle$ in one basis containing both modes. Then

$$
 |C|\le 1-(\sqrt{p_u}-\sqrt{p_v})^2 .
$$

To prove it, let $Q=|u\rangle\langle u|+|v\rangle\langle v|$ and $Y=|u\rangle\langle u|-|v\rangle\langle v|$. $X$ swaps $u,v$ and preserves their orthogonal complement. On the joint classical-flag state restricted to $Q$, the two observables $XS$ and $Y$ square to the identity and anticommute. A real linear combination with unit coefficient vector therefore has norm one, so their normalized expectations have squared sum at most one. The weight of this block is $q=p_u+p_v$ and its unnormalized $Y$ expectation is $p_u-p_v$. The block contributes at most $2\sqrt{p_up_v}$ to $|C|$. The remaining weight contributes at most $1-q$. This argument includes $q=0$ by omitting its empty block.

The bound is sharp given these two probabilities alone. One compatible average state is diagonal in $u,v$ with populations $p_u,p_v$ and with its residual weight equally spread over the six complementary dimensions. For this state the flag construction below reaches $1-q+2\sqrt{p_up_v}$ with equal flag probabilities. When using confidence intervals, maximize the bound by taking the smallest separation between their square-root intervals. The ordinary eight occupation probabilities cannot substitute for this calibration. For example, both $|u\rangle\langle u|$ and $I/8$ have identical occupations, while their maximum correlations are 0 and 1.

## The exact pinching curve

For the family $\Omega=(1-\eta)|u\rangle\langle u|+\eta I/8$, $0\le\eta\le1$, the two measured probabilities are $a=1-7\eta/8$ and $b=\eta/8$. The remaining six eigenvalues also equal $b$. Thus

$$
 |C|\le B(\eta)=6b+2\sqrt{ab}
  =\frac{3\eta+\sqrt{\eta(8-7\eta)}}4 .
$$

Put $P_\pm=(I\pm X)/2$ and $A_\pm=\sqrt\Omega P_\pm\sqrt\Omega$. These positive operators sum to $\Omega$ and both have trace $1/2$ because $\operatorname{Tr}\Omega X=0$. On the $u,v$ block, $\sqrt\Omega X\sqrt\Omega=\sqrt{ab}\,X$. On the complement it equals $bX$. Taking the trace with $X$ gives precisely $B(\eta)$. Swapping the flags reverses the sign. The analogous calculation with complementary weight $(1-a-b)/6$ proves sharpness of the two-projection bound. One can sample a classical fair flag first and prepare conditional clock states $2A_\pm$.

At $\eta=1/2$ use zero phases and label the positive records first. With $J$ the all-ones matrix, $\sqrt\Omega=(4I+J)/16$. The exact joint clock operators are $A_\pm=(4I+J)P_\pm(4I+J)/256$. For $S=+$, the first four diagonal numerators are 28 and the other four are 4. Thus the joint sign table has probabilities $(7,1,1,7)/16$ in the order $(++,+-,-+,--)$, and $P(X=S)=7/8$. Rephasing by the chosen fixed $\theta_j$ preserves these record probabilities.

## A direct test on a mass detector

Suppose a separate meter reads a mass $M$ on the environment of the calibrated clock state. For any measurable event $A$, give the meter output the binary sign $S_A=2\mathbf1[M\in A]-1$. The two clock operators obtained by selecting this event or its complement are positive and sum to $\Omega$, even with an inefficient meter if all trials including failures are assigned an outcome. The sign of this event may have any bias. For equiprobable record signs,

$$
\mathbb E[XS_A]=P(M\in A\mid X=+)-P(M\in A\mid X=-).
$$

Taking the supremum over events bounds the total variation distance between the two **entire conditional mass distributions** by $1-(\sqrt{p_u}-\sqrt{p_v})^2$. At half pinching it is at most $3/4$, attainable by letting the meter faithfully record the rational flag above. One prespecified threshold suffices to challenge the bound. A threshold chosen from the data needs independent validation or simultaneous uncertainty bounds. This distribution test requires neither a bounded mass range nor a two-source model. Feeding the observed $X$ into the meter would permit an arbitrary apparent separation. If mass is independently confined to a finite range of width $W$, the mean contrast is at most $W$ times total variation. For unbounded mass a bound on total variation alone need not bound a mean difference.

## From a flag to two measured mass means

For the same time window, let $d=\mathbb E[m\mid S=+]-\mathbb E[m\mid S=-]$. Measure $d$ independently by preparing the two source settings. Assume and check the conditional-mean restriction $\mathbb E[m\mid S,X]=\mathbb E[m\mid S]$ on populated cells. Individual masses may fluctuate. Write $x=\mathbb E[X]$, $s=\mathbb E[S]$ and $\Delta_X=\mathbb E[m\mid X=+]-\mathbb E[m\mid X=-]$. When both group means exist, binary covariance gives

$$
(1-x^2)\Delta_X=d(C-xs).
$$

The two-projection bound applies at any record bias. Converting it to a mass contrast requires measuring $x$ in the record basis and recording the flag bias. For the equiprobable flag and the uniform pinching family, $x=s=0$, giving $|\Delta_X|\le |d|B(\eta)$. If $d\ne0$ and $t=|\Delta_X/d|\le1$, inversion gives the necessary bound

$$
\eta\ \ge\ \frac{1+3t-\sqrt{(1-t)(1+7t)}}4 .
$$

Indeed $B(\eta)=1-(\sqrt a-\sqrt b)^2$ rises from zero to one. For $d=0$ the model predicts zero mass contrast. A value $t>1$ would exclude this two-mean model for any $\eta$. Interpreting the inverse as a pinching parameter requires independent support for the specified family. The direct two-projection bound is available on more general preparations.

For the mass-1 to mass-2 ingoing shell and rays crossing at radii 6 through 10, the registered model predicts early and late first-order mass deficits per unit source strength of approximately 0.11462961 and 0.06930667. Multiplying by $3/4$ gives maximum group contrasts of approximately **0.08597221 and 0.05198000**. Retain the sign of $d$ when comparing both windows. Conditional means within each flag, the clock projections, and the mass scale require the same preparation and compatible trial selection. This example uses calculated fluxes. A classical common preparation can generate the correlation, and an additional mass response within a flag can violate the conditional-mean assumption.

Run the NumPy replay with `python3 experiments/quantum-geometry/interior-clock-mass/balanced_record_mass.py`. It checks 420 full ensembles, the rational sign table, 120 more general flagged preparations, and the registered mass calibration. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1320)
