# When can classical phase shifts reproduce a thermal four-path endpoint?

One quiet path provides a phase reference for three equal paths driving one oscillator at phases $0,2\pi/3,4\pi/3$. A single four-port analyzer can decide membership of the entire class of correlated random path phases when the endpoint matrix is cyclically symmetric and its reference phase is calibrated. In the conditional-displacement model, every finite thermal occupation still permits exclusion at a sufficiently weak pulse. The event cost grows rapidly with temperature. At one mean thermal quantum the example below already uses 1,056,467 ideal preparations for a conservative 5% decision. The pulse geometry and analyzer are specified in the [four-path experiment](tt-four-path-phases.md). For the wider random-unitary dephasing problem see [Helm and Strunz](https://arxiv.org/abs/0910.5364) and [Helm et al.](https://arxiv.org/abs/1012.4685).

## The exact classical boundary

Normalize the Gram matrix to unit diagonal. Write $\omega=e^{2\pi i/3}$ and let the three-by-three outer block have entries $P_0+U\omega^{i-j}+V\omega^{j-i}$, with $P_0+U+V=1$. Its three eigenvalues are three times these nonnegative numbers. Let $h\ge0$ be the coherence of each outer path with the quiet reference after a common phase correction. Positivity requires $h\le\sqrt{P_0}$. With $b=U+V$ and $d=|\sqrt U-\sqrt V|$, the largest reference coherence attained by mixtures of four unit phases is

$$h_{\max}=\min\{\sqrt{P_0},\,1-(b+d^2)/2\}.$$

Every value in $[0,h_{\max}]$ is attainable. Equivalently $d^2\le A=1+P_0-2h$. The previously specified analyzer measures $p_B=3A/16$, $p_1=3U/4$, $p_2=3V/4$. Thus its decision uses just the three counted dark ports,

$$g=|\sqrt{p_1}-\sqrt{p_2}|-2\sqrt{p_B}\ \le 0.$$

For §39.13 itself, prepare four equal components of the eight-component seed with the other four zero. The specified world operator multiplies every off-diagonal entry by $1-\eta$ and preserves all populations. On this support it predicts $\rho_\Omega=(1-\eta)|+\rangle\langle+|+\eta I_4/4$, where $|+\rangle=(1,1,1,1)/2$. Thus all three dark ports have probability $\eta/4$ and $g=-\sqrt{\eta}$ for $0\le\eta\le1$. Even arbitrary random diagonal rephasings of this prediction obey $g\le0$ since the complete pinching term is itself an ensemble of phase shifts. A reliably positive measurement would falsify this scalar endpoint for every choice of $\eta$ on the calibrated input. The displacement coupling used below is an additional equation of motion. Deriving it and its normalization from the world operator remains open.

For necessity consider one phase realization. Write the outer phases as $z_j=m+s\omega^j+t\omega^{2j}$, with $x=|m|,a=|s|,v=|t|$. Parseval gives $a^2+v^2=1-x^2$. The vanishing first harmonic of $|z_j|^2$ gives $x|a-v|\le av$ by the reverse triangle inequality. If $|a-v|>1-x$, the squared inequality on the left of this assumption would imply $av<x(1-x)$, a contradiction. Hence $|a-v|\le1-x\le|m-z_R|$ for every reference phase $z_R$. The reverse triangle inequality in the ensemble's $L^2$ space gives $d\le\sqrt{\mathbb E|m-z_R|^2}$. This necessity works even without cyclic symmetry. Symmetry is used for sufficiency because it fixes the full matrix from the displayed entries.

To synthesize the matrix, start with $(1,e^{i\phi},e^{-i\phi})$ where $\cos\phi=(3x-1)/2$. Its mean is $x$, and its two other DFT coefficients are real, sum to $1-x$ and have product $-x(1-x)$. The difference of their magnitudes has absolute value $1-x$. Reflecting the triplet interchanges the two Fourier energies. Averaging cyclic rotations removes cross terms between distinct Fourier sectors and makes each reference coherence $x$.

* For $d\le1-\sqrt{P_0}$, set $x=\sqrt{P_0}$. Mixing the triplet and its reflection covers the interval $|U-V|\le(1-x)^{3/2}\sqrt{1+3x}$. This is exactly the specified range of $d$, since $|U-V|=d\sqrt{2b-d^2}$ increases with $d\in[0,\sqrt b]$.
* Otherwise set $k=(b+d^2)^2/(4d^2)$ and $x=(b-d^2)/(b+d^2)$. Use the triplet with weight $k$ and the constant outer phase $1$ with weight $1-k$. Here $b\le k\le1$, $k(1-x^2)=b$, and $\sqrt k(1-x)=d$. Reflection chooses the sign of $U-V$. This yields precisely the two desired energies and reference coherence $1-k+kx=1-(b+d^2)/2$.

Finally rotate all three outer phases by a common random angle of either sign to reduce their reference coherence to the specified $h$. The cases $P_0=0,1$ and $U=V$ are included. The [replay](tt_thermal_four_path.py) reconstructs all sixteen matrix entries from the phase ensembles at 975 points including boundaries, and also reconstructs feasible thermal states.

## Which thermal pulses distinguish the models?

Take $\alpha_R=0$ and $\alpha_j=\sqrt{\lambda}\,\omega^j$. A thermal oscillator with mean occupation $\bar n$ has $c=2\bar n+1$. The Weyl displacement rule and the thermal characteristic function give
$G_{jk}=\exp[-c|\alpha_j-\alpha_k|^2/2+i\,\mathrm{Im}(\alpha_j\bar\alpha_k)]$ after removal of known single-path phases. With $x=c\lambda$, $h=e^{-x/2}$, $v=e^{-3x/2}$ and $\theta=\sqrt3\lambda/2$, the three outer energies are

$$P_j=(1+2v\cos(\theta-2\pi j/3))/3,\qquad (U,V)=(P_1,P_2).$$

The replay independently sums thermal number weights times diagonal displacement elements $e^{-s/2}L_n(s)$, $s=|\alpha_j-\alpha_k|^2$. Twenty full matrices agree to $4\times10^{-16}$ on the recorded run. These are numerical checks of a model.

At any fixed finite $c$, $U-V=\lambda+O(\lambda^2)$, $U+V=c\lambda+O(\lambda^2)$, and $A=(c^2/2-1/4)\lambda^2+O(\lambda^3)$. The root difference is of order $\sqrt{\lambda}$ while $\sqrt A$ is of order $\lambda$. Thus $g>0$ for sufficiently small positive $\lambda$. For fixed $L>0$ and $\lambda=L/c^3$ as $c\to\infty$,

$$c^2g\longrightarrow \sqrt{3/8}\,(\sqrt L-L).$$

The asymptotic sign changes at $L=1$. $L=1/4$ maximizes this leading margin. The displayed limit alone leaves the sign at $L=1$ undetermined.

There is also a uniform strong-pulse region. Set $a=e^{-x/2}$ so that $v=a^3$. For positive $\lambda$,
$2(1-h)-b=\tfrac23(1-a)^2(a+2)-\tfrac23a^3(1-\cos\theta)$.
Furthermore $d^2\le (U-V)^2/b \le 3a^6\lambda^2/[2(1-a^3)]$ since $b\ge2(1-a^3)/3$. The subtracted cosine term and this bound on $d^2$ sum to at most $a^3(1/4+1/x)\lambda^2$, by $e^{3x/2}-1\ge3x/2$. The positive term is at least $a^2x^2/3$ by $1-a\ge ax/2$. The ratio is at most $3a(1+x/4)/(c^3\lambda)\le3/(c^3\lambda)$. Hence every $\lambda\ge3/c^3$ admits an exact phase ensemble. At intervening values the exact inequality decides.

## Readout cost

Use independent, identically prepared equal-amplitude inputs, one fixed pulse and calibrated, exhaustive port counts. For each of the three marginal counts the binomial Chernoff bound implies $\Pr(|\sqrt{\hat p}-\sqrt p|\ge r)\le2e^{-Nr^2}$. Indeed binary relative entropy bounds the squared Euclidean distance of the vectors of square roots from below by Jensen's inequality for the logarithm. A union bound gives $|\hat g-g|\le4r$ with probability $1-\delta$ for $r=\sqrt{\log(6/\delta)/N}$. Reject the phase model when $\hat g>4r$. Both false rejection under any phase law and missed detection at the specified alternative are bounded by $\delta$ when $g>8r$. The event totals assume ideal calibration and no discarded trials.

A lower bound also allows collective measurements on all the outgoing paths. Compare the model $\rho=G/4$ to a particular classical $\sigma$ obtained from Gaussian phases $\arg z_j=X\operatorname{Re}\alpha_j+Y\operatorname{Im}\alpha_j$ with independent centered Gaussians of variance $c$. This preserves every overlap modulus while deleting the Weyl phase. In the reference, symmetric, and two Fourier sectors its only nondiagonal block is $\frac14\left(\begin{smallmatrix}1&\sqrt3h\\\sqrt3h&3b_0\end{smallmatrix}\right)$ and the other two entries are $3q/4$, where $b_0=(1+2v)/3,\ q=(1-v)/3$. The quantum matrix changes the three outer diagonal entries by $3(P_0-b_0,U-q,V-q)/4$. Direct inversion for $\lambda>0$ gives

$$\chi^2=\operatorname{Tr}[(\rho-\sigma)\sigma^{-1}(\rho-\sigma)]
=\tfrac34[(P_0-b_0)^2/(b_0-h^2)+((U-q)^2+(V-q)^2)/q].$$

Cauchy–Schwarz for the trace norm gives $\|\rho-\sigma\|_1\le\sqrt{\chi^2}$ and $1+\chi^2=\operatorname{Tr}(\rho^2\sigma^{-1})$ multiplies on tensor products. A decision with both errors at most $\delta<1/2$ needs trace distance at least $1-2\delta$. Thus $N\ge\log(1+4(1-2\delta)^2)/\log(1+\chi^2)$. For $0<\lambda\le3/c^3$ and large $c$, $b_0-h^2=(1-a)^2(1+2a)/3$ is of order $x^2$, $q$ is of order $x$, and $P_0-b_0=O(\lambda^2)$, $U-q,V-q=O(\lambda)$ uniformly. Hence $\chi^2=O(c^{-4})$. Larger pulses have an exact classical simulator. Together these results give order $c^4$ copies at the best fixed pulse for fixed errors, allowing arbitrary collective path measurements. Only outgoing path systems are available in this comparison.

| Mean thermal occupation | Pulse $1/(4c^3)$ | $g$ | Necessary trials at this pulse | Sufficient trials at this pulse |
|---:|---:|---:|---:|---:|
| 0 | 0.25 | 0.138156 | 14 | 16,053 |
| 1 | 0.00925926 | 0.0170301 | 665 | 1,056,467 |
| 5 | 0.000187829 | 0.00126544 | 113,326 | 191,338,920 |

The two finite-sample bounds differ in constants. The success criterion in this table is 5% for each error. The classical phase exclusion tests a specific prediction that §39.13 can attach to an explicit conditional dynamics. A material oscillator with the same displacements and temperature has the same full endpoint. Source calibration, bounds on matter records and an independently predicted gravitational coupling remain necessary for a gravitational interpretation. [Conserved source](tt-conserved-emitter.md) · [Shared mechanical supports](tt-shared-support.md)
