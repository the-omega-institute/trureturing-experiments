# MODEL. A $121/240$ floor on a prescribed curved scalar matching fiber

Fix a smooth expanding late radiation geometry $a(t)$ of the type constructed in #3631, with $t$ conformal time. Use the scalar probes and polarizations of #3655 on this fixed background. The repaired source list of #3631 supplies the geometry. At the reference slice $T$ set
$$
A_T=a(T),\quad \tau=A_T(t-T),\quad b(\tau)=a(t)/A_T,\quad
H=b'/b,\quad X=b''/b,\quad J=[0,\pi].
$$
Primes are stretched-time derivatives and $b(0)=1$. Use the corresponding fixed unit collar for the comparison estimates. Write $P$ for physical momentum at $T$, $p=|P|$, and $B=\epsilon\hbar^2/(8\pi)>0$. The covariance $C_{\mathrm{corr},T}[G;p]$ is the centered, temporally symmetrized scalar matching-fiber covariance divided by $A_T^3$. It uses the time test $G$ in the spatial Fourier fiber of $a^{-4}h$. Pairing the $P$ and $-P$ fibers for a real spacetime test gives the temporal symmetrization. [Prescribed radiation geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/f941a76a16b79d5ccda3e5df1f7a5bb4635dc57a/experiments/quantum-geometry/corrected-trace-null-sign/README.md#L35-L46), [source of the geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/f941a76a16b79d5ccda3e5df1f7a5bb4635dc57a/experiments/quantum-geometry/massive-friedmann-nonlinear/README.md#L1-L10), [curved row and fiber normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/2f3aefca912d4e26bb4e36d3b280debba2b02235/experiments/quantum-geometry/corrected-trace-spatial-band/README.md#L5-L11).

Use
$$
(m^2,\alpha,c)=(1,\tfrac12,-1),(2,\tfrac12,2),(3,\tfrac12,-1),\qquad \alpha=6\xi-1 .
$$
The scaled outgoing modes satisfy $V''+(k^2+m^2b^2+\alpha X)V=0$. The diagonal quasifree probe density divided by $\hbar$, at radius $k$, is $(1+n)V(\tau)\overline{V(\tau')}+n\overline{V(\tau)}V(\tau')$. Index the three occupations by the mass square $a=m^2$. Each smooth radial $n_a$ is nonnegative and supported in $0<k<1$, where $k$ is scaled physical radius. Impose $n_1,n_3\le1/512$, with $n_2$ arbitrary in the same class. Use the Wick coefficient $2\epsilon\hbar^2/(2\pi)^3$ against the scaled loop measure, the listed signed weights, and weight $1/2$ per temporal branch. Define the signed vacuum by summing species at common averaged pair frequency before removing the cutoff and compressing to $J$. [Flat state and Wick conventions](https://github.com/the-omega-institute/trureturing-experiments/blob/011b3a03f564c4d0d77b21a07dd8a82fbc5835f5/experiments/quantum-geometry/flat-scalar-matching-fiber/README.md#L7-L16), [curved pair frequency and symmetrization](https://github.com/the-omega-institute/trureturing-experiments/blob/2f3aefca912d4e26bb4e36d3b280debba2b02235/experiments/quantum-geometry/corrected-trace-spatial-band/README.md#L32-L45).

Add two independent minimally coupled vacuum polarizations of masses $j=1,2$, independent of the probe sector, with weights $\mu_j=3B/\hbar$ on the linear polarization covariances. Let $q_j(\tau)=\sqrt{2/\pi}\sin(j\tau)$ and $u_j^0=-q_j'/j^2$. Take real homogeneous $u_j$ solving $u_j''+(j^2b^2-X)u_j=0$ with the Cauchy data of $u_j^0$ at $\tau=\pi/2$. Both entries of each polarized tensor are on-shell and their minimal-coupling polarization is conserved. Independence and centering eliminate the mixed covariances. [Polarization and covariance weights](https://github.com/the-omega-institute/trureturing-experiments/blob/011b3a03f564c4d0d77b21a07dd8a82fbc5835f5/experiments/quantum-geometry/flat-scalar-matching-fiber/README.md#L42-L69), [curved trace row](https://github.com/the-omega-institute/trureturing-experiments/blob/2f3aefca912d4e26bb4e36d3b280debba2b02235/experiments/quantum-geometry/corrected-trace-spatial-band/README.md#L5-L11).

At each reference slice $T$, use the homogeneous physical background $\Phi_j(t)=u_j(\tau)/b(\tau)$ for the auxiliary polarization. Its conformal mode is $a(t)\Phi_j(t)=A_Tu_j(\tau)$. In the conformal row this background has amplitude $A_T^{3/2}$ times the $A_T^{-1/2}u_j$ convention of a scaled quantum mode. The row is bilinear, so its linear covariance acquires the factor $A_T^3$. This yields the auxiliary weights $\mu_j$ in the stretched fiber after dividing the comoving covariance by $A_T^3$.

For real $p\ge50$ and $|\sigma|\le1$, use the zero extension of $G(\tau)=e^{i(p+\sigma/p)\tau}f(\tau)$, with complex $f\in H_0^1(0,\pi)$ and $\|f\|_2=1$. Require either $\pi^2\|f'\|_2^2\le45$ or $\pi^2\|b^{-1}(f'+Hf)\|_2^2\le45$. Norms below are on $J$ unless specified otherwise.

## Comparison inputs and their scope

Take a common late onset $T_0$ so the following comparisons hold in the units of the flat model.

- **Metric.** Let $\delta=C_g/T^2$ bound the supremum norms of $b^2-1,H,H',X$. The radiation expansion has $A_T\asymp T$. In the collar $t=T+\tau/A_T\asymp T$, and $b^{(s)}=a^{(s)}(t)/A_T^{s+1}$. The differentiated radiation expansion gives the finite jet bounds there. Integrating $b'$ from $b(0)=1$ and using $H'=X-H^2$ gives the claimed metric bound. [Radiation jets](https://github.com/the-omega-institute/trureturing-experiments/blob/f941a76a16b79d5ccda3e5df1f7a5bb4635dc57a/experiments/quantum-geometry/corrected-trace-null-sign/README.md#L35-L46), [differentiated expansion on the late ray](https://github.com/the-omega-institute/trureturing-experiments/blob/bef5d3d0597279158f3c20ab2b4e4115e0509791/experiments/quantum-geometry/massive-friedmann-hadamard/README.md#L126-L136).
- **Outgoing modes.** At each radius let $E=\sqrt{k^2+m^2}$ and $V_0=e^{-iE(\tau-\pi/2)}/\sqrt{2E}$. After a constant rephasing take both $\|\sqrt{2E}(V-V_0)\|_\infty$ and $\|\sqrt{2E}(V'-V_0')/E\|_\infty$ at most $\eta=C_m/T^2$. Rephasing preserves the covariance. For a fixed carrier band the compact terms need only $k\le P_*+1$. On the prescribed branch one can take a common $C_m,T_0$ at every radius. Indeed, for each fixed mass and coupling the unscaled frequency at comoving radius $k_{\rm com}$ satisfies $\Omega\asymp t+k_{\rm com}$ and $\Omega'\ge0$ on one late ray. The derivative of $m^2a^2$ dominates that of the curvature potential uniformly in $k_{\rm com}$. The adiabatic recurrence and Volterra estimate bound the relative value and first-jet error at trial order $2n$ by $O((t\Omega)^{-2n-1})$. With $k_{\rm com}=A_Tk$, this is $O(T^{-4n-2}\langle k\rangle^{-2n-1})$ on the collar, where $\langle k\rangle=\sqrt{1+k^2}$. In particular $n=3$ supplies the $T^{-14}\langle k\rangle^{-7}$ comparison used in the vacuum estimate. Positivity of the finite-order trials can be arranged for all $k$ by moving $T_0$ into the late ray, since $t\Omega$ is uniformly large there. For the scaled trial frequency $W$, take $|W-E|,|W'|\le C_W/(T^2E)$ from the scaled symbols, and let $C_{\rm ex}/T^2$ bound the true-to-trial errors in the two scaled norms. If $T_0^2\ge2 C_W$, anchoring the phase at $\pi/2$ gives
  $$
  C_m=(6+\pi/2)C_W+C_{\rm ex}.
  $$
  Here $\sqrt{E/W}$ differs from one by at most $2C_W/T^2$, the phase shifts by at most $(\pi/2)C_W/T^2$, and the terms from $W/E-1$ and the amplitude derivative cost at most another $4C_W/T^2$ in the scaled first jet. The finite species set allows the same constants for all probes and auxiliaries. [Exact outgoing modes and recurrence](https://github.com/the-omega-institute/trureturing-experiments/blob/bef5d3d0597279158f3c20ab2b4e4115e0509791/experiments/quantum-geometry/massive-friedmann-hadamard/README.md#L134-L150), [scaled symbols and first jets](https://github.com/the-omega-institute/trureturing-experiments/blob/83c5c0597c0756a42dd5e5b9d2eaca9e92172e5e/experiments/quantum-geometry/corrected-trace-growing-band/README.md#L9-L28).
- **Signed vacuum.** Let $C_{\mathrm{vac},T,p}$ and $C_{\mathrm{vac},0,p}$ be the curved and flat signed vacuum operators compressed to $J$, with the subscript $0$ denoting the flat operator. A single $C_v>0$ gives
  $$
  \|C_{\mathrm{vac},T,p}-C_{\mathrm{vac},0,p}\|_{2\to2}
  \le B C_v(1+\pi)^3(1+p)^5/T^2. \tag{1}
  $$
  Apply the operator estimate of #3624 with stretched length $\ell=\pi$ and radius $P_*=p$ for each fiber. The common $T_0$ can absorb the window requirement $\pi\le\log(T/T_{\rm ref})$ with the source's fixed $T_{\rm ref}>0$. The constant $C_v$ is expressed in the probe normalization of (1). For the probe list, $\sum c=\sum c m^2=0$ and $\alpha=1/2$ is common. Consequently $\sum c\alpha^2=\sum c\alpha m^2=\sum c\alpha^2m^2=\sum c\alpha^3=0$. The common averaged-frequency expansion of #3622 uses precisely these four identities to cancel degrees four through one at each angle and lag. In #3624 the internal ball is at scale $R=K(1+P_*)$, with $K$ fixed, and contributes $O(T^{-2}(1+\ell)^3R^5)$. The exact-mode remainder and the common-frequency order-zero high region obey the same bound, with constants uniform in $R$. These steps use the metric jets, outgoing symbol bounds and four moments, so they apply to the signed probes. Flat cut positivity enters the subsequent logarithmic positivity argument of #3624. Here the flat lower bound comes from the #3655 multiplier and polarizations. [Four moment cancellations](https://github.com/the-omega-institute/trureturing-experiments/blob/2f3aefca912d4e26bb4e36d3b280debba2b02235/experiments/quantum-geometry/corrected-trace-spatial-band/README.md#L32-L45), [uniform low region and exact-mode error](https://github.com/the-omega-institute/trureturing-experiments/blob/83c5c0597c0756a42dd5e5b9d2eaca9e92172e5e/experiments/quantum-geometry/corrected-trace-growing-band/README.md#L9-L28), [uniform high region](https://github.com/the-omega-institute/trureturing-experiments/blob/83c5c0597c0756a42dd5e5b9d2eaca9e92172e5e/experiments/quantum-geometry/corrected-trace-growing-band/README.md#L30-L45), [separate logarithmic positivity step](https://github.com/the-omega-institute/trureturing-experiments/blob/83c5c0597c0756a42dd5e5b9d2eaca9e92172e5e/experiments/quantum-geometry/corrected-trace-growing-band/README.md#L47-L55).

## Floor and explicit thresholds

Define
$$
\begin{aligned}
D_o&=9C_m+4C_g, & D_a&=26C_g+10C_m,\\
K_c&=\frac{3D_o}{32}+\frac{21D_a}{5}=\frac{4383}{40}C_g+\frac{1371}{32}C_m,\\
K(P_*)&=C_v(1+\pi)^3\frac{(1+P_*)^5}{P_*}+K_c, &
T_b&=\max\{T_0,\sqrt{40C_g},\sqrt{D_o}\}.
\end{aligned}
$$
For each finite $P_*\ge50$, the entire closed band $50\le p\le P_*$ satisfies
$$
\frac{C_{\mathrm{corr},T}[G;p]}{pB}\ \ge\ \frac{121}{240}=\frac12+\frac1{240}
\quad\text{if}\quad
T\ge\max\{T_b,\sqrt{240K(P_*)}\}. \tag{2}
$$
With the radius-uniform comparisons above the same floor holds on the closed band $50\le p\le c_*\sqrt T$, where
$$
c_*=\left[480 C_v(1+\pi)^3(51/50)^5\right]^{-1/4},\qquad
T\ge\max\{T_b,\sqrt{480K_c},(50/c_*)^2\}. \tag{3}
$$
The comparison constants depend on the fixed geometry and the probe list. The pinned estimates give their finiteness and common onset. Numerical calibration of $T_0,C_g,C_m,C_v$ on a selected branch remains open.

## Proof

**Vacuum.** For $s=\omega^2-p^2>0$, the flat signed multiplier divided by $B$ is $-s^2/16$ times the centered second difference at $2$ of $x\mapsto(1-4x/s)_+^{5/2}$. Its second derivative is between $0$ and $60/s^2$ on $[1,3]$. Integrating the derivative against the unit-area tent gives a multiplier between $-15/4$ and $0$, with zero for $s\le0$. Thus Parseval and $\|G\|_2=1$ give a flat debit at most $15/(4p)$ after dividing by $pB$. Equation (1) adds a debit at most $C_v(1+\pi)^3(1+p)^5/(pT^2)$. [Flat multiplier](https://github.com/the-omega-institute/trureturing-experiments/blob/011b3a03f564c4d0d77b21a07dd8a82fbc5835f5/experiments/quantum-geometry/flat-scalar-matching-fiber/README.md#L18-L40).

**Occupied probe shifts.** Write $T\ge T_b$ and set $e=D_o/T^2=9\eta+4\delta\le1$. In an occupied channel let the soft radius be $0<k<1$ and the hard radius $l=p+d$, $|d|\le k$. Only one leg can be occupied. For $F=V_l W_k$ with $W_k=V_k$ or $\overline V_k$, apply the curved trace row $m^2b^2F+\tfrac14[F''-(2HF)'+p^2 F]$. Using the exact oscillators gives
$$
 R=L F+\tfrac12 V_l'W_k'-\tfrac H2(V_l'W_k+V_lW_k'),\qquad
 L=\tfrac{m^2b^2}{2}-\tfrac X4-\tfrac{H'}2+\tfrac{p^2-k^2-l^2}{4}.
$$
The same estimates hold for the reflected rows. Set $v_r=\sqrt{2E_r}V_r$ with $E_r=\sqrt{r^2+m^2}$. The normalized jets $v_r,v_r'/E_r$ have flat modulus one, curved modulus at most $1+\eta$, and change by at most $\eta$. A product of two such jets changes by at most $3\eta$. Also $|L_0|/p\le 1/2+2/p\le1$ in the flat case, $|L-L_0|\le9\delta/4$, $E_k\le2$ and $E_l\le p+2$. In the row normalized by $2\sqrt{E_k E_l}/p$, the $L$ term changes by at most $3\eta+9\delta/p\le3\eta+\delta$. The first-jet product costs at most $3\eta E_k E_l/(2p)\le6\eta$. The $H$ term costs at most $2\delta(E_k+E_l)/p\le3\delta$. The total pointwise row change is at most $e$. [Curved pair row](https://github.com/the-omega-institute/trureturing-experiments/blob/2f3aefca912d4e26bb4e36d3b280debba2b02235/experiments/quantum-geometry/corrected-trace-spatial-band/README.md#L5-L11), [flat occupation conventions](https://github.com/the-omega-institute/trureturing-experiments/blob/011b3a03f564c4d0d77b21a07dd8a82fbc5835f5/experiments/quantum-geometry/flat-scalar-matching-fiber/README.md#L18-L40).

Each tested normalized row changes by at most $\sqrt\pi e$, and its flat amplitude is bounded by $4\sqrt\pi$ by the flat vertex bound and Cauchy–Schwarz. Each square thus changes by at most $\pi(8e+e^2)$. The normalized angular and Wick measure is $n_a(k)kl\,dk\,dd/(\pi E_k E_l)$ for each of four squares from the two channels and their reflections. The two placements cancel the temporal half. For each capped species use $kl/(E_k E_l)\le k$ and $\int_0^1 2k^2\,dk=2/3$. The change in its normalized unsigned shift has magnitude at most $(8e+e^2)/192$. Its flat shift is at most $1/12$. The positive species contributes nonnegative squares. Since $e\le1$, the normalized signed occupation contribution is at least $-1/6-3e/32$. [Flat occupation measure and bound](https://github.com/the-omega-institute/trureturing-experiments/blob/011b3a03f564c4d0d77b21a07dd8a82fbc5835f5/experiments/quantum-geometry/flat-scalar-matching-fiber/README.md#L18-L40).

**Auxiliary polarizations.** For $j=1,2$, put $Y_j=(ju_j,u_j')$, $s_0=\sqrt{2/\pi}$, and $r_j=u_j'-Hu_j$. The free evolution of $Y_j$ is a rotation. The exact evolution adds a matrix with operator norm at most $(j+1/j)\delta$. Duhamel's formula in either direction from the midpoint gives
$$
\|Y_j-Y_j^0\|_\infty\le s_0\big(e^{(j+1/j)\pi\delta/2}-1\big)\le 8s_0\delta,\qquad
\|Y_j\|_\infty\le3s_0.
$$
The exponential estimate follows by the chord bound on $0\le\delta\le1/4$, since $e^{5\pi/16}<3$. Using $u_j^{0\,\prime}=q_j$ and $j\le2$ yields $\|r_j-q_j\|_2\le11\sqrt2\delta$, $\|r_j\|_2\le4\sqrt2$, $\|u_j-u_j^0\|_2\le8\sqrt2\delta/j$, and $\|u_j\|_2\le3\sqrt2/j$. With $\alpha=-1$ and $X=H'+H^2$, the two oscillators reduce the trace row to
$$
R_j=-r_j(V_j'-HV_j)+2j^2b^2u_jV_j .
$$
Set $E_j=\sqrt{p^2+j^2}$ and $v_j=\sqrt{2E_j}V_j$. The row normalized by $\sqrt{2E_j}/E_j$ is $-r_j(v_j'-Hv_j)/E_j+2j^2b^2u_jv_j/E_j$. The derivative term differs from flat by at most $\sqrt2(11\delta+4\eta)$, the $H$ term costs at most $8\sqrt2\delta/50$, and the potential term costs at most $\sqrt2[(44/50)\delta+(4/50)(15/4)\eta]$, using $\|b^2u_j-u_j^0\|_2\le11\sqrt2\delta/j$. The $L^2$ row error is therefore at most $18\delta+7\eta$ for each $j$. Unit-norm testing gives a Euclidean error at most $d_a=26\delta+10\eta=D_a/T^2$ for the two resonant amplitudes. [Curved trace row](https://github.com/the-omega-institute/trureturing-experiments/blob/2f3aefca912d4e26bb4e36d3b280debba2b02235/experiments/quantum-geometry/corrected-trace-spatial-band/README.md#L5-L11), [flat polarization weights and tested rows](https://github.com/the-omega-institute/trureturing-experiments/blob/011b3a03f564c4d0d77b21a07dd8a82fbc5835f5/experiments/quantum-geometry/flat-scalar-matching-fiber/README.md#L42-L69).

Under the curved cap and $\delta\le1/40$, $\|f'\|_2\le (1+\delta)\sqrt{45}/\pi+\delta\le27989/12560<\sqrt5$. The flat cap also gives $\|f'\|_2<\sqrt5$. Dirichlet Parseval then gives $\sum_{j=1}^2|\int_J q_j f|^2\ge(9-\|f'\|_2^2)/8>1/2$. To compare the flat resonant amplitudes with these overlaps, use the centered time $\tau-\pi/2$, whose absolute value is at most $\pi/2$. After removing an overall phase the flat integrand has the factor $e^{i(p+\sigma/p-E_j)(\tau-\pi/2)}(q_j+2i q_j'/E_j)$. The detuning is at most $(1+j^2/2)/p$, and $\|q_j'\|_2=j$. The sum of the squared bounds on the two error numerators using $\pi/2<11/7$ is $18605/196<100$. Hence the flat resonant vector has norm at least $x=7/10-10/p>0$. Doubling the reduced row, squaring, and taking the temporal half gives $2\hbar\mu_j$ per squared tested reduced row, or $3E_j/p\ge3$ per squared normalized amplitude after division by $pB$. The reflected squares are nonnegative. The curved auxiliary contribution is therefore at least $3(x-d_a)_+^2\ge3x^2-(21/5)d_a$, using $x\le7/10$. [Flat detuning and normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/011b3a03f564c4d0d77b21a07dd8a82fbc5835f5/experiments/quantum-geometry/flat-scalar-matching-fiber/README.md#L42-L69).

**Assembly.** Adding the three estimates gives, for $p\ge50$ and $T\ge T_b$,
$$
\frac{C_{\mathrm{corr},T}[G;p]}{pB}
\ge 3(7/10-10/p)^2-\frac16-\frac{15}{4p}
-\frac{C_v(1+\pi)^3(1+p)^5/p+K_c}{T^2}. \tag{4}
$$
The bounded signed vacuum and the compact occupation and auxiliary forms extend continuously to $L^2(J)$ for fixed $p$ and occupations. The estimate therefore applies to the full stated $H_0^1$ energy classes. The flat lower function in (4) is increasing on $p\ge50$ and equals $61/120$ at $50$. Also $\frac{d}{dp}[(1+p)^5/p]=(1+p)^4(4p-1)/p^2>0$ there. The threshold in (2) makes the total loss at most $1/240$, giving $61/120-1/240=121/240$. [Flat endpoint and extension](https://github.com/the-omega-institute/trureturing-experiments/blob/011b3a03f564c4d0d77b21a07dd8a82fbc5835f5/experiments/quantum-geometry/flat-scalar-matching-fiber/README.md#L42-L69).

For the growing band, divide the radius-uniform vacuum estimate by $pB$ before balancing the powers. Since $p\ge50$, $(1+p)^5/p=p^4(1+1/p)^5\le p^4(51/50)^5$. The vacuum loss is thus at most $C_v(1+\pi)^3(51/50)^5 p^4/T^2$. At $p\le c_*\sqrt T$ this is at most $1/480$, by the definition of $c_*$. The occupation and auxiliary losses together are at most $K_c/T^2\le1/480$ under (3). The condition $T\ge(50/c_*)^2$ ensures the band is nonempty. The exponent $1/2$ comes from $p^4/T^2$, with the fourth power coming from the linear $pB$ normalization of a fifth-power operator estimate. This certifies an admissible band on the prescribed geometry. The time-dependent radius in (3) uses the same $C_v$ and $T_0$ at every momentum, as well as the uniform outgoing-mode constant for the compact terms. [Radius-uniform comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/83c5c0597c0756a42dd5e5b9d2eaca9e92172e5e/experiments/quantum-geometry/corrected-trace-growing-band/README.md#L9-L28), [fixed-radius comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/2f3aefca912d4e26bb4e36d3b280debba2b02235/experiments/quantum-geometry/corrected-trace-spatial-band/README.md#L47-L55).

## Exact arithmetic replay

From this directory, run `python3 -IBS verify_constants.py constants.json`. Compare stdout with [the exact receipt](receipt.exact.json). The replay checks the signed vacuum moments, the directed scalar estimates for the geometric and occupation terms, and the loss budget in both momentum bands. The proof above supplies the analytic comparisons on the prescribed geometry.
