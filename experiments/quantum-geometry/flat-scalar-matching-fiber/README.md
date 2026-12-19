# MODEL. A finite threshold in the flat scalar matching fiber

On prescribed flat space with $`a(T)=b=b_*=1`$ and $`H=X=0`$, the corrected temporally symmetrized scalar matching-fiber covariance is at least $`61pB/120`$ for all real $`p\ge50`$. This exceeds $`pB/2`$ by at least $`pB/120`$. Take $`p=|P|`$, $`\epsilon,\hbar>0`$, $`\kappa=\epsilon\hbar^2/(8\pi^2)`$, $`B=\pi\kappa`$, and $`I=(-\pi/2,\pi/2)`$. Use all complex $`f\in H_0^1(I)`$ with $`\|f\|_2=1`$ and $`\pi^2\|f'\|_2^2\le45`$. Use the zero extension and $`G(t)=e^{i(p+\sigma/p)t}f(t)`$ for real $`|\sigma|\le1`$.

## Trace row and covariance conventions

Use signature $`+---`$ and $`\Box=\partial_t^2-\Delta`$. For a Klein–Gordon solution of mass square $`a`$ and curvature coupling $`\xi`$, the flat improved stress tensor is the canonical tensor plus $`\xi(g_{ab}\Box-\partial_a\partial_b)\phi^2`$. The canonical trace is $`-(\partial\phi)^2+2a\phi^2`$, while $`\Box\phi^2=2(\partial\phi)^2-2a\phi^2`$. The resulting trace row at spatial momentum $`P`$ is

$$
D_{a,\alpha,p}=a+\frac{\alpha}{2}(\partial_t^2+p^2),\qquad
\alpha=6\xi-1.
$$

The canonical tensor divergence is $`(\Box+a)\phi \partial_b\phi`$, and the improvement has identically vanishing divergence. Polarization therefore gives a conserved bilinear tensor on pairs of on-shell fields.

Take the signed species $`(a,\alpha,c)=(1,1/2,-1),(2,1/2,2),(3,1/2,-1)`$. Use spatial inverse Fourier measure $`d^3k/(2\pi)^3`$. For $`E_a(k)=\sqrt{k^2+a}`$ the normalized modes are $`V_a(t,k)=e^{-iE_a(k)t}/\sqrt{2E_a(k)}`$. The diagonal quasifree two-point density divided by $`\hbar`$ is $`(1+n_a(k))V_a(t,k)\overline{V_a(t',k)}+n_a(k)\overline{V_a(t,k)}V_a(t',k)`$. Let $`n_a`$ be smooth, radial, nonnegative and supported in $`0<k<1`$. Require $`n_1,n_3\le1/512`$ pointwise and allow any nonnegative $`n_2`$ of this support. Form the centered Wick covariance with coefficient $`2\epsilon\hbar^2/(2\pi)^3`$ against $`d^3k`$, with $`D_{a,\alpha,p}`$ on each time slot. The factor two is from the two cross contractions. Sum with the weights $`c`$. Time symmetrization averages the forward and reflected kernels with weight $`1/2`$ each, as obtained by pairing $`P`$ and $`-P`$ for real spacetime tests. With $`\widehat G(\omega)=\int e^{-i\omega t}G(t) dt`$, the squared tests are $`|\widehat G(\omega)|^2`$ and $`|\widehat G(-\omega)|^2`$.

## Vacuum and occupied terms

Write $`k=|\mathbf k|`$, $`l=|P-\mathbf k|`$. For $`p>0`$, the angular Jacobian is $`d^3k=(2\pi kl/p) dk dl`$ on $`|p-k|\le l\le p+k`$. Including $`1/(4E_kE_l)`$ changes the measure to $`(\pi/(2p)) dE_k dE_l`$. On the positive sum shell $`\omega=E_k+E_l`$, let $`s=\omega^2-p^2`$. Timelike pair kinematics gives $`s\ge4a`$. The condition $`|2\omega E_k-s|\le2p\sqrt{E_k^2-a}`$, together with the positive energy constraints, gives the interval $`\tfrac12(\omega\pm p\sqrt{1-4a/s})`$ for $`E_k`$. Its length gives the factor $`(\pi/2)\sqrt{1-4a/s}`$ per $`d\omega`$. Multiplying by the Wick coefficient gives $`\kappa`$. Applying the temporal half and using full-axis Parseval measure $`d\omega/(2\pi)`$ gives $`B`$. The row $`D_{a,1/2,p}`$ has vertex $`a-s/4`$, so the signed vacuum multiplier divided by $`B`$ is

$$
M(s)=-\frac{s^2}{16}\left[H_s(1)-2H_s(2)+H_s(3)\right],\qquad
H_s(x)=(1-4x/s)_+^{5/2}\quad(s>0).
$$

Set $`M(s)=0`$ for $`s\le0`$. The continuous second derivative $`60(1-4x/s)_+^{1/2}/s^2`$ lies between zero and $`60/s^2`$ on $`[1,3]`$. The second difference integrates it against the tent $`1-|x-2|`$ of unit area, giving $`-15/4\le M\le0`$. At $`s=5`$ only $`a=1`$ is open and $`M(5)=-1/(16\sqrt5)`$. Define $`C_{\rm out}=B\int M(\omega^2-p^2)|\widehat G(\omega)|^2 d\omega/(2\pi)`$.

For $`p\ge4`$ at most one leg can be occupied. Place it at $`k<1`$ and set $`l=p+d`$ with $`|d|\le k`$. Put $`\omega_\eta=E_l+\eta E_k`$ and $`s_\eta=\omega_\eta^2-p^2`$ for $`\eta=\pm1`$, using each species' own $`E`$. Subtract the one-species out covariance. The unsigned shift $`O_a`$ is given by

$$
\frac{O_a}{p}=\kappa\int_0^1 dk n_a(k)\int_{-k}^k dd
\frac{kl}{E_kE_l}
\sum_{\eta=\pm1}\left(\frac{a-s_\eta/4}{p}\right)^2
\left(|\widehat G(\omega_\eta)|^2+|\widehat G(-\omega_\eta)|^2\right).
$$

Both channels have weight $`n_a`$ from the soft two-point density. The two placements cancel the temporal half. The angular, Wick, and mode factors give $`\kappa/p`$ before dividing the shift by $`p`$.

Here $`1\le E_k\le2`$ and $`0\le E_l-l=a/(E_l+l)\le1/2`$. Hence $`|\omega_\eta-p|\le7/2`$ and, by expanding $`s_\eta`$ in this difference, $`|a-s_\eta/4|/p\le209/64<4`$. Also $`kl/(E_kE_l)\le k`$ and $`|\widehat G|^2\le\pi`$. The four tests and $`\int_0^1 2k^2 dk=2/3`$ give $`O_a/(pB)\le1/12`$ for a cap of $`1/512`$. Thus $`\sum c_a O_a/(pB)\ge-1/6`$. For fixed $`f,n_a,\sigma`$, the leading signed form obeys the same normalized lower bound. The vacuum divided by $`p`$ tends to zero, the soft band has $`l/E_l\to1`$ and $`\omega_\eta-p\to d+\eta E_k`$, and the reflected Fourier test tends to zero by Riemann–Lebesgue. The finite-band majorant gives dominated convergence, and the leading lower bound suffices for the inherited choice of weight $`B`$.

## Conserved correction and finite estimate

Let $`q_j(t)=\sqrt{2/\pi}\sin(j(t+\pi/2))`$, $`j=1,2,\ldots`$. Use independent centered minimal-coupling vacuum fields of masses $`j=1,2`$, independent of the signed sector, with respective weights $`\mu_j=3B/\hbar`$ on their linear polarization covariances. Polarize about the real zero-spatial-momentum backgrounds $`u_j=-q_j'/j^2`$, extended by the trigonometric formula as Klein–Gordon solutions. Since $`u_j'=q_j`$ and $`\alpha=-1`$, the reduced trace row of $`u_j V_j`$ is

$$
\left(j^2-\frac{\partial_t^2+p^2}{2}\right)(u_j V_j)
=2j^2u_jV_j-u_j'V_j'=(iE_jq_j-2q_j')V_j,
\quad E_j=\sqrt{p^2+j^2}.
$$

The full linear cross term doubles the reduced row. Squaring and applying the temporal half gives $`2\hbar\mu_j`$ per squared tested reduced row. Conservation follows from the bilinear divergence identity, and centering and independence remove mixed covariances. In particular

$$
A_j^\pm=\int_I e^{i(p+\sigma/p\mp E_j)t}
                  (q_j\pm 2i q_j'/E_j)f(t) dt,\qquad
\frac{C_{\rm aux}}{pB}=\sum_{j=1}^2\frac{3E_j}{p}
 (|A_j^+|^2+|A_j^-|^2).
$$

Write $`x_j=|\int_I q_j f|^2`$. Dirichlet Parseval gives $`9-8(x_1+x_2)\le\sum_j j^2x_j=\|f'\|_2^2\le45/\pi^2<5`$. Thus the two-mode overlap norm exceeds $`7/10`$. Using $`E_j\ge p`$, $`|p+\sigma/p-E_j|\le(1+j^2/2)/p`$, $`|t|<11/7`$, $`\|q_j'\|_2=j`$, and $`|e^{ix}-1|\le |x|`$, the error in each $`A_j^+`$ is at most $`[(11/7)(1+j^2/2)+2j]/p`$. The sum of the squared numerators is $`18605/196<100`$. The reverse triangle inequality gives overlap at least $`7/10-10/p`$ in the two tested rows. For $`p\ge50`$ this bound is positive and increasing, as is $`-15/(4p)`$. Hence

$$
\frac{C_{\rm out}+\sum_a c_aO_a+C_{\rm aux}}{pB}
\ \ge\ 3(7/10-10/p)^2-\frac16-\frac{15}{4p}
\ \ge\ \frac{61}{120}.
$$

Define the vacuum initially on smooth tests, with the species summed at common $`\omega`$ before taking the common cutoff to infinity. The bounded signed multiplier extends continuously to $`L^2`$. For fixed $`p`$ and occupations, the compact soft-band integral and the auxiliary tests are continuous in $`L^2`$ on the common time window by the Fourier supremum bound and Cauchy–Schwarz. This yields the stated definition throughout the Dirichlet energy class by density. For instance, on the zero extension of $`q_1`$, each separate species' vacuum integral diverges. Its multiplier grows as $`\omega^4`$ and the squared envelope transform decays as a nonzero periodic cosine square times $`\omega^{-4}`$. The common-frequency sum before integration is essential on this fixture.

## Deterministic exact fixture at the closed endpoint

Take $`p=50`$, $`f=q_1=\sqrt{2/\pi}\cos t`$, and $`\sigma=50(\sqrt{2501}-50)`$, so the carrier is $`E_1=\sqrt{2501}`$, with $`9/20<\sigma<1/2`$. Use the same smooth bump $`n_a(k)=β(8(k-3/4))/512`$ for all three species, where $`β(x)=\exp(1-1/(1-x^2))`$ on $`|x|<1`$ and zero elsewhere. With the same $`p,f,\sigma`$, the vacuum, the negative-species-only bump configuration, and the configuration with all three bumps are reproducible occupation controls.

- The exact transform of $`q_1`$ at detuning $`x`$ is $`\sqrt{2/\pi} 2\cos(\pi x/2)/(1-x^2)`$ with continuous values at the removable points $`\pm1`$. It has strictly positive squared modulus near the vacuum cut $`s=5`$, where the detuning is less than $`1/25`$. Thus the signed vacuum contribution divided by $`pB`$ is in $`[-3/40,0)`$.
- The mass-square-one point $`k=3/4,\ l=9999/200`$ has energies $`5/4,\ 10001/200`$. The two rational frequencies have $`s_+=5083001/40000`$, $`s_-=-4917999/40000`$, and vertices of opposite sign. Their four reflected frequencies are distinct. Each detuning from the irrational carrier lies outside the integer zeros of the Fourier transform. At this point the soft occupation equals $`1/512`$.
- Each unsigned integrated occupation divided by $`pB`$ is in $`(1/53687091200,1/12]`$. For the lower bound use the sum channel on $`[47/64,49/64]\times[-1/64,1/64]`$ in $`(k,d)`$. On this rectangle $`n_a>1/1024`$, $`kl/(E_kE_l)>1/8`$, and the detuning $`\omega_+-E_1`$ is between $`23/20`$ and $`2`$. The bound on the detuning follows from $`6/5<E_k<39/20`$ and $`|E_l-E_1|<1/20`$. The cosine magnitude is at least $`\sin(3\pi/40)>9/80`$ by monotonicity on $`[0,\pi/2]`$ and $`\sin x\ge x/2`$ for $`0\le x\le1`$. The squared Fourier test thus exceeds $`1/400`$. The normalized vertex magnitude exceeds $`1/2`$ since $`s_+>2p(23/20)`$. Use $`1/\pi>1/4`$ and multiply the lower bounds by the rectangle area $`1/1024`$. Relative to the vacuum occupations the negative-only control strictly decreases the corrected covariance, and adding the positive bump to it strictly increases the corrected covariance.
- For auxiliary $`j=1`$, $`A_1^+=1`$ by resonance and $`\int q_1'q_1=0`$. This gives $`3\sqrt{2501}/50`$ exactly after division by $`pB`$. With $`F(x)=\int_I q_1^2 e^{ixt}dt=-8\sin(\pi x/2)/[\pi x(x^2-4)]`$ away from the removable points, integration by parts gives $`A_1^-=-F(2E_1)`$. Put $`\delta=E_1-50\in(9/1000,1/100)`$, so the numerator sine is $`\sin(\pi\delta)`$. The inequalities $`x/2\le\sin x\le x`$ on $`[0,1]`$ give a strictly positive normalized opposite square between $`10^{-15}`$ and $`10^{-13}`$. For $`j=2`$, use $`\int_I q_2 q_1=0`$, $`E_2-E_1=3/(E_2+E_1)`$, and the bound $`|t|\le\pi/2`$ on the resonant row. Integrate by parts on the opposite row, where the factor $`q_1`$ makes the endpoint values zero and the differentiated product has $`L^1`$ norm at most $`3+12/50`$. The sum of its two normalized squares is less than $`53/1000`$.
- Summing these enclosures gives $`331/120<C_{\rm corrected}/(pB)<13/4`$ with all three bumps. The fixture gives exact component enclosures and an exact resonant contribution. The general $`61/120`$ floor follows from the analytic estimates on the full class.

## Replay

Use standard-library Python and Bash from the directory containing these files.

~~~bash
set -o pipefail
python3 -IBS verify_two_mode.py | cmp - two-mode.exact.json
python3 -IBS verify_fixture.py | cmp - fixture.exact.json
~~~

The first checker verifies the uniform threshold constants. The second checks the rational inequalities and on-shell identities for the fixed fixture. The analytic definitions and estimates above supply the identities and integral bounds. The source and the two replay pairs are sufficient to check the flat result. A numerical threshold for the curved late #3631 branch remains open.

[Prescribed curved geometry and momentum-band thresholds](../curved-scalar-matching-fiber/README.md)
