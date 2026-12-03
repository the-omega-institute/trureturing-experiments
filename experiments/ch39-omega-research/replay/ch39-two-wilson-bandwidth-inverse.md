# Local inversion of the first Wilson prime bandwidth contact

The first contact of the two original Wilson rows has a third-derivative jump after multiplying the corrected minor by the cube of the half-bandwidth. Every locally integrable arithmetic density gives a continuous third derivative. The jump recovers the weighted atom at 19, under the archived exclusion of other atoms and the inner-knot contribution. A finite set of samples has a different identifiability limit. Four samples bound the third derivative of any interpolating comparison, while five bound its fourth derivative. Positive smooth densities with sufficiently narrow support can interpolate these particular samples exactly.

This is a written derivation using the fixed Wilson formulas and the Guinand–Weil normalization at [8b3f0ebe09d665fafe6e0cea43c0bf418d35c50b](https://github.com/the-omega-institute/trureturing-experiments/blob/8b3f0ebe09d665fafe6e0cea43c0bf418d35c50b/experiments/ch39-omega-research/replay/ch39-two-wilson-prime-bandwidth.md), accompanied by exact rational and 192-bit Arb computations.

## The original readout as a linear moment

Keep the original shell of squared radius 867 and its two actions $F_{12}=2E$, $F_{15}=8E(A-E)$, where $E=sAD$, $A=\sin^2(at)$, $D=\sin^2(bt)$, $s=3822025/12563572$, $a=\theta_{724}-\theta_{244}$, $b=\theta_{804}-\theta_{244}$ and $\theta_d=\arccos(1-d/1734)$. Keep the original integer carriers $16,17,18$, coefficient vectors $c_{uv}$, and half-bandwidth $B$ in angular frequency. With $c=c_{00}$ and $v=c_{-1,1}$, set
$$
\alpha=\sqrt{17}\log 2\,\det(c,v),
\qquad \det(c,v)=s^2(4-7s)/64>0.
$$

Define the fixed linear projection $D_*(B)=\det(c\log2,M_{\bullet17}(B))$ of the corrected matrix from the source, and $Y(B)=B^3D_*(B)$. For the actual arithmetic measure this is the original $16,17$ minor multiplied by $B^3$ throughout the neighborhood considered below, since $M_{\bullet16}=c\log2$ there. For a general comparison the projection uses a fixed known vector. A determinant whose two columns depend on the comparison measure is nonlinear.

For clarity, the original matrix entry is $M_{jm}=2\pi\sqrt m[P(H)+\mathcal A(H)-Z(H)]$ with $H(t)=h_B(t)F_j(t)\cos(t\log m)$, $h_B(t)=3B\operatorname{sinc}^4(Bt/4)/(8\pi)$ and $Z$ the entire nontrivial-zero sum with multiplicity. The archimedean integral and pole terms use the pinned source's convention. The Guinand–Weil identity evaluates this exact corrected observable on the arithmetic side; the real-ordinate interpretation uses classical RH.

Write $\mu=\sum_{q=p^k}(\log p)/\sqrt q\,\delta_{\log q}$ on the positive log-frequency axis. The following arguments also apply to locally finite signed measures on this axis, with finite variation on the packet neighborhoods being used. Let $\lambda_{uv}=\log17+2(ua+vb)$, and form the signed distance measure on $[0,\infty)$
$$
\nu=\sqrt{17}\log2\sum_{u,v}\det(c,c_{uv})
\big[(|\xi-\lambda_{uv}|)_*\mu+(|\xi+\lambda_{uv}|)_*\mu\big].
$$
Here a subscript star denotes pushforward under the indicated function of $\xi$. Both mirror packets and all coefficient signs remain in this formula. Equation (1) of the pinned source becomes $D_*(B)=\int W_B(r)\,d\nu(r)$, with the even cubic spline $W_B$ from that source. Central carrier atoms are annihilated by the projection $\det(c,c)=0$.

## Derivative identity and exact local recovery

For every $B>0$ and $r\ge0$ the spline satisfies
$$
B^3W_B(r)=2(B-r)_+^3-(B-2r)_+^3.
\tag{1}
$$
This follows by expansion on $[0,B/2]$, $[B/2,B]$ and $[B,\infty)$ as intervals for $r$. In particular the factor $B^3$ is essential to the polynomial moment identity. Differentiation under the finite local measure gives two continuous derivatives. The right and left derivatives of $Y''$ have the formulas
$$
Y'''_+(B)=12\nu([0,B])-6\nu([0,B/2]),
\qquad
Y'''_-(B)=12\nu([0,B))-6\nu([0,B/2)).
\tag{2}
$$
Indeed the second derivative of $(B-r)_+^3$ is $6(B-r)_+$, whose one-sided slopes are bounded and whose changes at the knot are given by the two endpoint conventions. Dominated convergence applies to the finite total variation on the relevant compact distance interval.

The jump at any $B>0$ is therefore
$$
J(B)=12\nu(\{B\})-6\nu(\{B/2\}).
\tag{3}
$$
Equivalently, on the open positive half-line, the fourth distributional derivative equals $12\nu-6(2r)_*\nu$. In this expression the mass at zero is excluded by the domain. The right-sided third derivative in (2) still includes the zero-distance mass. With measurements at the dyadically smaller bandwidths, (2) also gives a cumulative inversion
$$
\nu([0,B])=\frac1{12}\sum_{j=0}^{\infty}2^{-j}Y'''_+(B/2^j).
$$
Iteration leaves the remainder $2^{-n}\nu([0,B/2^n])$, bounded in magnitude by $2^{-n}|\nu|([0,B])$. Replacing cumulative mass by singleton mass gives the corresponding formula with $J(B/2^j)$ for $B>0$ and the same bound.

If $\mu$ has locally integrable density on the relevant packets, $\nu$ has locally integrable density $f$ there in distance coordinates. Each absolute-value map is affine with unit absolute slope on each side of its vertex. It thus preserves absolute continuity, including at its vertex. Summing finitely many signed pushforwards preserves this property. The cumulative functions in (2) are continuous, and $Y\in C^3$ at every interior bandwidth in the range. More generally, an atomless locally finite measure gives the same continuity. If $f$ is continuous at both radii, $Y^{(4)}(B)=12f(B)-3f(B/2)$ there.

The exact signed packet enumeration in the source, repeated by the replay, has only one noncentral contact up to $2B_1$. It is column 17, mode $(-1,1)$, positive center $\lambda_{-1,1}$, atom $\log19$, with
$$
B_1=\lambda_{-1,1}-\log19=2(b-a)-\log(19/17).
$$
There is no atom at distance $B_1/2$. In the source measure, $\nu(\{B_1\})=\beta=\alpha\log19/\sqrt{19}$, and the exact local function is
$$
Y(B)=2\beta(B-B_1)_+^3,\qquad 0<B\le2B_1.
$$
Consequently $J(B_1)=12\beta>0$, and the weight of the atom in $\mu$ is $J(B_1)/(12\alpha)$. The weight in the original Chebyshev measure is $\sqrt{19}$ times this quantity. Interval enclosures from the replay give
$$
\begin{aligned}
B_1&\in[0.000127578090507506,\ 0.000127578090507507],\\
J(B_1)&\in[0.062660600168775399,\ 0.062660600168775400],\\
\log19/\sqrt{19}&\in[0.675500629242556664,\ 0.675500629242556665].
\end{aligned}
$$
A comparison density, even one with integrable singularities and unrestricted signs, cannot produce this jump. Adding any such density to the arithmetic measure leaves the jump unchanged. For arbitrary atomic competitors, (3) identifies a signed combination of distances. A half-distance atom can contribute with the opposite sign, equal-distance modes can cancel, and $\lambda_{-1,1}+B_1$ reflects the location of $\log19$ about the packet center. Unique identification of the prime and its individual weight uses the known discrete prime-power support and exclusions. Bandwidth readings alone identify the distance measure.

## Four samples with a quantitative derivative bound

Use the rational center $b_0=127578/10^9$, any of the predeclared steps $h=10^{-5},10^{-6},10^{-7}$, and the four bandwidths $b_0-h,b_0,b_0+h,b_0+2h$. Set $e=B_1-b_0$ and $t=e/h\in(0,1)$. The pin encloses $e$ between $90\cdot10^{-12}$ and $91\cdot10^{-12}$. All sample bandwidths lie below $2B_1$. The third forward difference of $Y$ obeys
$$
T_3=\frac{\Delta_h^3Y(b_0-h)}{h^3}
=\beta\,\gamma_3(t),\qquad
\gamma_3(t)=2(5-3t-3t^2+2t^3).
\tag{4}
$$
The iterated fundamental theorem of calculus expresses the third forward difference of a $C^3$ function as the integral of its third derivative over three variables in $[0,h]$. Thus any $C^3$ comparison $G$ of the scaled data with errors at most $\eta$ at each sample must satisfy
$$
\sup_{[b_0-h,b_0+2h]}|G'''|\ \ge\ |T_3|-8\eta/h^3.
\tag{5}
$$
In particular with exact measurements at $h=10^{-5}$ the required derivative bound is at least $0.052216883242011419$. Any unknown additive baseline with $\sup|G'''|\le K_3$ and any measurements of $Y+G$ with errors at most $\eta$ lead to a finite weight interval
$$
\left|\widehat T_3-\alpha\gamma_3(t)\,w\right|
\le K_3+8\eta/h^3
$$
for $w$ the original atom weight in $\mu$. The positive $\alpha$ and $\gamma_3$ are enclosed by the original constants and the contact interval. Thus this is an interval division, including the uncertainty in $t$. An uncorrected estimate $\widehat T_3/(10\alpha)$ has relative registration bias from the exact atom alone of at most $3(t_{\max}+t_{\max}^2)/5$, where $t_{\max}=91\cdot10^{-12}/h$. A bound $\epsilon$ in the unscaled minor data gives $\eta=(b_0+2h)^3\epsilon$.

Four sample values also admit a cubic polynomial interpolant with fourth derivative zero, so they imply no universal fourth-derivative lower bound over $C^4$ comparison functions. The derivative estimates in this section concern $B^3$ times the comparison readout.

## Five samples recover a localized signed mass

Include the bandwidth $b_0-2h$. Define the normalized fourth forward difference
$$
T_4=\frac{\Delta_h^4Y(b_0-2h)}{8h^3}.
$$
The fourth difference of a single truncated cubic has a compact cubic spline as its coefficient. Expanding the five terms on either side of the inner and outer knots proves
$$
\frac{\Delta_h^4(B-r)_+^3\big|_{B=b_0-2h}}{4h^3}=W_{2h}(r-b_0).
$$
Linearity and (1) give the finite moment identity
$$
T_4=\int W_{2h}(r-b_0)\,d\nu(r)
-\frac12\int W_{2h}(2r-b_0)\,d\nu(r).
\tag{6}
$$
For the actual contact this is $\beta\gamma_4(t)$ with $\gamma_4(t)=1-3t^2/2+3t^3/4$. The uncorrected estimate $T_4/\alpha$ therefore has relative registration error at most $3t_{\max}^2/2$.

For a projected distance measure $\nu=\alpha w\delta_{B_1}+\sigma$, let $I=[b_0-2h,b_0+2h]$. The atom does not lie in $I/2$. Since $0\le W\le1$, a measurement $\widehat T_4$ of (6) formed from samples of absolute error at most $\eta$ satisfies
$$
\left|\frac{\widehat T_4}{\alpha\gamma_4(t)}-w\right|
\le\frac{|\sigma|(I)+\tfrac12|\sigma|(I/2)+2\eta/h^3}
{\alpha\gamma_4(t)}.
\tag{7}
$$
If $\sigma$ has density $f$ with $|f|\le L$ on both intervals, integrating the two windows gives the improved numerator $15hL/8+2\eta/h^3$. Here $\int_{\mathbb R}W_{2h}(x)dx=3h/2$ and the inner-window change of variable adds the factor $1/2$. For a fixed locally integrable $f$, the two local variation terms tend to zero as $h\to0$ if the stencil center is the actual contact or approaches it faster than $h$. There is no uniform rate over all integrable densities. At fixed nonzero $h$, (7) gives a certified conditional error without taking a limit.

For an arbitrary $C^4$ comparison, integration over four variables gives
$$
\sup_I|G^{(4)}|\ge 8|T_4|/h-16\eta/h^4.
\tag{8}
$$
For an unknown additive $C^4$ baseline replace the mass contamination in (7) by $h\sup_I|G^{(4)}|/8$. These estimates permit smooth backgrounds that approximate or interpolate individual points. Their required derivatives increase when the stencil shrinks about the contact.

The finite interval computation uses the full original columns and their determinants, followed by the differences. Selected conservative lower bounds for exact samples and upper bounds for registration bias are given below.

| $h$ | Required $\sup|G'''|$ | Required $\sup|G^{(4)}|$ | Four-sample relative bias | Five-sample relative bias |
|---:|---:|---:|---:|---:|
| $10^{-5}$ | $0.05221688$ | $4177.37$ | $5.461\times10^{-6}$ | $1.243\times10^{-10}$ |
| $10^{-6}$ | $0.05221433$ | $41773.73$ | $5.461\times10^{-5}$ | $1.243\times10^{-8}$ |
| $10^{-7}$ | $0.052188$ | $417736$ | $5.466\times10^{-4}$ | $1.243\times10^{-6}$ |

The replay records the actual rational nodes, enclosed minors, scaled samples at scale $10^{36}$, derivative and mass bounds, and recovered weight using the gap correction. Gap correction at all three steps recovers the same weight interval displayed above. The input samples are arithmetic-side interval calculations. Independent actual-zero prefix and tail measurements would have to meet the sample errors in (5) or (7), and have not been run here.

## Positive smooth interpolation is possible at the fixed samples

For the prescribed stencil only two bandwidths exceed $B_1$. Use $h=10^{-5}$ and choose two nonnegative normalized smooth bumps in the distance coordinate, one with its entire support between $b_0$ and $B_1$ and the other between $B_1$ and $b_0+h$. All lower sample values vanish for these bumps. Each of the upper two values comes solely from the outer-knot polynomial, since $2r>b_0+2h$ throughout these supports. The two upper readings from mass at distance $r$ have positive ratio
$$
R(r)=\left(\frac{b_0+2h-r}{b_0+h-r}\right)^3.
$$
This ratio is strictly increasing. Integrating a bump gives a ratio which is the weighted mean of $R(r)$ against the positive first reading. The two bump ratios strictly bracket $R(B_1)$. The linear system for positive masses of the two bumps consequently has a positive solution matching both of the atomic readings exactly. These masses are chosen from the target readings, providing an interpolation counterexample to unconditional finite-sample identification.

Choose, for instance, distance centers $b_0+45\cdot10^{-12}$ and $b_0+180\cdot10^{-12}$, both of halfwidth $10\cdot10^{-12}$. In log-frequency use $\xi=\lambda_{-1,1}-r$. Every other signed packet of the original column 17 is separated from those supports by more than the largest bandwidth, as certified in the replay. The original fixed projection thus multiplies these density readings by exactly $\alpha$. This construction works with compactly supported $C^\infty$ bumps and with a positive smooth background in distances outside the probed packets. The finite interval calculation explicitly tests normalized polynomial bumps proportional to $(1-((r-r_i)/\rho)^2)^6$ on $|r-r_i|\le\rho$ and zero elsewhere, with $\rho=10^{-11}$. They are $C^5$, with variance $\rho^2/15$ and zero centered odd moments. Those exact moments give a two-by-two linear system whose determinant is certified positive, and the solution has two strictly positive weights. A smooth density in the original positive arithmetic coordinate is obtained by the usual log-frequency change of variables, including the $x^{-1/2}$ factor.

## Scope and reproduction

The pinned source proves the rank transition and cubic onset. Its interpolation comparison references [positive smooth density at fixed window centers](正光滑密度可复现任意有限个十方环总读数而单带三窗能检验原子.md), which already establishes finite interpolation for total readings and a variance criterion in a separately isolated harmonic. The [six-center comparison](六个移窗的十方环读数排除三次对数修正的线性素数主项.md) gives bounds for finite-dimensional polynomial-log backgrounds. The new result within the pinned archive is the bandwidth-moment identity with both knots, the signed dyadic inversion and derivative jump for locally integrable comparisons, and the fixed four- and five-sample bounds and interpolation counterexample using the original two Wilson rows. The archive search at the specified commit for derivative jumps, dyadic inversions, and bandwidth curvature located the preceding cubic-onset note. The archived finite-zero-cutoff calculation certifies the minor at the larger bandwidth $1/5000$, which differs from the local finite-difference stencil and its error budget. [Finite-cutoff study](ch39-two-wilson-finite-zero-cutoff.md)

- Q1. This identifies an arithmetic spectral component of a prescribed corrected Wilson response. A derivation of physical kinetic coefficients, thresholds, Higgs mass and electroweak hierarchy from the common action remains required.
- Q2. The result supplies no chiral operator, anomaly calculation or three-family selection.
- Q3. The arithmetic weight is recoverable under the stated support hypotheses. The internal Dirac operator, flavor and baryon-number dynamics remain required.
- Q4. The result concerns an angular-frequency test of a fixed shell action. Lorentzian continuum dynamics, the gravitational normalization and the cosmological scale still require derivation from the common microscopic action.

Run from the published replay directory using Python 3 and python-flint (reference run 0.9.0). The original contact certificate and its reference output can also be replayed separately.

    python3 -B ch39-two-wilson-prime-bandwidth.py
    python3 -B ch39-two-wilson-bandwidth-inverse.py

[Replay](ch39-two-wilson-bandwidth-inverse.py) · [Reference intervals](ch39-two-wilson-bandwidth-inverse.json)
