# A pair of finite Chair44 shell windows tests the modulus-eight critical lines

Measure the positive arc between successive registered rays of the Chair44 corner column. At shell \(n\) its normalized length is \(A_n=\int_n^{n+1}2/(t^2+2)\,dt\). Let the detector accept with indicator \(B_n\) and put \(u_n=\Lambda(n)A_n B_n\). The exact native label 21 selects \(n\equiv1\pmod 8\). The noisy version accepts the odd labels 21, 78 and 83 with respective fixed probabilities \(a,b,c\). Shell readings are independent, even-shell probabilities may vary, and the common error envelope is \(1-a,b,c\le\delta<1/3\). Both versions use known absolute shell indices and the same registered arcs. [Chair44 label, arc and critical-line criterion](chair-column-characters.md) · [Noisy label criterion](chair-stochastic-labels.md)

At scale \(x\), take the mass in \((x,2x]\) and subtract twice the mass in \((2x,4x]\), using the same shell history everywhere:
\[
F(x)=\sum_{x<n\le2x}u_n-2\sum_{2x<n\le4x}u_n.
\]
Use the scales \(\mathcal G=\{m^2,2m^2:m\ge1,\ m\in\mathbb N\}\). Each of the following two conditions is individually equivalent to the critical-line condition for all four Dirichlet functions of modulus eight (with their underlying primitive functions):
\[
F(x)\le C x^{-3/2}\log^2(2x)\quad(x\in\mathcal G,\ x\ge X),\qquad
F(x)\ge-C x^{-3/2}\log^2(2x)\quad(x\in\mathcal G,\ x\ge X).
\]
The constants may differ between the two conditions. In the noisy version these equivalences hold on an event of probability one and the constants may depend on the history. Computing the test requires two finite sums at each sample and uses none of the numerical rates \(a,b,c\). The scales up to \(X\) number exactly \(\lfloor\sqrt X\rfloor+\lfloor\sqrt{X/2}\rfloor\), since a positive square cannot be twice a square. Each sample reaches shells up to four times its scale.

## Inverting two neighboring mass windows

Write \(T(x)=\sum_{n>x}u_n\). Then \(F(x)=T(x)-3T(2x)+2T(4x)\). Both observations have \(xT(x)\to L\), with \(L=1/2\) in the ideal case or \(L=(a+b+2c)/2\) in the noisy case. For the limit, the unconditional prime number theorem in each fixed progression gives the asymptotic of the expected tail. The even prime powers contribute \(O(x^{-2})\). The independent-shell fluctuation gives \(o(x^{-1})\) almost surely. Thus the limit exists before any critical-line condition is used. A profile \(L/x\) vanishes identically under the contrast. Among pairs of adjacent dyadic mass windows with fixed linear coefficients this cancellation forces the coefficients to be proportional to \((1,-2)\), since their masses for the profile are \(L/(2x)\) and \(L/(4x)\). [Asymptotics and independent-shell fluctuation](chair-stochastic-labels.md)

For \(t_j=T(2^jx)\), telescoping through \(N\ge0\) terms gives
\[
\sum_{j=0}^{N-1}(2^{j+1}-1)F(2^jx)
 =t_0-(2^{N+1}-1)t_N+(2^{N+1}-2)t_{N+1}.
\]
The right side tends to \(T(x)-L/x\). Every coefficient on the left is positive. If the samples at \(2^jx\) obey one of the stated bounds for all \(j\ge0\), its matching upper or lower bound therefore applies to \(T(x)-L/x\). Indeed
\[
\sum_{j\ge0}(2^{j+1}-1)(2^jx)^{-3/2}\log^2(2^{j+1}x)
   \ll x^{-3/2}\log^2(2x)\qquad(x\ge1)
\]
by geometric convergence with a quadratic polynomial factor in \(j\). The finite identity already implies convergence of the signed sum for each \(x\) from the limit of the boundary terms. Two strict OmegaMath roots replay the finite identity on every integer sequence at all truncations and the cancellation identity through 175 declarations with zero axioms. The same finite identities over the reals follow by addition and multiplication. [Strict integer identities](OmegaChairDyadic.lean) · [Fresh-kernel replay](ReplayChairDyadic.lean)

## Interpolation at squares and the need for scale resolution

Doubling preserves \(\mathcal G\) since twice a square belongs to the other family and four times a square is a square. Inversion therefore supplies the corresponding tail bound at every sufficiently large square \(m^2\). Write \(s=m^2\le x<(m+1)^2=t\). Nonnegativity of the measured masses gives \(T(t)\le T(x)\le T(s)\). At either endpoint the reciprocal-height background differs from \(L/x\) by \(O_L(x^{-3/2})\), since \(t-s=2m+1\). The one-sided tail bound thus holds for every sufficiently large real \(x\). Its one-sided analytic converse gives the four critical-line conditions. For the forward implication the critical-line estimate supplies the *two-sided* tail error, so applying the three-term contrast gives both advertised bounds. [Analytic converse and frozen Dirichlet input](chair-column-characters.md)

For the actual shell masses, even either square family alone suffices. Each \(u_n\) is bounded by \(O(n^{-2}\log(2n))\), independently of the calibration rates and history. Moving \(x\) by \(O(\sqrt x)\) changes each endpoint \(x,2x,4x\) by \(O(\sqrt x)\). Hence the absolute contrast change is \(O(x^{-3/2}\log(2x))\), which fits the target envelope. Interpolate directly from the chosen square family to all scales and then apply positive inversion. The argument for the union uses only monotonicity when interpolating the recovered tail.

The restriction to one isolated dyadic chain can lose variations inside each octave. To see this in the general class of decreasing tails with the prescribed asymptotic, fix a sign and take, for large real \(x\),
\[
T_\pm(x)=\frac1x\left(1\pm\frac{1-\cos(2\pi\log_2 x)}{\log x}\right).
\]
Each is positive and decreasing eventually, since the perturbation of its derivative is \(O(x^{-2}/\log x)\). Both have \(xT_\pm(x)\to1\). All contrasts at powers of two vanish. At \(x=2^{k+1/2}\) their respective signed tail errors have magnitude \(2/(x\log x)\), exceeding the required scale. These examples are continuous mass distributions. They delimit interpolation from dyadic samples using monotonicity and the leading term alone.
