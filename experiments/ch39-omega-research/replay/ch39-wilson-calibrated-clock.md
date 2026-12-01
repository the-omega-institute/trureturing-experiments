# Best Wilson cooling fits with one independent clock calibration

Keep the Chapter 12 inverse-square zero reference $T_j$ at unit clock scale under RH. In the Chapter 13 moving three-window model with fixed 105 winding weights and lowest height $\gamma_1$, choose a positive scale $A$ for the Wilson instrument, fixed across cutoffs and readings. For this scale the critical family of fixed-coordinate limits is
$$
 F_{p,c}(j)=1-\frac{p j^2}{c+j^2},\qquad c=(\gamma_1/A)^2>0,\qquad 0\le p\le1.
$$
The height count includes multiplicity and one neutral factor per counted height. Its dependence on a fixed $A$ affects which critical temperature realizes a given interior $p$. The reference is $T_j=\xi'(1/2+j)/(2jZ\xi(1/2+j))$ with $Z=\xi''(1/2)/(2\xi(1/2))$. These are coordinatewise limiting curves. The preceding unit-scale experiment fixes $c=\gamma_1^2$. [Wilson model and common reference](ch39-wilson-arithmetic-cooling.md)

| Readings | $p$ | $c$ | $A$ | Least maximum absolute error |
|---|---:|---:|---:|---:|
| $j=1,\ldots,7$ | 0.433206033147558 | 269.876231345850 | 0.860409207689396 | 0.000013721193678694594 |
| All positive integers | 0.908538752857135 | 1529.84699908378 | 0.361379379885323 | 0.091461247142864994 |

The finite signed errors $F-T$ have signs $+,-,+$ at $j=3,6,7$. For all integer readings the signs alternate at 18, 105 and the limiting coordinate $j\to\infty$, where the error tends to $1-p$.

**Certification of the candidates.** For any candidate with first and third contacts $i,k$, let $x=i^2$, $z=k^2$. Equal signed residuals at those two contacts determine
$$
 p(c)=\frac{(T_i-T_k)(c+x)(c+z)}{c(z-x)} .
$$
For the third contact at infinity, the corresponding expression is $p(c)=T_i(c+x)/c$. In each row of the table enforce opposite residuals at the first two contacts by solving their sum equal to zero. Continuous dependence and certified opposite endpoint signs enclose a root in $(269,270)$ or $(1529,1530)$, respectively. The replay bisects these intervals using outward-rounded arithmetic, verifies the positive contact errors and gives strict slack at every other tested index.

For the infinite row the replay tests the noncontact indices through 512. By the positive mixture representation of $T_j$, the sequence $T_j$ decreases to zero and $j^2T_j$ increases. With $N=512$ the strict tests $N^2T_N>pc$ and $T_N<2(1-p)$ imply, for every $j\ge N$,
$$
 0< \frac{pc}{c+j^2}<T_j<2(1-p).
$$
Thus the residual $(1-p)+pc/(c+j^2)-T_j$ lies strictly between $-(1-p)$ and $1-p$ and approaches the positive endpoint at infinity.

**Optimality and uniqueness.** The difference between any two candidate curves has the sign of an affine function of $x=j^2$ for every $x>0$, since its denominator is positive and the numerator is $x$ times an affine polynomial. To attain an error no larger than the tabled candidate, a competitor's difference from it must be nonpositive, nonnegative, nonpositive at the three ordered contacts. For three finite points the value of an affine function at the middle is a strict convex combination of its two endpoint values, so all three values must vanish. With the third contact at infinity its limiting sign instead requires the slope to be nonpositive. Together with the first two inequalities this again forces the affine function to vanish identically. Since the recorded $p$ is positive, identical functions give identical $p,c$ and hence the same scale.

From the replay directory run `python3 ch39-wilson-calibrated-clock.py` with python-flint 0.9.0. [Interval certificate](ch39-wilson-calibrated-clock.py) · [Completed xi evaluation](ch39-six-of-seven-arrival-times.py)
