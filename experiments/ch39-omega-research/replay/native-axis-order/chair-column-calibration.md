# Calibrating an octant shell counter from three Chair44 labels and one arc

On the positive registered corner column the eight successive native labels are \((27,21,22,83,27,78,77,83)\), repeating at every integer shell. Suppose the starting residue and traversal direction are unknown, and three consecutive cells are sampled in order at unit pitch. The numbers of possible records of lengths one, two and three are 6, 14 and 16. Exactly 16 combinations of residue and direction exist, so three labels determine both. The two-label word \((83,27)\) occurs from residues 3 and 7 in the forward direction, and \((27,83)\) occurs from residues 0 and 4 in reverse. All other length-two words identify a single combination. The statement applies to windows that stay on the positive column. [Actual Chair44 period and the identity class](chair-column-characters.md)

## An unknown origin leaves the critical-line criterion observable

Use the identified forward order and choose any provisional integer index calibrated by these three samples. Once advanced by one per step it has the form \(m=n+c\), where the fixed offset \(c\) belongs to \(8\mathbb Z\). Take the true measured arc \(A_n=\int_n^{n+1}2/(t^2+2)\,dt\), together with weights \(\Lambda(m)\) evaluated at the provisional index. At sufficiently late indices define
\[
T_c(x)=\sum_{m>x,\,m\equiv1\bmod8}\Lambda(m)A_{m-c}.
\]
For each fixed calibration,
\[
T_c(x)-T_0(x)=\frac{c}{2x^2}+o_c(x^{-2}).
\]
Indeed the arc as a smooth function satisfies \(A'(t)=w(t+1)-w(t)=-4t^{-3}+O(t^{-4})\), so \(A_{m-c}-A_m=4c m^{-3}+O_c(m^{-4})\). The unconditional fixed-modulus prime number theorem gives \(\psi(x;8,1)\sim x/4\). Partial summation gives \(\sum_{m>x,m\equiv1(8)}\Lambda(m)m^{-3}\sim1/(8x^2)\). The remainder contributes \(O_c(x^{-3})\) by the Chebyshev bound. In particular the bound \(O_c(x^{-2})\) alone follows from Chebyshev, and either one-sided \(x^{-3/2}\log^2(2x)\) criterion with main term \(1/(2x)\) is the same for all these fixed calibrations. Comparing the measured tail with the one computed from provisional arcs \(A_m\) at the same prime-power weights and cutoff would recover \(c\) as twice the limiting rescaled difference. A separate exact prime label at each true shell may change when the origin is moved. [Fixed-modulus criterion and sources](chair-column-characters.md)

## The arc precision needed for the absolute shell index

The arc itself is strictly decreasing and convex on the real interval \([1,\infty)\). Indeed \(w'(t)<0\) and \(w''(t)=(12t^2-8)/(t^2+2)^3>0\) there. Its first two derivatives can be obtained by integration on a unit interval. Thus for each fixed positive integer stride \(h\), the gaps \(A_n-A_{n+h}\) strictly decrease with \(n\).

If an observed arc has bounded additive error and \(1\le n\le N\), the minimum two-candidate arc spacing without extra data is \(A_{N-1}-A_N\) for \(N\ge2\). Here the range bounds the anchor alone, and its label window may extend beyond the upper endpoint. For a fixed three-label record, at least two admissible anchors give a sharp spacing equal to the arc difference between its two largest admissible anchors. A singleton record already determines the anchor. Taking the minimum over all records and their admissible pairs, the uniform spacing with the correct three noiseless labels is \(A_{N-8}-A_N\) for \(N\ge9\). Every pair realizing this minimum can be sampled with forward label windows at both sites. For each observation, nearest-arc decoding succeeds with error strictly less than half the relevant minimum gap. At its midpoint two candidates admit the same noisy observation. For an increasing range of shell indices these two radii are asymptotic respectively to \(2/N^3\) and \(16/N^3\). Thus three exact labels improve the uniformly tolerated arc error by a factor tending to eight. These radii use the normalized positive meridional arc \(A_n\), equal to \(\sqrt2\) times the spherical angle. They apply to a fixed finite candidate range and a common known arc normalization. The calibration from label words by itself recovers only a residue and a direction. [Directed words and ball-arithmetic evaluation](chair-column-calibration.py)

The checker reads the table from the pinned Chair44 substitution certificate used in the preceding result. It enumerates all 16 directed states and checks the arc spacings at 160 bits for upper limits 16, 64, 256 and 1024. At the last limit the two radii are approximately \(1.86263982\times10^{-9}\) and \(1.50554188\times10^{-8}\). The all-range conclusions follow from convexity, the derivative estimate, and the fixed-modulus prime number theorem.

## A sharp deterministic error scale for the tail

Assume the ordered labels and the one-step shell counter remain exact, with any fixed calibration offset from the preceding construction. An instrument reports \(A_{m-c}+\eta_m\) at index \(m\). If \(|\eta_m|\le Bm^{-5/2}\log^2(2m)\) eventually, then summing the absolute error with the nonnegative prime-power weights over the observed class changes the tail by at most \(O_B(x^{-3/2}\log^2(2x))\). This follows by Chebyshev on dyadic intervals. Either one-sided condition for the true tail is therefore equivalent to the same condition, with an adjustable constant, for this measured tail.

The exponent is sharp for deterministic envelopes even with positive arcs and relative error tending to zero. For any fixed \(2<p<5/2\), take errors \(\eta_m=\pm m^{-p}\). Their weighted contribution is
\[
\sum_{m>x,\,m\equiv1\bmod8}\Lambda(m)\eta_m
  \sim \frac{\pm x^{1-p}}{4(p-1)}
\]
by the unconditional progression prime number theorem. These perturbations are eventually smaller than the true arcs. Under the critical-line hypothesis the positive perturbation defeats the asserted upper bound and the negative one defeats the lower bound. At \(p=5/2\) the same calculation with \(\eta_m=\pm m^{-5/2}\log^q(2m)\), for fixed \(q>2\), gives a contribution asymptotic to \(\pm x^{-3/2}\log^q(2x)/6\). Thus within these eventually coherent deterministic perturbations the logarithmic exponent two is also sharp. In particular, error of order \(n^{-p}\) for \(5/2\le p<3\) preserves the tail criterion under this counter model, although the same envelope can merge adjacent admissible arc readings in large finite absolute-index decoding problems.
