# Complementary Hopf readouts under offset drift

This note supplies the two finite certificates in the complementary exposure section of *OMEGA Unification*. The six ordered pairs are $(1,1),(0,16),(8,10),(1,25),(0,8),(8,18)$. The last three reverse the polarities of the first three. The readout is linear, without clipping. For a vector $Y=(x,y,z)$ of radius $r\le1/2$, the centered readings are the opposite pairs of the three coordinates of
$$
F(Y)=\sqrt{1-r^2}Y+(yz,xz,xy).
$$
Let $D_\pm(r)=r\sqrt{1-r^2}/\sqrt3\pm r^2/3$.

## Six sorted readings

If the six readings in one report have a common additive offset, their sorted list is symmetric around that offset. Matching two sorted lists in maximum norm gives the best matching of their entries. Each centered difference occurs with its negative, so shifting one whole list relative to the other increases the maximum error by the absolute shift. Thus the optimal report separation is the smallest maximum-norm difference of the three sorted magnitudes, with arbitrary axes at each radius.

The inequality $\|(yz,xz,xy)\|_2\le r^2/\sqrt3$ puts $\|F(Y)\|_2/\sqrt3$ between $D_-(r)$ and $D_+(r)$. At two radii $s<r$, if these bounds separate, the least report difference is $D_-(r)-D_+(s)$. The lower bound follows from the norm difference and is attained by a negative body diagonal at $r$ and a positive body diagonal at $s$.

If $D_-(r)<D_+(s)$, monotonicity of $D_+$ gives $t<s$ with $D_+(t)=D_-(r)$. Start at the negative body diagonal on the sphere of radius $r$ and move continuously to a coordinate axis. The path of negated readouts starts in the interior of $F(B_s)$ and ends outside it, since the last readout equals $F(-r e_i)$. Indeed, the derivative of $F$ is positive definite in the interior of the half-unit ball. For a unit direction $U$ its mixed part is bounded by $2r/\sqrt3$, by applying Cauchy–Schwarz to $(U_2U_3,U_1U_3,U_1U_2)$. The derivative along $U$ is therefore bounded below by $\sqrt3 D_-'(r)>0$ for $r<1/2$. Integrating along a nonconstant segment gives injectivity also on the closed half-unit ball. The continuous path consequently meets $F(\partial B_s)$, giving equal sorted magnitudes at radii $r,s$. Equality of the endpoint bounds gives the same conclusion directly from the two diagonals. The smallest per-reading error that permits confusion is half the resulting separation,
$$
\tfrac12\max(0,D_-(r)-D_+(s)).
$$

For the specified critical-line calibration $r(\gamma)=(1+4\gamma^2)^{-1/2}$, the bounds become $(2\sqrt3\gamma\pm1)/(3(1+4\gamma^2))$. For $\eta=\gamma+d>\gamma$ their positive separation is equivalent to
$(4\gamma\eta-1)(\sqrt3 d-1)>2(1+d^2)$.
The open window $(500,1000)$ contains 380 ordinates and 19 colliding pairs. The open window $(1000,2000)$ contains 868 ordinates and 76 colliding pairs. All 95 collisions in the combined set are adjacent. The smallest positive half-error in the combined set occurs at indices 1514 and 1515 and is approximately $6.29216799765219\cdot10^{-10}$.

## Taking the half-differences first

When the recorder subtracts within each pair before erasing its address, the three pair offsets cancel separately. An error of at most $\epsilon$ on each exposure gives error at most $\epsilon$ in its pair's half-difference. The recorder can then output the three sorted magnitudes and the bit indicating a negative product of the measured half-differences.

This code classifies vectors up to coordinate permutations and sign changes of even parity. For a zero coordinate a sign change at that coordinate can adjust the parity without changing the vector. The map $F$ commutes with these operations. For $s<r$, integrate the derivative lower bound from the preceding section along the segment from $X$ to $Y$, after any allowed symmetry, with $\|X\|=s$ and $\|Y\|=r$. The norm along this segment is at most $s+t(r-s)$ for parameter $t$ in $[0,1]$, and $D_-'$ is decreasing. The integral gives
$$
\langle Y-X,F(Y)-F(X)\rangle
\ge \frac{\sqrt3 \|Y-X\|_2^2}{r-s}(D_-(r)-D_-(s)).
$$
Since $\|Y-X\|_1\le\sqrt3\|Y-X\|_2$ and $\|Y-X\|_2\ge r-s$, the maximum-norm separation is at least $D_-(r)-D_-(s)$. The two negative diagonals attain it. If the noisy codes coincide, an allowed symmetry matches their measured half-differences, so the two true vectors differ by at most $2\epsilon$ after matching. Conversely, moving those diagonal readouts to their midpoint gives a shared code at the half-distance. For the given two route radii $144/\sqrt{575761}$ and $65/\sqrt{575761}$, this gives $0.0243707701494354214$, compared with $0.0219247320653461320$ from the six sorted raw readings. The smallest restored half-gaps in the two windows occur at 606/607 and 1496/1497, respectively.

## Replay

Run `python3 -B replay_1.py` and `python3 -B replay_2.py` with Python 3.10 or later and `python-flint==0.9.0`. The two programs come from the [original complementary exposure computations](https://github.com/the-omega-institute/trureturing-books/issues/6171#issuecomment-7385630114). The first checks the pulse pairs and the finite ordinate table. The second checks the sign-code orbit rule, noise and offsets through a zero coordinate, and the restored finite thresholds.
