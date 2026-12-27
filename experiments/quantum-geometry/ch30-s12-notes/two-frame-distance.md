# The deterministic two-frame distance on four frames

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on the parent $64^3$ whose fourth frame records only the unordered slot $\{0,7\}$, so that the digit is $7$ or $56$. The deterministic two-frame algorithm takes $k=64$ at $n=64^4+7$ and $k=2$ at $n=64^4+56$; the markers of the rows $000$ and $111$ are antipodal, so one marker measured along their body diagonal tells which distance applies; with the slot $\{0,1\}$ the distances are again $64$ and $2$, and one marker gives at best $(1+1/\sqrt3)/2$ when a guess is forced and $1-\sqrt{2/3}$ when abstention is allowed but every answer must be correct.

## The algorithm

For an address $n>5040$ write $Y=\ln n$, $h=\ln64$, $e=v_2(n)$, $\alpha=1/(2^{e+1}-1)$, $C=e^\gamma$, $D=\sigma(n)/n$ and $L=C\ln Y$. Appending $k\ge1$ zero gates changes these by
$$\Delta D=D\alpha(1-64^{-k}),\qquad\Delta L=C\ln(1+kh/Y),$$
because $D(2^{e+6k})/D(2^e)-1=(1-64^{-k})/(2^{e+1}-1)$. Let
$$x=\frac Yh\big(e^{\alpha\ln Y}-1\big),$$
the real root of $g(z)=\ln(1+zh/Y)-\alpha\ln Y$. For $k>x$ we get $\Delta L>\alpha L$, hence $\Delta D/\Delta L<D\alpha/(\alpha L)=D/L$ and the ratio $D/L$ falls strictly from $n$ to $64^kn$; one then compares the absolute margins $L-D$ at the two ends.

The algorithm chooses an integer $k$ with $x+1\le k\le x+3$ without knowing $x$ exactly (the same test is described in [two-frame-ratio-test.md](../ch22-s04-notes/two-frame-ratio-test.md) for §22.4). With $b$ the bit length of $n$, $0<x<b^2$, and on $[0,b^2]$ the derivative $g'(z)=h/(Y+zh)$ exceeds $1/(2b^2)$. Bisect over integers in $[0,b^2]$, comparing $g$ at each integer midpoint $z$ with $0$ by an interval of width $1/(16b^2)$. If the sign is undecided, then $|z-x|\le1/8$ and the algorithm returns $z+2$; otherwise it reaches two adjacent integers $z_0<x<z_0+1$ and returns $z_0+2$. In particular, if $x$ is more than $1/8$ from every integer, every comparison is decided and $k=\lfloor x\rfloor+2$.

## The four-frame example

The parent is $64^3$ and the fourth digit is $7$, $56$, $1$ or $8$:

| $n$ | $v_2(n)$ | $x$ | $k$ |
| --- | ---: | --- | ---: |
| $64^4+7$ | $0$ | $(62.54,62.55)$ | $64$ |
| $64^4+56$ | $3$ | $(0.824,0.825)$ | $2$ |
| $64^4+1$ | $0$ | $(62.54,62.55)$ | $64$ |
| $64^4+8$ | $3$ | $(0.824,0.825)$ | $2$ |

All four $x$ are more than $1/8$ from an integer, so $k=\lfloor x\rfloor+2$, and the ratio $D/L$ falls strictly in each case. The algorithm says only that the ratio falls; whether the absolute margin also falls is a separate integer computation at the two ends.

## Row markers

The marker of row $x=x_1x_2x_3$ is the pure qubit $\rho_x$ with Bloch vector $((-1)^{x_1},(-1)^{x_2},(-1)^{x_3})/\sqrt3$, and $\operatorname{tr}(\rho_x\rho_y)=1-d_H(x,y)/3$. The ordered slot $(0,7)$ writes the digit $7$ in row $0$ and $(7,0)$ writes $56$ in row $7$, so the slot $\{0,7\}$ leaves the rows $000$ and $111$, whose markers are antipodal: one projective measurement along that body diagonal identifies the row with certainty, hence $k$.

The slot $\{0,1\}$ leaves the digits $1$ (row $0$) and $8$ (row $1$). The two markers have squared overlap $2/3$. For two pure states with equal priors the best success of a forced guess is $\frac12(1+\sqrt{1-|\langle\psi|\phi\rangle|^2})=(1+1/\sqrt3)/2$ (Helstrom), and the best success when the reader may abstain but every answer must be correct is $1-|\langle\psi|\phi\rangle|=1-\sqrt{2/3}$ (Ivanovic, Dieks and Peres); see [Watrous, *The Theory of Quantum Information*, ch. 3](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf) and [Peres 1988](https://doi.org/10.1016/0375-9601(88)91034-1).

## What the program checks

`two-frame-distance.py` needs python-flint 0.9.0 and runs in under a second. It encloses $x$ for the four addresses with 200-bit balls, runs the bisection rule and gets $64,2,64,2$, checks $\Delta L>\alpha L$ and the fall of $D/L$ for each, checks the formula for $\Delta D$ exactly on samples, and checks the marker overlaps and the two success probabilities.
