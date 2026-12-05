# How often must the hidden preparation ray be reused?

In the [two-return experiment](https://github.com/the-omega-institute/trureturing-experiments/blob/3d448f49132fed0c62eae847b96f65c4cca660e2/experiments/ch39-omega-research/replay/route-readout-certificates/query-notes/shared-preparation.md), make the reuse instruction probabilistic. Draw the first ray uniformly. With known probability $u$ reuse it for the second fresh preparation, otherwise draw the second ray independently and uniformly. The observer receives just the two return bits. The reuse decision, both ray names and the two independently drawn gate histories stay hidden. The unknown sign correlation $c\in[-1,1]$ is the same parameter in both histories. The two hypotheses, depth one and depth two, have equal priors. For a fixed $u$ maximize the worst-case success over randomized decision rules that cannot depend on $c$.

There are three regimes, separated by
$$
u_0=\frac{243585928}{68802346949365},\qquad
u_1=\frac{2850000722}{6304043589}.
$$
For $0\le u\le u_0$ the best guaranteed success is $1/2$. For $u_0<u<u_1$, guessing depth two on different bits and depth one on $11$ is optimal when the $00$ decision uses the probability below. For $u_1\le u\le1$, guessing one on either agreement is optimal. The thresholds are approximately $0.00000354037$ and $0.452091$. Arbitrarily small positive reuse changes the covariance at the single-return cancellation point, while a strictly positive worst-case advantage requires crossing the first threshold.

## Two coordinates for the likelihood changes

Write $L=-1$, $R=1$ and let $m(c)=(1705-1819c)/300000000$ be the two-step minus one-step difference in the single-return mean. Its zero is $c_*=1705/1819$. The one-step mean is $1/4$. Denote the change in agreement probability by $G(c)$, suppressing the known parameter $u$. Independence of the redrawn rays gives
$$
G(c)=(1-u)I(c)+uS(c),\qquad I(c)=-m(c)+2m(c)^2,\qquad
S(c)=\frac{-492295796373+363792263614c+6503951c^2}{60000000000000000}.
$$
Both $I$ and $S$ are increasing convex quadratics on $[L,R]$. For $I$ this follows from $m'<0$ and $4m-1<0$. For $S$ the derivative is positive even at $L$. Set
$$
A(c)=-G(c)/2-m(c),\qquad B(c)=-G(c)/2+m(c).
$$
The changes in the probabilities of the outcomes $11$, $00$ and different bits are $-A(c),-B(c),A(c)+B(c)$. The two orders of different bits have the same probability under each depth. A rule that guesses depth one with probabilities $a,b$ on $11,00$ and guesses two on different bits therefore has success $1/2+[aA(c)+bB(c)]/2$.

Let $D=m(L)-m(R)>0$, $w=-m(R)/D=57/1819$, and write $C=wG(L)+(1-w)G(R)$. The weights give mean $m=0$. For $u=0$ the chord value is $16739/1875000000000000$, and for $u=1$ it is $-22934034454479/9095000000000000000$. Thus $C=0$ exactly at $u_0$. Also $B(R)=0$ precisely at $u_1$, whereas $B(L)>0$ and $A(R)>0$ throughout. All these sign tests are affine in $u$ and can be verified at the two endpoints. [Exact arithmetic](partial_reuse_minimax.py)

## Matching tests and upper bounds

For $u\le u_0$, the two-step law at $c_*$ has coordinates $(m,G)=(0,uS(c_*))$, with $uS(c_*)\le0$. Mixing the two-step endpoint laws with weights $w,1-w$ gives $(0,C)$, with $C\ge0$. A further mixture therefore gives $(0,0)$, exactly the one-step law. For any decision rule the resulting average success is $1/2$, so its worst case cannot exceed $1/2$. A fair guess attains this value. This mixture supplies an upper bound even when the unknown $c$ in the physical experiment is a single fixed parameter.

For the middle regime choose $a=1$ and
$$
b=\frac{A(R)-A(L)}{B(L)-B(R)}
=\frac{D-(G(R)-G(L))/2}{D+(G(R)-G(L))/2}.
$$
Here $0<G(R)-G(L)<2D$ follows by testing $u=0,1$ in the affine endpoint difference. Hence $0<b<1$. The rule equalizes its two endpoint successes. Its success is concave in $c$ since $A+bB$ contains $-(1+b)G/2$ plus an affine term. Its worst-case advantage is consequently
$$
\frac{-D C}{2\,[B(L)-B(R)]}.
$$
To bound arbitrary rules, give $L$ the weight $-B(R)/(B(L)-B(R))$ and $R$ the remaining weight. These are valid weights for $u\le u_1$. They yield mean $B=0$ and mean $A=-DC/[B(L)-B(R)]>0$ when $u>u_0$. Against that mixture, $11$ favors depth one, different bits favor depth two, and $00$ has equal likelihood. The displayed randomized rule is Bayes-optimal for this mixture, so it attains the minimax value.

For $u\ge u_1$, set $a=b=1$. The advantage $-G(c)/2$ is smallest at $R$. There $A(R)>0$ and $B(R)\ge0$, so this agreement rule is Bayes-optimal at $R$ and attains the minimax advantage $-G(R)/2$. At $u=1$ this reduces to $5354042867/5000000000000000$. Both formulas coincide at $u_1$, and the middle expression gives zero at $u_0$.
