# Sharp split choices for first-five frequency disagreement

Draw a triple $(G,H,K)$ of positive zeta-zero ordinates before independently drawing any measurement settings. In a registered phase frame compare a direct path with a two-leg path. At split $s\in[0,1]$, averaging over an independent uniform log-clock reading on $[0,1/100]$ gives conditional rejection $r(G-sH-(1-s)K)$, where
$$
 r(x)=\tfrac12[1-\operatorname{sinc}(x/100)],\qquad \operatorname{sinc}(0)=1 .
$$
Write $W$ for the population mean rejection. Order the positive ordinates as $\gamma_i$, counted with multiplicity, and let $E$ mean that at least one frequency has one of the first five values and the three frequencies are not all equal. Equality here compares numerical heights. The first five heights are distinct. [Phase comparison model](https://github.com/the-omega-institute/trureturing-books/blob/9aed1e8fe5b5948482ba1a05e24e3c43bfc78173/books/omega-unification/en/ch03-s04-s02-four-leg-orthogonal-routes.md#ou-shared-frequency-right-corner) · [Single half-time comparison](ch39-half-time-five-frequency-bound.md)

Fix an admissible split range $[a,1-a]$ with $0\le a\le1/3$. Choose its two endpoints with equal probability, and set $\Delta=\gamma_5-\gamma_4$. Then
$$
 \Pr(E)\le C(a)W,\qquad
 C(a)=\frac{2}{r(a\Delta)+r((1-a)\Delta)} .
$$
This constant is sharp. Among split distributions supported on $[a,1-a]$ and independent of the frequency triple, the fair endpoint design minimizes the worst-case multiplier. It gives $C(0)=38090.2044986\ldots$, $C(1/4)=60943.3911738\ldots$, and $C(1/3)=68561.0240664\ldots$. At $a=0$ the endpoints are the zero-duration limits of the respective legs. Attainment there uses a model that admits these boundary settings.

**Uniform lower bound on rejection on the event.** Let $x=g-ah-(1-a)k$ and $y=g-(1-a)h-ak$. For $0\le a\le1/3$, $k-h=(y-x)/(1-2a)$, and $g-h$ and $g-k$ each have the form $((1-a)x-ay)/(1-2a)$ with $x,y$ interchanged as appropriate. Therefore the span $B=\max(g,h,k)-\min(g,h,k)$ is at most $3(|x|+|y|)$. It follows that
$$
 \min((x/100)^2,1)+\min((y/100)^2,1)
 \ \ge\ \min(1,2(B/600)^2).
$$
Indeed, either a square reaches one or Cauchy–Schwarz applies to both unclipped squares. If one ordinate is at least $\gamma_9$ and one is among the first five, $B\ge\gamma_9-\gamma_5$. The global sinc lower bound gives
$$
 \tfrac12(r(x)+r(y))\ \ge\ \tfrac{19}{480}
 \min(1,2((\gamma_9-\gamma_5)/600)^2)>0.0000499426 .
$$
The largest witness rejection over this interval is below $0.0000262535$. [Global sinc bound](ch39-half-time-five-frequency-bound.md)

The remaining triples use the first eight ordinates. On the entire finite contrast range $|x|\le\gamma_8-\gamma_1$ the function $r$ is strictly convex, since $r(x)=\tfrac12\int_0^1(1-\cos(ux/100))\,du$ and $(\gamma_8-\gamma_1)/100<\pi/2$. For each triple the fair endpoint response is a convex function of $a$, symmetric about $1/2$, hence nonincreasing on $[0,1/2]$. The witness response $z(a)=[r(a\Delta)+r((1-a)\Delta)]/2$ shares this property. Apart from $(\gamma_4,\gamma_4,\gamma_5)$, $(\gamma_5,\gamma_4,\gamma_5)$ and their leg exchanges, there are 263 finite triples on $E$ up to leg exchange. For each triple and each of the six intervals $[i/18,(i+1)/18]$, its response at the right endpoint exceeds $z(i/18)$ by more than $0.00000265$. This certifies the entire continuum. Both listed witnesses attain $z(a)$.

**Attainment and optimality.** Choose $G$ uniformly from $\{\gamma_4,\gamma_5\}$. Independently put $(\gamma_4,\gamma_5)$ on the two legs in a uniformly random order. The three marginals are identical, $E$ occurs surely, and the mean rejection at any split $s$ is $z(s)$. Convexity and symmetry of $z$ give $z(s)\le z(a)$ for every $s\in[a,1-a]$. Averaging this coupling over any admissible independent split law bounds its guaranteed rejection on $E$ by $z(a)$. The fair endpoint design attains the bound.

This same minimax value holds for the fixed RH inverse-square marginal $w_i=(S_2\gamma_i^2)^{-1}$, where $S_2=\sum_i\gamma_i^{-2}$. Choose $0<\lambda<\min(1,2w_4,2w_5)$, put mass $\lambda$ on the witness coupling, and put mass $w_i-\lambda(\mathbf 1_{i=4}+\mathbf 1_{i=5})/2$ on each all-equal triple of index $i$. Every coordinate then has the prescribed full marginal. Since every diagonal triple has zero rejection and lies outside $E$, the dilution multiplies both $W$ and $\Pr(E)$ by $\lambda$.

From the replay directory run `python3 ch39-sharp-two-split-design.py` with python-flint 0.9.0. [Interval certificate](ch39-sharp-two-split-design.py)
