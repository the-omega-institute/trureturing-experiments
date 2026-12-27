# The direction curve of the original anchors has no rational point

Supports Appendix J.3.2: the statement that the direction curve of the four anchors of squared length $7884$ has no rational point (the original anchors have a global obstruction), used in the proofs of `prop-seven-slot-leaf-family` and `prop-seven-slot-four-cycle-rational-table`. So these anchors do not extend to a table whose $64$ squared readings are all rational.

## Setting

Take the anchors of squared length $7884$ of [fixed-four-column-completion.md](fixed-four-column-completion.md), Section 4. In the Euclidean completion coordinates of that section ($H=I$),
$$K=\begin{pmatrix}840&1191&-127\\1191&-1764&1210\\-127&1210&924\end{pmatrix}$$
is $3942$ times the form $q-H$. The direction curve is $W:\ \ell^{\mathsf T}K\ell=0,\ h^2=-\ell^{\mathsf T}\operatorname{adj}(K)\ell$; the positive factor $3942$ and the change of coordinates multiply the right side by squares, so this is the curve of the book.

## 1. A quartic model

The conic $\ell^{\mathsf T}K\ell=0$ contains $P_0=(442,-140,525)$. For $s=(t,1,0)$ the second intersection of the line through $P_0$ in direction $s$ is $v=K(s,s)P_0-2K(P_0,s)s$. With $t=(15x-28)/35$ and $v$ multiplied by $35^2$, the program checks the polynomial identity
$$-v^{\mathsf T}\operatorname{adj}(K)\,v=1102500^2f(x),\qquad f=13740557229x^4+194154267384x^3+2062647021247x^2-7871244477298x+16168985956489 .$$
So $W$ is birational over $\mathbb Q$ to $y^2=f(x)$, with $h=1102500\,y$; we use the smooth projective model, written with primitive homogeneous coordinates $[X:Z]$ and $Y^2=f(X,Z)$.

## 2. A quaternion algebra

Let $d=-1949\cdot394819$, $H=1041192819x^2-610328186x+30827920657$, $k=29674081374877007$ and $L=883261787104444638x+8044458873152064951$. Then
$$k^2f-dL^2=HQ$$
with $Q=11620578471734845591373688667932159x^2+171010708200386766675512338455916810x+2077164469802845648926495177864961456$.

**Lemma 1.** The quaternion algebra $\mathcal A=(d,H(x))$ over the function field of $W$ extends to the Brauer group of the smooth projective model.

*Proof.* $\mathcal A$ can only ramify along zeros and poles of $H$. At a zero of $H$ on $W$ the identity gives $k^2y^2=dL^2$, and $L$ does not vanish there because $H$ and $L$ are coprime; so $d=(ky/L)^2$ is a square in the residue field and the residue $d^{v(H)}$ is trivial. Over $x=\infty$ the function $x$ has a simple pole at each point (or the point has degree two), so $H$ has a pole of even order and the residue is again trivial. $\square$

**Proposition 2.** For every place $v$ and every point $P_v\in W(\mathbb Q_v)$, $\operatorname{inv}_v\mathcal A(P_v)$ is $1/2$ for $v=1949$ and $0$ otherwise. Hence $W(\mathbb Q)=\varnothing$.

*Proof.* Evaluate with the binary form $H(X,Z)$ at primitive $[X:Z]$; it differs from $H(x)$ by a square. At every point below $H(X,Z)\neq0$ except where $d$ is a local square, in which case $\mathcal A$ is split over $\mathbb Q_v$ and the invariant is $0$ everywhere.

- *Real place and $2$.* $H$ is positive definite (positive leading coefficient, negative discriminant), so $(d,H)_\infty=1$. $d\equiv1\pmod8$ is a square in $\mathbb Q_2$.
- *Odd $p\nmid d$, generic.* If $d$ is a square mod $p$, the invariant is $0$. Let $d$ be a non-square and $p\nmid k\operatorname{lc}(H)\operatorname{Res}(H,f)$. If $p\mid H(X,Z)$, then $Z$ is a unit because $\operatorname{lc}(H)$ is, and $f(X,Z)$ is a unit because $\operatorname{Res}(H,f)$ is. The homogeneous identity gives $k^2Y^2\equiv dZ^2L(X,Z)^2\pmod p$ with $Y$ a unit, so $d$ would be a square mod $p$. Hence $H(X,Z)$ is a unit and $(d,H)_p=1$.
- *The other odd $p\nmid d$.* The prime factors of $k$, $\operatorname{lc}(H)$ and $\operatorname{Res}(H,f)$ outside $d$ are $3,5,23,191,1123,1493,42737,617693,40186907$. Modulo all of them except $1123$, $d$ is a nonzero square. At $1123$ the projective zeros of $H$ are $674$ and $\infty$, and $f$ takes the values $742$ and $889$ there, both non-squares mod $1123$. So no point of $W(\mathbb Q_{1123})$ reduces to a zero of $H$, and the symbol is $1$.
- *$p=1949$ and $p=394819$.* Here $H\equiv A(X-rZ)^2\pmod p$ with $A=\operatorname{lc}(H)$ and $r=1023$, resp. $348729$. If $X\not\equiv rZ$, then $H(X,Z)$ is a unit with the square class of $A$ and $(d,H)_p=(A/p)$. If $X\equiv rZ$, then $Z$ is a unit, and for $x=X/Z$ we have $H(x)\equiv H(r)\pmod{p^2}$ because $H'(r)\equiv0$ and $x-r\equiv0\pmod p$. As $H(r)/p\not\equiv0$, the tame formula gives $(d,H)_p=\bigl(-(d/p)(H(r)/p)\big/p\bigr)$. The program finds

| $p$ | $r$ | $H(r)/p\bmod p$ | $(A/p)$ | $\left(-(d/p)(H(r)/p)\,/\,p\right)$ |
|---:|---:|---:|---:|---:|
| $1949$ | $1023$ | $1343$ | $-1$ | $-1$ |
| $394819$ | $348729$ | $374395$ | $+1$ | $+1$ |

So the invariant is $1/2$ at $1949$ and $0$ at $394819$ for every local point. If $P\in W(\mathbb Q)$, Lemma 1 and the reciprocity law would give $\sum_v\operatorname{inv}_v\mathcal A(P)=0$, but the sum is $1/2$. $\square$

$W$ has points at every place: the local completions of [fixed-four-column-completion.md](fixed-four-column-completion.md), Section 4, give local points. So this is a Brauer–Manin obstruction to the Hasse principle on $W$; it needs no descent computation.

## Program

[direction-quartic-reciprocity.py](direction-quartic-reciprocity.py) uses only the Python standard library.

```sh
python3 experiments/quantum-geometry/appendix-j-tight-frames/direction-quartic-reciprocity.py
```

It checks the null vector and the parametrization identity, the identity $k^2f-dL^2=HQ$, coprimality and positivity, the factorizations and the list of exceptional primes, the residues at $1123$, the table above, and compares the Hilbert symbol on sampled local points at $1949$, $394819$, $1123$, $13$, $17$, $29$. It ends with `PASS 36 checks` in a few seconds.

First posted as discussion comments on the book repository.
