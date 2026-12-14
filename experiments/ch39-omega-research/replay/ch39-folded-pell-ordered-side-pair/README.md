# Sharp relative-minus bound for chronological Pell rows 1 and 2

Take a rational retention \(0<c<1\) and a rational inlet cap
\(0\le M<1\). Set \(e=(1-c)/(1+c)\),
\(\phi(x)=(e+x)/(1+ex)\), \(P=\phi(M)\), and \(L=\phi(-M)\).
The least upper bound on the full positive rational chart is
\[
U(c,M)=
\begin{cases}
\phi(P^2)\phi(-PL),& L\le 0,\\
\max_{e\le m\le P}\phi(m^2)\phi(-Lm),& L\ge0.
\end{cases}
\]
The formulas agree at \(L=0\). In the second line the maximum is
the largest value at the two endpoints or an interior real zero of
\[
-eL+2em-3L(1+e^2)m^2+2eL^2m^3-eLm^4.
\]
The value is strictly smaller than the composed sign-blind bound
\(\phi(P^2)^2\) throughout the registered parameter domain.

## Reduction to two inlet coordinates

After the first pinch write \(A=\phi(t)\), \(B=\phi(h)\) and write
\(U,V>0\) for the pinched plus coordinates. Their exact ranges are
\(A\in[e,P]\), \(B\in[L,P]\), with \(U,V\) independently arbitrary
positive rationals. For the reverse map, take
\[
t=\frac{A-e}{1-eA},\quad h=\frac{B-e}{1-eB},\quad
u=\frac{(1+et)U}{1-e},\quad v=\frac{(1+et)V}{1+eh}.
\]
One realizing coefficient tuple has \(w=(1+t)/2\), \(z=(1-t)/2\),
\(x=u/2\), \(a=v(1+h)/2\), and \(b=v(1-h)/2\). All necessary
denominators are positive on the registered domain.

The first normalized square gives
\[
t_1=\frac{A^2+B^2V^2}{1+U^2+V^2},\qquad h_1=AB.
\]
The second row has the opposite sign. Its relative-minus magnitude
is \(\phi(t_1)|\phi(-AB)|\). Since \(t_1\le \max(A^2,B^2)\),
this is at most \(\phi(m^2)|\phi(-AB)|\), where \(m=\max(A,|B|)\).
The coefficient bridge applies again after the first row because its
output has \(w>0\), \(z\ge0\), \(a,b>0\). This follows from the first
pinch's strictly positive retention and the displayed quadratic
coefficient formulas.

## Choosing the product endpoint

When \(L\le0\), use \(m=P\) for the upper estimate and
\(AB\in[PL,P^2]\). When \(L\ge0\), fix \(m=\max(A,B)\).
The exact product interval has endpoints \(mL,m^2\), reached with
\(A=m\) and respectively \(B=L,B=m\).

In either case the endpoint \(mL\) determines the larger absolute
factor. To verify it set \(K=-L\), so \(-1<K<m\) and \(0<m\le P<1\).
The identity
\[
1-m^3K-m(1-mK)=(1-m)(1+m^2K)>0
\]
and monotonicity in \(m\) give
\[
\frac{m^2-mK}{1-m^3K}<\frac{m-K}{1-mK}
\le\frac{P-K}{1-PK}=\frac{2e}{1+e^2}.
\]
The common numerator of \(\phi(mK)+\phi(-m^2)\) is therefore
positive. Also \(\phi(mK)\ge\phi(-m^2)\) because \(K\ge -m\).
Since \(\phi(mK)>0\), it bounds the absolute value at the other
endpoint and hence over the whole product interval.

For \(L\le0\), the maximizing coordinate values are \(A=P,B=L\).
For \(L\ge0\) one maximizes \(H(m)=\phi(m^2)\phi(-Lm)\).
Its derivative has sign given by the quartic above. More precisely,
the derivative is the quartic times \(1-e^2\), divided by
\((1+em^2)^2(1-eLm)^2\). Compactness gives the finite characterization.

For sharpness choose rational \(m\) approaching a maximizing value
from within \([e,P]\) and take \(A=m,B=L,U=V=1/n\). In the first
case take \(m=P\). The rational inlet constructed above realizes
these coordinates, and \(t_1\to m^2\). Continuity gives the required
strict approximation from within any positive tolerance. When
\(M=0\) the interval is the singleton \(m=e\) and the same sequence
applies.

Finally, \(P+L>0\). If \(L\le0\), then \(-PL<P^2\).
If \(L\ge0\), then \(\phi(-Lm)\le e<\phi(P^2)\).
In both cases the chosen second factor is strictly smaller than
\(\phi(P^2)\). The sharp value therefore improves the composed
one-step bound for every registered \(c,M\).

[Registered question](https://github.com/the-omega-institute/trureturing/issues/43990#issuecomment-7687473223) · [Exact coefficient and chart step](https://github.com/the-omega-institute/trureturing/blob/8f0c38f4625661439dff61c924aad0a95b9e48e3/D5/S3/Quantum/AURICOmega/SheetBeat/PellRelativeMinusCap.lean)

## Native parameter interval

For the fixed-strength Pell threshold set (M=137/10000) and
[
e_-=rac{46767}{453233}le elerac{3743}{36257}=e_+ .
]
This follows from the strength bracket in the signed gap certificate. Here
(e_->M), so (0<Lle e) and (Ple Q=e_++M).
On (ele mle P), the derivative quartic is bounded below by
[
2e_-^2-e_+^2-3e_+(1+e_+^2)Q^2-e_+^2Q^4 > 3/500.
]
The positive cubic term may be dropped. The maximum therefore occurs
at (m=P) for every strength in the interval.

The map (phi_e(x)) is increasing in both (e) and (x) for (|x|<1).
Let (P_-=phi_{e_-}(M)) and (L_-=phi_{e_-}(-M)).
The ratio of the sharp bound to the composed bound is at most
[
rac{phi_{e_+}(-P_-L_-)}{phi_{e_-}(P_-^2)}<4/5.
]
This quantifies the tightening of the relative-minus coordinate. The
rooted suffix (122) additionally requires its terminal score and
native realization conditions to settle a Bell threshold claim.

Run the following command from the experiments repository root.
It checks both rational inequalities and compares the two-step chart
with the existing homogeneous square on six native parameter witnesses
and three boundary witnesses. Trace normalization cancels from every
chart ratio and commutes with the next homogeneous pinch up to scale.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-folded-pell-ordered-side-pair/replay.py > ordered-side-pair.json
sha256sum ordered-side-pair.json
~~~

The expected SHA-256 is `05676947b3488a43d6c6716c651d67d6af53c0d946cef1c7ef709dbcc2ab7aa1`.

[Fixed-strength bracket](../ch39-folded-pell-signed-endpoint/tight-gap.md) · [Inherited square](../ch39-folded-pell-native-language.py)
