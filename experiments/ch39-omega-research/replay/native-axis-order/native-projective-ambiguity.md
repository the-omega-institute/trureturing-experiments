# A single ambiguous pair of readings for the six-prime Hurwitz gates

Let $g(x)=l x\bar r$ be any accumulated word in the 64 native gates, acting repeatedly on a real unit quaternion $x$. Put $h_j=\langle x,g^jx\rangle$. Write $(a,b,c)=(|h_1|,|h_2|,|h_3|)$. Every absolute lag is obtained by repeating $(1,a,b,c,b,a)$ from lag zero. The pair $(a,b)$ determines $c$ except when $(a,b)=(1/2,1/2)$, where both $c=0$ and $c=1$ occur. These two outcomes already occur at the same starting ray $[1]$ and native word depth two.

## The three families

Up to sign a Hurwitz rotor is the scalar unit, one of three pure coordinate units, or one of eight half-integer units. The scalar and half units have sixth power $1$, the pure units have sixth power $-1$. Therefore $g^6=\pm I$, and orthogonality of $g$ gives $|h_{6-j}|=|h_j|$. The principal plane cosines for $g$ are $\cos(\alpha+\beta)$ and $\cos(\alpha-\beta)$, where projective lifts may be chosen with rotor angles $0,\pi/2,\pi/3$ respectively. As the ray varies, the overlap at each lag uses the same nonnegative plane weights summing to one. [Real gate geometry](arbitrary-starting-ray-counts.md)

| Rotor types | Possible triples |
|---|---|
| Two coordinate units, allowing scalars | $(a,1,a)$ with $0\le a\le1$ |
| Two half units, or a scalar and a half unit | $(a,a,1)$ with $0\le a\le1$ |
| A pure unit and a half unit | $(a,1/2,0)$ with $0\le a\le\sqrt3/2$ |

In the first row the square is projectively the identity. Two pure units allow the plane cosines $1,-1$ and realize the full interval. In the second row two half units give plane cosines $1,-1/2$ with $T_2(x)=x$ and $T_3(x)=1$ on these two nodes. A scalar and a half give a single cosine $1/2$ and absolute triple $(1/2,1/2,1)$. In the third row the nodes are $\pm\sqrt3/2$, so the second and third Chebyshev polynomials take the constant values $1/2$ and $0$. Intersecting the three sets of possible first pairs gives exactly the stated ambiguity. At $[1]$ use $r=(1+i+j+k)/2$ with $l=i$ for the zero branch or $l=(1-i+j+k)/2$ for the unit branch.

## Distribution at the scalar ray

Take a fixed native word depth $k\ge1$, with independent uniform choices at every gate. The one-sided projective rotor is distributed over the 12 elements of the tetrahedral rotation group. Its four coordinate classes form a normal Klein four subgroup, and the eight possible native steps are uniform over the two other cosets. Multiplication by a fixed group element maps each coset bijectively to another coset. The two nonidentity cosets have equal mass by inversion symmetry of the step law, and the distribution is uniform within each occupied coset. The coordinate probability is $p_k=(1+2(-1/2)^k)/3$ by $p_0=1$ and $p_{k+1}=(1-p_k)/2$. Each coordinate class has mass $p_k/4$ for $k\ge1$, and each half class has mass $(1-p_k)/8$. [Exact native transitions](arbitrary-starting-ray-counts.md)

At $[1]$, the first overlap is the dot product of the left and right rotor lifts. Every pure/half pair gives the zero branch of the ambiguous readings. Every scalar/half pair gives the unit branch. For two independent half units take the positive scalar lifts $(1,\epsilon)/2$ and $(1,\eta)/2$. At Hamming distance $d$ their dot product is $1-d/2$. Its absolute value is $1/2$ for distances one or three, which contributes four of the eight equally likely choices of the second unit. Coordinate/coordinate pairs have $b=1$. Using independence of the two sides gives

$$
 \Pr((a,b,c)=(1/2,1/2,0))=\tfrac32p_k(1-p_k),\qquad
 \Pr((a,b,c)=(1/2,1/2,1))=\tfrac12(1-p_k).
$$

Conditioned on the ambiguous first pair, the respective probabilities are $3p_k/(1+3p_k)$ and $1/(1+3p_k)$. At depth two the two counts are 1,536 and 1,024 among 4,096 words. As $k\to\infty$, the conditional probabilities both tend to $1/2$. Under the book's critical-line input and its fixed-depth six-prime gate-word equidistribution theorem, these are also the height-limit frequencies among positive zeta-zero occurrences, counted with analytic multiplicity. The limit in height is taken separately at each fixed depth. [Six-prime gate-word theorem](https://github.com/the-omega-institute/trureturing-books/blob/02498d4825e2dd8216eaa861eb1fc0b28068c39a/books/omega-unification/en/ch03-s04-s16-individual-gate-word-frequencies.md#ou-six-prime-individual-gate-words)

## Verification

The strict OmegaMath roots `Omega.NativeAmbiguity.sixth_power` and `Omega.NativeAmbiguity.ambiguous_pair` verify the signed sixth power of all 24 doubled representatives and both quaternion witnesses. Their fresh-kernel replay under Lean 4.35.0 contains 89 transitive declarations and zero axioms. The finite-group probabilities and the full real-ray classification are derived above. The Python check computes all 144 projective gate pairs at five initial vectors over twelve lags and verifies the full endpoint distribution and both branch masses through depth 40. [Integer certificates](OmegaNativeAmbiguity.lean) · [Hosted replay](ReplayNativeAmbiguity.lean) · [Exact checks](native-projective-ambiguity.py) · [Strict library](https://github.com/the-omega-institute/trureturing/tree/3c2b40898227cb21e1bb59aaa3060dec83c488d8) · [Replay paths](arbitrary-starting-ray-counts.md)
