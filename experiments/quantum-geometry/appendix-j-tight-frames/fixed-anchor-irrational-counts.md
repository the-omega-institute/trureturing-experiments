# Rational readings of the completing lines for the four original anchors

Supports Appendix J.3.2, proof of `prop-seven-slot-irrational-counts`, first paragraph: a rational completing line gives exactly $20$ irrational directed readings, the three real quadratic exceptions give $26$, and every other completion gives at least $24$. It also supplies the non-vanishing resultants used in the second paragraph for the value $28$.

## 1. The cone and the five readings

The four anchors $V_1,\dots,V_4$ (the columns of `V` in [seven_slot.py](seven_slot.py)) are unit vectors for $q=\operatorname{diag}(1,7,7)/7884$, the spectral gap is $7/45$ and the eighth slot is empty, so the three remaining columns $B$ satisfy $BB^{\mathsf T}=\frac73q^{-1}-VV^{\mathsf T}$. The program checks that the rational matrix
$$R=\begin{pmatrix}73&59&25\\-22&10&26\\-11&5&-25\end{pmatrix}$$
satisfies $RR^{\mathsf T}=\frac73q^{-1}-VV^{\mathsf T}$. Every solution is therefore $B=RO$ with $O$ orthogonal, and the columns of $B$ are $R\ell_1,R\ell_2,R\ell_3$ for an orthonormal frame $\ell_1,\ell_2,\ell_3$ of $\mathbb R^3$. Each $R\ell_k$ must be a unit vector for $q$, which says $\ell_k^{\mathsf T}K\ell_k=0$ with
$$K=3942\,(R^{\mathsf T}qR-I)=\begin{pmatrix}840&1191&-127\\1191&-1764&1210\\-127&1210&924\end{pmatrix},\qquad\operatorname{tr}K=0 .$$
So a completion is an orthogonal triple of lines on the conic $\ell^{\mathsf T}K\ell=0$, and the conic has the rational point $u=(442,-140,525)$. Projection from $u$ gives the parametrization $\ell(x)=(b^{\mathsf T}Kb)\,u-2(u^{\mathsf T}Kb)\,b$ with $b=(x,1,0)$, a bijection from $\mathbb P^1$ onto the conic: the line through $u$ in direction $b$ meets the conic again in $\ell(x)$, and the tangent direction returns $u$ itself.

The fifteen variable edges split into three groups. The group of a line $\ell$ consists of its four readings against the anchors and the reading between the two other lines. With $A=\ell^{\mathsf T}\ell$,
$$N_i=(V_i^{\mathsf T}qR\ell)^2\quad(i=1,\dots,4),\qquad N_5=-\ell^{\mathsf T}\operatorname{adj}(K)\,\ell ,$$
the five readings are $f_i=N_i/A$ up to fixed nonzero rational factors. For $i\le4$ this is the squared unit inner product, because $(R\ell)^{\mathsf T}qR\ell=\ell^{\mathsf T}\ell$ on the conic. For $i=5$, in the orthonormal frame $\hat\ell,\hat m_1,\hat m_2$ the matrix $K$ has zero diagonal, the diagonal cofactor at $\hat\ell$ is $-(\hat m_1^{\mathsf T}K\hat m_2)^2$, and $(R\hat m_1)^{\mathsf T}qR\hat m_2=\hat m_1^{\mathsf T}K\hat m_2/3942$. The program checks that each $N_i$ is a quartic in $x$ prime to $A$ and not proportional to it, so each $f_i$ has degree exactly four on the conic. On the curve $W$ of ordered completions, which is a double cover of the conic, each $f_i$ therefore has degree eight.

## 2. One rational line

Let $\ell$ be rational. Its five readings are rational. The other two lines $m_1,m_2$ are the isotropic lines of $K$ restricted to the plane $\ell^\perp$, so they are defined over a quadratic field and are exchanged by its conjugation. They are not both rational, because a rational ordered triple would be a rational point on the direction curve of the original anchors, which has none ([direction-quartic-reciprocity.md](direction-quartic-reciprocity.md)). So $m_1,m_2$ are conjugate, and a reading of $m_1$ is rational only if it equals the corresponding reading of $m_2$.

For a vector $a$, let $\beta=Aa-(a^{\mathsf T}\ell)\ell$ be its projection to $\ell^\perp$ (scaled by $A$). The readings $(\beta^{\mathsf T}m)^2/(m^{\mathsf T}m)$ at $m_1$ and $m_2$ agree exactly when $\beta$ lies on a bisector of $m_1,m_2$, that is, on a principal axis of $K$ restricted to $\ell^\perp$ (or $\beta=0$). This is the condition $K\beta\in\operatorname{span}(\ell,\beta)$, i.e. $\det(\ell,\beta,K\beta)=0$. For the four anchors take $a=7884\,R^{\mathsf T}qV_i$. For the edge between $\ell$ and $m_k$ the reading is a fixed multiple of $(\ell^{\mathsf T}Km_k)^2/(m_k^{\mathsf T}m_k\,A)$, and since $\ell^{\mathsf T}K\ell=0$ the vector $K\ell$ already lies in $\ell^\perp$; the condition is $\det(\ell,K\ell,K^2\ell)=0$. These are binary forms of degrees $10,10,10,10,6$ in $x$. The program checks that none of them vanishes at any point of $\mathbb P^1(\mathbb F_{59})$, the point at infinity included. A rational zero would reduce to such a point, so for every rational $\ell$ the ten readings of $m_1,m_2$ are irrational. The five readings of $\ell$ are rational, so the table has exactly $10$ irrational undirected and $20$ irrational directed readings.

## 3. Three irrational lines

Now let no line be rational. Suppose two readings $f_i,f_j$ of the same group take rational values at an irrational parameter $x$. Then $x$ is algebraic (each $f_i$ is non-constant), $A(x)=\ell(x)^{\mathsf T}\ell(x)>0$ because $\ell(x)$ is a nonzero real vector, and for every conjugate $y\neq x$ we have $A(y)\neq0$ and the two values at $y$ are the conjugates of the rational values at $x$, hence equal to them. Hence $x$ is a root of
$$\operatorname{Res}_y\!\left(\frac{N_i(x)A(y)-N_i(y)A(x)}{x-y},\;\frac{N_j(x)A(y)-N_j(y)A(x)}{x-y}\right).$$
For all ten pairs the program checks that this resultant is not identically zero. It factors it over $\mathbb Q$, discards the linear factors (rational parameters) and factors of $A$, and for every remaining irreducible factor $h$ reduces $N_i/A$ and $N_j/A$ modulo $h$: the value at a root of $h$ is rational exactly when the reduction is a constant. A Sturm count decides whether $h$ has real roots.

| Pair | Degrees of the remaining factors | Real parameters with both values rational |
| --- | --- | --- |
| $(1,2),(1,3),(2,3)$ | $2,4$ | none |
| $(1,4),(2,4),(3,4)$ | $2,4$ | one quadratic factor with two real roots each |
| $(i,5)$, $1\le i\le4$ | $6$ | none |

For each exceptional quadratic $h$ the program also checks that modulo $h$ exactly the two readings of the pair are rational, and it computes $\operatorname{Res}_x(h(x),\ell(x)^{\mathsf T}\ell(y))$. The lines orthogonal to $\ell(x)$ on the conic are the two other lines, so their parameters are the roots of this resultant. It is one irreducible quartic with four real roots, and none of the five readings is rational modulo it. Its degree is four, so no root is lost at infinity. In an exceptional table the first group therefore has two rational readings, and the other two lines have degree four with all ten readings irrational: $13$ irrational undirected and $26$ irrational directed readings. In every other table with no rational line each group has at most one rational reading, which leaves at least $12$ irrational undirected and $24$ irrational directed readings.

The resultants also show that two readings of the same group never differ by a fractional linear change of variable: if $f_j=\phi\circ f_i$, all pairs of points with equal $f_i$ would have equal $f_j$, and the resultant of the pair would vanish identically.

## Program

[fixed-anchor-irrational-counts.py](fixed-anchor-irrational-counts.py) (flint) checks the matrix $R$, the conic and its parametrization, the five quartics, the five binary forms modulo $59$, the ten resultants with their factors and exceptions, and the orthogonal lines of the three exceptions. It ends with `PASS 36 checks`.

First posted as a discussion comment on the book repository.
