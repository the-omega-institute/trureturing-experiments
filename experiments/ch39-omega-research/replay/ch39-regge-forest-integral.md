# A forest of 609 squared edges for the physical Regge integral

On the same periodic $4^4$ triangulation, keep the 512 even-start three-step edges and add 97 odd-start three-step edges listed in the exact replay. A three-step edge is labeled by the starting vertex $x$ and the omitted axis $j$. Each simplex in the chain with ordered steps $(i_1,i_2,i_3,i_4)$ contains exactly two three-step edges, $(x,i_4)$ and $(x+e_{i_1},i_1)$. The starts have opposite parity. Join two selected variables if they occur in a common simplex. Repeated joint occurrences give one graph link. The resulting graph has 609 vertices, 582 links and 27 tree components. Of the 6144 simplices, 4980 have one selected variable and 1164 have two. The certificate enumerates every simplex and verifies that each connected component has one fewer link than vertices. [Forest indices and incidence check](ch39-regge-forest-integral.py) · [Independent-edge starting set](ch39-regge-parity-fibers.md)

There is a simple upper bound in this family. With all the even-start edges retained, each further odd-start edge $(y,j)$ contributes six distinct links, to $(y-e_j,k)$ and $(y+e_k,k)$ for $k\ne j$. These links belong to that odd-start edge alone. Adding $m$ odd-start edges therefore gives $512+m$ vertices and $6m$ links. A nonempty forest requires $6m\le511+m$, hence $m\le102$. The 97-edge choice leaves a gap of five to this counting bound; attainment of the bound remains open.

## Conditional integration on the trees

Fix the 3231 remaining squared edges $y$ on the section $\sum_i y_i=1$, and write $t_e$ for each of the 609 selected squared edges. The physical section measure has weight proportional to $V^{-1920}$. Two selected edges in one simplex generally have a joint fatness constraint. To retain it, for Laplace parameter $u>0$ multiply the local factors
$$
 {\bf1}_{\sigma\ {\rm admissible}}\,
 e^{-u V_\sigma}\sum_{j=0}^{k}\frac{z^j s_\sigma^j}{j!},
 \qquad
 s_\sigma=\sum_{h\subset\sigma}A_h(2\pi/n_h-\theta_{\sigma h}),
$$
with polynomial products taken modulo $z^{k+1}$. Set the entire factor to zero on inadmissible simplices before evaluating their geometry. Group factors involving only $t_e$ into $F_e(t_e)$ and those involving $t_e,t_f$ into $F_{ef}(t_e,t_f)$. A product over no factors equals one.

Root each tree anywhere. For a leaf or an internal vertex $e$ with parent $f$, integrate from the leaves inwards:
$$
 M_{e\to f}(t_f)=\int_0^\infty F_e(t_e)F_{ef}(t_e,t_f)
                   \prod_{g\ {\rm child\ of}\ e}M_{g\to e}(t_e)\,dt_e .
$$
At each root apply the same integral without a parent factor. Multiply the 27 root results. By successive integration on disjoint subtrees the coefficient of $z^k$, multiplied by $k!$, is the exact integral of $S_R^k e^{-uV}$ over the selected variables with all local constraints. No message is a function of more than one parent edge. Integration against $u^{1919+k/2}/\Gamma(1920+k/2)$ and over $y$ gives the numerator of $\mathbb E[(S_R/\sqrt V)^k]$ up to the common section constant. Divide by the corresponding $k=0$ integral for the physical moment. The local fatness area bound controls absolute integrals as in the independent-edge derivation.

The outer section now has dimension $3230$. The recursion preserves the full physical integral and its signed insertions. Quantitative quadrature error for these two-edge kernels and the signs of the first and third physical moments remain open.
