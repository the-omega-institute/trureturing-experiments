# What replicated static contact probes determine about current orientations

Fix the zero-hopping contact model in complex dimension two. Normalize out the common contact scales. Its single-site weight is $P(x)=1+24x+90x^2+80x^3+15x^4$, with $x=|g_L^\dagger g_D|^2$ uniform on $[0,1]$. Each Grassmann copy at site $i$ uses the same $x_i$ and fresh integration variables. Thus $r_i$ copies give weight $P(x_i)^{r_i}$. The unknown is the joint law of magnitudes across sites. [Single-site coefficient and shared-orientation average](ch39-proton-averaged-orientations.md)

## A dependence invisible at every volume with a finite number of copies per site

Fix any integer $m\ge1$. Take $k=4m+1$ and the shifted Legendre polynomial $H_k(x)=(d/dx)^k[x^k(x-1)^k]/k!$. With an equiprobable common sign $S=\pm1$, draw sites independently conditional on $S$ with density $1+S\varepsilon H_k(x)$. The Bernstein expansion has coefficients $(-1)^{k-j}\binom{k}{j}$ in the basis $\binom{k}{j}x^j(1-x)^{k-j}$. Hence $0<\varepsilon\le 1/\binom{k}{\lfloor k/2\rfloor}$ gives nonnegative densities. Repeated integration by parts gives
$$
 \int_0^1 x^j H_k(x)\,dx =
 \begin{cases}
 0 & j<k,\\
 (j!)^2/[(j-k)!(j+k+1)!]& j\ge k .
 \end{cases}
$$
The boundary terms vanish because $x^k(x-1)^k$ has a zero of order $k$ at both endpoints. The densities each integrate to one and their mixture is uniform. To realize this by unit currents, fix $g_L=e_1$ and take $g_D=(\sqrt{x}e^{i\theta},\sqrt{1-x}e^{i\phi})$ with fresh independent uniform angles at each site. Each $g_D$ has the uniform complex-sphere marginal. This construction gives an exchangeable sequence of arbitrary length.

All products of single-site polynomials of degree at most $4m$ have the independent expectation, since each conditional polynomial mean is independent of $S$. In particular every volume with $0\le r_i\le m$ gives exactly the independent partition reading. At two sites with $m+1$ copies each, put $A=\int_0^1 P^{m+1}H_k$. The projection formula above and the positive coefficients of $P^{m+1}$ give $A>0$. The two-site reading exceeds its independent value by $\varepsilon^2A^2$. For $m=1$, $A=815/39$ and $\varepsilon=1/10$ gives excess $26569/6084$. [Rational integration of both polynomial formulas](ch39-proton-replica-identification.py)

## An all-orders test given infinite exchangeability

Write $Y_i=P(x_i)$ and assume the magnitude sequence is infinitely exchangeable. Independence is equivalent to the diagonal two-site tests $\mathbb E[Y_1^rY_2^r]=(\mathbb E Y_1^r)^2$ for every integer $r\ge1$. For sufficiency, the variance of the empirical mean of $Y_i^r$ on $N$ sites equals $\operatorname{Var}(Y_1^r)/N$, by the two-site condition. Each empirical mean converges in mean square to its known marginal moment. For a fixed list $r_1,\ldots,r_n$, the expected product of the corresponding empirical means therefore tends to the product of the moments, since each factor is bounded. Sampling the $n$ site indices independently and uniformly repeats an index with probability at most $\binom n2/N$. On distinct indices exchangeability gives exactly the target joint moment. Taking $N$ to infinity yields factorization of every mixed moment. Polynomials are dense in continuous functions on each compact cube, and $P$ is strictly increasing on $[0,1]$. Hence each finite joint law of the $x_i$ is the independent law. The construction above shows why a fixed upper bound on $r$ cannot suffice.

Infinite extendibility matters. For independent uniform $U,V$, randomly permute the three coordinates $(U,V,(U+V)\bmod1)$. Every pair is independent and all diagonal tests pass. The joint law is supported on a finite union of planes of zero volume. These results concern the orientation magnitudes of the specified static probe. The phase correlations and the measure induced by the primary arc action require additional observables or dynamics.
