# Quantitative approach to the maximal areal spectral exponent

For the full degree-\(m\) real Fourier space in the reciprocal areal model, the variational exponent \(\beta_m\) tends to one. Its deficit obeys
\[
 \frac{c\log m}{m\log\log m}\ \le\ 1-\beta_m\
                 \le\ \frac{C\log m}{m\log\log m}
\]
for all sufficiently large \(m\), with numerical positive constants. A sign-concentrated trigonometric profile and a binomial polynomial of the Fejér kernel give the upper bound on the deficit. A quantitative interpolation argument on the rescaled circle gives the lower bound.

## Variational exponent

Work on the circle with normalized measure \(dx/(2\pi)\). The degree-\(m\) variational exponent is the maximum of \(\beta\ge0\) over real mean-zero trigonometric polynomials \(Q,p\) of degree at most \(m\), with a fixed nonzero normalization \(\|p\|_{L^2}=1\), subject to
\[
 Q_{\max}\le1,\qquad
 \beta-Q_{\min}\le1,\qquad
                   Q(x)\ge\beta\quad\text{whenever }p(x)>0 .
                                                                    \tag{1}
\]
This exponent determines the logarithmic high-energy growth rate of the classical sublevel volume and the reciprocal quantum eigenvalue count for fixed \(m\ge2\). The degree-asymptotic bounds below address the coefficient variational problem of that result. [Finite-degree variational exponent](https://github.com/the-omega-institute/trureturing-experiments/blob/f1ff835cb16dbf7318a3ac2615f82e94e1daa21d/experiments/quantum-geometry/radiation-two-harmonic-polynomial-spectrum/README.md)

For any feasible triple set \(\delta=1-\beta\). Since \(Q\) has zero mean, (1) gives \(\delta\ge0\). The real trigonometric polynomial
\[
                       f=Q+\delta
\]
satisfies \(0\le f\le1+\delta\), has mean \(\delta\), and is at least one wherever \(p>0\). Every equally spaced grid of \(m+1\) points has exactly zero discrete average of \(p\), since the nonzero Fourier frequencies have absolute value at most \(m\). Outside the finite set of grid shifts where all the sampled values vanish, at least one sampled value is positive. Indeed even the single sample at the shift belongs to the finite zero set of \(p\) if all samples vanish. Integrating the number of positive samples over a uniform shift proves
\[
      |\{p>0\}|\ge\frac{2\pi}{m+1},
                 \qquad |\{f\ge1\}|\ge\frac{2\pi}{m+1}.          \tag{2}
\]
In particular \((m+1)\delta\ge1\). The proof below strengthens this bound.

## A sign-concentrated momentum shape

For \(m\ge2\), let
\[
 \theta_m=\frac{\pi}{m+1},\qquad a_m=\cos\theta_m,\qquad
 c_j=\sin((j+1)\theta_m),\quad 0\le j\le m-1 .
\]
Define
\[
 p_0(x)=(\cos x-a_m)
                     \left|\sum_{j=0}^{m-1}c_j e^{ijx}\right|^2 .
\]
Its degree is at most \(m\), and its mean is zero. To verify the mean, the coefficients satisfy \(c_{j-1}+c_{j+1}=2a_m c_j\) with endpoint values \(c_{-1}=c_m=0\). Multiplying by \(c_j\) and summing gives
\[
               \sum_{j=0}^{m-2}c_j c_{j+1}
                              =a_m\sum_{j=0}^{m-1}c_j^2 .
\]
The two sides are exactly the respective mean contributions of \(\cos x\) and \(a_m\) in the definition of \(p_0\). At \(x=0\) the value \(p_0(0)=(1-a_m)(\sum_j c_j)^2>0\), so this is a nonzero momentum shape. It can be normalized by its \(L^2\) norm preserving its signs. Its positivity is confined to the principal arc \(|x|<\theta_m\), because the squared modulus factor is nonnegative.

## Positive polynomial with a near-constant value on the sign arc

Choose integers
\[
 k=\left\lceil\frac{4\log m}{\log\log m}\right\rceil,\qquad
 n=\left\lfloor\frac{m}{k}\right\rfloor
\]
for sufficiently large \(m\). The normalized Fejér polynomial
\[
 b_n(x)=\left|\frac1n\sum_{j=0}^{n-1}e^{ijx}\right|^2
\]
is real, has degree \(n-1\), satisfies \(0\le b_n\le1\), and has mean \(1/n\). The squared modulus expansion and \(1-\cos t\le t^2/2\) give
\[
 1-b_n(x)\le \frac{x^2}{2n^2}\sum_{j,l=0}^{n-1}(j-l)^2
           =\frac{(n^2-1)x^2}{12}.
\]
On \(|x|\le\pi/(m+1)\), this is at most \(1/k^2\), using \(\pi^2<12\) and \(n\le m/k\).

To keep the mean small while reducing the error on this arc, use the degree-\(k\) binomial tail polynomial
\[
 A_k(t)=\sum_{j=\lceil k/2\rceil}^k
                  \binom{k}{j} t^j(1-t)^{k-j},\qquad 0\le t\le1 .
\]
It lies between zero and one. Its binomial probability interpretation and Markov's inequality give \(A_k(t)\le kt/\lceil k/2\rceil\le2t\). If \(1-t\le 1/k^2\), each term in the complementary binomial sum contains at least \(\lfloor k/2\rfloor+1\) powers of \(1-t\). Hence
\[
 1-A_k(t)\le 2^k(1-t)^{\lfloor k/2\rfloor+1}
                  \le (2/k)^k\le m^{-2}
\]
for all sufficiently large \(m\). For the last inequality, \(k\log(k/2)/\log m\to4\) under the displayed choice of \(k\).

Set \(u=A_k(b_n)\). Its trigonometric degree is at most \(k(n-1)\le m\), and its mean \(\mu\) satisfies \(0\le\mu\le2/n\). It obeys \(0\le u\le1\), with \(u\ge1-m^{-2}\) everywhere on the sign arc of \(p_0\). Define
\[
        Q=\frac{u-\mu}{1-\mu},\qquad
        \beta=1-\frac{\max\{\mu,m^{-2}\}}{1-\mu}.
\]
Then \(Q\) is mean zero, its degree is at most \(m\), and \(Q_{\max}\le1\). Its minimum is at least \(-\mu/(1-\mu)\). On the positive set of \(p_0\) it is at least \(1-m^{-2}/(1-\mu)\). For large \(m\), \(\mu\to0\) and \(\beta>0\), so all requirements in (1) are satisfied. In particular,
\[
              1-\beta_m\le C\frac{\log m}{m\log\log m}.          \tag{4}
\]

## Quantitative lower bound on the deficit

We prove the stronger necessary inequality
\[
       \log(1/\delta)\le C(1+m\delta)\log(e+m\delta)               \tag{5}
\]
for any feasible \(\beta=1-\delta\) with \(0<\delta\le1/4\). Values of \(\delta\) bounded below by \(1/4\) already satisfy a lower bound of the required asymptotic order.

Rescale the circle by \(m\), writing \(F(y)=f(y/m)\) with period \(2\pi m\). Put \(M=m\delta\), so that
\[
 0\le F\le1+\delta,\qquad
              \int_0^{2\pi m}F(y)dy=2\pi M,\qquad
             |\{F\ge1\}|\ge 2\pi m/(m+1).
\]
Here \(M\ge m/(m+1)\). By the trigonometric Bernstein inequality, \(\|F'\|_\infty\le1+\delta\). Choose a maximal finite set of pairwise circle-distance-at-least-one points of \(\{F\ge1\}\). Each supports an interval of radius \(1/4\) on which \(F\ge1-(1+\delta)/4\ge1/2\). These intervals are disjoint, so their number is at most \(8\pi M\). The radius-one intervals about the selected points cover the high set, by maximality. Consequently one of them contains a high subset \(S\) of measure at least \(c_1/(1+M)\). Translate its center to zero and lift this interval to \([-1,1]\) on the line.

Take \(R=16\pi(1+M)\). If \(R\ge\pi m\) then \(\delta\) is bounded below by a numerical positive constant for large \(m\), and (5) follows after increasing its constant. Otherwise \([-R,R]\) lies within one period, and \(\int_{-R}^R F\le2\pi M\) ensures there exists \(y_*\in[-R,R]\) where \(F(y_*)\le1/2\). Define \(G(y)=1+\delta-F(y)\), so that \(0\le G\le\delta\) on \(S\) and \(G(y_*)\ge1/2\). Iterating the trigonometric Bernstein inequality on each spatial derivative proves
\[
             \|G^{(j)}\|_\infty\le1+\delta\le2\qquad(j\ge1)
\]
in the rescaled real coordinate. The same bound for \(j=0\) follows from nonnegativity of \(F\).

Let \(s=|S|\) and \(k_0=\lceil C_2(1+M)\rceil\) with a sufficiently large numerical \(C_2\). Choose \(k_0\) points of \(S\) at pairwise distance at least \(s/(2k_0)\). A greedy choice is possible because the previously selected \(j<k_0\) points and their open intervals of radius \(s/(2k_0)\) cover at most \(js/k_0<s\) of \(S\). Sort the points in increasing order \(y_1,\ldots,y_{k_0}\). The product of distances in the Lagrange interpolation denominator at node \(j\) is at least
\[
 \left(\frac{s}{2k_0}\right)^{k_0-1}(j-1)!(k_0-j)!.
\]
The numerator at \(y_*\) is bounded by \((R+1)^{k_0-1}\). Thus the degree-\((k_0-1)\) interpolating polynomial \(I\) for \(G\) at these nodes satisfies
\[
 \begin{split}
 |I(y_*)|
   &\le \delta
       \left(\frac{2k_0(R+1)}s\right)^{k_0-1}
                          \frac{2^{k_0-1}}{(k_0-1)!}\\
   &\le \delta [C_3(1+M)^2]^{k_0}.
 \end{split}
\]
The last inequality uses \(s\ge c_1/(1+M)\), \(R+1\le C(1+M)\), and the factorial lower bound \(j!\ge(j/e)^j\). The ordinary real interpolation remainder, valid at \(y_*\) even outside the node interval by the repeated Rolle theorem, is bounded by
\[
                 |G(y_*)-I(y_*)|
                          \le\frac{2(R+1)^{k_0}}{k_0!}
                          \le\frac14 .
\]
The last bound is ensured by the choice of \(C_2\) and the same factorial estimate. Since \(G(y_*)\ge1/2\) this gives \(\delta[C_3(1+M)^2]^{k_0}\ge1/4\), proving (5).

If \(M>\sqrt m\), then \(M\) is already larger than \(c\log m/\log\log m\) for large \(m\). Otherwise \(\log(1/\delta)=\log(m/M)\ge\frac12\log m\). Inequality (5) gives
\[
                      (1+M)\log(e+M)\ge c_4\log m .
\]
For \(M\ge\log m\) the desired bound again follows. If \(M<\log m\), then \(\log(e+M)\le C_4\log\log m\) for large \(m\), yielding \(M\ge c_5\log m/\log\log m\). Applying this to the maximal \(\beta_m\) proves the lower bound on its deficit. Together with (4) it gives the stated two inequalities.

These are degree-asymptotic bounds on the variational exponents. In particular the rate \(2m\beta_m\) of the fixed-degree high-energy spectral count approaches \(2m\) with a deficit of order \(\log m/\log\log m\). The constants of the fixed-degree spectral estimates themselves can depend on \(m\).

## Replay

The NumPy companion checks the sine-vector recurrence, integer composition degree, binomial tail certificate and quantitative interpolation certificate. Its numerical examples evaluate the inner plateau and the attained lower exponent at degrees \(512,1024,2048,4096,8192\). The certified lower bounds on \(\beta_m\) are approximately \(0.94118,0.96970,0.98413,0.99213,0.99582\), respectively. The rigorous estimates follow from the trigonometric inequalities and integer degree bounds above.

~~~sh
python3 -B ch39-radiation-areal-degree-exponent.py
~~~

Use the optional `--source` argument for the pinned variational manuscript when it is outside the sibling layout.
