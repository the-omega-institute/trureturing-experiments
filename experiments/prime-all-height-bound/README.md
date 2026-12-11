# All-height prime-readout upper bound

The experiment certifies an upper bound for the dimensionless coefficient
\(G=\pi c_*^2 C_{\rm all}/2\). In the real endpoint-coordinate variational
problem, the two controls are \(-p_i(t)e^{-t/2}\), where the coefficients of
\(p_i\) in ascending order are the two integer rows in the program divided
by \(100000\).

Run from the experiment repository root.

    python3 experiments/prime-all-height-bound/verify.py

The program uses the Python standard library. It computes the trial energy
rationally and uses the all-height triangle estimate to discard the
negative part beyond \(v=27\). On the remaining interval it encloses the
weighted negative-part integral by linear interpolation on a grid of
spacing \(1/512\). Interval Horner evaluation bounds the second derivative
on every cell. Rational Taylor bounds and outward rounding at scale
\(10^{24}\) enclose each exponential and the final product.

The resulting upper bound for the trial cost is the rational number
\(269654262960917162403479/50000000000000000000000\), which is below
\(53931/10000\). Infimizing over all admissible controls gives the same
upper bound for \(G\).

[Endpoint variational formula and triangle estimate](https://github.com/the-omega-institute/trureturing-books/blob/c0b6d81989b4957d565997381957e3340973668a/books/omega-unification/en/appendix-g-prime-quantile-precision.md#ou-zeta-boundary-control)
