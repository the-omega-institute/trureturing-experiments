# Exact growth exponents at the second and third longitudinal harmonics

The scaled-profile variational problem for the homogeneous material-area Hamiltonian has exact value \(\beta_2=1/3\) at degree two. Its maximizing profiles can also be classified up to spatial translation and momentum normalization. Thus the classical phase volume and the reciprocal quantum counting function both have logarithmic energy exponent \(4/3\) for the full two-harmonic space. At degree three the exact exponent is three.

## A connectedness upper bound in every degree

Let \(Q,p\) be real mean-zero trigonometric polynomials of degree at most \(m\ge1\), with \(p\ne0\). Let \(\beta\ge0\) satisfy the variational constraints

\[
 \max Q\le1,\qquad \beta-\min Q\le1,\qquad
             p(x)>0\ \Longrightarrow\ Q(x)\ge\beta .
\]

[Variational characterization](https://github.com/the-omega-institute/trureturing-experiments/blob/f1ff835cb16dbf7318a3ac2615f82e94e1daa21d/experiments/quantum-geometry/radiation-two-harmonic-polynomial-spectrum/README.md)

Put \(\delta=1-\beta\) and \(f=Q+\delta\). Then \(f\ge0\), its circle average is \(\delta\), and \(f\ge1\) on the closed set \(A=\overline{\{p>0\}}\). This set is nonempty because \(p\) is nonzero and has zero mean.

For \(l=m+1\), the average of \(p\) on any shifted equally spaced \(l\)-point grid is its circle average, zero. Unless all the grid values vanish, at least one of them must be positive. The exceptional shifts at which they all vanish form a finite set, because they lie among the zeros of the nonzero trigonometric polynomial \(p\). It follows that the translates
\[
                 A-2\pi j/l,\qquad 0\le j<l,
\]
cover all shifts outside a finite set. Their finite union is closed, so they cover the full circle.

At least two of these nonempty closed sets intersect. Otherwise their finite union would express the connected circle as a disjoint union of multiple nonempty closed sets, each also open as the complement of the other closed sets. Thus there is a shift whose grid has at least two distinct points of \(A\). At these points \(f\ge1\) and at all other points \(f\ge0\). Exact quadrature for the mean of the degree-\(m\) polynomial \(f\) therefore gives

\[
                  (m+1)(1-\beta)\ge2.
\]

Consequently

\[
                       \beta_m\le\frac{m-1}{m+1}.             \tag{1}
\]

The argument includes degree one, for which it gives zero, and improves the upper bound from a single positive grid point.

## The degree-two maximizing profiles

Take
\[
 Q(x)=\tfrac12\cos x-\tfrac16\cos 2x,\qquad
 p_0(x)=(\cos x-\tfrac12)(1+\cos x).
\]

The product has zero mean because
\(p_0=\tfrac12\cos x+\tfrac12\cos2x\). It is not identically zero, so normalization by its positive \(L^2\) norm is permissible and preserves its sign. For \(z=\cos x\), the configuration is \(Q=1/6+z/2-z^2/3\). On \([-1,1]\) it has minimum \(-2/3\) and maximum \(17/48\).

The positive set of \(p_0\) has \(1/2<z\le1\). On this interval the concavity of \(Q\) gives \(Q\ge1/3\), because its values at \(1/2\) and \(1\) both equal \(1/3\). Hence the constraints hold with \(\beta=1/3\). Together with (1) this proves

\[
                             \beta_2=1/3.
\]

## Classification of the maximizing profiles

For a degree-two optimizer, the grid with two points in A from the connectedness argument saturates the sum of the three values of f, which equals 2. Thus f has values 1,1,0 on that grid. Translate the zero to x=π, leaving the other two points at ±π/3. Since f≥0 and f(π)=0, its derivative at π vanishes. In a general degree-two trigonometric expansion, this derivative condition together with f(π/3)=f(-π/3) forces both sine coefficients to vanish. The zero at π and the fixed mean f̄=2/3 then give

\[
                    Q=a\cos x+(a-2/3)\cos2x .
\]

The value f(0)=2a requires a≥0. The grid at 0 and ±2π/3 must have a point in A and hence a value Q≥1/3. Its configuration values are 2a−2/3 and 1/3−a, so either a=0 or a≥1/2. The upper bound Q(0)≤1 forces a≤5/6.

To exclude a=0, note that Q=−(2/3)cos2x would imply A⊆{|cos x|≤1/2}, a union of two closed arcs of total length 2π/3. The grid coverage implies that A has length at least 2π/3, by subadditivity of circle length. Thus the positive set of p fills those two arcs up to a set of measure zero. The four endpoints must all be zeros of p, and a real degree-two trigonometric polynomial having these four distinct zeros is a constant multiple of \(1/4-\cos^2x\). This follows by multiplying its Laurent polynomial by \(e^{2ix}\) and factoring the resulting polynomial of degree at most four. The displayed function has nonzero mean, contradicting the assumptions on p.

For \(1/2\le a\le5/6\), the factorization, with z=cos x,

\[
 Q-1/3=(z-1/2)[2(a-2/3)z+2a-2/3]
\]

has its second factor positive on the open interval \((-1,1)\). The region Q≥1/3 is therefore the closed arc z≥1/2, possibly with isolated endpoints of no effect on the length. The grid coverage again implies that the positive set of p fills this arc up to a null set, and the two endpoints are zeros of p. Dividing the Laurent polynomial by the corresponding two roots shows

\[
                   p=(\cos x-1/2)(b+c\cos x+d\sin x).
\]

The signs of p require the second factor to be nonnegative on the entire circle by continuity. The mean-zero condition gives c=b. Nonnegativity then gives \(b\ge\sqrt{b^2+d^2}\) and hence d=0. Since p is nonzero, b>0.

Conversely, all configurations in the indicated interval and all positive multiples of the displayed momentum profile are feasible. At a=1/2 and a=5/6 the constraint inequalities follow from the quadratic in z (at the latter endpoint \(Q=(z^2/3)+(5z/6)-1/6\), which increases on the whole interval). Every intermediate configuration is a convex combination of those two endpoints, so it obeys the same pointwise constraints.

The full maximizing family, allowing arbitrary common spatial translation θ, is therefore

\[
 \begin{aligned}
 Q(x)&=a\cos(x-\theta)+(a-2/3)\cos(2x-2\theta),
                         &1/2\le a\le5/6,\\
 p(x)&=b(\cos(x-\theta)-1/2)(1+\cos(x-\theta)),
                         &b>0 .
 \end{aligned}
\]

The normalization \(\|p\|_2=1\) fixes the remaining amplitude b.

In this case the configuration has four nonconstant coefficients. The established recovery and quantum counting argument therefore gives the exact logarithmic exponents

\[
 \lim_{E\to\infty}\frac{\log\operatorname{vol}_{8}\{H\le E\}}{\log E}
 =\lim_{E\to\infty}\frac{\log n_K(E)}{\log E}
 =\frac43 .
\]

The quantum statement assumes a fixed positive Planck parameter and a fixed Gaussian coherent metric, using the reciprocal quantization of the exact smooth homogeneous material-area model. The exponent is independent of the fixed prescribed means.

## Degree three

Put \(h=1/\sqrt2\) and \(z=\cos x\). The profiles

\[
 Q=\tfrac12(z+h)^2-\tfrac12,\qquad
 p_0=(z-h)(1+2hz)^2
\]

have the requisite means. With \(2h=\sqrt2\), direct expansion gives \(p_0=(z-h)(1+\sqrt2z)^2\), which has zero mean since the odd powers of z have zero mean and the mean of \(z^2\) equals \(1/2\). Q also has zero mean. Their degrees are at most two and three respectively.

The minimum of Q is \(-1/2\) and the maximum is \(1/4+1/\sqrt2<1\). Positivity of \(p_0\) implies \(z>h\), where Q exceeds \(1/2\). Thus \(\beta=1/2\) is feasible, after normalizing the nonzero momentum. The connectedness bound (1) for \(m=3\) gives the reverse inequality. Consequently

\[
                       \beta_3=\frac12,\qquad
 \lim_{E\to\infty}\frac{\log\operatorname{vol}_{12}\{H\le E\}}{\log E}
 =\lim_{E\to\infty}\frac{\log n_K(E)}{\log E}=3 .
\]

## Replay

The companion verifies the degree-two polynomial coefficients, endpoint bounds and maximizing family by rational arithmetic. It also checks the degree-three fixture and the discrete quadrature identity through degree 40.

~~~sh
python3 -B ch39-radiation-degree-two-growth-exponent.py
~~~
