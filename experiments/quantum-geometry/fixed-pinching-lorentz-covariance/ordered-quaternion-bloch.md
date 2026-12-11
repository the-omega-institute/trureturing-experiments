# Ordered quaternion filters on the closed Bloch ball

Run the [exact replay](ch39-quaternion-bloch-noncentral.py) from the repository root.

~~~sh
python3 -I -B experiments/quantum-geometry/fixed-pinching-lorentz-covariance/ch39-quaternion-bloch-noncentral.py
~~~

The replay uses the Python standard library. It compares exact complex matrix congruences with a separate Hamilton-quaternion calculation and emits rational strings. The physical output is JSON `null` when the ordered trace is zero.

## Premises and orientation

Take real Hamilton quaternions \(w_1,w_2\) with \(ij=k\) and \(w_1.\mathrm{re}=w_2.\mathrm{re}=0\). Write \(\operatorname{xyz}(q)=(q_i,q_j,q_k)\), \(p(x)=(0,x_0,x_1,x_2)\), and \(S(v)=v_X X+v_Y Y+v_Z Z\), with \(Y_{01}=-\mathrm i\). Put \(B(t,v)=(tI+S(v))/2\), \(F(w)=I+S(\operatorname{xyz}(w))\), and \(Q(a,v)=aI-\mathrm i S(v)\). The source spinor basis is \((-j,1)\), with complex multiplication by right \(+k\) and filter axis \(-k\). In \(G=F(w_1)F(w_2)\), \(w_2\) acts first. [Source task #43239](https://github.com/the-omega-institute/trureturing/issues/43239) · [Book orientation correction #8477](https://github.com/the-omega-institute/trureturing-books/issues/8477#issuecomment-7611710137)

Assume also \(c=1-w_1w_2\ne0\), \(x\in\mathbb R^3\) with \(\|x\|\le1\), and \(T_G(x)=\operatorname{Re}\operatorname{tr}(GB(1,x)G^\dagger)>0\). Define
\[
\delta=\operatorname{normSq}(c),\qquad m=(w_1+w_2)c^{-1},\qquad
u=\operatorname{xyz}(m),\qquad z=\operatorname{xyz}(c\,p(x)c^{-1}).
\]
The rotation precedes the outgoing filter. The incoming parameter \(c^{-1}(w_1+w_2)\) belongs to the filter-before-rotation factorization.

## Calculation and trace guard

The Pauli identity \(S(a)S(b)=(a\cdot b)I+\mathrm iS(a\times b)\) makes \(Q\) multiplicative and gives \(Q(\bar q)=Q(q)^\dagger\). For \(a=\operatorname{xyz}(w_1)\), \(b=\operatorname{xyz}(w_2)\), the real part of \(m\) is \(-(a+b)\cdot(a\times b)/\delta=0\). Expanding \(F(w_1)F(w_2)\) gives \(Q(c)+\mathrm i Q(w_1+w_2)=F(m)Q(c)\). Thus \(Q(c)B(1,x)Q(c)^\dagger=\delta B(1,z)\), and \(\|z\|=\|x\|\).

Expanding the remaining congruence by \(F(m)\) yields
\[
\begin{aligned}
D&=1+\|u\|^2+2u\cdot z,\\
N&=(1-\|u\|^2)z+2(1+u\cdot z)u,\\
GB(1,x)G^\dagger&=\delta B(D,N),\qquad T_G(x)=\delta D.
\end{aligned}
\]
The raw identities use purity and \(c\ne0\) and hold for arbitrary \(x\). On the closed ball the input and congruence are positive semidefinite. When \(T_G(x)>0\), division by the trace gives \(B(1,N/D)\), with Bloch readout \(N/D\). If the first congruence has trace \(T_2\), then \(T_G(x)>0\) implies \(T_2>0\). Normalizing at each step gives the same output since the second trace after the first normalization is \(T_G(x)/T_2\).

On the ball, \(D=\|u+z\|^2+1-\|z\|^2\). It vanishes exactly when \(\|x\|=\|u\|=1\) and \(z=-u\). Every interior input therefore has positive trace under purity and \(c\ne0\). At the center, \(z=0\) and \(N/D=2u/(1+\|u\|^2)\).

## Exact witnesses

Take \(w_1=i/2\), \(w_2=j/2\), \(x_+=(1/2,0,1/3)\). The squared norm of \(x_+\) is \(13/36\), \(c=1-k/4\), and \(\delta=17/16\). The outgoing \(m\) is \((10i+6j)/17\) and the incoming parameter is \((6i+10j)/17\). The ordered rotated vector is \((15/34,-4/17,1/3)\).

| Readout | Input | Trace of its congruence | Its denominator | Raw \(Z\) | Normalized \(Z\) |
| --- | --- | ---: | ---: | ---: | ---: |
| Ordered | \(x_+\) | \(31/16\) | \(31/17\) | \(3/16\) | \(3/31\) |
| Reversed | \(x_+\) | \(35/16\) | \(35/17\) | \(3/16\) | \(3/35\) |
| Ordered | \(x_-=(1/2,0,-1/3)\) | \(31/16\) | \(31/17\) | \(-3/16\) | \(-3/31\) |

For the reversal test, replace only the readout by the reversed product. The premise still uses the ordered trace \(31/16>0\), and the right-hand side still uses the ordered \(c,m,z,D,N\). The different coordinate \(Z\) rejects that readout. The \(x_-\) row exhibits state dependence at fixed filters. Substituting the center denominator \(25/17\) at \(x_+\) would instead give \(3/25\) in coordinate \(Z\).

Take \(w_1=i\), \(w_2=j/2\), and \(x_b=(-3/5,-4/5,0)\). Their products are \(w_1w_2=k/2\) and \(w_2w_1=-k/2\). The rank-one input satisfies \(\|x_b\|^2=1\), \(c=1-k/2\), \(\delta=5/4\), \(m=i\), and \(z=(-1,0,0)\). The first congruence is
\[
F(w_2) B(1,x_b) F(w_2)^\dagger
=\frac9{40}\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
\]
Its trace is \(9/20\), and its normalized Bloch vector is \((-1,0,0)\). The all-ones matrix \(F(w_1)\) annihilates this state, giving \(D=0\), \(N=0\), and a zero ordered congruence. The ordered center has trace \(5/2\), the ordered antipode \(-x_b\) has trace \(5\), and reversing the filters at \(x_b\) gives trace \(1\). The zero congruence admits no trace-one normalization. With Lean's totalized \(0^{-1}=0\), both vector terms at this boundary are zero, so this input witnesses the physical trace guard.

For a separate coefficient control, \(w_1=2i\), \(w_2=-i/2\), \(x=x_+\) give \(c=0\) and \(T_G(x)=9/4\). The trace and coefficient guards are independent. All listed traces use the displayed, unscaled filter matrices.

## Sharp trace margin for strict filters

For a pure imaginary pair with squared norms less than one, write
\(d_i=1-\|w_i\|^2\) and \(T=\operatorname{Re}\operatorname{tr}(G\rho G^\dagger)\).
On the closed Bloch ball, the Lean trace-margin candidate proves
\(T>(d_1d_2)^2/16>0\). The constant \(1/16\) is the greatest uniform
constant in this inequality. [Lean #43290](https://github.com/the-omega-institute/trureturing/pull/43290)

In the Pauli chart take \(w_1=w_2=(1-1/n)k\), \(n\ge2\), and the pure
input \(x=-e_z\). The ordered diagonal matrices give \(T=1/n^4\) and
\[
 \frac{T}{(d_1d_2)^2}=\left(\frac n{2n-1}\right)^4
 \downarrow \frac1{16}.
\]
The same limit holds along interior inputs. If
\(z=-1+n^{-5}\), the trace gains
\(\frac{1+z}{2}((2-1/n)^4-n^{-4})\) above the boundary trace.
Its ratio to \((d_1d_2)^2\) tends to zero. Transverse components
\((n^{-5}/3,2n^{-5}/3)\) still lie inside the ball and leave the trace
unchanged for the diagonal pair.

At \(x=-e_z\), the two pairs \((k,k/2)\) and \((k/2,k)\) give zero trace
and a zero deficit product. The antipodal input gives trace \(9\)
for either order.

The optional sweep checks the actual congruence and exact Hamilton
calculation on 37 rational inputs, including strict filter sequences
and both boundary controls.

~~~sh
python3 -I -B experiments/quantum-geometry/fixed-pinching-lorentz-covariance/ch39-quaternion-bloch-noncentral.py --trace-margin-sweep
~~~

## Aligned input sensitivity

~~~sh
python3 -I -B experiments/quantum-geometry/fixed-pinching-lorentz-covariance/ch39-quaternion-bloch-noncentral.py --aligned-sensitivity-witness
~~~

Take \(w_1=ak,\ w_2=bk\) with \(0\le a,b<1\), and write
\(\lambda_\pm=(1\pm a)(1\pm b)\),
\(P=(1-a^2)(1-b^2)=\lambda_+\lambda_-\),
\(\kappa=(\lambda_+^2-\lambda_-^2)/(\lambda_+^2+\lambda_-^2)\), and
\(h=2P/(\lambda_+^2+\lambda_-^2)\). The normalized Bloch output at
\(x=(p,z)\) is \(f(x)=(hp,z+\kappa)/(1+\kappa z)\). The replay measures
\(\|f(x)-f(y)\|_2^2/\|x-y\|_2^2\) using the normalized matrix readout.

For \((a,b)=(1/4,2/7)\) and radii \((1/2,3/10)\), the southern axial pair
gives \(225/361\). The pair \((4/17,0,-15/34),(36/725,0,-429/1450)\) at
the same radii gives \(494551893501/634591513765\), which is greater.
For \(\kappa>0\), the pair \((-e_z,-\kappa e_z)\) gives the unsquared
secant \(1/(1-\kappa)\), with \(P^2/(1-\kappa)=(P^2+\lambda_+^4)/2\).
