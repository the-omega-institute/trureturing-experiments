# A certified secant maximum at two prescribed Bloch radii

Run the exact replay from the experiments repository root.

~~~sh
python3 -I -B experiments/quantum-geometry/fixed-pinching-lorentz-covariance/ch39-unequal-radius-maximizer.py
~~~

The replay uses standard-library rational arithmetic and the landed
ordered-filter implementation for actual matrix congruences and trace
normalization. It emits the rational witness, its two positive traces,
the four azimuth cases and the Bernstein cover counts.
[Accepted ordered-filter replay](ordered-quaternion-bloch.md) · [Experiment #3155](https://github.com/the-omega-institute/trureturing-experiments/pull/3155)

## Physical map and azimuth

Let \(e,j\in\mathbb R^3\) be orthogonal unit vectors. Take \(0\le a,b<1\)
and \(0\le B<A\le1\), and constrain \(\|x\|=A\), \(\|y\|=B\). In the
Pauli chart write \(G=(I+aS(e))(I+bS(e))\) with the right factor acting
first and \(B(1,x)=(I+S(x))/2\). Set
\[
t=\frac{a+b}{1+ab},\quad k=\frac{2t}{1+t^2},\quad
h=\frac{1-t^2}{1+t^2}.
\]
Here \(0\le k<1\), \(h>0\) and \(h^2=1-k^2\). For
\(x=ze+u\), \(y=we+v\) with \(u,v\perp e\), write
\(d=1+kz\ge1-kA>0\) and \(d'=1+kw\ge1-kB>0\).
The aligned product is \(G=(1+ab)(I+tS(e))\). Its actual success trace
at \(x\) is \((1+ab)^2(1+t^2)d\). Dividing the congruence by this trace
gives the Bloch readout \(f(x)=((z+k)e+hu)/d\). In particular,
\[
f(x)-f(y)=\frac{h^2(z-w)}{dd'}e+h\left(\frac{u}{d}-\frac{v}{d'}\right).
\]

The identity \(1-f(x)\cdot f(y)=h^2(1-x\cdot y)/(dd')\), applied to
\((x,y),(x,x),(y,y)\), gives
\[
Q=\frac{\|f(x)-f(y)\|^2}{\Delta}
=\frac{h^2}{dd'}+\frac{K}{\Delta},\qquad
K=\frac{h^2(d'-d)((1-B^2)d-(1-A^2)d')}{(dd')^2},
\]
where \(r=\|u\|\), \(s=\|v\|\) and
\(\Delta=(z-w)^2+r^2+s^2-2rs\eta\ge(A-B)^2>0\).
When \(rs>0\), \(\eta\) is the cosine of the relative azimuth and
\(\partial Q/\partial\eta=2rsK/\Delta^2\).

| Premise | Maximizing relative cosine |
| --- | --- |
| \(rs>0,\ K>0\) | \(+1\) |
| \(rs>0,\ K<0\) | \(-1\) |
| \(rs>0,\ K=0\) | Every cosine |
| \(rs=0\) | The quotient is independent of the transverse direction |

The endpoint pairs \(u=rj,\ v=\pm sj\) realize the two choices at every
height. The product of the two meridian circles is compact, and the
chord denominator has the positive lower bound above. Thus the squared
maximum is attained and equals the squared optimum over the product of
spheres. The reduction includes \(B=0\), \(A=1\) and \(a=b=0\).

## Exact fixture

Use \((a,b,A,B)=(1/4,2/7,1/2,3/10)\) and hence
\((t,k,h)=(1/2,4/5,3/5)\). For \(p\in[0,1]\), \(q\in[-1,1]\) and
\(\sigma,\tau\in\{-1,1\}\), set \(S=1+p^2,\ T=1+q^2\),
\(X=\sigma(p^2-1),\ Y=\tau(q^2-1)\). The signed meridian coordinates
are \(z=X/(2S),\ u=(p/S)j,\ w=3Y/(10T),\ v=(3q/(5T))j\). These four
rectangles cover the two circles up to simultaneous transverse
reflection, with \(\sigma=\tau=+1\) selecting the southern hemispheres.

Put \(D=5S+2X,\ E=25T+6Y,\ L=5XT-3YS,\ J=10pT-6qS,\ W=pE-3qD\).
The input chord components are \(L/(10ST),J/(10ST)\), and the output
components are \(9L/(2DE),3W/(DE)\). The replay verifies the cleared
polynomial identities and checks the chart evaluations against the
matrix readout. The quotient is
\[
\frac{N}{M}=\frac{225S^2T^2(9L^2+4W^2)}{D^2E^2(L^2+J^2)}.
\]
Here \(D=5Sd\), \(E=25Td'\) are positive and the chord floor gives \(M>0\)
throughout the rectangles.

Let \(\ell_-=0.781737537917523\) and \(\ell_+=0.781737537917524\), read as
exact decimal rationals. Strict positivity of every Bernstein coefficient
on a subrectangle implies strict positivity of its polynomial
throughout that subrectangle. Exact midpoint de Casteljau subdivision
certifies \(\ell_+M-N>0\) on all four closed rectangles and
\(\ell_-M-N>0\) outside the open southern-chart box
\[
(0.2744756,0.2744759)\times(0.0938034,0.0938038).
\]
The chart point \((274475759/10^9,\ 93803551/10^9)\) gives an admissible
rational pair whose matrix-read squared secant exceeds \(\ell_-\).
Consequently the attained squared maximum is strictly between
\(\ell_-\) and \(\ell_+\), and every maximizing meridian chart point
is in the open box.

For \(H_\ell=N-\ell M\), the Bernstein tests give
\(H_{\ell,pp}<-300000,\ H_{\ell,qq}<-90000,\ |H_{\ell,pq}|<140000\)
on the box at both endpoint values of \(\ell\) and hence throughout
their interval by affinity. The Hessian is negative definite since
\(300000\cdot90000>140000^2\). At the optimum value \(H_\ell\le0\)
on the box, so strict concavity gives a unique zero there. The maximizer
is interior and hence stationary. Conversely an interior stationary
zero is the maximum of \(H_\ell\) on the box, so its \(\ell\) is the
maximum quotient there. This characterizes the maximizing chart point
and value by \(H_\ell=\partial_pH_\ell=\partial_qH_\ell=0\).

The box has \(rs>0\), \(z<w\) and \((1-A^2)d'<(1-B^2)d\), so \(K>0\).
Every maximizing pair has a common transverse direction, with the
remaining freedom a common rotation about \(e\).

## Comparison with the accepted mixed-radii replay

The two #3155 values at these filters and radii are \(225/361\) for
the southern axial pair and \(494551893501/634591513765\) for the tilted
pair at chart point \((1/4,1/12)\). Both are below \(\ell_-\). The
equal-radius squared constants \(h^2/(1-kR)^2\) at \(R=B\) and \(R=A\)
are \(225/361\) and \(1\), respectively. The certified mixed-radii
maximum exceeds the former and lies strictly below the latter.
The R148 uniform mixed-radii bound specializes to \(525/361\).
The #3155 moving-radius family has \(A=1,\ B=k\) and unsquared secant
\(1/(1-k)\). Its inner radius varies with the filters.
[Accepted mixed-radii replay](ordered-quaternion-bloch.md#aligned-input-sensitivity)
