# Seven or eight absolute readings for a repeated rotation in four dimensions

Let a unit vector $v$ evolve under repeated application of $g\in SO(4)$. Write $h_j=\langle v,g^jv\rangle$. The measured projective data are $|h_1|,|h_2|,\ldots$ and the normalization is $h_0=1$. Eight such readings determine the full sequence of absolute overlaps for every initial state. Two explicit rotations and initial states agree through lag six and disagree at lag seven. These bounds leave the universal sufficiency of seven readings open.

## Eight measurements suffice

An orthogonal decomposition into two oriented rotation planes gives
$h_n=w\cos(n\alpha)+(1-w)\cos(n\beta)$ where $w$ is the squared norm of the projection of $v$ onto the first plane. This includes rotations through zero and $\pi$, repeated angles and $w\in\{0,1\}$. Conversely, every pair of angles and every $0\le w\le1$ is realized by the corresponding block rotation and $v=(\sqrt{w},0,\sqrt{1-w},0)$.

Put $u=1-w$. The product-to-sum identities express $h_n^2$ as the $n$th Chebyshev moment of a positive atomic measure. At $1$, $\cos(2\alpha)$, $\cos(2\beta)$, $\cos(\alpha+\beta)$ and $\cos(\alpha-\beta)$ put the respective masses
$(w^2+u^2)/2$, $w^2/2$, $u^2/2$, $wu$ and $wu$. Add masses at coincident nodes. Since $T_n(\cos\theta)=\cos(n\theta)$, integrating $T_n$ gives $h_n^2$.

Two models have at most nine distinct nodes between them because both measures contain $1$. If their first eight absolute readings coincide, the difference of the measures annihilates $T_0,\ldots,T_8$, including the known normalization. These span all polynomials of degree at most eight. At any one of the distinct nodes, the Lagrange cardinal polynomial has degree at most eight, value one there and value zero at the others. Its integral against the difference gives zero mass at that node. Thus the two measures agree and so do the absolute readings at every lag.

## Six measurements can agree

For signed data $p=h_1$, $q=h_2$, $r=h_3$ with $D=1+q-2p^2>0$, the characteristic polynomial of the two rotation planes is
$X^4-tX^3+mX^2-tX+1$, where $t=(r+p-2pq)/D$ and $m=2(tp-q)$. The second equality follows by evaluating the recurrence at lag zero with $h_{-j}=h_j$, the first by evaluating it at lag one. This gives
$h_{n+4}=t(h_{n+3}+h_{n+1})-mh_{n+2}-h_n$.
Recover the two plane cosines as the roots $x<y$ of $X^2-(t/2)X+(m-2)/4$. When $-1<x<p<y<1$, the choice $w=(y-p)/(y-x)$ realizes the first two values $h_0=1$ and $h_1=p$. The polynomial relation at lags zero and one forces $h_2=q$ and $h_3=r$.

Take the unique real root $z\in(0.076571038,0.076571046)$ of

$$
82944z^7-414720z^6+714688z^5-483808z^4+120828z^3-12208z^2+407z+1=0 .
$$

Take $p=\sqrt z$. Obtain $q$ by evaluating the polynomial with descending coefficients

~~~text
-77000470718976, 375029756580096, -615234210207968,
371036689265408, -66700638464182, 4344750719457, -122637559003
~~~

at $z$ and dividing by $92101432012$. Choose the two third readings

$$
r_\pm=\pm\sqrt{4p^2q-3p^2-2q^3-2q^2+q+1}.
$$

For both signs $D>0$ and $-1<x<p<y<1$. After substituting $r_-=-r_+$ the exact polynomial remainders for $h_4^++h_4^-$, $h_5^+-h_5^-$ and $h_6^++h_6^-$ vanish. The symbolic check clears nonzero denominators, divides the odd residual by $r_+$, substitutes its square, and reduces modulo the displayed polynomial. Certified interval arithmetic gives $0.060<|h_7^+|<0.061$ and $0.676<|h_7^-|<0.677$. Both models realize six identical absolute readings, with different seventh readings.

## Verification

The Python certificate uses SymPy 1.14.0 for polynomial identities, real-root counting and isolation, and python-flint 0.9.0 for certified real balls at 256-bit precision. It checks both plane pairs, positive weights and the seventh-lag inequalities. [Executable certificate](projective-moment-bound.py)

The strict OmegaMath roots `Omega.SquaredOrbitLags.square_polarization` and `Omega.SquaredOrbitLags.fourth_collision_residual` give the integer polarization and the division-free fourth-lag identity used above. With Lean 4.35.0 and the pinned strict library, both roots replay in a fresh kernel with 173 transitive declarations and zero axioms. The real plane decomposition, finite-measure argument and algebraic counterexample are justified above. [Integer identities](OmegaSquaredOrbitLags.lean) · [Hosted replay driver](ReplaySquaredOrbitLags.lean) · [Library pin](https://github.com/the-omega-institute/trureturing/tree/3c2b40898227cb21e1bb59aaa3060dec83c488d8) · [Replay paths](arbitrary-starting-ray-counts.md)
