# Global phase area for the five simultaneous generation counts

On the full two-clock torus consider the nineteen magnetic eigenvalues at each of the five charges $q=1,2,3,4,6$. A light level satisfies $\lambda|\lambda-c|<9$, where $c$ is the mean of the eighteen positive neutral eigenvalues. Require exactly three light levels at every charge, with the next strictly above the cut. The normalized Haar area of this set, at unit conductance or with any of the specified finite radial corrections at height $\gamma>10000$, is bounded by
$$
 \frac{119736}{16777216}\ \le\ \mu_{\rm cut}\ \le\ \frac{133458}{16777216}.
$$
Consequently the full native gauge fit satisfying the cut occupies at most $0.795472\%$ of the torus. The lower bound $0.713682\%$ concerns the five counts. The [successful phase square](ch39-gauge-coset-clock-cells.md) gives a separate positive lower bound for the coupling fit.

At the unit neutral mean $c=15$ the light part of the spectrum is $[0,a)\cup(b,d)$, with
$$
 a=(15-\sqrt{189})/2,\qquad b=(15+\sqrt{189})/2,\qquad d=(15+\sqrt{261})/2.
$$
On a square of angular half-width $\pi/N$, the magnetic matrix changes in operator norm by at most $\sqrt8\,|q|\pi/N$ from its unit-weight center. The additional radial decrement has norm less than $10^{-12}$ for $\gamma>10000$ and changes $c$ by less than $2\times10^{-12}$. Each of the three roots has derivative of absolute value less than $2$ in this range of $c$. Use the common margin $\varepsilon=\sqrt8\,|q|\pi/N+10^{-10}$.

For a center matrix let $n(x)$ count its eigenvalues below $x$. Evaluating the inertia at the six certified regular points $a\pm\varepsilon,b\pm\varepsilon,d\pm\varepsilon$ bounds the number of light levels throughout the square. The lower bound is $n(a-\varepsilon)+\max(0,n(d-\varepsilon)-n(b+\varepsilon))$. The upper bound is $n(a+\varepsilon)+n(d+\varepsilon)-n(b-\varepsilon)$. The margins put any level at the cut into the possible count and keep it out of the definite count.

To evaluate the counts, place the three clock-column sites last. In the shifted Hermitian matrix the leading $16\times16$ block $D$ is phase independent. Its inertia and inverse are certified once per charge and shifted threshold. The coupling to the three sites is $B=B_0+zB_1+wB_2$, where $z,w$ are the charged clock phases. Completing the square gives the remaining three eigenvalue signs from $C-B^\dagger D^{-1}B$. Its entries are Laurent polynomials in $z,w$. At each cell center the signs of its three leading principal minors are certified by outward-rounded arithmetic, and sign changes starting at $+1$ give its negative inertia.

Begin at $N=32$. Retain a whole square if both count bounds equal three for every charge, remove it if a charge interval excludes three, and split every other square into four. At $N=4096$ the inner cover has 119736 finest-cell units and the outer cover has 133458 of 16777216. Both covers apply uniformly throughout the tail of the zero spectrum. With the critical line established, two-clock Landau–Weyl equidistribution transfers their areas to bounds on the lower and upper natural densities among positive zeros. The rectangular covers have zero-area boundaries, so this transfer does not require any regularity assumption on the unknown exact count-set boundary. [Complete inertia and area replay](ch39-gauge-coset-torus-area.py)
