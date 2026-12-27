# Turning the central chair about its notch diagonal

This note supports the paragraphs "Looking along the notch diagonal (MODEL / ARGUED)" in Section 30.9.3 of *Geometric Intuition for Quantum Computing*. The chair is the plain carrier without relief, with uniform density.

## 1. The seat

The central chair is $[1,3]^3\setminus(2,3]^3$. The seven outer chairs fill the other seven octants of $[0,4]^3$, each with its notch turned inwards. Together they form the doubled chair. Each outer chair shares three unit panels with the central one, 21 in all.

Let the central chair turn by the angle $\theta$ about the line through $(2,2,2)$ with direction $(1,1,1)$.

**Claim 1.** After a turn by $60^\circ$ the mass of every line parallel to the axis is unchanged, the area of coplanar contact with the outer chairs is zero, and the central chair overlaps an outer chair in volume.

*Proof.* *Mass.* Project along the axis. The projected density is the density of the side-2 cube minus that of the unit notch cube. The centres of both cubes lie on the axis, and each cube is symmetric about its centre. So both projections are symmetric under the half turn. The chair is invariant under cyclic permutation of the coordinates, a turn by $120^\circ$. Hence the projection is invariant under $180^\circ$ and $120^\circ$, and so under $60^\circ$.

*Contact.* Two planar faces can share positive area only if their normals are parallel. The turn by $60^\circ$ sends $(1,0,0)$ to $(2/3,2/3,-1/3)$ and the other two axes to cyclic shifts of this vector. No image is parallel to a coordinate axis.

*Overlap.* Relative to $(2,2,2)$ the point $(-\frac34,-\frac34,\frac34)$ is interior to the central chair. It moves to the absolute position $(\frac94,\frac34,\frac94)$. This point is interior to the cell with lower corner $(2,0,2)$ of an outer chair. $\square$

## 2. The moments

Use coordinates with origin at the centroid, $t=x+y+z$ and $w=x+\omega y+\omega^2z$ with $\omega=e^{2\pi i/3}$. In the frame where the notch cube is $[1,2]^3$ and the big cube is $[0,2]^3$, the centroid is $\frac{13}{14}(1,1,1)$. A right-handed turn by $\theta$ about $(1,1,1)$ keeps $t$ and multiplies $w$ by $e^{i\theta}$. For the turn by $120^\circ$ this is the cyclic shift $(x,y,z)\mapsto(z,x,y)$, under which $w$ becomes $\omega w$. So a turn multiplies the mean $\mathbb E[t^aw^b\bar w^c]$ by $e^{i(b-c)\theta}$. The monomials $t^aw^b\bar w^c$ of a given degree span the polynomials of that degree.

**Claim 2.** Every moment of degree at most 3 is independent of $\theta$. In degree 4, $\mathbb E[tw^3]=-\frac{127}{280}e^{3i\theta}$. If only the projected mass is kept ($a=0$), every moment of degree at most 5 is independent of $\theta$, and in degree 6, $\mathbb E[w^6]=\frac{73}{84}e^{6i\theta}$.

*Proof.* The program integrates the polynomials exactly over the two cubes and subtracts. All 14 moments with $a+b+c\le3$, $b\ne c$ vanish. So do all 18 moments with $a=0$, $b+c\le5$, $b\ne c$. The two values at $\theta=0$ are $-127/280$ and $73/84$. $\square$

The vanishing also follows from the symmetry. The $120^\circ$ symmetry kills all moments with $b-c$ outside $3\mathbb Z$. The half turn of the projection kills odd $b-c$ when $a=0$. In degree 3 the only remaining angular moment is $w^3$ with its conjugate, which has $a=0$ and is odd.

## 3. The two waist routes

The terminal spins of the one-turn and two-turn routes have the numerators $745+144i$ and $756+65i$ of common squared norm $575761$. Their quotient is $(180+19i)/181$. Quaternion conjugation turns a vector by twice the argument, so the two terminal positions differ by the turn $\delta=2\arctan(19/180)$. A turn about the common normal does not change the component of the pointer along the normal. If the two-turn route is adjusted to the seat, the one-turn route is off by $\delta$. As $0<6\delta<\pi$, both normalized moments $e^{3i\theta}$ and $e^{6i\theta}$ then differ between the routes.

**Claim 3.** Let both routes share the added angle $\beta=\gamma\log2+\beta_0$, where $\gamma$ runs through the ordinates in $(0,T]$ with multiplicity and $\beta_0$ is fixed. Read the sign of the real part of $e^{ik(\beta+\theta)}$ with $k=3$ or $k=6$. As $T\to\infty$ the two routes show opposite signs with limiting frequency $k\delta/\pi$. For each single route both signs have limiting frequency $\frac12$.

*Proof.* By the classical Riemann hypothesis (frozen as `D5/S3/Zeros/GRH.riemannHypothesis`), $2^{\rho-1/2}=e^{i\gamma\log2}$. The frozen estimate `D5/S3/Weil/ZetaExplicit/LandauUniformCutoff.actual_cutoff_landau_envelope` gives, for each fixed integer $m\ne0$, $\sum_{0<\gamma\le T}e^{im\gamma\log2}=O_m(T)$. The number of ordinates is $N(T)\sim T\log T/(2\pi)$. So all non-zero Fourier coefficients of the empirical phases tend to 0, and by Weyl's criterion the phases $\beta$ become uniform on the circle. The positive signs form half circles in the variable $k\beta$, shifted by $k\delta$ between the routes. Since $k\delta<\pi$, their symmetric difference has length $2k\delta$ out of $2\pi$. The boundaries have measure zero. $\square$

The limits are $3\delta/\pi=0.20085\ldots$ and $6\delta/\pi=0.40170\ldots$.

## 4. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/chair-yaw-moments.py` counts cells and panels, integrates the moments exactly, turns the witness point and encloses $\delta$.

First posted as a discussion comment on the book repository.
