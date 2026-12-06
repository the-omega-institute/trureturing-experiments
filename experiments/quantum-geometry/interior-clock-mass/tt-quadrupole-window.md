# How long do two compact quadrupole drives need to entangle path qubits?

For two stationary point quadrupoles a distance $D$ apart, let $T_*$ be the infimum duration of a common drive window capable of entangling initially independent equal path superpositions. The weak-field vacuum model gives
$$\boxed{\quad 25/11\ \le\ cT_*/D\ \le\ 200/83 \quad}.$$
Every allowed real pair of waveforms produces a separable endpoint through $T=(25/11)D/c$. An explicit pair of axial pulses admits entanglement at $T=(200/83)D/c$. The interval is about 2.273–2.410 light-crossing times. The calculation includes all five trace-free quadrupole components and traces the complete outgoing radiation. The controlled bit at each site switches its branch-dependent quadrupole on or off. These are predictions for that interaction, with no direct material channel. [Earlier time-window estimate](tt-compact-front.md) · [Five-component two-qubit criterion](tt-five-quadrupoles.md)

## Allowing arbitrary different waveforms

Write $s=t/T$, $x=\omega T$, $\ell=D/(cT)$. For a real waveform supported on $0\le s\le1$ define $F(x)=\int_0^1f(s)e^{ixs}ds$ and $I_f=\int_0^\infty x^5|F(x)|^2dx$. Use the energy closure of smooth compactly supported drives extended by zero. For two unit-energy components $f,g$ the complex response in sector $m$ is
$$B_m(f,g)=\int_0^\infty Z_m(\ell x)\,x^5\operatorname{Re}(\bar F G)\,dx.$$
The real part of $B$ is the normalized retarded phase $K$ and its imaginary part is the real radiation covariance $A$ in the same units. The normalized response of the full tensors is a sum across their orthogonal components. The two-qubit partial transpose can become negative at some common drive strength precisely when its modulus exceeds one. Thus an all-waveform bound must control an infinite-dimensional space. A single witness waveform suffices for the opposite direction. [Propagation kernels and endpoint criterion](tt-five-quadrupoles.md)

Put $u=2s-1$. A complete real basis in this energy norm is proportional to $(1-u^2)_+^{5/2} C_n^{(3)}(u)$, where $C_n^{(3)}$ is a Gegenbauer polynomial. To verify completeness, the fractional Laplace polynomial identity in one dimension, with exponent $\alpha=5$, maps each weighted polynomial to a nonzero multiple of the corresponding polynomial in the open interval. A drive energy-orthogonal to the basis therefore has all its ordinary polynomial moments zero. The pairing first holds for smooth compact tests and extends by energy closure; the energy controls the ordinary $L^2$ norm on the compact interval. Polynomial density then gives the zero drive. The basis elements have finite energy by their Bessel transforms and belong to this closure by interior dilation followed by mollification. [Dyda, Kuznetsov and Kwaśnicki, Theorem 3](https://arxiv.org/pdf/1509.08529#page=12)

After removal of the common phase $e^{ix/2}$ the unit-energy Fourier columns $x^{5/2}F_n(x)$ are
$$\phi_n(x)=i^n\sqrt{2p/x}\,J_p(x/2),\qquad p=n+3.$$
Integration against the Gegenbauer weight gives this transform, and $\int_0^\infty J_p(t)^2\,dt/t=1/(2p)$ fixes its normalization. Distinct indices of the same parity are energy-orthogonal. Even and odd columns are pointwise real and imaginary up to their common phase. Their cross terms vanish in $\operatorname{Re}(\bar F G)$ for real drives. This is where reciprocity of the two-source action enters. [Fourier transforms of orthogonal polynomials](https://dlmf.nist.gov/18.17) · [Bessel product integral](https://dlmf.nist.gov/10.22.E57)

For a fixed parity let $D(x)=\sum_{n\ {\rm of\ that\ parity}}|\phi_n(x)|^2$. The pointwise squared Fourier amplitude times $x^5$ of any unit drive in that subspace is at most $D(x)$ by Cauchy–Schwarz on its coefficients. For any offset $r>0$ this yields
$$|B_m(f,g)|\ \le\ r+\int_0^\infty (|Z_m(\ell x)|-r)_+ D(x)\,dx.$$
Indeed the baseline term uses the unit norms, and the excess uses the diagonal bound on each input. The excess vanishes outside a finite frequency interval since each transfer decays. The integral controls the entire space, including all omitted polynomial orders. Across parity and tensor components a final Cauchy–Schwarz inequality on their energy norms gives the largest of the six bounds for two independently shaped tensor drives.

## A rational certificate for every control

Use $\ell=11/25$ and $r=0.15,0.17,0.46$ in sectors $|m|=0,1,2$. The existing outgoing kernel is $Z_m(y)=\tfrac54\sum_{j=0}^4 e^{iy}i^j w_m^{(j)}(1)y^{-j-1}$. The sum of the absolute terms at $x=20$ is below the corresponding $r$ and decreases thereafter. For $0\le x\le20$ multiply the excess by $x^5$ and divide $D$ by $x^5$ before integration. Both factors then have finite limits at zero. In particular $16\ell^{10}x^{10}|Z_m(\ell x)|^2$ is an even polynomial in $\ell x$ with the coefficients already given by the five-component experiment.

The [certificate program](tt_quadrupole_window.py) integrates upper bounds on cells of width $1/200$. For $p=3,\ldots,18$ it encloses $g_p(x)=4^pp!J_p(x/2)/x^p$ with its alternating power series at the midpoint, bounding the remainder after term 22. The normalized Bessel integral gives $|g_p|\le1$ and differentiation gives $g'_p=-xg_{p+1}/[8(p+1)]$. These control the entire cell. At the right endpoint $b$ the majorant for the first omitted density term divided by $x^5$ is $2p b^{2p-6}/(4^pp!)^2$ at $p=19$, and subsequent ratios are at most $b^2/[16p(p+1)]<1$. The resulting geometric tail is included in each parity bound. Arithmetic uses exact fractions or outward-rounded integer endpoints; the printed values round upward. [Bessel integral representation](https://dlmf.nist.gov/10.9)

| Tensor sector | Even bound | Odd bound |
|---|---:|---:|
| Axial, $m=0$ | 0.979959 | 0.268992 |
| Mixed, $\lvert m\rvert=1$ | 0.619839 | 0.252236 |
| Transverse, $\lvert m\rvert=2$ | 0.681998 | 0.537641 |

All bounds are below one. A drive allowed in a shorter common window also fits this longer window by extending it by zero. The no-entanglement conclusion therefore covers every $cT/D\le25/11$, even for unequal amplitudes and changing orientations.

## An axial witness in a longer window

At $\ell=83/200$ choose the same axial drive $f=[4s(1-s)]^{5/2}$ on both sites. Its transform is $60\pi e^{ix/2}J_3(x/2)/x^3$, giving the exact self-energy $I_f=600\pi^2$. Define $R(z)=\int f(t)f(t+z)dt$. In the axial kernel the terms $-12/y^3,-36i/y^4,36/y^5$ times $5e^{iy}/4$ give
$$K=\frac{12R''(\ell)/\ell^3-36R'(\ell)/\ell^4+36R(\ell)/\ell^5}{480\pi}.$$
Here $R''=-\int f'(t)f'(t+\ell)dt$. The time-domain calculation bounds $f,f'$ over 4,096 subintervals of the overlap. Rational square-root enclosures and $223/71<\pi<22/7$ give **$1.001761<K<1.004759$**. Thus $|K+iA|>1$ even without measuring the covariance to select the pulse. For example, at equal emitted numbers $N=0.05$ these bounds already imply $\sin(NK/2)>\sinh(N/2)$. The odd partial-transpose block then has negative determinant for every $|A|\le1$. Interior dilation and smoothing preserve the strict margin by continuity of the energy and time-domain pairings, and can keep the supports inside the original window. [Radiated-number normalization and two-qubit readout](tt-quadrupole-pair.md)

The exact first time inside the interval remains open. In §39.13 the scalar world operator on this independent product input predicts a separable endpoint at all times. The window is a discriminator for an additional two-source equation of motion with a fixed spacetime interpretation. A timing measurement needs calibrated separations, synchronous supports, independent path preparation and limits on other intersite coupling and uncontrolled records. Finite source size, material loss and statistical readout uncertainty enter a physical test separately.
