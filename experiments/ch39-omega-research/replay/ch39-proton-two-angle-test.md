# Testing full threefold phase symmetry from two source angles

Use one charged contact insertion $W$ at zero auxiliary charge-three source. Give each of $n$ additional zero-hopping sites the same charge-three source $\eta=h e^{i\phi}$ with fixed $h>0$. All sites share the same random overlap $r e^{i\theta}$ with fixed $0<r\le1$ and have independent Grassmann variables. Hold the phase probability law $\mu$ fixed while varying sources. At $K_{11}=K_{22}=1$, the charged numerator of the first site is $r P'(r^2)e^{-i\theta}$. Each of the other sites supplies a positive neutral weight
$$
 a+2b\cos(3\theta-\phi),\qquad
 a=P(r^2)+2880h^2(1+3r^2),\qquad b=120hr^3(4+3r^2)>0 .
$$
The partition denominator is positive. Thus vanishing of the charged response is equivalent to vanishing of the integrated numerator. To recover numerical unnormalized readings from ratios, the neutral partition at each setting must also be supplied. [Pinned local source integral](https://github.com/the-omega-institute/trureturing-experiments/blob/a0f8fd7c40cbdfe61622278dca0c807052e64132/experiments/ch39-omega-research/replay/ch39-proton-averaged-spurion.md)

## Exact angular condition

Let $m_j=\int e^{ij\theta}\,d\mu$. At fixed $\phi$, neutral site counts $n=0,\ldots,N$ span all polynomials of degree at most $N$ in $x=\cos(3\theta-\phi)$, since the affine coefficient $2b$ is nonzero. In this span the observable $2T_k(x)$ gives, after dividing out $rP'(r^2)$,
$$
 e^{-ik\phi}m_{3k-1}+e^{ik\phi}m_{-3k-1},\qquad 1\le k\le N.
$$
The zero-copy observable gives $m_{-1}$. The recurrence $T_0=1,T_1=x,T_{k+2}=2xT_{k+1}-T_k$ yields the formula by substituting $x=(v+v^{-1})/2$, $v=e^{i(3\theta-\phi)}$. In the pinned OmegaMath recurrence the coefficient ring here is the complex Laurent polynomials in $v$ and the congruence is equality. The induction compares $2T_k(x)$ with $v^k+v^{-k}$. [OmegaMath recurrence](https://github.com/the-omega-institute/trureturing/blob/d0d78fafcf1e78b137bd64acdaacc5145ef3de62/src/OmegaMath/Harmonic/ChebyshevHecke/Recurrence.lean)

At two fixed angles with difference $\Delta$, the two rows at order $k$ have determinant of magnitude $2|\sin(k\Delta)|$. All charged responses for all site counts vanish exactly when the phase law is invariant under a third-turn rotation, provided $\Delta/\pi$ is irrational. Indeed every pair of moments in the display then vanishes. Together with complex conjugacy they exhaust all indices not divisible by three. Rotation through $2\pi/3$ leaves the remaining coefficients unchanged, and trigonometric polynomials determine a finite measure on the circle.

Conversely if $k\Delta\in\pi\mathbb Z$ for some $k\ge1$, the two rows at that order have a common nonzero null vector. Put a small multiple of this pair into the Fourier moments $m_{3k-1},m_{-3k-1}$ of a uniform density, together with their conjugates. The specified positive and negative frequencies have distinct absolute values. A sufficiently small perturbation keeps the density positive and leaves all other tested pairs zero. This constructs a phase law that breaks threefold rotation yet passes every site count at both angles. The same argument works for a single angle. For $\phi=0,\pi$, the density proportional to $1+\tfrac14(\cos 2\theta-\cos4\theta)$ is an explicit example. With independent phase draws at each site the integrated numerator factorizes and vanishes whenever $m_{-1}=0$, even for a law that breaks the symmetry.

## Precision of angular separation

For a cap $N\ge1$, the two-angle system separates precisely the displayed pairs through $N$ if $\sin(k\Delta)\ne0$ for $1\le k\le N$. Its order-$k$ smallest singular value is $2\sin(\operatorname{dist}(k\Delta,\pi\mathbb Z)/2)$. The minimum of those distances is the smallest pairwise circular distance among $0,\Delta,\ldots,N\Delta$ modulo $\pi$, at most $\pi/(N+1)$ by the sum of the circular gaps. Taking $\Delta=\pi/(N+1)$ attains equality. The largest achievable worst-order singular value is therefore $2\sin(\pi/[2(N+1)])$. This controls inversion of the extracted Chebyshev readings. Errors in raw partition readings also pass through the polynomial change of basis and their normalizers. The threefold symmetry characterized here belongs to the specified shared phase law. Its realization by the primary arc action remains open. [Exact harmonic and resonance replay](ch39-proton-two-angle-test.py)
