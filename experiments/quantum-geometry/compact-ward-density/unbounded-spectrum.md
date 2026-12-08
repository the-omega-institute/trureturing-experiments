# Finite-hold overlap without a shared spectral width

At any finite list of \(m\ge1\) sample times, a closed model with at most \(2m\) spectral slots can reproduce the exponential survival amplitude exactly, provided the model class places no common upper bound on the spectral width. At four specific times, an explicit eight-slot spectrum does so and returns to probability one at the next time. The same finite system therefore yields a later measurement that distinguishes it from the exponential reference.

## Matching any finite list of holds

Let \(a>0\) be the amplitude decay rate and let \(t_1,\ldots,t_m\) be the sample times. The exponential reference amplitude at nonnegative times is \(e^{-at}\). Use its even extension \(e^{-a|t|}\) for signed times because a symmetric finite spectrum has a real even survival amplitude. Remove zero holds, which have amplitude one, and keep one representative of each distinct positive \(|t_j|\). Write the resulting list as \(s_1,\ldots,s_n\), \(n\le m\). If \(n=0\), a single slot at frequency zero suffices. Otherwise define the bounded continuous curve
\[
\gamma(\omega)=(\cos(\omega s_1),\ldots,\cos(\omega s_n)),\qquad \omega\ge0.
\]

The symmetric density \(a/[\pi(a^2+\omega^2)]\) on the whole real line has characteristic function \(e^{-a|t|}\). For \(t\ge0\), integrate \(a e^{itz}/[\pi(a^2+z^2)]\) around an upper semicircle of radius \(R>a\). Its arc integral tends to zero, since \(|e^{itz}|\le1\) on this arc and \(|a^2+z^2|\ge R^2-a^2\). The sole interior pole \(ia\) has residue \(e^{-at}/(2\pi i)\), giving the stated integral. Symmetry gives the result at negative times. Folding the density to the nonnegative axis therefore gives the expectation
\[
m_*=(e^{-as_1},\ldots,e^{-as_n})
=\int_0^\infty \gamma(\omega)\frac{2a}{\pi(a^2+\omega^2)}\,d\omega .
\]

### Convex hull membership

Let \(C=\{\gamma(\omega):\omega\ge0\}\) and \(K=\overline{\operatorname{conv} C}\). Approximate the integral by convex combinations of curve points. On a compact interval, partition the frequencies finely enough that \(\gamma\) varies by an arbitrarily small amount within each bin, and give the selected point its bin's probability. Assign the remaining tail probability to \(\gamma(0)\); the error from this assignment tends to zero because the integrand is bounded. Thus \(m_*\in K\).

The expectation is in the relative interior of \(K\), meaning the interior in its affine span. To see this, work in that affine span. If \(m_*\) is a boundary point and the affine dimension is positive, choose exterior points converging to \(m_*\) and take a nearest point in \(K\) to each exterior point. Such nearest points exist by compactness and converge to \(m_*\). The unit vectors from the nearest points to the exterior points have a convergent subsequence with limit \(v\) of norm one. For each exterior point \(x\) and its nearest point \(z\), the derivative of \(\|x-z-h(y-z)\|^2\) at \(h=0\) is nonnegative for \(y\in K\), since the segment from \(z\) to \(y\) stays in \(K\). Passing to the limit gives \(v\cdot(y-m_*)\le0\) on \(K\). This inequality is strict at some curve point because the curve spans the affine space and \(v\) lies in its direction space. By continuity the inequality is strict on a relatively open interval of nonnegative frequencies, which the folded density gives positive mass. Integrating contradicts the defining expectation. In affine dimension zero, relative interior membership is automatic.

For positive affine dimension \(d\), take a small \(d\)-simplex inside \(K\) whose relative interior contains \(m_*\). For example, use a basis \(e_1,\ldots,e_d\) of the direction space and vertices \(m_*+\epsilon e_i\) together with \(m_*-\epsilon\sum_i e_i\) for sufficiently small \(\epsilon>0\). Replace each vertex by a nearby point of \(\operatorname{conv} C\), using density in \(K\). Affine independence and the positivity of the barycentric coordinates of \(m_*\) persist by continuity of the solution of the barycentric linear system. This puts \(m_*\) in \(\operatorname{conv} C\) itself, represented by finitely many actual curve points. In dimension zero any curve point already equals \(m_*\).

### Reducing the number of frequencies

Suppose a finite convex representation uses affinely dependent vertices \(v_i\) with positive weights \(w_i\). Choose a nonzero affine dependence \(\sum_i c_i v_i=0\), \(\sum_i c_i=0\). Replace \(w_i\) by \(w_i-\theta c_i\) with \(\theta=\min_{c_i>0}w_i/c_i\). The weights remain nonnegative and sum to one, the target stays fixed, and at least one vertex can be discarded. Iteration reduces the count to at most \(d+1\).

If it still uses \(d+1\) affinely independent curve points with positive weights and \(d\ge1\), continuously move the first point from \(\gamma(\omega_1)\) to \(\gamma(\omega_2)\) by varying its argument linearly from \(\omega_1\) to \(\omega_2\). Keep the other vertices fixed. The condition that the simplex is affinely independent with positive barycentric coordinates of \(m_*\) is open along the path. Follow its initial interval to the first exit, which occurs by the endpoint where two vertices coincide. The weight vectors before exit lie in the compact probability simplex, so a subsequential limit gives a representation by the vertices at exit. Either some weight vanishes or the vertices are affinely dependent, since positive weights and independence would extend the interval. Discard a zero weight or apply the affine-dependence reduction once more. This leaves at most \(d\) points of \(C\), with finite frequencies. The argument is the path-connected case of the Fenchel–Eggleston improvement of Carathéodory's theorem. [Eggleston, Convexity](https://www.cambridge.org/core/books/convexity/307ECEFE21BF85D9AC1FF99019507087)

Write the resulting representation as \(\sum_{\ell=1}^{k}p_\ell\gamma(\omega_\ell)\), with \(k\le d\le n\) when \(d>0\). For each \(\omega_\ell>0\), use frequencies \(\pm\omega_\ell\) each with weight \(p_\ell/2\), and merge the weights of any zero frequencies into a single slot. The survival amplitude is \(\sum_\ell p_\ell\cos(\omega_\ell t)\), so it agrees with \(e^{-a|t|}\) at every original hold. The number of slots is at most \(2d\le 2m\), with one slot in the zero-dimensional case. These weights define an actual normalized state, with coefficients equal to their square roots in the eigenbasis of a diagonal Hamiltonian. A common shift of the Hamiltonian frequencies changes the amplitude by a phase and preserves survival probabilities.

## Exact overlap with a common readout

The constructed closed model and the exponential reference have the same probabilities \(e^{-2a|t_j|}\) at the chosen holds. A common affine loss readout \(Q=b+g(1-P)\) gives identical observed Bernoulli means for every legal common offset \(b\ge0\) and gain \(g\ge0\) with \(b+g\le1\). With independent repetitions, the entire observation law at these settings agrees. In particular, a test at these holds has the same acceptance probability in the two models.

The time list may be selected as a function of the reference rate, or of other fixed inputs to a proposed test. After those inputs and the time list are fixed, the construction produces a finite spectrum for that list. It uses a shared list of actual times in both models. A deterministic adaptive test of bounded depth with binary outcomes has a finite tree of possible hold times. Applying the construction to the union of those times gives the same transcript law, with the slot bound determined by the size of the union. Continuous time jitter or an independently randomized continuum of settings falls outside this finite-list statement.

The constructed spectrum has finite width. Its width is specific to the time list and the construction gives no shared width calibration across the model class. A common upper bound on spectral width is an input to the earlier four-hold certificates. A finite spectrum also cannot follow \(e^{-2at}\) on a nonempty open positive-time interval when \(a>0\). Its survival probability is the restriction of an entire even finite cosine sum, so equality on the interval would continue to zero with derivative \(-2a\), whereas the derivative of the even probability at zero is zero. [Four-hold spectral certificate](four-hold-survival.md)

## An explicit eight-slot overlap

In dimensionless time take \(r=1/2\), \(a=-\log r\), and eight frequencies \(\theta_k=k\pi/4\) for \(k=0,\ldots,7\). Choose weights
\[
w_k=\frac{1+2r^7\cos\theta_k+2r^6\cos(2\theta_k)
             +2r^5\cos(3\theta_k)+r^4\cos(4\theta_k)}{8}.
\]
Each weight is at least \([1-2r^7-2r^6-2r^5-r^4]/8=53/512>0\). Define the real even array on residues modulo eight by
\[
c_0=1,\quad c_1=c_7=r^7,\quad c_2=c_6=r^6,\quad
c_3=c_5=r^5,\quad c_4=r^4 .
\]
Then \(w_k=8^{-1}\sum_{\ell=0}^7c_\ell e^{i\ell\theta_k}\). The finite geometric sum gives \(8^{-1}\sum_k e^{i(\ell-j)\theta_k}=1\) when \(\ell=j\bmod8\), and zero otherwise. Thus the eight weights sum to one and the closed amplitude at every integer \(j\) is \(c_{j\bmod8}\). Replacing \(\theta_k\) by its representative in \([-\pi,\pi)\) leaves each integer-time amplitude unchanged.

| Hold \(j\) | Closed and exponential amplitude | Closed and exponential probability |
| --- | --- | --- |
| 4 | \(1/16\) | \(1/256\) |
| 5 | \(1/32\) | \(1/1024\) |
| 6 | \(1/64\) | \(1/4096\) |
| 7 | \(1/128\) | \(1/16384\) |

At hold \(8\), the closed probability is one and the exponential probability is \(1/65536\), a gap of \(65535/65536\). A common nonzero readout gain scales the gap by \(g\).

## Replay

Run **`python3 ch39-unbounded-spectrum.py`** from this directory. The program represents each real term as a pair of rational coefficients in \(\mathbb Q(\sqrt2)\). It checks normalization and the strict lower bound on all eight weights, verifies the real and imaginary parts of every integer-time amplitude from zero through eight, and confirms the four matching probabilities and the exact return gap. It also verifies the equality of the integer-time amplitudes for the centered spectrum.
