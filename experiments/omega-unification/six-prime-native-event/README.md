# Orthogonal-triple probabilities for twelve native frames

This note supports the six-prime preparation in Chapter 3 and Appendix A of *OMEGA Unification*. The left primes are $(2,3,5)$ and the right primes are $(7,11,13)$. At ordinate $\gamma$, the incoming phases in radians are $\gamma\log p_i+v_i$ and $\gamma\log q_j+w_j$. Draw the six offsets from the density
$$
1+\frac19\sum_{i,j}\cos(v_i-w_j-a_i+b_j),
\qquad a=(0,18,57)\pi/32,\quad b=(14,43,13)\pi/32,
$$
with respect to normalized Haar measure. The density is nonnegative because it has nine cosine terms. Integrating out any offset in each pair leaves zero for that term, giving total mass one and uniform single-coordinate marginals. Hold the offsets fixed throughout the word and its exact repetition.

The frame $O$ has one signed entry $O_{ji}=s_i$ in column $i$ at $j=i+k\pmod3$, where the three signs multiply to $1$. The event is that the starting ray and the rays after each application of the repeated word are pairwise orthogonal. Use the paired-axis conditional law in [the book's orthogonal-triple section](https://github.com/the-omega-institute/trureturing-books/blob/f6088dc1c23fa4e534b8df6caf9f4b7d30e214c2/books/omega-unification/en/ch03-s04-s16-individual-gate-word-frequencies.md#ou-native-frame-orthogonal-triples). At depth $d$ its frame-dependent part is zero when $d$ is even. When $d$ is odd the conditional term is $-2^{-2d-1}O_{ji}W_d(x)W_d(y)$, where $x,y$ are incoming phases in radians and
$$
W_d(t)=\prod_{r=0}^{d-1}\operatorname{sgn}_+(\cos(2^r t)).
$$

For $d\ge1$ put $N=2^d$. On $(0,\pi)$ every $j\pi/N$ with $1\le j<N$ is a zero of exactly one cosine factor. Thus the product alternates signs on the $N$ equal subintervals, starting positive. It is even, so its first Fourier coefficient is real and equals
$$
\frac1\pi\sum_{j=0}^{N-1}(-1)^j\left[\sin((j+1)\pi/N)-\sin(j\pi/N)\right]
=\frac2\pi\tan\frac{\pi}{2N}.
$$
The equality follows by summing the geometric series of ratio $-e^{i\pi/N}$. A density term for indices $(i,j)$ selects just this first coefficient in each incoming phase. Translation by the two carrier phases gives the phase difference $\gamma\log(p_i/q_j)+a_i-b_j$. Therefore the averaged probability at odd depth is
$$
\frac{(1-(-1/2)^d)^2}{6}
-\frac{B_d}{9}\sum_{j,i}O_{ji}
  \left\langle\cos(\gamma\log(p_i/q_j)+a_i-b_j)\right\rangle,
\qquad B_d=2^{-2d-1}\left(\frac2\pi\tan\frac{\pi}{2^{d+1}}\right)^2.
$$
At even depth only the first term remains.

At depth one, take the first 128 positive ordinates, counted with analytic multiplicity. The 128th and 129th ordinates lie on opposite sides of 284. The smallest gap across the 66 pairs lies in $(0.00002607263879844439,0.00002607263879844440)$. The minimizing frames have $k=1,2$ and $s=(-1,-1,1)$ for both. Their probabilities are approximately $0.37499497517018848936$ and $0.37496890253139004497$. This gap concerns probabilities under the specified preparation.

Run `python3 -B event_probabilities.py` with `python-flint==0.9.0`. The 128-bit ball computation is from the [original finite-sample certificate](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7301666970).
