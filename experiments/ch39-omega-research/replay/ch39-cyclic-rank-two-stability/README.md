# Stability at the negative cyclic rank-two floor

Let \(\gamma=(3+\sqrt{13})/4\), \(N=\|B\|_F^2\), \(P\) be the orthogonal projection onto \(\operatorname{ran}B^*\), and \(\tau=\langle e_0,Pe_0\rangle\). Work in the singlet/triplet frame. Write \(F(B)=-\operatorname{Re}(\operatorname{pairing}(\mathrm{sector2},B))/2\) and \(\delta=\gamma N-F(B)\). For every complex \(4\times4\) matrix of rank at most two,
\[
\boxed{\delta\ \ge\ (\gamma-1)(1-\tau)N.}
\]
The coefficient \(\gamma-1\) is the largest for this uniform linear inequality. With \(\mathcal C=\{\beta\,\operatorname{diag}(2\gamma,vv^*):\ \beta\in\mathbb C,\ v^*v=1,\ v^Tv=0\}\), one also has
\[
\operatorname{dist}_F(B,\mathcal C)^2\le 30\delta,\qquad
\operatorname{dist}_F(B,\mathcal C\cap\{\|B\|_F=1\})^2\le 60\delta
\quad(N=1\text{ for the second bound}).
\]
The numbers 30 and 60 are explicit upper bounds. The square-root dependence of the distance on the deficit is optimal.

For the physical matrix \(A=H B H^*\), \(H=\operatorname{unitFrame}(c)\) for either calibrated orientation, let \(\Delta\) denote the pairing minus \((1-4u\gamma)N/16\) at scale \(-u\). The transport gives \(\Delta=u\delta/4\). Thus for \(N=1\) and fixed \(u>0\),
\[
1-\|P_{\operatorname{ran}A^*}H e_0\|^2 \le \frac{4\Delta}{u(\gamma-1)},\qquad
\operatorname{dist}_F(A,H(\mathcal C\cap\{\|B\|_F=1\})H^*)^2\le\frac{240\Delta}{u}.
\]
The same sector estimates apply at the negative endpoint \(u=1/(4\gamma)\), where the floor is zero.

## Sharp singlet overlap estimate

Write \(n=\|E_{00}B\|_F^2\), \(m=\|(I-E_{00})B\|_F^2\), \(N=n+m\), \(\alpha=B_{00}\), \(t=\operatorname{tr} B_{TT}\), \(a=|\alpha|^2\), \(d=|t|^2\), \(h=\sum_{j>0}|B_{0j}+B_{j0}|^2\) and \(s=\sum_{1\le i<j\le3}|B_{ij}-B_{ji}|^2\). For actual rank \(r\), the support factorization gives \(a\le\tau n\) and \(d,s\le(r-\tau)m\). Set \(k=2-\tau\) and \(x=1-\tau\). For a positive slope \(\ell\) and \(q=\ell/k\), the sector square completion reads
\[
\ell N-F(B)=
 \frac h2+\frac{km-s}{2}+(q-\tfrac12)(km-d)
 +(\tfrac32+\tfrac1{4q})(\tau n-a)
 +[\ell-\tau(\tfrac32+\tfrac1{4q})]n
 +\frac{|\alpha-2qt|^2}{4q}.
\]
The sharp slope gap is the specialization \(\ell=\gamma\). Take \(\ell=1+(\gamma-1)\tau\). Then \(\ell-k/2=(\gamma-\tfrac12)\tau\) and, using \(4\gamma^2-6\gamma=1\),
\[
4\ell(\ell-\tfrac32\tau)-\tau k
 =4x[1+(2\gamma-3)\tau].
\]
The coefficient of \(n\) is \(x[1+(2\gamma-3)\tau]/\ell\). All terms are nonnegative, proving the bound.

If \(B\ne0\) and \(0<\tau<1\), equality in this bound would force \(n=0\), then \(\alpha=t=0\) and \(km=d=0\). At \(\tau=1\), equality is exactly the stated cone. At \(\tau=0\), vanishing of the terms forces \(n=0\), \(t=0\), and \(s=2m\), hence \(B=\operatorname{diag}(0,D)\) with \(D^T=-D\). Every nonzero \(3\times3\) complex skew matrix has rank two, and this whole family attains the overlap bound. In particular \((E_{12}-E_{21})/\sqrt2\) is unit, has \(\tau=0\), and has \(F(B)=1\), proving sharpness.

For actual rank one, Cauchy–Schwarz gives
\[
2\operatorname{Re}(\overline\alpha t)\le 2\sqrt{\tau n x m}\le xn+\tau m.
\]
Using \(s\le xm\) now gives \(F(B)\le \tfrac32N-xn-m\). Consequently \(\delta\ge(\gamma-\tfrac32)N\), with equality precisely on the nonzero multiples of \(E_{00}\) among rank-one matrices. For unit tests, \(\Delta<u(\gamma-\tfrac32)/4\) forces rank two.

## Distance and the circular right-support direction

Assume \(r=2\) and \(\tau>0\). Let \(T=I-E_{00}\) and \(C=TB\). Choose \(y=Pe_0/\sqrt\tau=\sqrt\tau\,e_0+\sqrt x\,w\) and a unit \(v\in\operatorname{ran}P\) orthogonal to \(y\). Then \(v\) is triplet, \(w\) is unit triplet orthogonal to \(v\), and for \(x=0\) any such \(w\) works. Write \(P_v=vv^*\) in the full space with its zero singlet row and column. Set
\[
V=TP=P_v+\sqrt{x}\,w y^*,\qquad \beta=t/k,\qquad E=C-\beta V .
\]
Since \(\langle V,C\rangle_F=t\) and \(\|V\|_F^2=k\), one has \(\|E\|_F^2=m-d/k\) and \(|\beta|^2\le m/k\). The original six terms at \(\ell=\gamma\) give
\[
n-a\le 2\delta/3,\qquad
|\alpha-2\gamma\beta|^2\le 4\gamma\delta/k,\qquad
\frac{km-s}{2}+(\gamma-k/2)\|E\|_F^2\le\delta .
\]
For the first bound use \(n-a=xn+(\tau n-a)\) and the two coefficients at least \(3/2\) in the original gap.

Let \(SZ\) denote the vector of triplet entries \(Z_{ij}-Z_{ji}\) for \(i<j\). On the Hilbert space of matrices \(Z=TZ=ZP\), the same frame \(P\) gives \(\|SZ\|^2\le k\|Z\|_F^2\) by applying the rank-factorized skew bound to the same support. Hence \(Q=(kI-S^*S)^{1/2}\) exists. Applying the triangle inequality to \(Q(\beta V)=QC-QE\) and weighted Cauchy–Schwarz gives
\[
|\beta|^2\|QV\|^2
 \le (\sqrt{km-s}+\sqrt{k}\|E\|_F)^2
 \le \frac{2\gamma}{\gamma-k/2}\delta .
\]
The triplet block of \(V\) is \(P_v+xP_w\). The dyad identity \(\|S P_v\|^2=1-|v^Tv|^2\) and the triangle inequality show, with \(f=\sqrt{1-|v^Tv|^2}\), that \(\|SV\|\le f+x\). Thus
\[
\|QV\|^2=k^2-\|SV\|^2\ge (1-f)(1+f+2x)\ge |v^Tv|^2 .
\]
This use of the skew deficit as a squared seminorm preserves a bound linear in \(\delta\) for the squared circularity defect.

Up to phase, the real and imaginary parts of \(v\) are orthogonal. Their norms are \(\sqrt{(1+|v^Tv|)/2}\) and \(\sqrt{(1-|v^Tv|)/2}\). Normalize both and take their circular combination \(v_c\), choosing any perpendicular real unit vector for a zero imaginary part. Then \(|v_c^*v|^2=(1+f)/2\), so \(\|P_{v_c}-P_v\|_F^2=1-f\le |v^Tv|^2\). The same choice bounds the two-dimensional right-support deficit.
\[
|\beta|^2 |v^Tv|^2\le \frac{2\gamma}{\gamma-1}\delta,\qquad
2-\operatorname{tr}(P(E_{00}+P_{v_c}))\le x+\tfrac12|v^Tv|^2.
\]
The second bound uses \(\langle v_c,Pv_c\rangle\ge |v^*v_c|^2\). For unit tests with \(\delta<1/30\) the construction below gives \(|\beta|\ge(1-\sqrt{30\delta})/\sqrt{4\gamma^2+1}\), so the latter trace deficit is \(O(\delta)\) near equality.

Take \(B_0=2\gamma\beta E_{00}+\beta P_{v_c}\in\mathcal C\). In the triplet rows use
\[
\|C-\beta P_{v_c}\|_F
 \le \|E\|_F+|\beta|\sqrt{x}+|\beta|\|P_v-P_{v_c}\|_F
 \le \frac{2+\sqrt{2\gamma}}{\sqrt{\gamma-1}}\sqrt\delta .
\]
Here \(k\in[1,2]\), \(\gamma-k/2\ge\gamma-1\), and \(|\beta|^2x\le Nx\le\delta/(\gamma-1)\). The singlet part of \(\|B-B_0\|_F^2\) is \(n-a+|\alpha-2\gamma\beta|^2\). This yields
\[
\|B-B_0\|_F^2\le
\left(\frac23+4\gamma+\frac{(2+\sqrt{2\gamma})^2}{\gamma-1}\right)\delta<30\delta
\quad(\delta>0).
\]
For the constant use \(33/20<\gamma<5/3\) and \(\sqrt{2\gamma}<11/6\). Rank one and \(\tau=0\) obey the cone estimate by taking \(B_0=0\), using their gaps above. At \(\delta=0\), the overlap inequality forces \(\tau=1\) for nonzero \(B\), and the same construction gives \(B=B_0\). Conversely the cone has zero deficit by substitution. For unit \(B\), let \(M\in[0,1]\) be the maximal absolute overlap with a unit orbit element. Optimization over the complex scalar on each orbit line gives cone distance squared \(1-M^2\) and unit-orbit distance squared \(2(1-M)\le2(1-M^2)\).

## Experiment controls and degeneracies

- **Distance exponent.** For fixed circular \(v\), let \(U=\operatorname{diag}(2\gamma,P_v)/\sqrt{4\gamma^2+1}\) and \(W=\operatorname{diag}(1,-2\gamma P_v)/\sqrt{4\gamma^2+1}\). The Frobenius-unit family \(B_\theta=\cos\theta\,U+\sin\theta\,W\) has \(\delta=(2\gamma-\tfrac32)\sin^2\theta\) by diagonalizing the singlet/trace quadratic on this two-dimensional subspace. For small \(\theta\) both block coefficients are positive, so the maximum absolute orbit overlap is \(\cos\theta\), attained at the original triplet line. The unit-orbit distance is \(2|\sin(\theta/2)|\).
- **Tilt and circularity.** Vary \(x\) with \(B=[2\gamma\,e_0(\sqrt{1-x}\,e_0+\sqrt{x}\,e_3)^*+P_v]/\sqrt{4\gamma^2+1}\) and \(v=(e_1+i e_2)/\sqrt2\). This rank-two family is nonnormal for \(x>0\). It has the prescribed singlet loss \(x\) and sector deficit \([8\gamma^2x+2\gamma(1-\sqrt{1-x})]/(4\gamma^2+1)\). A separate sweep uses \(B=\operatorname{diag}(2\gamma,P_v)/\sqrt{4\gamma^2+1}\) with variable unit \(v\). Here \(\tau=1\) throughout and \(\delta=|v^Tv|^2/[2(4\gamma^2+1)]\). The latter sweep isolates the circularity residual from singlet overlap.
- **Rank and scale.** Rank one has the strict gap above, and \(B=0\) is homogeneous equality. At \(u=0\) the physical gap vanishes on the entire unit test set. At rank three the negative qutrit attainer has \(\tau=1\) and slope \(1+\sqrt2/2>\gamma\), so the rank-two sector deficit is already negative.

## Exact physical replay

The replay constructs the calibrated Choi pairing from the Pauli double commutator and checks both orientations. It evaluates the actual matrix rank and right-support projection in an exact algebraic field. Tests include tilt, ellipticity, singlet weight, the small positive scale, the exact cutoff and the zero-scale degeneracy. The matrix-distance bound in this note follows from the written proof. [Signed qubit formalization](https://github.com/the-omega-institute/trureturing/issues/43911) · [Related qutrit witnesses](../ch39-cyclic-qutrit-amplification/README.md)

Run with Python 3 and assertions enabled.

    python3 -IBS replay.py
