# Repair across primes and an unordered readout at zeta zeros

Supports Section 30.6.3 of *Geometric Intuition for Quantum Computing*, the paragraph "A worked example of repair across primes" (the $1092$ interchange products, the deleted descent $9+10i$, the two inverse letters $1\pm2j$, the four-letter repair word) and the paragraph "A readout at actual zeros" (the identities for $H$ and $J$ and the limit $(2/\pi)\arcsin c\approx0.866098333147$).

Program: [`cross-prime-repair.py`](cross-prime-repair.py).

## 1. Repair across primes (exact enumeration)

$A_{181}$ is the set of $182$ primitive integer quaternions of squared norm $181$ up to sign; $B$ deletes the six axial letters and the $24$ proper Clifford conjugates of $9+6i-8k$, leaving $152$ letters (closed under conjugation); $G=\{1\pm2i,1\pm2j,1\pm2k\}$. The program checks:

* **Interchange.** The $182\cdot6=1092$ projective products $ag$ ($a\in A_{181}$, $g\in G$) coincide, as a set, with the products $g'a'$: for each $a,g$ there are $a'\in A_{181}$, $g'\in G$ with $ag=\pm g'a'$.
* **Unique descent at $181$.** The $182$ letters give $182=p+1$ distinct isotropic image lines modulo $181$; at every point of positive $181$-depth exactly one letter lowers the exponent of $181$ and the others raise it. A squared-norm-$5$ letter keeps the exponent of $181$. Exchanging a $5$-letter with a descending $181$-letter by the interchange table therefore moves it toward the ancestor, and the exchanged letter descends as well; so the ancestor of a reachable point is reachable.
* **The target.** $t=(32039j-6840k)/32761$ has least denominator $181^2$; its descending letters are $9+10i$ twice, which is deleted. Of the six inverse $5$-letters, only $1\pm2j$ keep denominator $181^2$ (the other four give $5\cdot181^2$), and the preimages under them descend through $9-6i\pm8k$, also deleted. Hence one squared-norm-$5$ turn is not enough. Every positive-depth point reached by retained $181$-letters alone has all three numerator coordinates nonzero modulo $181$, so the other equatorial arm must be a pole.
* **Witness.** From $-j$, the chronological word $7-8i+2j+8k$, $1+4i-8j+10k$, $1-2k$, $1-2j$ reaches $t$ exactly (two retained $181$-letters and two $5$-letters).

The Gram determinant of $(i,j,t)$ is $(6840/32761)^2=46785600/1073283121$.

## 2. Unordered aperture readout

Let the two equatorial lines make angles $a=\alpha+\phi$, $b=\beta+\phi$ with the first aperture direction after the rotation $\phi$. Each aperture records the unordered pair of squared projections of the two lines with common gain $g>0$ and offset $o$: aperture 1 gives $\{g\cos^2a+o,\,g\cos^2b+o\}$ and aperture 2 gives $\{g\sin^2a+o,\,g\sin^2b+o\}$; the apertures themselves are unordered too. Then
$$H=\bigl|g(\cos^2a+\cos^2b)-g(\sin^2a+\sin^2b)\bigr|=g|\cos2a+\cos2b|=2gc|\cos\Sigma|,$$
$$J^2=2\cdot2\bigl(g(\cos^2a-\cos^2b)\bigr)^2=4g^2\sin^2(a+b)\sin^2(a-b),\quad J=2gd|\sin\Sigma|,$$
with $c=|\cos(\alpha-\beta)|$, $d=|\sin(\alpha-\beta)|$, $\Sigma=a+b=\alpha+\beta+2\phi$. Both are symmetric in the two lines and in the two apertures, and the offset cancels. Moreover $H^2-J^2=4g^2(\cos^2\Sigma-\sin^2(\alpha-\beta))=4g^2\cos2a\cos2b$. The program checks the two identities and the equivalence $H^2\ge J^2\iff\cos^2\Sigma\ge d^2$ exactly on $343$ rational configurations (rational points of the circle, varying gain and offset).

**Limit.** $H\ge J$ iff $c|\cos\Sigma|\ge d|\sin\Sigma|$ iff $|\tan\Sigma|\le c/d$ (for $d>0$). This set of $\Sigma$ modulo $\pi$ is an interval of length $2\arctan(c/d)=2\arcsin c$ (since $c^2+d^2=1$). With $\phi=\phi_0+2\gamma\log(P/Q)$, $\Sigma$ is a constant plus $4\gamma\log(P/Q)$. By the classical Riemann hypothesis, proved and frozen in trureturing as `D5/S3/Zeros/GRH.riemannHypothesis`, every nontrivial zero is $\rho=1/2+i\gamma$. The limit needed here is itself a frozen theorem, `D5/S3/Weil/ZetaExplicit/LandauFixed/Cutoff.actual_fixed_phase_tendsto`, whose proof uses that one: for each fixed real $x>1$, $T^{-1}\sum_{0<\gamma\le T}e^{i\gamma\log x}\to-\Lambda(x)/(2\pi\sqrt x)$, where $\Lambda(x)=0$ for noninteger $x$. Since $N(T)$ grows like $T\log T/(2\pi)$ (the Riemann-von Mangoldt formula), the same sum divided by $N(T)$ tends to $0$. Applying it to $x=(P/Q)^{4m}$, $m\ge1$ (a noninteger rational), gives $N(T)^{-1}\sum_{0<\gamma\le T}e^{4im\gamma\log(P/Q)}\to0$, and the negative frequencies are complex conjugates. By Weyl's criterion $\Sigma$ is equidistributed modulo $2\pi$, hence modulo $\pi$, and the interval has boundary of measure zero, so the comparison frequency tends to $(2/\pi)\arcsin c$.

For the waist example $c=32039/32761$, $d=6840/32761$, giving $(2/\pi)\arctan(32039/6840)=0.866098333147\ldots$ (checked numerically to $5\cdot10^{-13}$). For the Clifford pair $(j,k)$, $c=0$ and the limit is $0$.

## Running

```sh
python3 experiments/quantum-geometry/ch30-s06-s10-notes/cross-prime-repair.py
```

Standard library only; under a second. Last line `PASS 6711 checks`.

First posted as a discussion comment on the book repository.
