# Waiting times at the dark port with paired readings

Supports Section 30.10 of *Geometric Intuition for Quantum Computing*, the paragraph on two interferometer readings per step: the mean step $\mu=V^2\sin^2(\pi p/4)/2$ and $\mathbb E[\tau_2^{3/4}]=2^{9/4}\Gamma(1/4)m/(\pi^{3/2}V)+O_V(1)$ for $m$ disjoint certified cells.

Program: [`dark-port-first-passage.py`](dark-port-first-passage.py).

## Setting

A certified cell is hit with probability $p$ (its area share; the cells are disjoint, so $\sum_jp_j\le1$). Given a hit, each step chooses a reference phase $A\in\{0,\pi/2\}$ with equal probability and makes two independent preparations at that phase, with fresh orientations $S_1,S_2=\pm1$ and port readings $Y_1,Y_2=\pm1$, $\mathbb E[Y_i\mid S_i,A]=V\sin(\phi-A+S_i\pi p/4)$. The counter adds $X=(S_1Y_1)(S_2Y_2)\in\{\pm1\}$, and $\tau_2$ is the number of steps until it first reaches $+1$. Outside the certified cells $\tau_2=0$.

## 1. The mean step

Given $A$, $\mathbb E[S_iY_i\mid A]=\tfrac12[V\sin(\phi-A+\pi p/4)-V\sin(\phi-A-\pi p/4)]=V\cos(\phi-A)\sin(\pi p/4)$, and the two preparations are independent given $A$, so $\mathbb E[X\mid A]=V^2\cos^2(\phi-A)\sin^2(\pi p/4)$. Averaging over $A$ gives $\mu=\mathbb EX=V^2\sin^2(\pi p/4)/2$, whatever $\phi$ is. The steps are independent with $P(X=1)=(1+\mu)/2$.

## 2. The first-passage law

For a $\pm1$ walk with up-probability $a=(1+\mu)/2$ and down-probability $b=(1-\mu)/2$, a path first reaching $+1$ at step $2l+1$ is a Dyck path of length $2l$ followed by an up-step, and there are $C_l=\binom{2l}{l}/(l+1)$ Dyck paths. Hence
$$P(\tau=2l+1)=aC_l(ab)^l=\frac{1+\mu}{2}C_l\Bigl(\frac{1-\mu^2}{4}\Bigr)^l.$$
The program checks this against an exact dynamic programme for $\mu=1/3,1/7,2/5$ and $l\le40$. By optional stopping ($\mu\,\mathbb E(\tau\wedge n)=\mathbb E A_{\tau\wedge n}\le1$, then dominated convergence) $\mathbb E\tau=1/\mu$; the program confirms it by summing the law.

## 3. The critical moment

Put $\lambda=-\log(1-\mu^2)$, so $(1-\mu^2)^l=e^{-\lambda l}$ and $\lambda=\mu^2+O(\mu^4)$. Stirling's formula gives $C_l4^{-l}=\pi^{-1/2}l^{-3/2}(1+O(1/l))$, and $(2l+1)^{3/4}=(2l)^{3/4}(1+O(1/l))$. Hence
$$\mathbb E\tau^{3/4}=\frac{1+\mu}{2}\Bigl[\frac{2^{3/4}}{\sqrt\pi}\sum_{l\ge1}l^{-3/4}e^{-\lambda l}+O\Bigl(\sum_{l\ge1}l^{-7/4}\Bigr)\Bigr]+O(1).$$
Comparing the sum with the integral ($l^{-3/4}e^{-\lambda l}$ is decreasing) gives $\sum_{l\ge1}l^{-3/4}e^{-\lambda l}=\Gamma(1/4)\lambda^{-1/4}+O(1)$. With $\lambda^{-1/4}=\mu^{-1/2}(1+O(\mu^2))$ and $(1+\mu)/2=1/2+O(\mu)$ (and $\mu\cdot\mu^{-1/2}\to0$),
$$\mathbb E\tau^{3/4}=c\,\mu^{-1/2}+O(1),\qquad c=2^{-1/4}\Gamma(1/4)/\sqrt\pi,$$
uniformly for $0<\mu\le\mu_0<1$.

For a cell of share $p$, $\mu^{-1/2}=\sqrt2/(V\sin(\pi p/4))=4\sqrt2/(\pi Vp)+O_V(p)$, so the cell contributes $p\,\mathbb E[\tau_2^{3/4}\mid p]=c\cdot4\sqrt2/(\pi V)+O_V(p)$, and $c\cdot4\sqrt2/\pi=2^{9/4}\Gamma(1/4)/\pi^{3/2}$. Summing over $m$ disjoint cells with $\sum p_j\le1$ gives $\mathbb E[\tau_2^{3/4}]=2^{9/4}\Gamma(1/4)m/(\pi^{3/2}V)+O_V(1)$.

The program evaluates $\mathbb E\tau^{3/4}$ from the law for $\mu=0.08,\dots,0.005$ and checks that $\mathbb E\tau^{3/4}-c\mu^{-1/2}$ stays in $[-2,0]$ with shrinking successive changes (a numerical illustration of the additive $O(1)$), and checks the identity of the two constants.

## 4. The single-reading bound used in the previous paragraph of the book

With one reading per trial the mean step is $v\sin z$, $z=\pi p/4$, $v=V\cos\phi$, so a hit cell contributes $p/(v\sin z)$. From $z-\sin z\le z^3/6$ and $\sin z\ge2z/\pi$ on $(0,\pi/2]$, $z/\sin z-1\le\pi z^2/12$, hence $0\le p/\sin z-4/\pi\le\pi^2p^2/48$; summing over cells with $\sum p_j^2\le\sum p_j\le1$ gives $0\le\mathbb E\tau-4m/(\pi v)\le\pi^2/(48v)$. The program checks the two elementary inequalities on a grid of $(0,\pi/4]$.

## Running

```sh
python3 experiments/quantum-geometry/ch30-s06-s10-notes/dark-port-first-passage.py
```

Standard library only; a few seconds. Last line `PASS 11 checks`.

First posted as a discussion comment on the book repository.
