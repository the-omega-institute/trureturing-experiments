# Reaching a far zero-gate endpoint with one direction measurement

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the sentence that at $p=40$, with the source state that minimizes misattribution of the parent cell, a direction already in one of the two candidate parent cells reads the required zero tail with probability about $1.1943\times10^{-17}$, and one full-sphere preparation hits directly with probability about $7.8256\times10^{-28}$.

## Setting

The three-frame addresses $u=267856$ and $v=267885$ (arithmetic gates $1|25|16$ and $1|25|45$) first separate by one reading at $k=50977412$ appended zero frames when the threshold is $|\lim f_k|-2^{-40}$. The replay `../replay/robin-earliest-frame-readout.py` certifies this index.

A direction measurement on the sphere with source Bloch vector $r$, $|r|\le1$, gives a region $A$ the probability $(\Omega_A+r\cdot V_A)/(4\pi)$, where $\Omega_A$ is the area of $A$ and $V_A=\int_Av\,d\Omega$. Cells are triangles of the octant subdivision with the children order of `../replay/first-frame-qubit-minimum.py`, three base-four digits per frame.

The experiment keeps a direction only if it lands in the parent cell of $u$ or of $v$, and does not record which. It then reads the following gates along the same direction and counts a hit when the next $k$ frames are all arithmetic zero gates. Let $C_w(k)$ be the cell of $w$ followed by $k$ zero frames, and put $\Omega=\Omega_{C_u(k)}+\Omega_{C_v(k)}$, $V=V_{C_u(k)}+V_{C_v(k)}$.

## Zero frames on the vertices

In unnormalized form a cell is a triple of integer vectors $(a,b,c)$, and child $0$ of $(a,b,c)$ is $(a,a+b,a+c)$. An arithmetic zero frame takes child $0$ three times, so it maps $(a,b,c)$ to $(a,b+3a,c+3a)$, and $k$ zero frames give $(a,b+3ka,c+3ka)$. The parent cells are

$$
u:\ ((27,10,3),(62,23,7),(76,28,9)),\qquad v:\ ((91,33,12),(36,13,5),(83,30,11)).
$$

## The optimal source state

Let $\epsilon_k$ be the least value, over $|r|\le1$, of the conditional probability that a hit came from $u$:

$$
\epsilon_k=\min_{|r|\le1}\frac{\Omega_u+r\cdot V_u}{\Omega+r\cdot V},
$$

writing $\Omega_u,V_u$ for $C_u(k)$. The denominator is positive on the ball because $|V|<\Omega$ for a region smaller than a hemisphere.

*Claim.* $x=\epsilon_k$ is the unique solution in $(0,\Omega_u/\Omega)$ of $\Omega_u-x\Omega=\|V_u-xV\|$, and the minimum is attained at $r=-(V_u-xV)/\|V_u-xV\|$.

*Proof.* For fixed $x$, the inequality $\Omega_u+r\cdot V_u\ge x(\Omega+r\cdot V)$ for all $|r|\le1$ is equivalent to $\Omega_u-x\Omega\ge\max_{|r|\le1}\bigl(-r\cdot(V_u-xV)\bigr)=\|V_u-xV\|$. The function $g(x)=\Omega_u-x\Omega-\|V_u-xV\|$ is concave, positive at $x=0$ (as $\|V_u\|<\Omega_u$) and at most $0$ at $x=\Omega_u/\Omega$. A concave function that is positive at $0$ has at most one zero on $(0,\infty)$, because a second zero would force the first one to lie strictly above the chord from $0$. The minimum ratio is the largest $x$ with $g(x)\ge0$, which is this zero, and equality holds exactly at the stated $r$. $\square$

The program squares the equation, takes the smaller root of the quadratic, and checks the sign $\Omega_u-x\Omega>0$ needed before squaring. It also evaluates the ratio at the computed $r$ and checks that it equals $x$.

At this $r$, the hit rate given the parent sieve is

$$
h_k=\frac{\Omega+r\cdot V}{\Omega(0)+r\cdot V(0)},
$$

where $\Omega(0),V(0)$ are taken over the two parent cells. A full-sphere preparation hits with probability $(\Omega+r\cdot V)/(4\pi)$.

## Values

The program `zero-tail-hit-probability.py` computes these with 420-bit Arb balls. The high precision is needed because $\Omega$ is of order $k^{-2}$ and $\Omega-\|V\|$ of order $k^{-4}$.

| $k$ | $\epsilon_k$ | $h_k$ | direct hit |
| --- | --- | --- | --- |
| $50977412$ | $(3.65263,3.65264)\times10^{-17}$ | $(1.19429,1.19430)\times10^{-17}$ | $(7.82561,7.82562)\times10^{-28}$ |
| $775$ | $(1.57435,1.57437)\times10^{-7}$ | $(5.16462,5.16465)\times10^{-8}$ | |

The direct hit probability corresponds to about $1.28\times10^{27}$ full-sphere preparations on average. The arithmetic endpoint itself is found by computation; these numbers concern only how often one direction measurement reaches it.

First posted as a discussion comment on the book repository.
