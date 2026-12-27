# The longest run of alternating readings at the route joins

This note supports the paragraphs "Reading the normal at the route joins (MODEL example)" in Section 30.9.3 of *Geometric Intuition for Quantum Computing*. The word facts about $\lambda=4-\sqrt{15}$ are in section 1 of [throat-register-window.md](throat-register-window.md).

## 1. Setting

The state is $(y,r)$ with $y\in[0,1)$ uniform and an independent fair parity $r\in\{0,1\}$. At a join the next letter is $S$ if $y<1-\lambda$ and $M$ otherwise. The step replaces $y$ by $\{y+\lambda\}$. The letter $S$ makes one lap and reverses $r$; $M$ makes two laps and keeps $r$. The history $h$ consists of the last 62 letters. A code is a fixed function $c(h,r)\in\{0,1\}$. It is read at every join. We ask for the probability that the reading changes at each of $n$ consecutive steps.

History and next letter depend on $y$ only. They are constant on the cells between the points $\{-j\lambda\}$, $-62\le j\le1$. Longer stretches of the orbit are treated the same way with more points. The program takes $-62\le j\le497$, which gives 560 cells. The enclosure of $\lambda$ certifies their order.

## 2. The history graph

The enumeration gives 63 histories and 64 pairs of a history and a possible next letter. Exactly one history $h_*$ allows both letters. Starting from $h_*$ with $S$, the forced continuation returns to $h_*$ after 63 steps. It contains 8 letters $M$ and visits every history once. It makes $55+2\cdot8=71$ laps, so the parity is reversed. Starting with $M$ the return takes 55 steps, and all edges after the first belong to the $S$ loop.

**The code.** Run through the $S$ loop twice, once with each initial parity. This is one closed walk of length 126 through all 126 pairs $(h,r)$. If the reading changes at every step of this walk, then $c$ is fixed by its value at one pair. As 126 is even, the walk closes consistently. So the code is unique up to the exchange of 0 and 1. It has the form $c(h,r)=c_0(h)+r$ modulo 2.

This code changes its reading on every edge except the edge $(h_*,M)$, at both parities. Indeed the $M$ loop has 55 steps and 62 laps. The form of the code and the even number of laps make the total change of the reading even along the loop, and the 54 other edges contribute 54 changes. The program confirms this edge by edge.

## 3. The surviving phases

The pair $(h_*,M)$ occurs exactly for the phases in $I=[1-\lambda,\,1-\lambda+(63\lambda-8))$. The rotation returns to $I$ after 433 steps from a part of length $496\lambda-63$ and after 496 steps from the rest, of length $55-433\lambda$. So a run of changes has at most 495 steps. The enumeration of all 560 cells gives the exact statement.

**Claim 1.** The first 495 readings after the start all change if and only if $y\in[0,55-433\lambda)$. The probability is $55-433\lambda=0.0017889\ldots$, for each initial parity. No phase gives 496 changes.

**Claim 2.** Every other code fails within any 181 consecutive steps. So its probability of 495 changes is zero, and the largest probability of 496 changes over all codes is zero.

*Proof.* Let $c$ differ from the code of section 2 and from its complement. Then for some position $i\in\{0,\dots,62\}$ of the $S$ loop and some parity $r_0$ at the start of the loop, the reading does not change on the $i$-th edge. Whenever the orbit is at $h_*$ with parity $r_0$ and continues with $S$, it runs through the whole loop and meets the bad edge $i$ steps later. The enumeration shows that from every phase and every parity such a departure with parity $r_0$ happens at one of the first 181 steps. The rotation is invertible, so this holds for every block of 181 consecutive times of the orbit extended to both sides. A block of 181 times shifted back by $i$ contains a departure, hence the block itself contains the bad edge. $\square$

## 4. Preparation from one ordinate

Put $x=\gamma\log3/(2\pi)$, $\beta=\lambda/(1+\lambda)$ and $H=1-\beta=1/(1+\lambda)$. The two marks are $U=\{x/2\}$ and $V=\{\beta x\}$. Accept if $h=\{V-\beta\{2U\}\}<H$. Set $y=h/H$ and $r=\lfloor2U\rfloor$.

*One step of the model is the return to acceptance.* One lap adds $(\frac12,\beta)$ to $(U,V)$. It keeps $\{2U\}$, reverses $r$ and adds $\beta$ to $h$. If $h<H-\beta$, the next lap is accepted, and $y$ grows by $\beta/H=\lambda$; here $y<1-\lambda$. Otherwise $h+\beta\in[H,1)$ is rejected. The second lap gives $h+2\beta-1\in[0,H)$, that is, $y+\lambda-1$, with $r$ unchanged. This is the letter $M$.

*The limit law.* Draw the ordinate uniformly, with multiplicity, from $(T,2T]$. A character $(j,k)\ne0$ of $(U,V)$ takes the value $e^{iu\gamma}$ with $u=(\frac j2+k\beta)\log3\ne0$, because $\beta$ is irrational. By the classical Riemann hypothesis and the Landau bound (frozen as `D5/S3/Zeros/GRH.riemannHypothesis` and `D5/S3/Weil/ZetaExplicit/LandauUniformCutoff.actual_cutoff_landau_envelope`) the sum over the ordinates is $O_{j,k}(T)$. Their number is asymptotic to $T\log T/(2\pi)$ (`D5/S3/Weil/ZeroData/CumulativeRvmError.cumulative_rvm_error`). By Weyl's criterion $(U,V)$ becomes uniform on the torus. For fixed $U$ the value $h$ is then uniform on the circle. So after acceptance $y$ is uniform and $r$ is an independent fair bit. All events have boundaries of measure zero.

**Claim 3.** Let the second mark have an error of at most $\epsilon<\beta$ turns at the preparation only. Among the samples accepted without error, the limiting fraction that is accepted and gives 495 changes for every allowed error is $\max(55-433\lambda-2\epsilon/H,0)$.

*Proof.* An error $e$ in $V$ replaces $h$ by $h+e$ modulo 1. With $w=55-433\lambda$, the sample succeeds if and only if $h+e\in[0,Hw)$ modulo 1. Since $2\epsilon<1$, this holds for all $\lvert e\rvert\le\epsilon$ if and only if $h\in[\epsilon,Hw-\epsilon)$ up to end points. The length of this interval, divided by $H$, is $w-2\epsilon/H$ if positive. $\square$

## 5. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/waist-flip-code.py` runs the enumeration. Interval lengths are summed exactly in the form $p+q\lambda$ with integers $p,q$.

First posted as a discussion comment on the book repository.
