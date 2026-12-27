# The normalized square of an unknown state with a random number of copies

This note supports the paragraph "How many inputs prepare the coherent frame at beat $k$?" in Appendix J.3 of *Geometric Intuition for Quantum Computing*. There the dimension is $d=8$. The proof below works for every $d\ge2$.

## Statement

Let $V=\mathbb R^d$ and let $R$ be an unknown real density matrix on $V$, that is, a real symmetric positive semidefinite matrix of trace 1. Put

$$
\Theta(R)=\frac{R^2}{\operatorname{tr}(R^2)} .
$$

A *protocol* receives independent copies of $R$ one at a time. It may measure them, choose later measurements from earlier results, use its own randomness and known auxiliary states, and announce delivery of a state on $V$ after finitely many copies. It is *exact at $R$* if the average of the delivered states over all successful records, each weighted with its probability, is a multiple of $\Theta(R)$. Different records may deliver different states.

**Theorem.**

1. There is one protocol that is exact at every positive definite $R$ and delivers with probability 1 on each of them. It uses only the copies, known real pure states drawn at random, and classical randomness.
2. Let a protocol be exact at every positive definite real $R$. Then on every singular real density matrix its probability of delivering after finitely many copies is 0.

Part 2 assumes nothing about singular inputs. It makes no claim about protocols that are exact only on a smaller set.

## Part 1: a protocol

Write $\delta=\det R$. For a real unit vector $u$ define

$$
f(R,u)=\frac{\delta}{2\,\lvert R^{-1}u\rvert^{d+2}}\quad(\delta>0),\qquad f(R,u)=0\quad(\delta=0).
$$

One trial draws $u$ uniformly from the unit sphere, then flips a coin that shows 1 with probability exactly $f(R,u)$, made from fresh copies of $R$. If it shows 1, the known pure state $uu^{\mathsf T}$ is prepared and delivered. Otherwise a new trial starts.

### Bounds for $f$

Let $\lambda_1,\dots,\lambda_d$ be the eigenvalues of a positive definite $R$. They lie in $(0,1]$, so $\delta\le\lambda_i\le1$, and the eigenvalues of $R^{-1}$ lie between $1$ and $1/\delta$. Hence $1\le\lvert R^{-1}u\rvert\le1/\delta$ and

$$
\tfrac12\delta^{\,d+3}\le f(R,u)\le\tfrac12\delta .
$$

Let $D$ be the compact set of all pairs $(R,u)$, singular $R$ included. The upper bound shows that $f$ is continuous on $D$, and $0\le f\le\frac12$ there.

### The coin

**Lemma.** Let $f:D\to[0,1)$ be continuous with $f=0$ where $\delta=0$, and let $f\ge c\,\delta^{j}$ for some constants $c>0$, $j\ge1$. Then there is a procedure that uses copies of $R$ and the known vector $u$, stops with probability 1 at every point of $D$, and outputs 1 with probability exactly $f(R,u)$.

*Proof.* The procedure works in stages with functions $f_0=f,f_1,f_2,\dots$, each of which satisfies the hypotheses of the lemma with the same $j$. At stage $k$ it uses an event $Q_k$ that is decided by a fixed finite number of fresh copies. With probability $\frac14$ it stops and outputs 1 exactly if $Q_k$ occurs. With probability $\frac34$ it goes on to stage $k+1$ with

$$
f_{k+1}=\frac{4f_k-Q_k}{3},
$$

where $Q_k$ also denotes the probability of the event as a function on $D$. Suppose the events satisfy

$$
Q_k\le 2f_k,\qquad Q_k>4f_k-3\qquad\text{on }D. \tag{1}
$$

Then $f_{k+1}\ge\frac23f_k\ge\frac23c_k\delta^{j}$ and $f_{k+1}<1$. Since $0\le Q_k\le2f_k$, the function $f_{k+1}$ vanishes where $\delta=0$. It is continuous because $Q_k$ is a polynomial in the entries of $R$ with coefficients continuous in $u$. So the hypotheses persist. Before stage $n$ is entered, 1 has been output with probability $f-(\frac34)^nf_n$, and stage $n$ is entered with probability $(\frac34)^n$. Therefore the procedure stops with probability 1 and outputs 1 with probability $f$.

It remains to find an event with (1). Drop the index $k$. By compactness $f\le1-2\eta$ for some $\eta>0$. The set where $f\ge\frac12$ is compact and does not meet $\delta=0$, so there is $\eta_0\in(0,1)$ with $f<\frac12$ wherever $\delta\le\eta_0$. Put $\psi=\max(0,2f-1)$. This is continuous on $D$ and vanishes where $\delta\le\eta_0$.

Take $N$ blocks of $d$ copies. On each block measure the projector onto the totally antisymmetric subspace of $V^{\otimes d}$, which is one-dimensional. The result is positive with probability $\det R=\delta$. Let $M$ be the number of positive results. On $N$ further groups of copies measure a fixed finite set of effects whose probabilities determine a real symmetric matrix. Compute an estimate and replace it by the nearest real density matrix $\widehat R$. The event $Q$ is: $M\ge\eta_0N/2$, and a private coin with probability $\psi(\widehat R,u)$ shows 1. The two parts are independent, so its probability is

$$
Q(R,u)=\Pr\bigl(M\ge\tfrac12\eta_0N\bigr)\;\mathbb E\,\psi(\widehat R,u).
$$

*Uniform approximation.* By Chebyshev's inequality $\widehat R\to R$ in probability, uniformly in $R$. As $\psi$ is uniformly continuous on $D$, $\mathbb E\,\psi(\widehat R,u)\to\psi(R,u)$ uniformly on $D$. Where $\delta>\eta_0$, Chebyshev's inequality also gives $\Pr(M<\eta_0N/2)\le 4/(\eta_0^2N)$. Where $\delta\le\eta_0$, $\psi=0$. So $Q\to\psi$ uniformly on $D$.

*Small determinants.* The union bound over the sets of $\lceil\eta_0N/2\rceil$ blocks gives $Q\le2^N\delta^{\eta_0N/2}=(2^{2/\eta_0}\delta)^{\eta_0N/2}$. Put $\eta_1=\min(\eta_0,2^{-1-2/\eta_0})$. If $\delta\le\eta_1$ and $\eta_0N/2\ge j$, then

$$
Q\le(2^{2/\eta_0}\delta)^{j}\,2^{-(\eta_0N/2-j)} ,
$$

which is at most $2c\,\delta^j\le2f$ once $N$ is large.

*Conclusion.* Choose $N$ so large that this holds and that $\lvert Q-\psi\rvert\le e$ on $D$, where $e>0$ is smaller than $c\,\eta_1^{\,j}$ and smaller than $4\eta$. For $\delta\le\eta_1$ we have $Q\le2f$ and $f<\frac12$, so $4f-3<0\le Q$. For $\delta\ge\eta_1$ we have $f\ge c\,\eta_1^{\,j}\ge e$, hence $Q\le\max(0,2f-1)+e\le2f$ (in the first case because $e\le f$, in the second because $e<1$). Finally $Q\ge2f-1-e>4f-3$, because $2-2f\ge4\eta>e$. This is (1). $\square$

The choice of $N$ at each stage depends on $f_k$ only, not on the input. The procedure is therefore the same for all $R$ and $u$.

### The delivered state

Let $\sigma$ be the uniform probability measure on the unit sphere and let $A$ be real, symmetric and positive definite. Then

$$
\int\frac{uu^{\mathsf T}}{(u^{\mathsf T}Au)^{(d+2)/2}}\,d\sigma(u)=\frac{A^{-1}}{d\,\sqrt{\det A}} . \tag{2}
$$

Indeed, the Gaussian integral $\int_{V}xx^{\mathsf T}e^{-x^{\mathsf T}Ax/2}\,dx$ equals $(2\pi)^{d/2}(\det A)^{-1/2}A^{-1}$. In polar coordinates $x=ru$ the radial integral $\int_0^\infty r^{d+1}e^{-r^2q/2}\,dr$ is a constant times $q^{-(d+2)/2}$ with $q=u^{\mathsf T}Au$. So the two sides of (2) agree up to a factor that depends only on $d$, and $A=I$ shows that the factor is 1.

With $A=R^{-2}$ we have $u^{\mathsf T}Au=\lvert R^{-1}u\rvert^2$ and $(\det A)^{-1/2}=\delta$. The unnormalized state delivered by one trial is

$$
\int f(R,u)\,uu^{\mathsf T}\,d\sigma(u)=\frac{\delta^2}{2d}\,R^2 .
$$

A trial succeeds with probability $\delta^2\operatorname{tr}(R^2)/(2d)>0$, and the state averaged over the successes is $\Theta(R)$. Each trial uses finitely many copies with probability 1. Independent trials repeated until the first success therefore deliver with probability 1, and the average state is $\Theta(R)$. For $d=8$ the success probability of one trial is $\delta^2\operatorname{tr}(R^2)/16$. $\square$

Nothing is said here about the expected number of copies.

## Part 2: singular inputs

Fix $n$. Collect all records that deliver after at most $n$ copies and let unused copies be discarded. This gives a completely positive map $E_n$ from operators on $V_{\mathbb C}^{\otimes n}$ to operators on $V_{\mathbb C}$ that does not increase the trace. Let $K_1,K_2,\dots$ be Kraus operators of $E_n$. If $R$ is positive definite, exactness gives

$$
E_n(R^{\otimes n})\le p(R)\,\Theta(R)\le\Theta(R), \tag{3}
$$

where $p(R)$ is the total probability of delivery.

**Step 1: one free slot.** Let $S\subset V$ be a real hyperplane with unit normal $\nu$ and let $P_S$ be the orthogonal projector onto $S$. For $0<\epsilon<1$ put

$$
R_\epsilon=\frac{1-\epsilon}{d-1}P_S+\frac{\epsilon}{d}I .
$$

This is positive definite with trace 1 and $R_\epsilon\nu=\frac{\epsilon}{d}\nu$. Because $\operatorname{tr}(R_\epsilon^2)\ge1/d$, (3) gives $\langle\nu,E_n(R_\epsilon^{\otimes n})\nu\rangle\le\epsilon^2/d$. Expand $R_\epsilon^{\otimes n}$ into products of the two summands. All terms are positive semidefinite, so each of them contributes at most $\epsilon^2/d$. The term $P_S^{\otimes n}$ has a weight of order 1. A term with one factor $I$ and $n-1$ factors $P_S$ has a weight of order $\epsilon$. Letting $\epsilon\to0$ shows that both kinds of term contribute 0. So for every Kraus operator $K$

$$
\nu^{\mathsf T}K(x_1\otimes\dots\otimes x_n)=0\quad\text{if at least }n-1\text{ of the vectors }x_i\in V\text{ lie in }S. \tag{4}
$$

**Step 2: rotation.** Suppose $x_1,\dots,x_n\in S$ and $y=K(x_1\otimes\dots\otimes x_n)\ne0$. By (4), $\nu^{\mathsf T}y=0$. Let $w$ be the real or the imaginary part of $y$, whichever is nonzero. Then $w\in S$ and $w^{\mathsf T}y\ne0$. The matrix $X=\nu w^{\mathsf T}-w\nu^{\mathsf T}$ is real and antisymmetric, so $e^{tX}$ is a rotation. Put $g(t)=K(e^{tX}x_1\otimes\dots\otimes e^{tX}x_n)$. All arguments lie in the hyperplane $e^{tX}S$ with normal $e^{tX}\nu$. Statement (4) holds for every hyperplane, so $(e^{tX}\nu)^{\mathsf T}g(t)=0$ for all $t$. The derivative at $t=0$ is

$$
(X\nu)^{\mathsf T}y+\nu^{\mathsf T}g'(0)=0 .
$$

Since $X\nu=-w$, this gives $\nu^{\mathsf T}g'(0)=w^{\mathsf T}y\ne0$. But $g'(0)$ is a sum of $n$ terms, in each of which one slot holds $Xx_i$ and the other $n-1$ slots hold vectors of $S$. By (4) each term has zero component along $\nu$. This is a contradiction. Hence $K$ vanishes on $S^{\otimes n}$ for every hyperplane $S$.

**Step 3.** A singular real density matrix $R$ has its range inside some hyperplane $S$. Then $R^{\otimes n}$ is a sum of projectors onto products of vectors of $S$, so $E_n(R^{\otimes n})=0$. The probability of delivery within $n$ copies is 0 for every $n$, and so is the probability of delivery after finitely many copies. $\square$

In particular, no fixed number of copies suffices for a protocol that must succeed with positive probability on every input. The book proves that statement directly.

## What the program checks

[`square-readout-random-stopping.py`](square-readout-random-stopping.py) checks finite cases in exact arithmetic. It cannot replace the proof.

- The antisymmetric projector on $d$ copies has probability $\det R$, for sample matrices with $d=2,3$.
- The two bounds for $f$, for sample matrices with $d=2,3,8$.
- Formula (2) for $d=8$ and matrices $A$ with two eigenvalues of multiplicity four, where the integral reduces to a rational one. This includes the success probability $\delta^2\operatorname{tr}(R^2)/16$.
- Part 2 as linear algebra over the prime field with 1000003 elements. For $d=2$, $n\le5$ and $d=3$, $n\le4$, every map with property (4) for the listed hyperplanes vanishes on $S^{\otimes n}$ for each of them. Nonzero maps first appear at $n=d+1$.

Part 1 is a construction from a density formula for Gaussian directions and a stage-by-stage coin in the manner of Keane and O'Brien, *A Bernoulli factory*, ACM Transactions on Modeling and Computer Simulation 4 (1994), 213–219. That paper is named for orientation only. Its text was not consulted for this note, and the proof above does not use it.

First posted as a discussion comment on the book repository.
