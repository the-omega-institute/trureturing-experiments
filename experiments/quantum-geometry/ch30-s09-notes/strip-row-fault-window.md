# The shortest window that excludes short vertical shifts under whole-row faults

This note supports the paragraphs "Periodic fits under whole-row faults (hand derivation)" in Section 30.9.2 of *Geometric Intuition for Quantum Computing*.

## 1. Setting

Put $a=4-\sqrt{15}$. A window of the strip is a word $w_i=\lfloor(i+1)a+t\rfloor-\lfloor ia+t\rfloor$ of length $N$, with 1 for $M$ (two-turn) and 0 for $S$. These words are the factors of the substitution word, by Lemma 1 of [strip-short-period-window.md](strip-short-period-window.md): the phases $\lbrace ia\rbrace$ are dense, and a floor word of length $N$ is constant on an interval of phases that is closed on the left and open on the right.

A report may contain $E$ rows marked as missing. Each fit may use up to $F$ arbitrary wrong rows. Two label words fit a common report if and only if they differ in at most $B=E+2F$ rows. Indeed each row where they differ is missing or is wrong for one of the two fits, and conversely $B$ differences can be shared out among the three allowances.

**Claim.** Let $B=30743$. Every window of at least $242048$ rows excludes all vertical shifts by $p=1,\dots,495$ rows. A window of $242047$ rows exists that admits the shift $p=248$. So $242048$ is the smallest length after which every window excludes all these shifts.

## 2. Majorities in residue classes

A $p$-periodic word gives one letter to each residue class of row numbers modulo $p$. The smallest number of changes is the sum over the classes of the number of minority letters.

The rows of one class read the rotation by $pa$: row $i$ has the letter $M$ if and only if the fractional part of $ia+t$ lies in $J=[1-a,1)$. Write $\lVert y\rVert$ for the distance from $y$ to the nearest integer, $\delta=\lVert pa\rVert$, and define

$$
r_p=\begin{cases}\lceil a/\delta\rceil,&\delta<a,\\\lceil a/\lVert2pa\rVert\rceil,&\delta\ge a .\end{cases}
$$

**Lemma.** Among $m\ge2r_p$ consecutive rows of a class, at most $m/2$ have the letter $M$.

*Proof.* *Case $\delta<a$.* The class moves by a fixed signed step of size $\delta<a<1/7$. A run of $M$ stays in $J$, which is half-open of length $a$. So a run has at most $\lceil a/\delta\rceil=r_p$ rows. Between two runs the class crosses the complement of $J$, of length $1-a$, and spends at least $\lfloor(1-a)/\delta\rfloor$ rows there. With $y=a/\delta>1$ and $(1-a)/a>6.8$, this number is above $6.8y-1>4y>2\lceil y\rceil$ (as $2\lceil y\rceil<2y+2<4y$). So it is at least $2r_p$. If the $m$ rows meet at most one run, they contain at most $r_p\le m/2$ letters $M$. If they meet $g\ge2$ runs, they contain at most $gr_p$ letters $M$ and at least $2r_p(g-1)\ge gr_p$ letters $S$.

*Case $\delta\ge a$.* Two points of $J$ are less than $a$ apart, so no two consecutive rows have the letter $M$. If more than half of the $m$ rows had it, the letters would alternate, starting and ending with $M$. Then $m=2g-1$ with $g$ letters $M$, whose phases move inside $J$ by a fixed signed step of size $\lVert2pa\rVert$. (If $\lVert2pa\rVert\ge a$ then $g=1$.) So $(g-1)\lVert2pa\rVert<a$, hence $g\le r_p$ and $m\le2r_p-1$. $\square$

## 3. Length 242048 and above

The program computes $r_p$ for $1\le p\le495$. The largest values of $2pr_p$ are $242048$ at $p=248$, $62352$ at $p=433$ and $25160$ at $p=370$. If $N\ge242048$, each class modulo $p$ has at least $\lfloor N/p\rfloor\ge2r_p$ rows. By the lemma $S$ is a majority letter in every class. So the smallest number of changes is the number of letters $M$ in the window. This number is at least $\lfloor Na\rfloor\ge\lfloor242048a\rfloor=30744>30743$. Hence no $p$-periodic word fits.

## 4. Length 242047

Take $t=\tfrac12$. This window has $30744$ letters $M$. For $p=248$ the class of remainder $247$ has $975$ rows, $488$ of them with $M$. Its phase moves by $496a-63=a^4$ after two rows. This is the case $k=3$ of the identity $qa-u=a^{k+1}$ in [strip-total-count-fit.md](strip-total-count-fit.md), section 2. So every other phase stays in $J$, whose length is $a$. No other class has a strict majority of $M$. Giving $M$ to this class and $S$ to all others changes $30744-488+487=30743$ rows. Shorter prefixes of this window need no more changes, so they also admit the shift $248$. $\square$

A finite block of any length can be repeated with its own length as period. The claim therefore concerns only the listed shifts.

## 5. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/strip-row-fault-window.py` computes all $r_p$ with a rational enclosure of $\sqrt{15}$. It also counts the letters $M$ directly in more than $400$ sliding stretches of $2r_p$ rows for each $p$, and it rebuilds the witness, which occurs in $\sigma^7(S)$ at the zero-based position $226675$.

First posted as a discussion comment on the book repository.
