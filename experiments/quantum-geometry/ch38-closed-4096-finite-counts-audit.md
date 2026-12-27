# Recomputing the finite counts of Sections 38.60 to 38.68

Sections 38.60 to 38.68 of *Geometric Intuition of Quantum Computing* state about three hundred and fifty finite facts about the closed $4096$ transformation monoid and the objects built on it: cardinalities of finite sets, exact rational ratios, polynomial identities and the results of small enumerations. The pages label them `NUM` and collect ten of them per section in a closing ledger. The pages cite no formal declaration and no program. This note records an independent recomputation of these statements from the definitions on the pages.

The evidence is labelled as follows.

- **exact computation**, with the name of the program: integer arithmetic or `fractions.Fraction`, mostly exhaustive enumeration. Decimals are compared after exact rational rounding to the number of places on the page; irrational numbers are enclosed between rational bounds before rounding.
- **derivation**: the argument is written out here.
- **not checked**: a statement that has not been checked.

No conclusion rests on floating point.

The programs are in `experiments/quantum-geometry/replay/`. There is one per section, `ch38-s60-num-audit.py` to `ch38-s68-num-audit.py`. The first five import `ch38_s60_s64_num_audit_common.py` and the last four import `ch38_s65_s68_num_audit_common.py`. The two helper modules were written by different people and implement the same objects independently: the field $\mathbb F_4$, the set $\Omega_{64}=\mathbb F_4^3$, the monoid $\mathcal M_{4096}$ with its action and composition law, and (in the second module) the cochain complex on the twelve minimal arcs.

The *pages* are the files `books/quantum-geometry/en/ch38-s60-*.md` to `ch38-s68-*.md` of the book repository and the Chinese files of the same names. Line numbers refer to commit `f6088dc1c2` and are the same in both languages. The definitions that the nine sections use from earlier sections were read from Sections 38.29, 38.50, 38.57, 38.58 and 38.59 at the same commit.

## 1. Result

Every finite statement that was recomputed agrees with the pages, with the exceptions in Section 2. A *row* is one compared quantity; a sentence with several numbers gives several rows.

| Section | Rows compared | Same | Program |
| --- | --- | --- | --- |
| 38.60 | 28 | 28 | `ch38-s60-num-audit.py` |
| 38.61 | 38 | 38 | `ch38-s61-num-audit.py` |
| 38.62 | 57 | 57 | `ch38-s62-num-audit.py` |
| 38.63 | 31 | 31 | `ch38-s63-num-audit.py` |
| 38.64 | 34 | 34 | `ch38-s64-num-audit.py` |
| 38.65 | 47 | 47 | `ch38-s65-num-audit.py` |
| 38.66 | 49 | 49 | `ch38-s66-num-audit.py` |
| 38.67 | 28 | 28 | `ch38-s67-num-audit.py` |
| 38.68 | 33 | 33 | `ch38-s68-num-audit.py` |

(Exact computation, the nine programs.) The counts are those of the programs as archived, which compare against the corrected sentences of Section 2. One further row of Section 38.68 is under-defined (Section 3), and ten statements are not finite: one of them is proved in Section 4 and the other nine were not checked.

Each program prints one line per row with the value on the page and the recomputed value, and ends with `RESULT: as stated` and exit status 0. Each has a control that must fail: the first five accept `--control`, which alters one expected value; the last four alter the first expected value internally and accept `--mutate <row id>`. In every control run the altered row is reported as different and the exit status is 2.

## 2. Three sentences that were not right as written

The audit was made on the pages at commit `f6088dc1c2`. Three sentences there were changed afterwards, and the archived programs compare against the changed sentences.

**Section 38.61, line 75: how many full states determine the orbit.** The page said that an observer who knows the throat $42$ can reconstruct the single-cell orbit from $6$ consecutive centred full states, and from $7$ raw full states if the offset $42$ is not known. The sentence did not say what the observer knows about the map. If the map $\mathcal S_{42}$ itself is known, one state is enough. If it is only known to be linear on $\mathbb F_2^6$ (affine for the raw stream), which is the reading that the words "linear complexity" in the same sentence point to, the least numbers are $7$ and $8$, and with $6$ and $7$ states there are still $64$ possible next states.

*Derivation.* Let the unknown linear map be $A$ and let $d_0,\dots,d_{n-1}$ be the observed centred states. They give the $n-1$ equations $Ad_t=d_{t+1}$, so $Ad_{n-1}$ is determined exactly when $d_{n-1}$ lies in the span of $d_0,\dots,d_{n-2}$. The minimal polynomial of the centred stream is the primitive polynomial $x^6+x+1$, so any six consecutive states are linearly independent: with $n=6$ the vector $Ad_5$ is free ($64$ values), and with $n=7$ it is fixed. For the raw stream $w_{t+1}=Aw_t\oplus c$ the same argument applies to the extended vectors $(w_t,1)\in\mathbb F_2^7$, which gives $8$. *Exact computation* (`ch38-s61-num-audit.py`, rows `38.61-C21`, `38.61-C22` and `38.61-C22b`): for every one of the $63$ starting states the next state is forced from $7$ centred states and not from $6$, and from $8$ raw states and not from $7$; a second method, which enumerates the candidate rows of the map bit by bit, gives the same counts. The numbers $12=2\times6$ and $14=2\times7$ of single-bit taps in the same sentence are correct (rows `38.61-C18` and `38.61-C19`).

**Section 38.65, lines 52 and 138: how many initial states freeze.** The page said that under every zero-temperature single-bit cooling rule that only accepts $\Delta E<0$, at least $19$ of the $64$ initial states of the $37$-term benchmark stay frozen at $E>0$. This is true and not sharp. From exactly $28$ initial states no strictly descending single-bit path reaches the ground state $42$, so at least $28$ states freeze under every such rule, and a rule that sends every other state along a path to $42$ freezes exactly $28$. Under the rule of the page (steepest descent, ties broken by the smallest pole index) exactly $35$ states freeze. (Exact computation: `ch38-s65-num-audit.py`, rows `s65-16a`, `s65-16e-R2` and `s65-16e-R1`; the last two take "any flip with $\Delta E<0$" and "any steepest flip" as the class of rules and both give $28$.) The local minima are $42$ ($E=0$), $21$ ($E=1$) and the six antipodal states $9,18,27,36,45,54$ ($E=4$).

**Section 38.68, line 141: the distance from the Planck values.** The Chinese page said that the three shares $4459/6656$, $1854/6656$ and $343/6656$ differ from the Planck values quoted on the page by "about $1.4$ to $1.5$ percentage points"; the English page said "within about $1.4$ to $1.5$". With the page's own values $68.47\%$, $26.45\%$ and $4.93\%$ the differences are $-1.4778$, $+1.4046$ and $+0.2232$ percentage points, so the baryon share is not in that range. The sentence now gives the largest difference, about $1.5$ percentage points, and the three values. (Exact computation: `ch38-s68-num-audit.py`, rows `s68-17a`, `s68-18` and `s68-19`; row `s68-18b` repeats the count on the $4096\times2197$ product cells without the eight-to-one folding and gets the same differences.)

## 3. Under-defined

Section 38.68 derives $\Omega_c\approx26.45\%$ and $\Omega_b\approx4.93\%$ from $\Omega_ch^2=0.1200$ and $\Omega_bh^2=0.02237$ and does not give the Hubble parameter $h$. With $h=0.6736$ both values round as stated (exact computation, row `s68-20a`). This value of $h$ is not on the page and was not compared with the source (not checked), so the pages were left as they are.

## 4. Statements that are not finite

These were set aside. Not checked: the growth $2^{\Theta(w)}$ of dynamic-programming tables in the separator width and the statements about treewidth $\omega(\log n)$ (Sections 38.60 and 38.64); the uniqueness of the conserved quadratic norm for every $p\ne2$ (38.61; the cases $p=1,\dots,10$ are in the program); the limits of $p_K$ as $K\to\infty$ (38.62); the hardness and derandomisation results quoted in 38.63; the results on adiabatic gaps and query lower bounds quoted in 38.65; the coarse-graining bound of 38.66, which the page marks as open; Niven's theorem (38.67); and the Planck and DESI values with their uncertainties and the "about $120$ orders of magnitude" (38.68).

One general statement is proved here. Section 38.62 (line 68) asserts that for every integer $b\ge2$ the map $\mathcal R_b(p)=(1-(1-p)^3)^b$ has exactly one fixed point $p_c(b)$ in $(0,1)$ and that $\mathcal R_b'(p_c(b))>1$.

*Derivation.* Put $q=1-p$, $g(p)=1-q^3=p(1+q+q^2)$ and $\varphi(p)=b\ln g(p)-\ln p$, so that the fixed points in $(0,1)$ are the zeros of $\varphi$. Then $p\varphi'(p)=b\psi(p)-1$ with $\psi(p)=pg'(p)/g(p)=3q^2/(1+q+q^2)$. The function $\psi$ decreases strictly from $1$ at $p=0$ to $0$ at $p=1$, so for $b\ge2$ the derivative $\varphi'$ changes sign exactly once, from positive to negative. Since $\varphi(p)\to-\infty$ as $p\to0$ and $\varphi(1)=0$, the function $\varphi$ rises to a positive maximum and falls to $0$, and it has exactly one zero in $(0,1)$, on the rising part. There $b\psi(p_c)>1$, and $\mathcal R_b'(p_c)=\mathcal R_b(p_c)\,b\,g'(p_c)/g(p_c)=b\psi(p_c)$. The argument holds for every real $b>1$. *Exact computation* (`ch38-s62-num-audit.py`): for $b=2,\dots,40$ a Descartes count finds one root, and $p_c(3),\dots,p_c(7)$ round to $0.3177$, $0.4203$, $0.4893$, $0.5393$, $0.5774$.

## 5. Statements for general $K$ or $N$

The following rules were compared for the listed cases only; the general case follows from the stated one-line reason (derivation).

- $P(E_d)=1-2^{-d}$ (38.60): $d=1,\dots,12$; the complement is the single all-ones state.
- $N_{\mathrm{fov}}(K)=63K+1$ (38.61, 38.68): $K=0,\dots,4$ by enumeration of the summary map of Section 38.57; one class for the focus and $63$ per depth.
- The denominators $2^{(3b)^k}$ of $p_k$ (38.62): $b=2,\dots,7$, $k\le3$; if $p$ is an odd number over $2^m$, so is $1-(1-p)^3$ over $2^{3m}$.
- $W_{L_2}(K)=64^{-K}$ and $\Delta\tau=\lfloor4096/64^K\rfloor$ (38.65): $K=1,\dots,4$.
- The uncoupled visibility $(7/13)^{3K}$ (38.66): $K=1,2$; cells are independent. The coupled case is an open problem on the page.
- The Zeno sequence $P(N)=(N^2/(N^2+1))^N$ (38.67): monotone and above the stated bound for $N\le200$; Bernoulli's inequality for general $N$.
- The Pell staircase $S_k^2=8-4/c_k^2$ (38.67): the first three rungs.

## 6. Readings

Some numbers depend on a convention that the pages fix elsewhere or leave implicit. The programs compute the alternatives as information rows.

- The twelve-arc complex: the page numbers ($2113$ as a closed non-gradient cochain, $27$ dark words in the kernel) hold with the third circle ordered $(X,Z)$ as in Section 38.59. With the order $(Z,X)$ the corresponding numbers are $577$ and $33$.
- The eight-to-one folding in 38.68 is well defined for $g\mapsto g\bmod 8$ only.
- The symbol $\mathrm{tw}$ refers to the primal variable graph in 38.60 and to the graph of charts in 38.64. Each number is correct for its own graph.
- In 38.65 the list of $13$ states that must fall into $21$ is the list for the shells $k\le2$. Without that restriction the set has $16$ states for rules that accept any flip with $\Delta E<0$ and $19$ for steepest-descent rules.
- In 38.66 the value $3947/4096$ is the exact optimum: it equals $4096-149$, and $149=2197-4\times512$ is the least possible number of misclassified words.

## 7. What this note does not cover

The statements labelled `MODEL`, the quoted literature and the open problems at the end of each section were not examined, except that numbers quoted from the same page were compared. The list of rows was made by reading the pages; nothing guarantees that it is complete. The proofs that the pages give for general statements were not re-derived, apart from Sections 2 and 4. Nothing here is formalized.

## Replay

~~~sh
python3 -B experiments/quantum-geometry/replay/ch38-s60-num-audit.py
python3 -B experiments/quantum-geometry/replay/ch38-s61-num-audit.py
python3 -B experiments/quantum-geometry/replay/ch38-s62-num-audit.py
python3 -B experiments/quantum-geometry/replay/ch38-s63-num-audit.py
python3 -B experiments/quantum-geometry/replay/ch38-s64-num-audit.py
python3 -B experiments/quantum-geometry/replay/ch38-s65-num-audit.py
python3 -B experiments/quantum-geometry/replay/ch38-s66-num-audit.py
python3 -B experiments/quantum-geometry/replay/ch38-s67-num-audit.py
python3 -B experiments/quantum-geometry/replay/ch38-s68-num-audit.py
~~~

The programs need only the Python standard library, write no files and take a few seconds each.
