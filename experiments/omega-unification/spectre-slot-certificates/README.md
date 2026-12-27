# Spectre slot counts and first-stop readout

These two certificates support the Spectre passages in Chapter 15 of *OMEGA Unification*. Both use a two-type slot model. A single tile has seven single-tile slots and one Mystic slot. A Mystic has six single-tile slots, one Mystic slot and one vacant slot. A frame selects two three-bit slots in order and fails if either selected slot is vacant. Slot labels specify the experiment. Assigning them to actual positions in a tile requires separate placement data.

## Weights on successful frames

Number the slots from 0 to 7. Write `(a,b,d)` for the labels of the two Mystic slots and the vacant slot, with `b != d`. A successful frame `(u,v)` has weight $z^k$, where $k$ counts the common 1-bits of $u$ and $v$. In $A(z)$, columns index starting types and rows index arrival types. The entry adds the weights of successful frames between those types.

All 448 assignments have the same unweighted matrix
$A(1)=\left(\begin{smallmatrix}55&48\\8&7\end{smallmatrix}\right)$.
There are 100 distinct polynomial matrices. From a single tile, the prefix sum beginning with the empty word is
$T(s)=\boldsymbol 1^\mathsf T(I-A(2^{-s})/64)^{-1}e_S$,
and $T(0)=4160/129$.

For $z>0$ the entries are positive and the Perron root increases strictly with $z$. The series converges when the root is below 64. The program locates the crossing by testing that both diagonal entries are below 64 and that $\det(64I-A(z))>0$. These are equivalent to the root being below 64 for this positive two-by-two matrix. The crossing is simple because there is a nonconstant entry and the left and right Perron vectors are positive.

| Extremum | Bracket for $z$ | Slot assignments |
| --- | --- | --- |
| Smallest | $(1.04093865862447,1.04093865862450)$ | `(0,1,0)`, `(0,2,0)`, `(0,4,0)` |
| Largest | $(1.04657510025880,1.04657510025884)$ | `(7,3,7)`, `(7,5,7)`, `(7,6,7)` |

The program uses exact rational bisection. The displayed abscissae $-\log_2 z$ range from about $-0.065676$ to $-0.057885$. With the book's classical RH input for the calibration point $s=\rho_1-1/2=i\gamma_1$, the program evaluates $T(s)$ in complex balls. It gives approximately $1.097860331+0.087575967i$ at `(0,1,0)` and $1.147545063+0.078227631i$ at `(7,6,7)`. The finite slot counts and the real crossings are independent of this calibration.

Run `python3 -B weighted_slots.py` with Python 3.10 or later and `python-flint==0.9.0`. The source comes from the [original weighted slot computation](https://github.com/the-omega-institute/trureturing-books/issues/6142#issuecomment-7371262918).

## A single readout of the first stop

For a record of length $n$, let $j$ be the number of initial successful frames, with $j=n$ for a prefix that survives the cutoff. The first $j$ signs in the record are $+1$ and the remainder are $-1$. Each $j$ can occur because there is a successful frame from a single tile back to a single tile and a frame from a single tile that hits the vacancy on its second slot. The linear readout is $Y=AS_j$ with one unknown gain $A\in[a,b]$ in each candidate history, where
$H_n=\sum_{r=0}^{n-1}8^{-r}$ and
$S_j=2\sum_{r=0}^{j-1}8^{-r}-H_n$.

For $n\ge2$, $S_0<0$, $0<S_1\le7/8$, and $31/28\le S_j<8/7$ for $j\ge2$. The endpoint intervals of the [fixed gain certificate](https://github.com/the-omega-institute/trureturing-books/blob/3a354252bf638515196431ad49dcf11c378144a2/books/quantum-geometry/replay/klein-bottle-crossing-gap.py) give $7b/8<31a/28$ and $32a<31b$. This separates zero successes, one success, and two or more successes in the absence of additive error. Every deep-class interval $[aS_j,bS_j]$ contains the common value $aH_n$, since $S_j\le H_n<8/7$ and $bS_j\ge31b/28>8a/7$. In this model, a surviving prefix at the cutoff is in the deep class whenever $n\ge2$.

For independent uniformly sampled frames, the successful counts from a single tile at depths 1 and 2 are 63 and 3905. Thus the probabilities of the three classes are $64/4096$, $127/4096$ and $3905/4096$. Run `python3 -B first_stop.py` to check the exact endpoint inequalities and counts with the standard library. The source comes from the [original first-stop computation](https://github.com/the-omega-institute/trureturing-books/issues/6142#issuecomment-7386968963).
