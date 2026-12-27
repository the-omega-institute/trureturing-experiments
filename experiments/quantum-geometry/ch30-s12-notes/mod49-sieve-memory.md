# Memory of a frame-by-frame reader for the mod-49 sieve

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on how much classical memory the sieve needs (the counts $693$, $1038$, $49$ and $113$, the bit lengths $11$ and $7$), and through it the dimension $1038$ in the next paragraph on quantum memory.

## Setting

Start from the sentinel $h_0=1$. Each frame writes a gate $d=8i+j$ with $i,j\in\{0,\dots,7\}$ and updates $h\gets64h+d$. The reader sees only the unordered slot $\{i,j\}$, which allows the two digits $8i+j$ and $8j+i$. After a finite record the compatible addresses are all $h$ obtained by choosing one of the two digits in each frame. Let $A\subseteq\mathbb Z/49$ be the set of their residues modulo $49$; it starts as $\{1\}$ and is updated by

$$
A'=(64A+8i+j)\cup(64A+8j+i)\pmod{49}.
$$

All compatible addresses avoid the factor $49$ exactly when $0\notin A$. A *reader* is a deterministic automaton that reads one slot per frame and must answer correctly after every finite prefix. Two prefixes are *separated* by a suffix when the correct answers after the two extended records differ. The least number of states of a reader equals the number of classes of prefixes that no suffix separates (Myhill–Nerode).

## Proposition 1. Exactly $693$ residue sets occur, and every two are separated

*The sets lie in one class modulo $7$.* Since $64\equiv1\pmod7$, every compatible address has $h\equiv1+\sum(i+j)\pmod7$, so $A$ lies in a single class $c+7\mathbb Z$. Write its elements as $c+7k$ and call $k\in\mathbb Z/7$ the positions. Because $64\cdot7k\equiv7k\pmod{49}$ and $(8j+i)-(8i+j)=7(j-i)$, one frame translates the positions and replaces the position set $K$ by the sumset $K+\{0,j-i\}$, where the sign of $j-i$ depends on which digit is taken as base point.

*Every reachable position set is an arithmetic progression.* A sumset with a two-point set $\{0,\delta\}$ preserves central symmetry. In $\mathbb Z/7$ every set of size $1$ or $2$ is a progression. A centrally symmetric set of size $3$ is $\{m-a,m,m+a\}$, and the centrally symmetric sets of sizes $4,5,6$ are complements of those of sizes $3,2,1$; the complement of a progression of difference $a$ is again a progression of difference $a$, since the $7$ terms $m+ka$ run through all of $\mathbb Z/7$. So every nonempty centrally symmetric subset of $\mathbb Z/7$ is a progression. There are $7,21,21,21,21,7,1$ progressions of sizes $1$ through $7$, $99$ in all.

*All of them occur in every class.* Reading the same slot with difference $\delta$ repeatedly gives the progression of difference $\delta$ and any length. Six frames of digit $0$ followed by the diagonal digit $9$ (slot $\{1,1\}$) map $x\mapsto64^7x+9\equiv x+9\pmod{49}$, because $64^7=(1+63)^7\equiv1+7\cdot63\equiv1\pmod{49}$. Since $9$ generates $\mathbb Z/49$, every translate is reachable. Hence exactly $7\cdot99=693$ sets occur.

*Separation.* Let $A\ne B$ and pick a residue $r$ in one but not the other. The diagonal translation above, repeated, moves $r$ to $0$ by the same suffix for both sets, and the two answers $0\notin A'$, $0\notin B'$ then differ. So every two of the $693$ sets are separated, even by suffixes of diagonal slots. $\square$

If every frame reveals the ordered digit, $A$ is a single residue, and the same translation argument separates all $49$ residues.

## Proposition 2. With the threshold $5040$ the least readers have $1038$ and $113$ states

The answer is now "all compatible $h$ satisfy $h>5040$ and $49\nmid h$". Store with $A$ the number $m=\min(5041,\min h)$. Since $64h+d$ increases with $h$ and $d$, the least compatible address is updated by $m'=\min(5041,64m+\min(8i+j,8j+i))$, starting from $m=1$. The conjunction of the two universal statements is $0\notin A$ and $m=5041$, even when the residue $0$ and the least address come from different addresses. So the pair $(A,m)$ determines the answer after every suffix, and the least reader has as many states as there are classes of reachable pairs under refinement by the answers on all suffixes.

The program finds $1231$ reachable pairs for unordered slots. Refining by the answer and then by the classes of all $36$ successors gives $2,346,1034,1038,1038$ classes in successive rounds. After round $\ell$, two pairs share a class exactly when every suffix of length at most $\ell$ gives the same answer; once the count is stable it is the Myhill–Nerode count. For ordered digits the numbers are $1059$ reachable pairs and $2,99,113,113$ classes. A state number of fixed width needs $\lceil\log_2 1038\rceil=11$ and $\lceil\log_2113\rceil=7$ bits. $\square$

## Quantum memory

Replace the memory by a quantum register on which each identified slot applies a fixed channel, with one measurement at the end, and require zero error. If two prefixes are separated by a suffix $w$, pulling the measurement effect for the answer of the first back along the channels of $w$ gives a positive operator with expectation $1$ on the first state and $0$ on the second. So the two states have orthogonal supports. The $1038$ classes of Proposition 2 are pairwise separated, so the register needs at least $1038$ dimensions; encoding the classical states in an orthonormal basis and implementing each transition by measuring and preparing a basis state attains this.

## What the program checks

`mod49-sieve-memory.py` uses only the Python standard library. It enumerates the reachable residue sets and pairs, checks that each set lies in one class modulo $7$ and that each class carries exactly the $99$ progressions, refines the automata for unordered, diagonal-only and ordered suffixes and the threshold version, and compares the automaton with the full list of compatible addresses on all $1+36+36^2+36^3$ records of at most three frames. It also checks the book's example $\{2,2\},\{4,5\}$, whose compatible addresses $5285$ and $5292=49\cdot108$ have residues $42$ and $0$.
