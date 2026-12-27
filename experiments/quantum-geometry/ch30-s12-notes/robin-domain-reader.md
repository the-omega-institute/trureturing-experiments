# Deciding entry into Robin's domain from unordered records

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph asking whether the eight-level prototile can decide the domain $h>5040$ of Robin's criterion (the two-frame criterion, the example $4992$, $7232$, the counts $108$, $393$, $795$, the seven states for the three-valued answer and the five dimensions for the one-sided question).

## Setting

Start from the sentinel $1$ and write a gate $d$ per frame by $h\gets64h+d$. An unordered slot $\{i,j\}$ allows the digits $8i+j$ and $8j+i$. Taking the smaller digit in every frame gives the least compatible address $h_-$, and the larger digit gives the greatest $h_+$, because $64h+d$ increases in both $h$ and $d$. A record is *outside*, *partly inside* or *inside* when $h_+\le5040$, $h_-\le5040<h_+$ or $h_->5040$.

After one frame $h\le127$, and after three or more frames $h\ge64^3$, so only two frames matter. There $h=4096+64a+b$, and $h>5040$ exactly when $64a+b>944=64\cdot14+48$, that is, when $a>14$ or $a=14$, $b>48$. Only the slot $\{1,6\}$ has the digit $14$, and its other digit is $49$, so the record $\{1,6\},\{0,0\}$ allows $4992$ and $7232$.

## Proposition 1. The two-frame counts

Of the $36^2=1296$ two-frame records, $108$ are outside, $393$ partly inside and $795$ inside. The program counts them directly. By hand: classify the first slot by its two digits against $14$. Three slots have both digits below $14$ ($\{0,0\},\{0,1\},\{1,1\}$), $22$ have both above, ten straddle $14$ without equaling it, and $\{1,6\}$ has least digit $14$ and greatest $49$. The second slot matters only for $\{1,6\}$, where it matters through its least digit; exactly $\{6,6\},\{6,7\},\{7,7\}$ have least digit above $48$. So the outside records number $3\cdot36$, the inside ones $22\cdot36+3$, and the rest are partly inside: $108$, $795$ and $1296-903=393$. $\square$

## Proposition 2. Seven states for the answer none, partly or all

A reader reads one identified slot per frame and must report the class of every finite prefix. Its states can be the pair $(\min(h_-,5041),\min(h_+,5041))$. Refining these by the answers on all suffixes leaves seven classes: the start, four one-frame classes (both digits below $14$, straddling, least digit $14$, both above), the state "partly inside now and inside after any further frame", and the absorbing state "inside". The one-frame class "both above" behaves like a two-frame outside record, since both report "none" now and "all" after one more frame. The four one-frame classes are separated by the answers after one more frame of least digit at most $48$ or above $48$. The start is separated from the first class by the suffix of two zero frames, and the last two states already differ on the empty suffix.

*Lower bound for any quantum reader.* Let each slot apply a fixed channel to one register and measure once at the end, with zero error. If a suffix gives different correct answers after two prefixes, the effect for the first answer pulled back along that suffix has expectation $1$ on the first state and $0$ on the second, so the two states have orthogonal supports. The seven classes are pairwise separated, so at least seven dimensions are needed. Seven orthonormal basis states with measure-and-prepare transitions attain the bound, so one eight-level register suffices. $\square$

## Proposition 3. Five dimensions for "all inside", even with one-sided error

Now the reader only has to click with positive probability on records that are inside and never click on the others. The least classical reader has five states: the start, least first digit below $14$, least first digit $14$, "inside after any further frame" (least first digit above $14$, or two frames read without being inside), and "inside". Their sets of accepted suffixes are strictly increasing in this order; the program checks the inclusions with the product automaton. Example suffixes in the successive differences are two frames of digit $0$, one frame of digit $63$, one frame of digit $0$, and the empty suffix; each digit $0$ or $63$ is a diagonal slot.

*Lower bound.* Let $\rho_1,\dots,\rho_5$ be states reached by prefixes in the five classes, in this order, and let $w_k$ be a suffix accepted from class $k+1$ but not from class $k$. Pull the click effect back along $w_k$ to a positive operator $E_k$. Every class $j\le k$ rejects $w_k$, so $\operatorname{Tr}(\rho_jE_k)=0$ and the support of $\rho_j$ lies in $\ker E_k$. Class $k+1$ accepts $w_k$, so $\operatorname{Tr}(\rho_{k+1}E_k)>0$ and its support leaves $\ker E_k$. Hence the span of the supports grows strictly at each of the five steps and has dimension at least five. Five orthogonal states updated frame by frame attain it. The same proof applies when the ordered digit is read directly; the program checks that this reader also has five states in a strict chain. $\square$

## What the program checks

`robin-domain-reader.py` uses only the Python standard library. It checks the one-, two- and three-frame domain facts and the example, counts the $1296$ two-frame records and the first-slot classes $3,10,1,22$, minimizes both readers by refinement, and checks the strict chain of accepted-suffix sets for the unordered and the ordered alphabet.
