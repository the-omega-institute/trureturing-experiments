# One off-axis share under a prefix cap

Supports Section 30.6.3 of *Geometric Intuition for Quantum Computing*, the paragraphs "A single off-axis share" and the two after it: the first prefix cap $5{,}536{,}609$ admitting equal reports, the unique common share $207018083463129/507758928862939$, the two witness pointers with denominator $5169541$, the least gap $828512/3004490703331$ and the raw-error threshold $207128/3004490703331$.

Program: [`mounted-share-prefix-cap.py`](mounted-share-prefix-cap.py).

## Setting

$n=(3,1,-3)$, $|n|^2=19$, and the reported scalar is $\Phi_n(x)=(n\cdot x)^2/19$. The two routes start at $j$ and $w=(32039j-6840k)/181^2$, with least denominators $1$ and $181^2$. Each route may be mounted independently by conjugations with $s+w'$, $s\in\{1,13\}$, $w'\in\{-2,2\}^3$ (squared norms $13$ and $181$), and by free proper signed coordinate permutations. The *prefix cap* bounds, at every prefix of the mounting words (the empty word included), the least common multiple of the least denominators of the two mounted pointers.

## Proofs

1. **Denominators of the share.** Let $D$ be the least denominator of $x$, $Dx=(a,b,c)$, and $p\in\{13,181\}$ with $p\mid D$. If also $p\mid n\cdot Dx=3a+b-3c$, then $b\equiv3(c-a)$ and $a^2+b^2+c^2\equiv0\pmod p$ give $a^2+9(c-a)^2+c^2\equiv0$, i.e. $(10a-9c)^2\equiv-19c^2\pmod p$. The program checks that $-19$ is a quadratic nonresidue modulo $13$ and $181$ and, independently, that $a^2+9(c-a)^2+c^2\not\equiv0$ for every nonzero $(a,c)$ modulo each prime. Hence $c\equiv0$, then $a\equiv0$, then $b\equiv0$, contradicting minimality. So $p$ appears in the reduced denominator of $\Phi_n(x)$ with exponent $2v_p(D)$; the program checks this on every visited pointer.
2. **Exact enumeration.** The program searches all mounting pairs in order of their peak prefix denominator (a shortest-path search in which a state is the pair of mounted pointers), with at most one squared-norm-$181$ gate per route. The first peak at which the two routes share a value of $\Phi_n$ is $181^2\cdot13^2=5{,}536{,}609$, and at that cap there is exactly one shared value, $207018083463129/507758928862939$.
3. **Witnesses.** Replaying the stored words gives two pointers with denominator $5169541$ and numerators $(4095228,3136011,344524)$ and $(-12516,3749643,-3558676)$. Their cross product is nonzero, so they span distinct lines. The program checks that each gate is the Hamilton conjugation $x\mapsto qx\bar q/N(q)$ and that the free moves are quarter turns about $i$ and $k$.
4. **Gap and noise.** With at most one squared-norm-$181$ gate in total at the same cap, the least difference between the two routes' shares is $828512/3004490703331$. Each raw channel may err by at most $\eta$, so each averaged share moves by at most $2\eta$ and two report intervals first meet when $4\eta$ equals the gap. Discrimination is guaranteed exactly for $\eta<207128/3004490703331$; equal errors in both channels at every exposure attain the bound.

All arithmetic is exact.

## Running

```sh
python3 experiments/quantum-geometry/ch30-s06-s10-notes/mounted-share-prefix-cap.py
```

Standard library only; about one second. Last line `PASS 31286 checks` (most checks are the per-pointer valuation test of step 1).

First posted as a discussion comment on the book repository.
