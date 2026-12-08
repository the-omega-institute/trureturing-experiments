# External anonymous note: candidate structural lemmas for Erdős #7

**Status.** Anonymous external contribution for review and de-duplication. This is **not a solution** of Erdős #7 (the unrestricted problem is open), and the statements below are **candidate lemmas** with proof sketches; the exact constants are quoted from recorded rational computations but the derivations have not been independently audited. No priority claim is made and no Lean formalization is attached. The same text was posted in the `goldcheck` Issue #1 thread:
https://github.com/epsilon-lain/goldcheck/issues/1#issuecomment-7505080623

Contact is possible only through this repository thread. If the material is out of scope or already covered, this note can be closed as a duplicate without further action.

## 1. Near-cover ⇒ cover: a density-transfer lemma

**Setting.** A *system* is a finite family of congruence classes \(a_i \bmod d_i\) with pairwise distinct odd moduli \(d_i>1\). Let \(s\) be the number of distinct primes dividing \(\operatorname{lcm}(d_i)\), and \(h\) the natural density of the uncovered set.

**Claim 1 (candidate).** For every \(s\ge1\) there exist \(\delta_s>0\) and an odd integer \(N_s\) such that: if a system with at most \(s\) prime types has \(h<\delta_s\), then there is a complete covering of \(\mathbb Z\) by pairwise distinct odd moduli \(>1\), all dividing \(N_s\). One may take \(\delta_s\ge\exp(-Cs^3\log(2s))\) for an absolute constant \(C\).

**Equivalent form.** Erdős #7 has a positive answer iff, for some fixed \(s\), systems using at most \(s\) prime types have uncovered density arbitrarily close to \(0\). (The forward direction is trivial; the converse is Claim 1.)

**Finite core of the proof sketch.** Fix the \(s\) primes, \(Q=\prod p_i\), \(L=Q^T\), \(X=\tau(L)=\prod(T+1)\), widths \(B_i\), \(Y=\prod(T+B_i+1)\), \(A=Y-X\), and a prime \(q\nmid2Q\) with \(qA\le X\). Keep shallow rows (all exponents \(\le T\)); a boundary row projects to \(d_{c(e)}=\prod p_i^{\min(e_i,T)}\). Hall's condition for assigning \(q\) distinct divisors \(u\mid d_{c(e)}\) to every boundary shape reduces to \(qA\le X\). Blank coarse cells contain a fraction at least \(1-F\) of uncovered points, so \(n\le R=\lfloor X/q\rfloor-A\) when \(h<(R+1)(1-F)/L\). Keeping shallow rows, adding the classes \((a_e \bmod u_b,\ b \bmod q)\) for boundary shapes and \((C \bmod u,\ b \bmod q)\) for blank cells covers every integer with distinct odd moduli. Widths with \((p_i-1)p_i^{B_i}\ge2s(T+2)^{s-1}\) give \(F\le1/2\); \(T\asymp s^2\) gives the stated order.

**Explicit instance.** For \(s=167\), \(T=180000\), \(Q=\prod_{3\le p\le997}p\) (167 primes), the sufficient condition is \(h<1/(2Q^{180000})\), whose \(\log_{10}\) is about \(-7.5\times10^7\). The best explicit near-cover obtained on the same period has \(h<1/108640\approx9.2\times10^{-6}\), far above that threshold; the lemma isolates what a construction must beat.

**Relation.** McNew–Setty Cor. 4.8 (almost-covering number plus a suitable new prime) is a one-row special case in spirit; BBMST's density bounds concern a different axis. No exact statement of Claim 1 was found in a quick search, but priority is unknown.

## 2. No all-3 cover; two covers share three moduli

**Claim 2a (candidate).** No finite covering by pairwise distinct odd moduli \(>1\) can have every modulus divisible by \(3\).

**Corollary.** If an odd covering exists, then \(3\mid\operatorname{lcm}\) (Hough–Nielsen) and, by 2a, at least one modulus is not divisible by \(3\).

**Equivalent form.** There do not exist two complete covering systems by pairwise distinct odd moduli with disjoint modulus sets. (Given such a pair, add \(0\bmod3\) and lift the two systems to \(1\bmod3\) and \(2\bmod3\); conversely restrict an all-3 system to the classes in the two nonzero branches and divide moduli by \(3\).)

**Companion 2b (candidate).** Any two complete odd covers share at least three actual moduli \(d\), and they may be chosen with \(P^+(3d)\le10^7\), \(3d\le2^{288}\), \(\max_p\nu_p(3d)\le16\); at least two of them may be taken in the smaller range \(P^+(3d)\le10^5\), \(3d\le2^{120}\), \(\max_p\nu_p(3d)\le8\).

**Sketch.** A weighted 3-adic distortion measure is constructed on residues modulo powers of 3; the head (height up to 4000) is \(<0.765655\) and the single-row tail is \(<0.017043\), leaving \(>0.21730\) mass uncovered, a contradiction. Lifting two covers to an all-3 cover and applying the quantitative form of the argument bounds the mass that duplicated rows can carry; finite gap computations give the stated ranges.

## 3. A finite conflict–flow criterion

**Claim 3 (candidate).** Let a finite family of pairwise distinct odd moduli \(>1\) with residues cover \(\mathbb Z\), and split rows into \(A\) (\(3\mid d\)) and \(B\) (\(3\nmid d\)); by 2a both are nonempty. Then:

**(a)** there are rows \(a\bmod d\in A\), \(b\bmod e\in B\) such that among the primes dividing \(\gcd(d,e)\) exactly one prime \(p\in\{5,7,11,13,17,19,23,29,31,37,41,43,47,53,59\}\) makes the residues incompatible; writing \(g=\min(\nu_p(d),\nu_p(e))\), they already differ modulo \(p^{\min(6,g)}\), and if \(g>6\) they agree on the seventh and higher \(p\)-adic digits; moreover \(P^+(d),P^+(e)<2^{70}\), every exponent is \(\le24\), and \(d,e\le2^{5600}\);

**(b)** the bipartite graph of qualified pairs satisfies a max-flow inequality. With \(s(m)=\#\{r\in\{5,\dots,59\}:r\mid m\}\), \(W(m)=\prod_{r^t\parallel m}b_r/r^t\), \(k_p=\min(\nu_p(d_u),\nu_p(d_v),6)\), \(b_r=c_r/f_r\), \(c_r=(1-\delta_r)^{-1}\), \(f_r=(r-2)/(r-1)\) and the finite rational threshold table \(\delta_r\) for primes \(r\le4000\) (\(c_r=2\) for \(r>4000\)), give vertex \(v\) capacity \(2^{s(d_v)}W(d_v)\) and edge \(uv\) capacity \(2^{s([d_u,d_v])-1}(b_p/p^{k_p})W([d_u,d_v])\); the maximum flow must exceed \(0.0014124\). Conditioning on a common external residue gives the refined necessary condition \(\sum_{t\bmod u}\min\{W(u),F_t\}\ge0.0014124\) for odd \(u\) coprime to \(3\) and to \(\{5,\dots,59\}\).

**Use.** For an explicit candidate list one computes the exact rational max-flow; if it is at most \(0.0014124\), the list cannot be completed to a complete odd cover by adding rows that create no new qualified pairs (for instance, rows with all prime factors \(>59\)). The bounds \(2^{70},24,2^{5600}\) make this finite. The threshold comes from an exact certificate (protected gap \(0.00141242\ldots\), per-pair weight \(>1/12000000\)).

**Limits.** The constants \(b_r\) come from a specific distortion-sieve normalization; the \(\delta_r\) table is finite but not reproduced here (available on request). The criterion alone does not settle #7; trivial examples such as \(0\bmod15\), \(1\bmod5\) already exceed the threshold.

## 4. What the bundled verifier checks

`python3 verify_external_anonymous_candidates.py` (standard library only) recomputes, with exact integer/rational arithmetic:

1. Claim 1's explicit instance: minimal widths \(B_i\) for \(s=167,T=180000\) (291–1834), the exact ratio \(A/X\in(0.42245,0.42246)\), the packing-capacity lower bound \(\in(0.46702,0.46703)\) and its comparison with \(A/X\), and the order of magnitude of \(\log_{10}(2Q^{180000})\approx7.47\times10^7\).
2. Claim 2's quoted inequalities: head \(<0.765655\), tail \(<0.017043\), leftover \(>0.21730\).
3. Claim 3's quoted certificate inequalities: protected gap \(>0.0014124\) and per-pair weight \(>1/12000000\).

Items 2–3 are consistency checks of the quoted rational values; the underlying sieving derivations are **not** re-derived by the script. The script prints `PASS` only if every check holds.

## 5. Overlap and scope

This repository's `docs/reports/erdos7-odd-covering/` already contains an extensive finite-head/profile/carrier (convex transfer) family. The mechanisms above are different (Hall matching construction; distortion-sieve all-3 obstruction; conditional max-flow over unique-conflict pairs), but no report-by-report comparison was performed. Please treat this note as a candidate pointer and deduplicate; if overlapping, closing it is fine.

## 6. Requests

- Counterexamples to any of the three claims, or an audit of Claim 1's \(F\)-bound and Claim 2a's recursion.
- If Claim 1 is correct, a Lean formalization of its finite core (Hall matching + CRT construction) is independent of the analytic estimates.
- Exact certificates and checkers can be supplied on request.
