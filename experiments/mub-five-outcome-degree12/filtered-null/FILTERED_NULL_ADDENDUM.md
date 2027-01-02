# Ordinary-degree faithful-null saturation in the direct degree-12 certificate
This supplements, without altering, the frozen certificate MANIFEST SHA e1f0afea759cbbc41b45502933da084378ccf80625bd7e0661ec4256fbb547e1. It strengthens its caution concerning extra zero polynomial propagation inside the ordinary degree filtration.

Let V_d denote the span of operator words of length at most d, and J_d the linear span of the literal Fourier source sandwiches transported on both sides with pre-reduction degree at most d, reduced only using exact unitary adjacent products. For d≤6, J_d is a subspace of J_6 ∩ V_d. The full certified Hermitian Gram on V_6 has kernel exactly J_6: every source lies in the Gram kernel by direct trace constraints, and every remaining quotient sector has strictly positive definite selected Gram. Charge splitting and setting/scaling permutations identify all charge sectors with one of the five representative blocks.

We independently regenerated J_d using the same exhaustive direct source constructor but with maximum pre-degree d=3,4,5. This does not reuse the large degree-six pivots in the small row generators. In each charge block, word enumeration is ascending degree, followed by lexicographic order. Echelon reduction selects the maximal nonzero word as pivot. A linear combination of distinct pivot rows has highest word equal to the greatest pivot with nonzero coefficient. Consequently the dimension of J_6 ∩ V_d is exactly the number of degree≤d pivots in the degree-six echelon basis. The following are simultaneously the exact separately computed ranks of J_d and the exact pivot-count dimensions of J_6 ∩ V_d:

| representative b | d=3 | d=4 | d=5 |
|---|---:|---:|---:|
| 0 | 0 | 84 | 480 |
| 1 | 3 | 39 | 417 |
| 2 | 2 | 22 | 332 |
| 3 | 0 | 15 | 226 |
| 4 | 0 | 0 | 100 |

There are no degree≤2 pivots, and no source predegree≤2. Thus for every 0≤d≤6, J_6 ∩ V_d=J_d. This is an exact linear-algebra equality, not a numerical singular-value threshold. The replay checks all 15 equalities and confirms that the smaller word enumerations are literal initial slices of the full enumeration. As a redundant direct check, all 49,760 one-letter left/right transports of degree≤5 null pivot rows reduce to zero in the appropriate charge's full J_6. Counts by pivot degree 3,4,5 are 160, 4,960, 44,640; all passed.

**Consequence:** any degree≤6 polynomial q whose squared norm vanishes in the certified functional belongs to J_d for d=deg q. Therefore q has a representation by direct transported source relations of predegree no larger than d. For arbitrary monomial contexts L,R with |L|+d+|R|≤12, multiplying that representation shows τ(LqR)=0 using the already verified direct trace constraints. The same is true of any linear combination of such contexts. Hence adding ordinary faithful-null propagation of all *actual degree≤6 zero-norm polynomials* to the relaxation, provided traces retain total ordinary predegree≤12, cannot invalidate our explicit functional. Iterating such propagation changes none of these rows or the Gram. This includes inferred nulls from a smaller relaxation only insofar as they are zero on this particular degree12 feasible functional, as they necessarily are when universally valid across the lower direct relaxations.

This does not address weighted/preprocessed encodings with a different filtration, trace identities specific to a finite physical rank, or null polynomials whose squared norm demands degree greater than12. It does not assert feasibility for any higher hierarchy or real physical fourfold configuration.
