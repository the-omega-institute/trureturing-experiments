# Exact two-support minimum, and an actual order-seven action degree-four family

For every finite group, let h2 be the minimum true hole degree among actual four-slot observation targets with at most two support labels in one input. The new theorem proves h2 = min(least prime-order eligible element, p^(a_p+1) for each prime's least nonnormal cyclic p-subgroup order p^a_p). Prior actual signed quotient [#47903](https://github.com/the-omega-institute/trureturing/pull/47903), weighted two-row theory [source #1534](https://github.com/the-omega-institute/trureturing-source-theories/pull/1534), and unrestricted degree-through-three [#1537](https://github.com/the-omega-institute/trureturing-source-theories/pull/1537) are suppliers. This formula is a complete restricted-minimum classification, not the unrestricted h(G).

The same contribution constructs degree-four true holes in every group containing an order-seven element and a conjugator acting by exponent 4 (or 2), including nonsplit/non-order-three conjugators of order any multiple of3. For odd groups with no 3-torsion in gamma3, their unrestricted minimum is exactly4.

Run with Python 3, NumPy and SymPy:

```sh
python two-row-minimum-replay.py
```

Author and independent exact replay EXIT0: 1,838 actual double-coset orbit size/intersection checks,340 actual nonnegative rational/HNF-signed witnesses,11,724 positive unit-capacity allocations rejected. Four actual C7 semidirect N=3,6,9,15 degree-four witnesses with both product outputs, signed HNF, all 24 integer permutations and literal quotient hom checks. The source theorem gives the general classification by proof, not a finite group sample. No native full theorem or complete odd-nonabelian unrestricted minimum claim.
