# Exact row memory on a reachable phase cylinder

Run the portable exact-arithmetic experiment with Python 3 and assertions enabled. The replay reads the two adjacent files from the [shot-25 and shot-26 experiment](https://github.com/the-omega-institute/trureturing-experiments/pull/3172).

```sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-phase-r152-row-memory.py
```

The physical decoder uses fresh unfiltered copies, midpoint product PVMs, and conditional joint half-L1 TV on the 25 displayed fine labels. The nominal idle law is uniform, the anchor singleton radius is 52363/1000000000, and the target singleton radius is 13/250000 (52 ppm). The Born audit checks all 16 fixtures and both paid settings.

## Reachable histories and exact minimum

Fix fixture (1,1,1,1), the ordered source word h^2 star^22, and the displayed prefix (0,0)^2 (3,4)^22 after shot 24. The two idle draws leave the singleton score at zero and contribute unconditional mass (Q_h/25)^2, where Q_h=55973637/500000000. All 22 star positions are fixed. Before each of those singleton updates the score is strictly inside the two caps. The conditional star kernel combined with the fresh star mass and fine-label split admits exactly two positive matched cells, with the following unconditional source-and-report probabilities.

| Successor and retained group | Mass |
|---|---:|
| z+1, + | B = 1437843/31948000000000 |
| z-1, - | R = 10159281/31948000000000 |

The path-count induction covers every ordered retained word. At singleton layer n, each word with D reversals has score z=n-2D and mass (Q_h/25)^2 B^(n-D) R^D. There are binom(n,D) such words and all have positive mass. The recursion checks the complete positive outgoing support at every reachable score, then checks the count and weight of every (score,D) class against these formulas. Thus there are 2^22 ordered histories and exactly 23 classes at shot 24. The total target cylinder mass is (Q_h/25)^2 (B+R)^22.

Shot 25 is paid at setting (3,4). Integrate out the fresh base symbol and use the exact joint row of (successor score, retained group, displayed fine report). For each even score z in [-22,22], use its marker (z+1,+,(3,4)). The 23-by-23 matrix of marker masses is diagonal. The diagonal is 894118516719/15974000000000 at z=-22, 1788247192719/31948000000000 at every interior score, and 31947637/1000000000 at z=22. All 253 pairs are distinguished. In particular the histories -^11 +^11 and -^10 +^12 share the indicated public prefix, source word and star positions. Their scores are 0 and 2, and the marker (1,+,(3,4)) has respective probabilities 1788247192719/31948000000000 and 0.

Any exact representation by M hidden fresh kernels gives a factorization of the marker matrix through M columns, even if histories determine mixtures of these kernels. Its rank is 23 and therefore M must be at least 23. The accepted kernel is a function of the score, which gives a matching 23-state representation at this cut and requires five fixed-width bits when the private score, defect count and retained sequence are unavailable. Known D determines z=22-2D and gives the whole row, so the additional private memory at this cut is zero bits when D is supplied. For continuation the actual successor score can be updated using each joint kernel outcome.

## Public stopped experiment

For each law and fixture sign, all singleton rows share the complete displayed projection. The group masses are (h,l,N) under the anchor and (a,b,N) under the target, uniformly split among the corresponding Born groups. For idle shots use the nominal 25-label uniform law. Inductively conditioning on the unique live displayed prefix at each paid shot gives precisely these public rows.

The first mismatch ends the experiment with decision -1 and all 26 matches give decision +1. A public generator can sample the predictive row of the paid shot and follow this stop rule with zero extra private bits. The exact replay propagates the private score law and compares the probability of every one of the 625 terminal fine transcripts with the public generator, including the all-match atom. This preserves the law of every public stopped loss.

The state lower bound is for exact private conditional rows of the fixed accepted decoder on the specified physical cylinder at the post-shot-24 cut. This cylinder is distinct from the earlier shot-25/26 ordered-state split. The controller-uniform 279-versus-280 minimax memory and risk questions at 52 ppm remain open.
