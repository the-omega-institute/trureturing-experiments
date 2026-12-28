# RT: exact stationary price criterion for single-contact full-rank optimum

The companion theorem gives an exact full-rank fixed-price iff: a one-contact optimal row representation exists iff its cap product weighted flow is balanced, preserving full L,N. Includes inclusive moderate price spread sufficiency, arbitrary mixed-rank exact diagonal-deficiency inequality and necessary spread bound for one contact; no assumption saturated diagonal or diagonal symmetrizability. For feasible general allocation a global one-contact certificate additionally requires tight scalar tests, cap slack, inactive zero-price routes and compatible positive stationary row rays.

Run standard-library Python:

```sh
python3 author_price_spread.py
python3 author_stationary.py
python3 independent_replay.py
```

Author exact price replay: 250 moderate optima,100 inclusive threshold,100 rank-two fixed-price beyond-threshold,41 strict-cap nonsymmetric unsaturated cyclic Choi examples,20 mixed-rank positive-defect examples,7,659 exact moment comparisons. Author stationary replay: 140 actual one-contact rows beyond moderate spread,100 nonstationary fixed-price rank2,500 balanced algebra panels/16,224 arcs. Independent replay verifies all 140 beyond-spread fixtures (1,260 floor +1,260 derivative/balance,420 caps,140 PF rank/nullspace,140 price spreads,140 dual equalities) and490 balanced cycles/13,814 arcs. Full written theorem independently audited, finite controls not proof.