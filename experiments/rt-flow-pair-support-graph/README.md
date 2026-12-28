# RT: stationary flow compression and exact pair-support graph rank

General positive-loss tight recovery contacts have common support and their weighted product moments are balanced directed flows. The companion source proves contact compression to at most 2e+c per active row preserving N and the dual objective (not necessarily full L). A second mathematical theorem gives exact support-two factor count e plus the number of PD tree components for arbitrary nonnegative moment graphs with PSD comparison matrix. Its direct recovery application is restricted to saturated reciprocal pair contacts with freely adjustable amplitudes, not arbitrary unsaturated rows.

Run standard Python:

```sh
python3 author_flow_replay.py
python3 author_pair_graph_replay.py
python3 independent_replay.py
```

Author exact checks: 600 support graphs/4,694 edges/13,223 coordinates,450 actual tight ordered contacts,1,470 cyclic valid-row resolvent controls; 650 pair-graph panels,964 tree/310 cyclic/667 isolated components,2,266 leaf eliminations,1,034 retained edges,1,234 cycle boxes. Independent exhaustive 1,099 labeled simple graphs n≤5,1,513 components, 5,325 edges,1,099 rank tests,1,506 tree and1,520 cyclic slack profiles,4,298 leaves,5,006 boxes,3,040 exact Möbius endpoint signs. Universal proofs are independently audited, not inferred from finite controls.