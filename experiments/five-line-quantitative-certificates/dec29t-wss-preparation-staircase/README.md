# WSS §38: descending preparation staircase and exact weighted phase

Run `node preparation-staircase-replay.js` for exact BigInt verification.

This fixed monogenic arithmetic theorem uses successive scalar monic division and Hensel preparation to read every Smith exponent, exact weighted residue unit product, and the stepwise golden-depth deficit. Unconditional observed signed precision p^(e+1) suffices; arbitrary exact polynomial lifts of observed p^e coefficients are sufficient only for the established nonhomogeneous r<N case. Reverse construction freely chooses abstract distinguished H and g, not fixed cyclotomic omega or actual signed golden f. Actual D0 panels are nonexceptional controls; nonzero/repeated/high-depth models are synthetic. No WSS existence or kernel Lean claim.

Independent mathematical and full replay PASS:111 profiles (78 depth>=2,30 repeated including9 repeated divisor),215 scalar stages,2901 Hensel digits,111 scalar Smith and phase comparisons,111 e+1 precision/111 e terminal stalls/55 nonhomogeneous exact lifts,860 defects/416 strict comparisons/111 ordinary and111 golden specialization telescopes,24 reverse models/84 prescribed units,8 actual D0 panels/344 signed cells.
