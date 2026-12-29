# CFMP opposite-mark generalized fiber and ordinary closure exact replay

Run `node replay.js` (standard JavaScript BigInt; no dependencies). The script reconstructs the actual 18-cell face-mate quotient and checks determinant and pi-angle threshold identities exactly at all displayed samples. Expected output:

```json
{"faceChecks":216,"quotientOwners":10,"panels":5841,"cross":36,"single":12,"empty":1,"rows":882,"certs":126}
{"rationalPanels":3840,"mixedStrict":240,"approach":240}
```

See the [complete written theorem](https://github.com/the-omega-institute/trureturing-source-theories/blob/dev/docs/develop/theory/CFMP_OppositeMarkClosure.md). The generalized fiber and ordinary-closure proof uses the established volume pinning theorem (#1515); these finite exact tests are not an analytic proof, Lean certification, or an unrestricted CFMP claim.
