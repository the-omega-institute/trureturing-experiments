# Returned prime-slab rows

The bounded MPS search stores its original GPU return values. Its verification pass decodes each saved row, rebuilds the exact adjacent or reflected slot, records disagreements, then calls the independent Arb classifier. This component implements the returned-row audit used by that pass.

The release ships the stable-ABI CPython module and the line-oriented command together. From a directory containing the published prime corner-order input and exported raw records, run the command below.

    trureturing-prime-slab-row-audit --input corners.json --input-sha256 SHA256 < returned-rows.jsonl

Each successful output line contains the original exact audit, including rational endpoints, integer guard bits and proposal classification. An invalid record reports the reason and exits 2. Python applications with validated corner rows call the module's audit_row(raw, constants). The standalone command additionally checks the supplied input digest and its complete corner table.

The Rust library uses unbounded integers and reduced fractions. Its Verus-checked mask function binds all five comparisons to their original bit positions and the active reflection decision. Its proposal function verifies that active error or nonfinite input yields an indeterminate proposal and that both definite signs require clean finite input. CPython float.fromhex, floating arithmetic, the arbitrary-precision libraries and the recorded GPU input are trusted for this stage. The original Arb classifier independently checks each audited row in the production comparison.

The verification adapter accepts the original operator path and its existing verify arguments via the --verify-window option. It uses the original source to compute the saved search identity. Each verification-attempt receipt separately records the module SHA-256, command SHA-256 and number of returned rows audited during that invocation.

The historical (5,7,11) report contains eight full reflected records. Native CI compares each audit and the original full Arb result, runs the original exact and certification tests, and exercises malformed and disagreeing returned data. [Original operator](https://github.com/the-omega-institute/trureturing/pull/6759) · [Recorded window](https://github.com/the-omega-institute/trureturing/pull/6862)
