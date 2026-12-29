# Alternative H2 ray matching classification

Run `python3 replay.py` using the standard library. Exact multiquadratic rational arithmetic throughout; no floating point.

The manuscript proves that for any non-Fourier actual complex MU pair, distinct physical H2 matching assignments must have equal mismatch type 4 or 6 on both sides. It gives full homogeneous type-4 and opposite-shift type-6 normal forms. Two exact witnesses have two and four H2 assignments respectively and are not Fourier-equivalent (every row/col minor incidence is <9, whereas Fourier or transpose has an incidence >=9). The count is solely a literal equivalence invariant, not a disputed quartet condition.

Expected:
- 4/4 homogeneous panels 105 actual gates 945
- 4/4 exact literal masses36 weighted Gram36 minors225 zero17 max per pair5/5 H2 assignments2
- 6/6 exact literal masses36 Gram36 shift72 minors225 zero33 max per pair5/5 H2 assignments4
- Fourier literal incidence lower controls 75

Independent full mathematical proof and exact replay PASS. This pair-level negative uniqueness result does not establish existence or nonexistence of an arbitrary complex quartet.
