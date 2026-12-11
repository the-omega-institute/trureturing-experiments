# CFMP Fibonacci ramification checks

Run `trureturing-cfmp-fibonacci` to reproduce the finite checks accompanying Sections 133–139 of the CFMP observation dynamics manuscript. The command prints the original JSON report and exits on a failed invariant. All inputs come from the published packet families and finite grids.

The executable checks primitive Fibonacci-ring elements and their conjugates, enumerates actual modular fibres, verifies free-word substitutions and Fricke invariance, and reconstructs each cyclic face pairing, oriented edge return and link fan. The Verus specification covers the predicted one- or five-state kernel size used in the modular enumeration. The finite experiments leave the manuscript's general proofs and marked-cover assumptions with their authors.

[Author source](https://github.com/the-omega-institute/trureturing/blob/ec6842992a47eab7ece3c04476f2cfd39d6dbddd/tools/scripts/agent/cfmp/cfmp_fibonacci_ramification_check.py) · [Library note](https://github.com/the-omega-institute/trureturing/blob/b799ae32e6817a039cd7f1a3a9fc73199e74837f/Library/Geometry/cfmp2026fibonacciobstruction.md#L90)

The [original CFMP programs](author/README.md) reproduce the finite checks from four manuscripts and the Fibonacci library note.
