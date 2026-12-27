# trureturing experiments

Experimental programs, datasets, numerical certificates and research reports for [trureturing](https://github.com/the-omega-institute/trureturing).

The original report and experiment paths are preserved under `docs/reports/` and `experiments/`. Run commands from this repository root; experiment-specific requirements and instructions accompany their programs. Lean proofs and their formal evidence belong to the main repository.

The GPU5040, prime-slab and xi quantization programs retain their original paths under `tools/scripts/agent/`.

- [GPU5040 search and trial history](tools/scripts/agent/gpu5040/README.md)
- [Prime-slab CPU instructions](tools/scripts/agent/prime_slabs/CPU.md) and [search program](tools/scripts/agent/prime_slab_search.py)
- [Xi quantization program](tools/scripts/agent/xi_quantization.py) and [author tests](tools/scripts/agent/test_xi_quantization.py)

Third-party licenses and notices accompany the relevant material.

The chapter 39 experiments study the four unification questions in §33.9 of *Geometric Intuition for Quantum Computing*. The Chinese research map links the numbered zeta-zero witnesses, model assumptions, proofs and replay programs. [Research map and replay archive](experiments/ch39-omega-research/README.md)

The quantum geometry book also cites the independent [quantum geometry replay programs](experiments/quantum-geometry/README.md). The Omega unification volume cites programs and data in the [chapter 39 replay archive](experiments/ch39-omega-research/replay/) and the [certificates used by its written proofs](experiments/omega-unification/written-proof-certificates/README.md). Each book links to the exact experiment commit used for its published claims.
