# Prime-slab operator and bounded CPU inquiry

This directory owns the experiment-facing prime-slab operator, exact and Arb
audits, bounded Metal search, durable checkpoint store and CPU foreground
inquiry. The independently released Metal kernel and returned row auditor
remain separate components.

Run from this directory with the published corner-order input.

    make prime-slab-test
    make prime-slab-device-test
    make prime-slab-search SLAB_FIRST=148800 SLAB_LAST=148863
    make prime-slab-verify SLAB_FIRST=148800 SLAB_LAST=148863
    make prime-slab-cpu CPU_SLAB_INPUT=... CPU_SLAB_SHA=... CPU_SLAB_OUTPUT=... CPU_SLAB_PHASE=pilot CPU_SLAB_BOXES=64 CPU_SLAB_DEADLINE=...

Runtime state must be outside this source tree. Every checkpoint records
source, input, dependency and shader digests and uses the shared GPU5040
state lock and history format.
