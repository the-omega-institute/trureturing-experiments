Advance trureturing-books #8453. Book validation uses hosted CI and Pages. Work inside your isolated target. Root owns tracked delivery. Preserve exact inputs, stdout, stderr, exits and evidence. No GitHub writes. Return the canonical implementation worker envelope.

GoalArtifact /tmp/ch39-8453-evidence/sshx-r646-deterministic-and-delivery.12KmQQAV/goal.json
Completed R645 /tmp/ch39-8453-evidence/sshx-r645-finite-balance-and-tail.rNNttpPv
Root deterministic copy proof /tmp/ch39-8453-evidence/8453-deterministic-copy-eb.XPEzo6LH
Evidence root /tmp/ch39-8453-evidence

Audit R645 least-budget refinement and derive a compact exact interval/class-specific lower bound for n=6940592359, and maximize applicability. Preserve same fixed eta, nearest physical score target. Avoid repeating prior positive examples.

## Runner-owned artifact contract

The attempt directory is /home/heca/.sshx/6b2112d673110e1e9b897a6a/attempt-1. Publish the worker-owned artifacts there.
The runner never creates, repairs, copies, normalizes, or touches them.
- Result envelope: /home/heca/.sshx/6b2112d673110e1e9b897a6a/attempt-1/result.json
- Completion sentinel: /home/heca/.sshx/6b2112d673110e1e9b897a6a/attempt-1/completion.sentinel
- Stage: implementation; allowed verdict: no-verdict-required
The envelope must be strict JSON whose top-level value is an object containing exactly the keys "conclusion" and "log_ref".
"conclusion" must be a JSON object, not a string. "log_ref" must be a non-empty JSON string.
For the "thinking", "review", and "termination" stages, "conclusion.verdict" must be a JSON string and one of the values on the allowed verdict line above. The "implementation" stage does not require a verdict.
Minimum structurally accepted envelope shape: {"conclusion":{},"log_ref":"/home/heca/.sshx/6b2112d673110e1e9b897a6a/attempt-1/worker.stdout.log"}
This example is only the minimum structurally accepted shape; the worker must populate "conclusion" with the complete structured result required by its task brief and must not submit this skeletal example unchanged.
Worker-owned: only result.json, completion.sentinel and their same-directory temporary publication files.
Runner-owned: brief.md, worker.stdout.log, worker.stderr.log, last-message.txt, status.json, carrier.exit and their temporary files. Do not create, overwrite, append to, repair, normalize or forge any runner-owned artifact. Do not read diagnostic log bodies for this task.
Copy the example's "log_ref" as an opaque diagnostic reference; it needs no creation, repair or narrative log. Another existing non-empty diagnostic reference is allowed only when the task explicitly supplies it.
Complete all work and verification BEFORE publication. Your LAST tool action must write result.json.tmp and atomically rename it to result.json, then write completion.sentinel.tmp and atomically rename it to completion.sentinel.
After publishing, immediately return your compact final reply. Do not run further tools, inspect artifacts or rewrite result/sentinel after publication.
These are worker obligations, not filesystem isolation; runner validation still requires successful carrier termination and never treats the sentinel alone as success.
