Advance trureturing-books #8453. Book validation uses hosted CI only. Write only in this assigned target. Root owns publication and tracked edits. Use original exact evidence with outputs and exits and the runner envelope. State model dependencies and unresolved cases.

GoalArtifact /tmp/ch39-8453-evidence/sshx-r606-c19-next-certificates.zkdIcOXV/goal.json
R605 /tmp/ch39-8453-evidence/sshx-r605-c18-residue-followup.qjrvdkLH
R604 /tmp/ch39-8453-evidence/sshx-r604-c18-and-open-windows.PVUzXzWo
Evidence /tmp/ch39-8453-evidence

Independently check R605 joint-affine Lean result, domain roots, unit-scale semantics and exact dependency consumption. Compile approved side certificate and full typed result. Compare condition with first submitted one-point certificate. Do not alter tracked files.

## Runner-owned artifact contract

The attempt directory is /tmp/ch39-8453-evidence/sshx-r606-c19-next-certificates.zkdIcOXV/native-run-root/6b206dcf58d046452c0aa7d5/attempt-1. Publish the worker-owned artifacts there.
The runner never creates, repairs, copies, normalizes, or touches them.
- Result envelope: /tmp/ch39-8453-evidence/sshx-r606-c19-next-certificates.zkdIcOXV/native-run-root/6b206dcf58d046452c0aa7d5/attempt-1/result.json
- Completion sentinel: /tmp/ch39-8453-evidence/sshx-r606-c19-next-certificates.zkdIcOXV/native-run-root/6b206dcf58d046452c0aa7d5/attempt-1/completion.sentinel
- Stage: review; allowed verdict: approve|comment|reject
The envelope must be strict JSON whose top-level value is an object containing exactly the keys "conclusion" and "log_ref".
"conclusion" must be a JSON object, not a string. "log_ref" must be a non-empty JSON string.
For the "thinking", "review", and "termination" stages, "conclusion.verdict" must be a JSON string and one of the values on the allowed verdict line above. The "implementation" stage does not require a verdict.
Minimum structurally accepted envelope shape: {"conclusion":{"verdict":"approve"},"log_ref":"/tmp/ch39-8453-evidence/sshx-r606-c19-next-certificates.zkdIcOXV/native-run-root/6b206dcf58d046452c0aa7d5/attempt-1/worker.stdout.log"}
This example is only the minimum structurally accepted shape; the worker must populate "conclusion" with the complete structured result required by its task brief and must not submit this skeletal example unchanged.
Worker-owned: only result.json, completion.sentinel and their same-directory temporary publication files.
Runner-owned: brief.md, worker.stdout.log, worker.stderr.log, last-message.txt, status.json, carrier.exit and their temporary files. Do not create, overwrite, append to, repair, normalize or forge any runner-owned artifact. Do not read diagnostic log bodies for this task.
Copy the example's "log_ref" as an opaque diagnostic reference; it needs no creation, repair or narrative log. Another existing non-empty diagnostic reference is allowed only when the task explicitly supplies it.
Complete all work and verification BEFORE publication. Your LAST tool action must write result.json.tmp and atomically rename it to result.json, then write completion.sentinel.tmp and atomically rename it to completion.sentinel.
After publishing, immediately return your compact final reply. Do not run further tools, inspect artifacts or rewrite result/sentinel after publication.
These are worker obligations, not filesystem isolation; runner validation still requires successful carrier termination and never treats the sentinel alone as success.
