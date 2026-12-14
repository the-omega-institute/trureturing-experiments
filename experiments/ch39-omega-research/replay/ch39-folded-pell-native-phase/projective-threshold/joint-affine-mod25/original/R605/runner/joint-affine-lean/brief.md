Advance active trureturing-books #8453. Write only in your isolated target. Root owns tracked edits and publication. Books verification uses hosted CI only. Preserve exact original inputs, receipts, proof scope and failures. Return the proper worker envelope.

GoalArtifact /tmp/ch39-8453-evidence/sshx-r605-c18-residue-followup.qjrvdkLH/goal.json
R604 /tmp/ch39-8453-evidence/sshx-r604-c18-and-open-windows.PVUzXzWo
R603 /tmp/ch39-8453-evidence/sshx-r603-c17-and-crossing.NEZ741dw
Evidence /tmp/ch39-8453-evidence

For r=2+5d and 4+5d use the root joint-affine closure as data, derive a compact Lean certificate for all successful lifts. Verify unit normalization over Z/25Z and discuss exact table representation. Do not edit tracked native files.

## Runner-owned artifact contract

The attempt directory is /tmp/ch39-8453-evidence/sshx-r605-c18-residue-followup.qjrvdkLH/native-run-root/6b206a2ff5803cda17b55140/attempt-1. Publish the worker-owned artifacts there.
The runner never creates, repairs, copies, normalizes, or touches them.
- Result envelope: /tmp/ch39-8453-evidence/sshx-r605-c18-residue-followup.qjrvdkLH/native-run-root/6b206a2ff5803cda17b55140/attempt-1/result.json
- Completion sentinel: /tmp/ch39-8453-evidence/sshx-r605-c18-residue-followup.qjrvdkLH/native-run-root/6b206a2ff5803cda17b55140/attempt-1/completion.sentinel
- Stage: thinking; allowed verdict: propose|revise|reject|abstain
The envelope must be strict JSON whose top-level value is an object containing exactly the keys "conclusion" and "log_ref".
"conclusion" must be a JSON object, not a string. "log_ref" must be a non-empty JSON string.
For the "thinking", "review", and "termination" stages, "conclusion.verdict" must be a JSON string and one of the values on the allowed verdict line above. The "implementation" stage does not require a verdict.
Minimum structurally accepted envelope shape: {"conclusion":{"verdict":"propose"},"log_ref":"/tmp/ch39-8453-evidence/sshx-r605-c18-residue-followup.qjrvdkLH/native-run-root/6b206a2ff5803cda17b55140/attempt-1/worker.stdout.log"}
This example is only the minimum structurally accepted shape; the worker must populate "conclusion" with the complete structured result required by its task brief and must not submit this skeletal example unchanged.
Worker-owned: only result.json, completion.sentinel and their same-directory temporary publication files.
Runner-owned: brief.md, worker.stdout.log, worker.stderr.log, last-message.txt, status.json, carrier.exit and their temporary files. Do not create, overwrite, append to, repair, normalize or forge any runner-owned artifact. Do not read diagnostic log bodies for this task.
Copy the example's "log_ref" as an opaque diagnostic reference; it needs no creation, repair or narrative log. Another existing non-empty diagnostic reference is allowed only when the task explicitly supplies it.
Complete all work and verification BEFORE publication. Your LAST tool action must write result.json.tmp and atomically rename it to result.json, then write completion.sentinel.tmp and atomically rename it to completion.sentinel.
After publishing, immediately return your compact final reply. Do not run further tools, inspect artifacts or rewrite result/sentinel after publication.
These are worker obligations, not filesystem isolation; runner validation still requires successful carrier termination and never treats the sentinel alone as success.
