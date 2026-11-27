# Execution amendment 01 — host-local Python identity

17 October 2026, after the initial replay-job startup failure and before any
new full-horizon scientific outcome. This is a manual, bounded execution repair.
The original source closure and freeze are preserved in `initial_source/`, and
the original private deployment, scheduler receipts and failure log remain intact.

## Diagnosis and scope

The initial replay job failed in the launcher's executable-identity guard before
running the model: the compute host's Python binary did not have the login
host's resolved-path/hash identity. Neither the baseline grid nor the selector
started; their complete/progress inventories were empty. Both dependent jobs
were confirmed pending with failed dependencies before cancellation. No fitted
probability, policy output or scientific result informed this repair.

The declared virtual-environment interpreter entry remains fixed. Its actual
compute resolved path and binary hash are recorded, and must remain stable
within an auxiliary stage, rather than being required to equal the login-host
binary. Linux Python 3.12.3, the declared package versions and single-thread
limits remain mandatory. Scheduler executable bindings remain unchanged.
Successful scientific replay of the same nine fixtures is still required;
relaxing the binary comparison alone does not establish numerical equivalence.

The repaired execution additionally anchors both production banks to the
successful compute-probe receipt. Their complete software dictionaries,
including the full Python build string but excluding the host platform string,
must equal the probe's dictionary. The probe hash is bound to worker manifests
and analysis receipts. Thus two individually consistent but different builds
cannot be combined across calibration and policy. The replacement execution
is restricted to one compute host, with the same fixed concurrency cap and
lower scheduling-priority request.

Only execution/provenance validation and its tests change. The workflow model,
baseline selector, bootstrap/statistical functions, design, configurations,
seedbook, observation horizons, scientific workload, interpretation, worker
wall limits and worker retry limit remain byte-identical or functionally
unchanged as documented in the exact diff. No old scientific result is replaced.

## Bounded recovery

Preserve the initial failure; do not rewrite old submission intents or replay
receipts. Use a fresh deployment and fresh receipts only after confirming the
two old dependent jobs are terminal-cancelled. Bridge the revised freeze to the
original freeze and record every changed file. Generate a new local reference
under the revised freeze and require its scientific hashes to match all nine
original fixtures exactly.

Allow exactly one replacement five-minute probe. If it fails, preserve that
failure and stop: this amendment authorizes no further probe expansion. Only a
passing replacement probe releases the unchanged baseline grid; policy remains
conditional on the once-only baseline selection. No new cases or seeds are added.

The scientific maximum remains 1,536 baseline records plus at most 1,536 policy
pairs. The model-worker allocation ceiling remains 768 CPU-hours, with one
initial attempt and at most one restart per partition. Selection and final
analysis retain 30 minutes each. Including both five-minute probe allocations,
the conservative total execution-allocation ceiling becomes **769 hours and
10 minutes**, five minutes above the initial plan. The old pending grid and
selector received no allocation; their cancelled requested limits are not
consumed CPU time. This is distinct from summing limits of every submitted,
including never-started, scheduler request.

## Review and acceptance

Independent execution and scientific reviewers assessed the diagnosis before
this repair. Recheck the changed gates and regression tests, preserve an exact
original-to-amended diff, verify every unchanged frozen file, and require the
new local interruption/resume and compute replay gates. Keep all original
failed matching checks and all future selection failures/undefined draws.

This amendment creates no recurring monitor, public commit, external message,
clinical validation or manuscript claim.
