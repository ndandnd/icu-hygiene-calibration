# Bounded execution plan

Prepared before prospective outcomes, 23 October 2026. See `PROTOCOL.md` for the
scientific design. Current cluster readiness is recorded separately, and must be
checked again immediately before launch.

## Work and resource ceilings

Use 32 grid partitions (16 baseline records each) and 64 policy partitions
(16 pairs each), with at most **8 concurrent one-CPU workers**, 1 GiB per worker
and two hours per attempt. Grid and policy phases are sequential. Each partition
has at most an initial attempt and one restart. The hard requested model-worker
allocation ceiling is (32+64)*2*2 = **384 CPU-hours**. Unused allocation is not
consumed CPU time and does not authorize more scientific observations.

Reserve a single five-minute, one-CPU production replay probe, 30 minutes for
selection and 30 minutes for final analysis, without automatic retries. Total
maximum requested allocation is **385 hours 5 minutes**. Unexpected probe or
scientific-validation failures stop the dependent chain. Any recovery beyond
these fixed limits requires a preserved diagnosis and amendment, not a silent
retry or replacement study directory.

Historical measured aggregate costs were about 66 CPU-hours for 1,536 baseline
records and 101 hours for 1,536 policy pairs. Proportional planning for the new
512/1,024 workload gives about **89.3 worker-hours**, before auxiliary overhead.
This is not a new hardware benchmark or a wall-time promise. At eight workers,
idealized compute time is about 11 hours; queueing, imbalance and different
combined-profile dynamics can extend that time. The 384-hour ceiling is
conservative allocation headroom, not the expected expenditure.

## Runtime and source binding

Use the preserved Linux Python 3.12.3 runtime with Mesa 1.2.1, NumPy 1.26.4,
pandas 3.0.6 and networkx 3.7; bind to the successful compute-probe software
dictionary. Numerical library thread counts are one. Preserve the original
execution amendment's distinction between declared virtual-environment entry
and actual host executable: record actual binary identity, require stability
within each stage, and require consistent production software across all banks.
Do not assume login and compute binaries have the same resolved path/hash.

Deploy a new private directory with a complete member-hash manifest and frozen
source closure. Bind every output to its study/config/source and successful
replay receipt. No historical source or completed bank may be modified. The
pre-production Git commit and launch receipts establish the declared sequence;
they are not an external registry or evidence of blind design.

## Priority, local fallback and recovery

Read the live user queue before initial dispatch. Active OPTE work defers fresh
competing ABM submission. New ABM jobs request Slurm nice=10000 and retain the
eight-worker cap; do not release held V2G jobs or reprioritize, interrupt or
message other projects. Once the bounded chain is admitted, its existing
selection/policy/analysis follow-ons may finish with the same lower priority.

Cluster first. While waiting, local work is limited to serial implementation
tests, analysis and document preparation. If material queue delay makes local
production worthwhile, use at most **two single-thread simulation workers** and
document a runtime amendment before local scientific outcomes. Local production
CPU time must count against the same overall ceiling; moving work does not add
resource or scientific observations. No silent mixing
of Mac and Linux production records is allowed. Identify non-overlapping work
and replay evidence before any fallback; no duplicate run is authorized by a
delay alone. A Linux-only study is preferred when the queue is serviceable.

Completed records publish atomically and remain immutable. Interrupted incomplete
records restart from their original seed, within the single-restart ceiling.
No retry follows a scientific validation error. Preserve incomplete attempts,
failure logs and elapsed cost. Unknown submission outcomes fail closed: inspect
durable intent, job receipt and scheduler accounting before any action. Never
blindly resubmit. Operate only this study's identified jobs.

## Completion

Validate the whole grid before selection and the whole policy bank before final
inference. Freeze derived selection/configuration and every baseline input hash.
No bracket means a recorded unsuccessful selection and no policy comparison.
Collect to a fresh local folder, verify transport/member hashes, and obtain an
independent evaluator before integrating scientific claims. Report consumed
resources, matching failures, undefined draws and any deviations. Retain all raw
outcomes and input receipts, even if the primary prediction fails.
