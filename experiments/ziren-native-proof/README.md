# Native CPU proof qualification (pending native execution)

This trial exercises the pinned public Ziren recursion CPU prover and the unchanged upstream verifier, without a Gnark wrapper, CUDA, or the high-level prover crate. It is not a new proving protocol or an optimized implementation.

## Run

After completing the existing program-profile build, reuse its isolated checkout, Cargo cache, target directory and pinned nightly. Do not run the program-profile script concurrently with this trial.

```sh
python3 experiments/ziren-native-proof/run.py
```

Defaults: four Rayon threads, two Cargo build jobs, dynamic commitment geometry, two public workloads, plain and instrumented binaries. For the smallest initial diagnosis use `--workloads four-ops --mode plain`. The optional `--geometry class0` uses the upstream first production recursion pin class (2^25 field cells per round); it is more memory-intensive and should be tested separately only after the dynamic sanity trial. The upstream compress machine's default pin is 2^27 cells per round. Dynamic geometry explicitly removes those area pins for the bounded test; neither security parameters nor transcript event ordering are modified. Do not compare different geometries as an optimization A/B. The config is the upstream inner core profile used by the recursion test harness, not the root compress WHIR schedule.

The public workload `four-ops` follows the seed and instructions of the upstream ExtAlu test. The `mixed` workload contains 4,096 extension operations with both homogeneous and variable selector blocks plus 512 Poseidon2 permutations. Both compute their public memory read expectations before executing the real recursion runtime. The latter is a controlled public program, not a Normalize or Compose execution with a valid child proof.

The runner verifies source anchors, origin, HEAD and clean tracked state; applies the existing reviewed three-edge lock correction; checks normal/build dependency closure; builds the plain binary and a second binary with timing-only source insertions. It restores the exact tracked source and lock bytes before proof execution, including on ordinary build failure. No automatic checkout reset, dependency installation or cleanup. A hard interruption may leave temporary edits; inspect them before retrying. The new untracked binary entry is retained; a differing existing entry is not overwritten. Both binaries, complete serialized proofs, VKs and logs remain in a new ignored local run directory. Keep the underlying checkout idle during this trial.

## Acceptance and measurements

The plain executable runs a real CPU proof; a separate process using the plain executable and its baseline VK deserializes and verifies every plain and instrumented proof, and must reject a changed skip coefficient and a changed main commitment. The runner checks the exact pinned protocol profile digest. Program digest, commitment and chip geometry must match between the two builds. Skip and proof fingerprints are compared and reported separately, without assuming all upstream proof-of-work choices or serialization are deterministic. A mismatch is a diagnosis target, not evidence of an optimization.

The plain run records program construction, runtime, key setup, proof generation and total-to-proof wall time, serialized proof size and peak process RSS where the host time utility reports it. The profile run adds per-chip elapsed time for skip and first fold, wall time for the entire skip, fold and binary sumcheck, and existing upstream trace/commit/open and LogUp-GKR/zerocheck/evaluation-claims diagnostics. Parallel per-chip elapsed times overlap; they must not be added as disjoint wall-time shares. Instrumented times are for attribution, not a speedup claim. One sample per configuration is a sanity check, not a statistical benchmark.

The runner only emits a workload summary after verification and rejection checks pass. Review the local summary before sharing; raw logs, proof files and environment-specific paths are not needed for publication.

## Current validation scope

Python syntax and CLI checks passed. A synthetic marker fixture checked the timing insertion generator and source-drift rejection; the nine markers were also checked for unique occurrence in the actual pinned upstream zerocheck source. This does not qualify native compilation or runtime. No Rust compiler or dependency network was available in the preparation environment. The Rust binary, the complete runner, proof acceptance, timing output and memory measurements are **not yet qualified**. Do not treat this bundle as proof performance evidence. Next obtain the bounded native baseline, then profile a genuine valid child-proof Normalize/Compose workload and compare the unchanged native prover with exact selective ExtAlu evaluation at matched geometry and transcript.
