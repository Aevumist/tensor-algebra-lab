# Native CPU deterministic grinding study (pending execution)

## Motivation and exact scope

The pinned Ziren CPU LogUp-GKR path calls `logup_gkr::gkr_grind` -> `whir::grind::deterministic_grind` -> `windowed_host_grind` when no accelerator is registered. The latter clones a challenger for each witness and searches growing windows with Rayon `find_first`. In contrast, the pinned Plonky3 DuplexChallenger already has an ordered SIMD search (`challenger/src/grinding_challenger.rs`) with a shared absorption prefix; its dedicated pool is hardcoded to eight workers. The lab applies the same mathematical idea to the exact typed inner challenger on the existing pool, and separates scheduling, prefix reuse and packing. This is classical exact implementation reuse, not a new matrix multiplication algorithm or a reduction of the required number of cryptographic hash evaluations.

Ziren pin: `d991994cb289fa335270f2b8f214132ddc1bc5f8`. Plonky3 lock pin: `5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091`. See source anchors in the runner. Original verifier, field, permutation, transcript ordering, proof format, difficulty, query counts, commitments, and all mathematical statements are untouched. Existing accelerator registration takes precedence. The new method only takes effect for the exact `JaggedChallenger` type (safe downcast), never on name or layout guesses.

For a fixed transcript with pending input length i<8, the pre-permutation state is the original capacity with the first capacity cell incremented by i+1, the pending elements in the rate, the candidate in slot i, and zeros in the remaining rate. One permutation yields the same low-bit predicate at rate slot 7 as the original scalar check. Every lane of a packed permutation is one independent scalar permutation. Search batches in ascending order using Plonky3's existing `find_map_first`, then choose the earliest passing lane, excluding noncanonical tail lanes. This is precisely the least valid canonical witness, independent of lane or worker count. Apply it to the original challenger using the unchanged `check_witness` exactly once (zero difficulty is a no-op). The scalar-clone control evaluates that predicate on each clone. The scalar shared-prefix control isolates the cost of repeated state preparation from vectorization. No private transcript is logged.

## Run

Requires the same isolated checkout and pinned nightly as the qualified `ziren-native-proof` trial; no new dependency, toolchain, feature or upstream checkout is needed. Do not run the other lab scripts concurrently.

```sh
python3 experiments/ziren-grind-study/run.py
```

Defaults: dynamic geometry, four global Rayon workers, two build jobs, two existing public workloads, three independent rotated samples per mode and workload. An initial single workload can be selected with `--workloads four-ops`. The study compares the four modes in the SAME instrumented executable:
- reference: unchanged windowed host search;
- ordered-clone: same scalar candidate test on each clone, ordered chunk scheduler;
- ordered-scalar: same ordered scheduler, shared absorption prefix and scalar permutation;
- ordered-packed: same scheduler and prefix, actual platform field packing.

The existing Plonky3 WHIR path (including its dedicated pool) is kept unchanged across all four modes. The pool count reported for LogUp must equal the selected global worker count. A packing width of one is a valid scalar platform, not evidence of SIMD acceleration.

First build a plain binary and an independent timing/candidate binary. The runner checks clean tracked source, exact lock correction and dependency graph, including the pinned Plonky3 checkout and selected source blobs. It restores the original tracked source and lock bytes before execution; on unexpected edits it refuses overwrite. A hard interruption may leave the temporary overlay. Reuse the same original public proof fixture. The plain binary produces a fresh oracle and verifies every candidate proof with the oracle VK, plus both original tamper rejection checks. Require identical commitment, program, chip geometry, profile, all skip/proof fingerprints and proof size. The shadow mode also compares all three candidates to the original grinder on the actual proof challenge, including the complete duplex buffers and state; the independent ascending scalar oracle checks 960 method/state/difficulty cases on public artificial transcripts. Shadow and plain runs are excluded from timing ratios.

## Attribution

The trial directly times the LogUp grinding call and each WHIR grinding call, GKR construction/layer sumchecks/opening extraction, PCS jagged reduction and WHIR opening. The upstream detailed WHIR event is retained where present. These scopes overlap: do not add WHIR grind time to the parent WHIR open time. The overall proof time comes from the unchanged native proof entry. The new local report includes raw samples and per-repeat ratios; compact stdout reports medians and a reference phase breakdown. Three samples per mode are preliminary; they are not a robust statistical acceptance threshold. A separate same-source A/A series and larger valid child-proof recursion program remain necessary if a promising speedup is measured. Dynamic commitment geometry does not shrink the fixed 20-bit recursion row cube or 21-bit WHIR stripe height. Neither geometry nor security parameters may be reduced to create an apparent optimization.

The full report, binaries, raw proof files, keys and host logs remain under ignored local results. Review the compact report before sharing; do not publish personal measurements or paths.

## Status

Source inspection confirms the existing ordered search contract and the exact inner sponge prefix. The twelve patch markers were checked for unique occurrence in the pinned Ziren sources. The Rust overlay and complete runner are **not yet compiled or executed**. This environment has no Rust toolchain or dependency network; no performance or proof acceptance claim is made for the new candidate. The previously qualified public proof entry is unchanged. No owner-specific result is included.
