# Valid-child Normalize proof qualification

This experiment compares the original CPU recursion prover with the cumulative ordered-packed LogUp, marginal WHIR, STIR row and planes-padded encoding overlays on a genuine Normalize verifier program. It does not use a dummy proof, a production workload, or a complete recursive aggregation.

Pinned Ziren revision: `d991994cb289fa335270f2b8f214132ddc1bc5f8`. The runner reuses the prior isolated checkout, reviewed lock correction, and pinned Plonky3 sources. The normal/build dependency graph must exclude Gnark, CUDA, test-artifacts and the high-level prover. Two harness-only re-exports expose existing bincode and SHA-256 dependencies to the circuit binary; no new dependency is introduced.

## Run

```sh
python3 experiments/ziren-recursion-study/run.py
```

The plain binary generates a complete core proof using the upstream three-instruction public MIPS test sequence relocated to an aligned nonzero entry and base address (`0x00400000`), and verifies it, including the global proofs. The original upstream host-only test uses PC zero, which violates the Normalize execution-shard assertion in `core_jagged.rs:396`. The harness checks the verified shard's actual public entry PC, first shard index and exit code before compiling the recursive verifier. The prior zero-entry fixture cannot be reused because the statement and verifying key bind the PC; regenerate only this fixture. The runner may replace its exact previous untracked generated entry, but refuses any unknown local modification. It derives the actual global-chain context, constructs the first execution shard's Normalize input, compiles it with the upstream constructor, and serializes the real witness. All subsequent proof processes use these same frozen files, checked by SHA-256. The input is deliberately an incomplete Normalize segment with a public zero lab root, not a production VK allowlist claim. Compose membership and complete aggregation are outside this trial.

Default geometry is dynamic with organic compiler shape; optional class0 uses the existing pin class and must be evaluated separately. The default uses four Rayon workers, two build jobs and three rotated independent samples of reference, optimized and reference-aa. A separate plain run supplies the oracle proof and VK. Each sample must match its program digest, chip heights, canonical VK identity and complete proof bytes, pass the independent plain verifier with the baseline VK, and reject both existing tamper cases. The optimized path must actually exercise each selected overlay. Runtime, setup and prover times are separated; total-to-proof includes runtime, setup and proving but excludes fixture preparation, deserialization, digesting and output serialization. Peak RSS is a process measurement. Phase diagnostics retain the actual stripe counts and codeword dimensions. Reference-aa measures same-source variation.

The runner temporarily overlays only anchored upstream sources, restores tracked bytes before execution and on ordinary build failure, and refuses to overwrite unexpected edits. Do not run concurrent lab scripts in the checkout. All generated fixtures, binaries, logs, keys and proofs stay in ignored local results. Review compact stdout before sharing.

## Status

Source contracts inspected. The initial harness's zero-PC fixture is incompatible with the recursive execution-shard constraint; the relocated fixture is pending native qualification. No cumulative Normalize performance result is claimed. This is a trial of exact conventional arithmetic optimizations, not implementation of the paper's strict saving recursion or a production adoption. No security parameter, verifier, commitment, proof format or private workload changes.
