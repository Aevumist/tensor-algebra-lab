# Two independent SHA-256 chains in a Merkle commitment

## Contract and scope

This experiment targets the publicly identified SHA-256 row-commitment and binary Merkle-fold maps at RISC Zero revision [`22c5fb90522cb4d9427d4af6c05e747d20be2b7f`](https://github.com/risc0/risc0/tree/22c5fb90522cb4d9427d4af6c05e747d20be2b7f). See `risc0/zkp/src/hal/cpu.rs`, `risc0/zkp/src/prove/merkle.rs`, and `risc0/zkp/src/core/hash/sha/{mod,cpu}.rs`. The suite's leaf contract is raw in-memory field words, zero-padding only a partial final block, and no standard SHA-256 length trailer. Each parent compresses its two 32-byte child digests from the standard IV, without a trailer. This is the existing fixed-shape protocol map, **not** a general-purpose hashing interface. The independent source does not change the hash, the tree, the transcript, or the field representation of an upstream prover.

The two-stream kernel interleaves two independent SHA-NI message schedules and round chains in each worker. No compression is removed. Every leaf and internal node is retained at its original heap index. The control uses OpenSSL's hardware-dispatched SHA-256 compression and a second control uses the same SHA-NI implementation one chain at a time. None of these controls allocates per leaf. The optional local-subtree schedule uses the same two-stream kernel and is not selected as an improvement. Scheduling is based on public dimensions, not data-dependent deduplication.

## Measured results

[Source](../experiments/sha256-merkle.c); [all samples and provenance](../results/sha256-merkle-x86_64.json).

The six-tree suite follows the public synthetic profile's shapes: four trees of height 262,144 and widths 1, 1, 2, 16, followed by two FRI trees of height 16,384 and 1,024 and width 64. All entries are independent synthetic field words, including the one-column case. In particular the experiment does not skip a constant or all-zero trace. There are 1,118,208 leaf and 1,065,978 internal compressions, 2,184,186 in total, in every version. The fixture contains no application workload.

| Threads | Median paired ratio, two/one | Range | Median two/best single stream | OpenSSL A/A median |
| --- | ---: | ---: | ---: | ---: |
| 1 | 0.73052 | 0.72046–0.75509 | 0.73052 | 1.00828 |
| 4 | 0.69625 | 0.63067–0.77922 | 0.69625 | 1.06310 |

The range of four-thread ratios against the faster of the two single-stream controls is 0.63067–0.81783. Ratios are medians of within-process medians, not ratios of separately pooled durations. Four-thread noise is substantial. Individual shapes do not all improve; inspect the raw data. The local-subtree variant has no consistent incremental win. Six serial processes, seven timed calls per slot and shape, including an independent identical OpenSSL A/A slot; 1,260 timed comparisons including 210 six-tree suite comparisons. Each call verifies every tree node against the oracle after timing. Each process also checks 726 small complete tree shapes per candidate and a known compression vector. ASan/UBSan validation passed with one and four threads. Scratch allocation and worker lifecycle are inside the measured kernel, while input/output allocation, fixture setup and verification are outside. No performance counters, actual memory traffic or peak RSS are claimed.

Reproduce on x86-64 with SHA-NI, SSSE3 and SSE4.1, GCC, OpenMP and OpenSSL development headers (do not use this experimental binary as a product dependency):

```sh
gcc -O3 -march=native -Wno-deprecated-declarations -Wall -Wextra -Werror -fopenmp experiments/sha256-merkle.c -lcrypto -o /tmp/sha256-merkle
/tmp/sha256-merkle check 1
/tmp/sha256-merkle 7 1 20261205
/tmp/sha256-merkle 7 4 20261205
```

The result is native CPU evidence for independent commitments only. It is not an algebraic operation saving, an implementation of a new matrix multiplication or tensor geometry theorem, a Rust HAL integration, an ARM result, or a complete proof measurement. Any integration must dispatch only on supported CPU features and the exact suite, preserve every committed byte and verifier result, and compare against the actual optimized upstream implementation. CPU instruction scheduling and data layout, not tensor rank, are the bottlenecks addressed here.
