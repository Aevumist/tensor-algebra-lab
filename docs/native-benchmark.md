# Native CPU benchmark protocol

This is a synthetic exact BabyBear field benchmark for the normalized three-sector target in [three-sector.md](three-sector.md), not a full matrix multiplication 9/4 construction or a prover benchmark.

## Candidates

All methods compute exactly the same complete output, use the same sector plan and transposed right-hand gathering, and allocate their outputs inside the timed call.

- Modular: per-product reduction and ordinary dot products.
- Lazy: strong scalar baseline with contiguous dot products and one remainder per up to four products. For p=2013265921, 4(p-1)^2+(p-1)<2^64.
- Winograd: paired inner products with both row and column corrections, using lazy accumulation for mixed products; falls back to Lazy when rows<4 or the inner dimension is 1.
- SharedWinograd: the same candidate with a per-call cache keyed by the lowest middle dimension and original left input index. No reuse of values across changed inputs or timed calls.

These are new native kernels. They intentionally replace the earlier rectangular Strassen fallback with the Lazy baseline; the earlier JavaScript operation counts do not apply to these implementations. No SIMD, threads or GPU are assumed.

## Reproduction

Use a shared host Rust installation with a project-local Cargo home and target directory. The crate has no external dependencies.

    cargo +1.100.1 test --locked --offline
    cargo +1.100.1 run --release --locked --offline -- verify
    cargo +1.100.1 run --release --locked --offline -- bench 1 8

Run on a quiet machine. Capture compiler version, OS, CPU architecture/model and command line, but not hostnames, serial numbers, user paths or environment dumps. Keep raw data local until reviewed. Each candidate is checked against the independent coefficient oracle before timing. Calibration targets at least 20 ms per sample; nine samples are collected in rotating order. The median and range are reported as nanoseconds per invocation.

Fresh-plan timing includes plan construction/destruction, input gathering, arithmetic, scattering and output allocation/destruction. Reused-plan timing excludes the input-independent layout construction but includes the other costs. Input generation, oracle checks and calibration are not reported as timed measurements. All methods are single-threaded. The full map is evaluated; no output is silently omitted. The output size is 5^k and all candidate inputs are synthetic.

This is a first-pass scalar benchmark, not an optimized SIMD comparison. Do not claim an overall speedup unless the candidate beats Lazy, not merely Modular, with the same plan mode. Repeat runs and inspect sample spread. Native Rust compilation and Mac timing were not available in the authoring environment; the source is a candidate awaiting local execution. No timing results are claimed.

## Next decision

If Winograd loses even with lazy reduction, inspect additions and cache overhead rather than tune multiplication counts in isolation. Profile matching public prover workloads before asserting any ZKP relevance. Cross-leg balancing and amortized exactification remain separate mathematical work.
