# Native joint LDE and retained coefficient benchmark

The standalone `joint-lde` binary implements the previously checked [finite shared-label construction](joint-lde-consumer.md). The exact JavaScript model and ledger remain unchanged. It works on reduced BabyBear Montgomery words using the fixed primitive 2^27 root 137. No dependencies, unsafe code, new cryptographic primitives or security assumptions are introduced. It is a scalar CPU experiment, not a complete prover or an implementation of the 9/4 theorem.

## Contracts and controls

A witness call takes natural evaluations, interpolates and applies the coset factor g=3, and returns *both* natural-order shifted coefficients and all expanded evaluations. A coefficient-only call starts with native bit-reversed compact coefficients and returns all expanded evaluations; it does not interpolate, shift, or modify its input. The coefficient-only timer isolates LDE, rather than including the downstream coefficient permutation. This matches the scope of the earlier ledger. Unit twiddles are omitted in both radix controls and the compact first block. The scalar Montgomery representation matches the [pinned public field](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/core/src/field/baby_bear.rs); this independent implementation is not timing the actual upstream HAL.

| Method | Witness route |
|---|---|
| Radix2 | Scalar radix-2 stages; normalize in the final inverse pair, separate shift and expansion. |
| Radix4 | Paired inverse/forward stages; normalize in final inverse block, separate shift and expansion. |
| Compact | Same Radix4, but generate the first active forward block directly from compact coefficients. |
| Diagonal | Fold inverse normalization into the coset diagonal; staged expansion. |
| DiagonalCompact | Combined diagonal and compact evaluation, with a full coefficient-buffer boundary. |
| Joint | Fuse the final inverse block, combined diagonal, retained coefficient writes and first active forward block. |
| Radix4Control | Identical Radix4 under a separate measurement label. |
| DiagonalCompactControl | Identical DiagonalCompact under a separate measurement label. |

Coefficient-only cases use Radix2, Radix4, Compact and Radix4Control. The new Joint route must beat DiagonalCompact to establish a marginal benefit of crossing the producer/consumer boundary; compare every candidate against the best matched direct route. Both inverse stage controls already normalize at the terminal block. The native implementation thus does not rely on the separate radix-2 normalization pass in the earlier JS control. The candidate builds the combined diagonal directly with the same recurrence length as the ordinary coset table, rather than preparing both tables. The implementation may still multiply some unit diagonal entries; the JS unit-skipping arithmetic ledger is not a measured native instruction count.

Each plan retains forward twiddles, and only for witness calls inverse twiddles and one diagonal. Reported plan payload counts the actual field words, excluding scalar metadata and allocator overhead. No extra input-sized workspace is introduced. The existing coefficient and full evaluation buffers are still required; do not infer peak RSS or physical memory traffic from this count.

## Verification and timing

The independent oracle uses canonical arithmetic, small direct DFTs, large natural-order radix-2 transforms with independently generated twiddles, and zero padding instead of expanded repetitions. It compares both retained outputs for every witness case and full evaluation output for every coefficient-only case. The supplied tests include 120 basis cases and 171 dense/boundary batches (three larger sizes), empty/invalid dimension handling before output mutation, odd/even stage parity, expansion bits 0..3, and g=1,3. The internal reduced-word precondition is the same for all methods. Rust compilation and execution have not yet been performed by the authoring environment.

Five serial shapes follow the public synthetic STARK profile: witness n=65536 with one and two rows; coefficient-only n=65536 with four and sixteen rows; coefficient-only n=4096 with four rows. All expand by four. Each process records nine raw samples per method and mode, with rotating order and calibrated repetitions. Both modes use preallocated identical output buffers. Fresh includes construction and destruction of each method's own plan, including required twiddles and diagonal; reused excludes plan construction and destruction, and the plan is warmed before timing. Both include all input copying, arithmetic and required output writes. One plan is retained at a time for each sample. Fixtures, oracle, output allocation, calibration and comparisons are outside reported time. Each batch is checked after measurement. Identical-code control labels are not distinct algorithms.

Use the existing isolated project environment and pinned toolchain:

    cargo test --release --locked --offline --bin joint-lde
    cargo build --release --locked --offline --bin joint-lde
    "$CARGO_TARGET_DIR/release/joint-lde" verify
    mkdir -p results/local/joint-lde
    for seed in 20261205 20261206 20261207; do
        "$CARGO_TARGET_DIR/release/joint-lde" bench "$seed" > "results/local/joint-lde/seed-$seed.csv" || break
    done

Use a fresh output directory or filenames for new runs, retain every sample, and do not publish private machine records. A scalar improvement is necessary but not sufficient for proof integration. A real combined witness interface must preserve the existing downstream coefficient buffer and unshifted check-polynomial contract, while a compact-only route can use the existing evaluation interface. Actual parallel HAL integration, exact proof seals, verification and full proving time remain untested. Do not claim that the geometric theorem proves the physical memory-access or time improvement.
