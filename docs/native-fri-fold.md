# Native FRI fold in the Montgomery domain

This independent scalar benchmark follows the exact [fused consumer construction](balanced-consumer.md). It does not implement the complete 9/4 matrix multiplication algorithm, a zkVM, or a proof system. All inputs are synthetic. There are no new dependencies, unsafe blocks, or changes to the existing tensor kernels.

## Workload and arithmetic contract

The [public synthetic HAL](https://github.com/Aevumist/finite-fourier-lab/blob/352ab2904e7114c7fb2e7d4f932081e258c6a2c28202e3285a4806293f41fcac/integration/src/linear.rs) folds 16 degree-four extension elements, with a shared challenge-power table and unit first weight. The [pinned field implementation](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/core/src/field/baby_bear.rs) uses p=2013265921, R=2^32, and X^4=-11. Its coefficients are reduced Montgomery words. The standalone candidate preserves that representation, the four component planes, and the four-bit-reversed fold offsets. It does not benchmark conversion between canonical and Montgomery words. Only the independent reference and fixture generation use canonical arithmetic.

Rather than applying full Montgomery reduction to each scalar product, maintain the raw R^2-scaled sum modulo pR. Since

    4(p-1)^2 = 16212958658533785600 < 2pR = 17293822577692639232 < 2^64,

a group of at most four raw products can be normalized with one conditional subtraction of pR. Adding two values below pR also fits u64 and takes at most one conditional subtraction to normalize. This changes the representative but not its residue modulo p. Once all groups have been merged, the sum lies below pR; one Montgomery REDC converts it to an R-scaled reduced field value. REDC's intermediate is below 2pR, so no overflow is needed. Add the unit-weight first slot only after this conversion. The same scheme is available to both direct and fused schedules. No widened raw sum is mistaken for a reduced field element.

For a 15-slot fold, the raw direct path has 240 products, 120 conditional-normalization applications and four final REDCs, with 45 wrap-weight preparations per call. The fused path has 135 raw products, 72 conditional-normalization applications and nine final channel REDCs, followed by the four decoder Montgomery multiplications and ordinary field additions. Its 75 weight-encoder additions are local to the call. These counts are not instruction timings; in particular, normalization applications need not all subtract, and compiler scheduling, register pressure, memory traffic, and scalar versus SIMD execution matter.

An independent authoring-time BigInt model checked the Montgomery identities against canonical polynomial multiplication: 4,112 primitive cases, 240 basis pairs, and 288 dense/boundary folds of various lengths. Both raw accumulators matched. This is mathematical/arithmetic validation, not compilation or execution of the Rust source.

## Native candidates

| Method | Contract |
|---|---|
| Schoolbook | Shared powers, ordinary wrapped coefficient products, reduced multiplication; scalar arithmetic reference to the pinned upstream formula, not upstream HAL timing. |
| Preweighted | Three wrapped coefficients prepared per weight; 16 scalar products per nonunit slot. |
| DirectWide | Same direct coefficients; four-product raw groups, normalize modulo pR and reduce once per output component. |
| SeparateNine | Nine-channel encoding with a decoder on each product. |
| FusedNine | Shared nine-channel weight encodings and one decoder per output. |
| FusedWide | Same fused map, raw accumulation in groups of four slots. |
| DirectWideControl | Identical DirectWide implementation under a second timing label; measures noise, not acceleration. |

The first slot is copied as a unit-weight term in every candidate. Every method regenerates the 15 challenge powers inside the timed call and performs only its own plan preparation. Every output is overwritten, with caller-allocated output storage, no input-sized temporary, and no conversion or caching across calls. All methods are single-threaded and use the same input/output shape. This is not a comparison against an actual upstream parallel HAL or an optimized vector implementation.

The tests cover a separately implemented canonical polynomial oracle (including an independent bit reversal and canonical/Montgomery conversions), 240 arbitrary-weight basis pairs, 165 challenge/layout cases including empty input, random data, maximum reduced words, zero/one/minus-one challenges and dirty output, arithmetic bounds, and invalid dimensions before mutation. The Rust tests are supplied but have not yet been compiled or executed in the authoring environment.

## Reproduction

Use the existing shared Rust toolchain, isolated Cargo home and target directory. No additional compiler or dependency is needed if the pinned toolchain is already installed.

    cargo test --release --locked --offline --bin fri-fold
    cargo build --release --locked --offline --bin fri-fold
    "$CARGO_TARGET_DIR/release/fri-fold" verify
    mkdir -p results/local/fri-fold
    for seed in 20261205 20261206 20261207; do
        "$CARGO_TARGET_DIR/release/fri-fold" bench "$seed" > "results/local/fri-fold/seed-$seed.csv" || break
    done

Use a fresh output directory or filenames for repeated studies. Each process measures four sizes (16, 256, 4096, 65536 output positions), nine samples per method, rotating method order, with separately calibrated repetitions. All raw samples and elapsed nanoseconds are retained. Fixtures, independent oracle, output allocation, calibration and comparisons are outside the reported timers. Power generation, weight encoding, complete input access, arithmetic and output stores are inside. The output is checked before calibration and after each measured batch. Do not publish private machine metadata.

## Admission and proof relevance

At the public [SharedPowers synthetic STARK profile](https://github.com/Aevumist/finite-fourier-lab/blob/352ab2904e7114c7fb2e7d4f932081e258c6a2c28202e3285a4806293f41fcac/results/shared-powers-linux-x86_64.json) (65536 trace rows), the median of per-proof FRI folding/whole-proof time ratios is 1.49% on one thread and 3.65% on four threads; corresponding Native ratios are 1.51% and 4.13%. There were two fold calls per proof. The profile does not record fold dimensions or measure the later FRI-powers schedule. These are instrumented observations, not a current application workload. Halving that 3.65% would reduce total time by only 1.82% if everything else stayed fixed. The experiment sizes span small to larger synthetic folds, not claimed production sizes.

Require repeatable improvement over the best matched direct method and evaluate it against the same-source control spread before considering integration. If the fused path loses, do not claim a time saving from the operation ledger. If it wins, the next gate is actual typed/parallel HAL integration with independent exact seals, unchanged verifier and proof bytes, and paired whole-proof timing. The other public repository is read-only in this experiment. A measured scalar win would not establish a proof-system win, nor should fold optimization alone distract from the larger LDE and hashing costs.

No native timings, Rust test passes, or proof acceleration are claimed in this commit.
