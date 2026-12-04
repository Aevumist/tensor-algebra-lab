# Shared-label joint interpolation and compact LDE

## Scope and motivation

The earlier [balanced consumer](balanced-consumer.md) and [native fold candidates](native-fri-fold.md) remain intact. This experiment changes a larger consumer boundary rather than tuning the extension fold. It is a finite algebraic dataflow construction motivated by shared-leg and dual-map composition. In the [Euclidean tensor geometry theorem](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex), the price of a shared label is normalized mean width; introducing a copy along an already occupied segment has zero incremental spectral price. This is not a theorem equating spectral price with CPU memory traffic. The new finite identities below are independently derived and verified. No claim of implementing the complete 9/4 algorithm, the geometry compressor, or the paper's Fourier saving recursion is made.

Only exact finite-field operations and public synthetic inputs are used. No new cryptographic primitive, curve, pairing, discrete-logarithm, RSA, lattice assumption, trusted setup, hash or proof-parameter change is introduced. Matching this finite map does not certify an entire proof system as post-quantum secure.

## Actual consumer and retained outputs

The pinned public [prover](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/prove/prover.rs) copies a witness, performs normalized inverse NTT and then coset shift in make_coeffs. [PolyGroup](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/zkp/src/prove/poly_group.rs) expands and evaluates, bit-reverses coefficients and constructs the Merkle tree. Both shifted coefficients and full evaluations must survive. The check polynomial group is constructed differently; no witness coset shift is inferred for it. The public [Native and Fused implementation](https://github.com/Aevumist/finite-fourier-lab/blob/352ab2904e7114c7fb2e7d4f932081e258c6a2c28202e3285a4806293f41fcac/src/radix4.rs) already fuses pairs of ordinary stages and omits unit twiddles. It still expects expanded bit-reversed input with q repetitions of each short coefficient. We use that fused schedule as the primary logical control; the separate radix-2 schedule is only a secondary reference and has a separate inverse scaling pass.

Let n=2^k, q=2^e, N=nq. The final inverse DIF block width is r=4 for positive even k and r=2 for odd k. This is also the width of the first active forward block after removing expansion in the paired-stage schedule. The two blocks are aligned on the same r consecutive bit-reversed coefficient labels. For n=1 use a copy. The input length is n, not N independent values.

Let u denote the terminal unnormalized inverse output for a block. For bit-reversed index j with natural degree rev(j), form

    x_j = u_j * (g^rev(j) / n).

The diagonal absorbs inverse normalization and coset shift into one multiplication. Build the combined table from initial value n^-1 and repeated multiplication by g, with the same n-1 recurrence multiplications as an ordinary coset table. For an existing ordinary table, construction of a separate combined table must be charged if both are still needed. The experimental plan contains both for differential checking; the per-row arithmetic ledger excludes plan construction and allocation. The candidate can replace, not duplicate, the ordinary table for eligible groups, requiring n words for that diagonal. Other groups continue to use their proper existing contract.

Store every x_j in its coefficient buffer. Instead of filling an expanded buffer with q copies, use x_j directly for the initial forward block. For width four, write its compact labels as a,b,c,d and let w be the 2q root at lane j, and v0,v1 the 4q roots at lanes j,j+q. Compute

    u = a + w*b, v = a - w*b,
    s = v0*(c + w*d), t = v1*(c - w*d).
    out = (u+s, v+t, u-s, v-t).

Write these four values at the correct separated lane offsets, then continue the existing paired forward stages. For width two use its single butterfly. Local values are held once for all q lanes; no q-fold coefficient buffer is constructed. The terminal inverse, diagonal, and initial forward stages may thus run as one block loop. Reorder retained coefficients exactly as in the original pipeline afterward, rather than omit them or scatter in place through unread inverse data. Neither evaluations nor Merkle opening data are discarded. This crosses existing HAL call boundaries for eligible witness groups; a real integration needs an explicit combined contract and must not alter the meaning of individual HAL calls or the unshifted check path.

## Exact execution and cost model

The executable compares a scalar staged control, a fused radix-4 control, compact-only expansion, and joint interpolation/shift/compact evaluation. All use BabyBear and the pinned primitive 2^27 root 137. An independent oracle uses direct inverse DFT and Horner evaluation in natural order. For coefficient-only calls it independently reverses the input index. The tests execute 120 basis input vectors and 168 dense/boundary input vectors across n=1..64 powers of two, expansion bits 0..3 and g=1,3. Both coefficient and evaluation outputs are checked where applicable; 196 independent analytical/actual ledger checks use g=3. Reproduce with `node experiments/joint-lde-consumer.mjs`.

Array data reads and writes are logical field-word accesses to the main coefficient and output buffers, with initial witness copying and final coefficient reordering included for eligible joint routes. Local scalar values, index arithmetic, allocations/zeroing, compiler spills, plan preparation, cache lines, physical memory traffic, and scheduling are excluded. The baseline gives expansion the benefit of reading each compact coefficient just once, and paired stages load/store each field word only once per pair; it is not a deliberately inefficient unpaired comparator. Twiddle table reads are reported separately, including the modeled unit entries. Multiplications by one are omitted in all models. In particular, the compact-only path saves exactly N main-buffer reads and N writes for n>=2; it does not claim fewer butterfly operations. The joint path additionally eliminates the separate coset scale pass, absorbs normalization and avoids reloading coefficients for the first forward block. All output and coefficient payloads are unchanged. The data-word ledger is not a hardware I/O lower bound.

## Public workload projection

The pinned [public synthetic STARK raw profile](https://github.com/Aevumist/finite-fourier-lab/blob/352ab2904e7114c7fb2e7d4f932081e258c6a2c28202e3285a4806293f41fcac/results/shared-powers-linux-x86_64.json) records six LDE calls at log_n=16, 24 large polynomial rows of length 65536 -> 262144 and four rows of length 4096 -> 16384. Only four large witness rows have the matching inverse/shift contract (two one-row calls and one two-row call); the remaining 20 large and four small rows are charged compact-only. No joint inversion or coset shift is assumed for them. The profile's separate method times are instrumented, not timings of this candidate.

| Input length | Rows | Route | Saved main-buffer read words | Saved main-buffer write words | Saved nonunit field multiplications |
|---:|---:|---|---:|---:|---:|
| 65536 | 4 | joint | 1572860 | 1310716 | 262140 |
| 65536 | 20 | compact-only | 5242880 | 5242880 | 0 |
| 4096 | 4 | compact-only | 65536 | 65536 | 0 |

The aggregate modeled main-buffer accesses fall from 115161080 to 101660672 words, a 11.72% reduction, or 51.50 MiB of logical transfers. Nonunit multiplications fall from 51494940 to 51232800, saving 262140; additions are unchanged. This is a shape projection, not an execution of the complete large workload. It excludes other prover methods and does not imply that the whole proof uses 11.72% fewer memory accesses or is 11.72% faster. The additional fresh-plan preparation and cache policy must be measured.

## Next gate

The construction is an exact finite fusion of a producer and its retained-output consumer. Unlike a new cryptographic protocol, it changes neither statement nor transcript nor roots. Before admission, implement a native candidate in the actual representation, compare against matched paired-stage and compact-only controls, include plan setup and repeated use, and then validate exact complete proofs and measure actual end-to-end time. An explicit combined interface may be required at the prover boundary; do not modify another repository as a side effect of this experiment. No new Rust binary, native measurement, or proof acceleration follows from this commit. The previous benchmark and all historical evidence remain unchanged.
