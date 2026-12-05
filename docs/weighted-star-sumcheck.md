# Equality-weighted persistent star sumcheck

## Contract and relevance

Extend the [unweighted experiment](persistent-star-sumcheck.md) to a decomposable equality factor. The polynomial is the product of four independent multilinear vertex tensors on the six pairwise K4 edges times eq(z,x). Each bit occurs in two vertex factors and one equality factor, so each message has degree at most three. Compute all four evaluations at 0,1,2,3, the initial weighted sum, all challenge restrictions and final factor values. Fixed synthetic points are correctness fixtures, not security parameters. No transcript, commitment, opening or proof protocol is implemented.

Related honest-prover optimizations include [Dao and Thaler, More Optimizations to Sum-Check Proving](https://eprint.iacr.org/2024/1210) and the [Jolt equality-polynomial implementation description](https://jolt.a16zcrypto.com/how/optimizations/eq.html): both factor equality rather than maintain a full Boolean-cube table. Our additional graph structure permits per-edge weight placement and persistent responses. No priority claim for factoring equality or reconstructing an evaluation from a known sum.

The pinned public RISC Zero STARK uses [DEEP-ALI and FRI](https://dev.risczero.com/proof-system/proof-system-sequence-diagram), not this K4 sumcheck. [TensorZKP, USENIX Security 2026](https://www.usenix.org/conference/usenixsecurity26/presentation/lu-tao) reports GPU Tensor Core reformulations with HyperPlonk and Brakedown; its degree-two vector kernel does not establish a K4 workload or CPU saving. Jolt commonly uses products on a shared hypercube, not the exact pairwise incidence of four factors here. No compatible deployed K4 workload was established by this screening. Do not replace a protocol merely to use this candidate.

## Separate internal and open weights

Store suffix-weight vectors for each edge, constructed from w0=1-z and w1=z. An edge of length d requires 2d-1 entries over all suffix lengths, rather than materializing the product of six edge dimensions. Form each pair using one product and one subtraction; charge all setup, including public inversions.

For response H_A, attach only internal complement-edge weights to one endpoint. Keep open-edge weights outside the response and center until querying. The response stays multilinear in each open bit, so binding commutes with contraction. Binding a Boolean table that already incorporates its active equality factor would alter the non-Boolean polynomial. For queries, multiply the relevant slices elementwise and reduce remaining open axes using suffix weights, largest axis first.

Let h(X) be the quadratic message excluding its active linear equality factor and fixed-prefix weight. The normalized claim is w0*h(0)+w1*h(1). Compute one endpoint (0 if w1 is nonzero, 1 otherwise) and the leading coefficient via two weighted contractions. Recover the other endpoint by division by a nonzero public weight. Batch-invert those weights with one field exponentiation, skipping unit weights, and charge all multiplications. Form the actual cubic message as prefix*eq(z_i,X)*h(X). Update the normalized claim to h(r) and prefix to prefix*eq(z_i,r). No division by the prefix occurs, including when it is zero; all original factors are updated. A boundary fixture deliberately sets the prefix to zero and continues every round.

## Matched field-aware controls

The direct control permits all binary contraction trees, shared stable pairs between two ordinary queries, and any consecutive star segment. Enumerate either endpoint for each internal edge's weight. Ordinary queries enumerate placements on all remaining edges, sharing weighted copies of unchanged factors. Crossing-enabled adds six relabelings of the transposed crossing response, charges rectangular residuals and can select direct. Both use the same shapes and variable order. Dynamic programming minimizes underlying base primitive operations by homogeneous tags, charging initial claim, weight application, contractions, slice differences, weighted reductions and restrictions. Common public setup and message reconstruction are counted separately in actual full-run totals.

The previous experiment exposes a narrow importable entry point; its standalone code and logical-cost planner are preserved. Weighted runs select schoolbook or tiled recursive Strassen-Winograd using actual primitive costs: base/base product 1, base/extension product 4, extension/extension product 19 base multiplications plus 12 additions, for total 31. Mixed addition/subtraction and extension additions are charged as executed. Each selected structural step must agree exactly with the instrumented primitive ledger. An initial uncommitted check detected omission of the 12 additions; the corrected cost model includes them. This comparison is restricted to the declared schedule and matrix kernels; not an optimality claim over arbitrary subgraph caching, tensor circuits, or SIMD.

## Executed results

Both modes start with base vertex tensors. The extension mode uses Fp4 equality points and challenges over X^4+11, promoting internal tensors before challenge binding. The reported underlying operation count includes every multiplication and addition including those of equality weights and extension products, not a relabeling of unweighted logical results.

| Edge dimensions AB,AC,AD,BC,BD,CD | Order | Rounds | Fp direct | Fp crossing-enabled | Saving | Fp4 direct base ops | Fp4 crossing-enabled base ops | Saving |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 2x2x2x2x2x2 | star (zero prefix) | 6 | 636 | 636 | 0.00% | 13600 | 13600 | 0.00% |
| 2x2x2x2x2x2 | interleaved | 6 | 709 | 709 | 0.00% | 14756 | 14756 | 0.00% |
| 4x4x4x4x4x4 | star | 12 | 6359 | 6359 | 0.00% | 81925 | 79957 | 2.40% |
| 8x8x8x8x8x8 | star | 18 | 142974 | 118590 | 17.05% | 1472314 | 1134682 | 22.93% |
| 8x8x8x8x8x8 | interleaved | 18 | 233495 | 202775 | 13.16% | 2572022 | 2116758 | 17.70% |
| 16x16x16x16x16x16 | star | 24 | 4116689 | 2746321 | 33.29% | 38310003 | 24272435 | 36.64% |
| 8x16x8x8x16x8 | star | 20 | 280686 | 263278 | 6.20% | 2698702 | 2536718 | 6.00% |
| 16x8x16x16x8x16 | star | 22 | 1059553 | 808417 | 23.70% | 9966551 | 7312823 | 26.63% |

Both methods agree on every message, initial and final value. Each mode executes 16 complete schedules, verifies 24 rounds against independent Boolean enumeration at four message points and the challenge. Typed matrix tests compare against independent canonical arithmetic and the primitive ledger. The boundary fixture includes zero, one and half equality coordinates, and a challenge making the prefix zero. Later rounds are not suppressed. No native timing or actual proof acceleration is measured.

## Reproduction and decision

    node experiments/weighted-star-sumcheck.mjs

[Raw ledger](../results/weighted-star-sumcheck.json). The earlier standalone command retains its original computation; the new run does not repeat the earlier full study. The weighted construction is an exact generalization, not a speedup for all zerochecks or an existing proof system. Further native work requires a compatible actual workload or a separately justified synthetic research benchmark. No new curve, pairing, discrete logarithm, RSA, lattice assumption, trusted setup, security parameter or cryptographic primitive is introduced. No private measurements or runtime Rust code are included.
