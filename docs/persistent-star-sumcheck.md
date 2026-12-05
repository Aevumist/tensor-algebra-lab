# Persistent star responses and transposed crossing for complete sumcheck messages

## Scope

Continue the exact [closed crossing contraction](closed-crossing.md), rather than repeating a scalar trace benchmark. The target is a synthetic product of four independent multilinear extensions whose index sets are the incident edges of K4. The six dimensions, in order, are AB,AC,AD,BC,BD,CD, each a positive power of two. The statement is the sum of their product over every Boolean edge bit. Each variable occurs in two factors, so the round polynomial has degree at most two. We use the same statement, variable order, public deterministic challenge sequence, and all three round evaluations for every algorithm.

This experiment evaluates the complete honest interactive sumcheck arithmetic, including the initial claim if not supplied, all round messages, challenge bindings, and the four final factor values. The final independent relation check is outside the prover arithmetic ledger. It does not implement a cryptographic transcript, commitment, hiding, polynomial opening, verifier for untrusted committed inputs, or a complete zero-knowledge proof. Fixed challenges and base-field runs are correctness fixtures, not security parameters. No new cryptographic primitive, curve, pairing, discrete-logarithm, RSA, lattice assumption, trusted setup, or parameter change is introduced.

## 1. Preserve the environment response across a star

For vertex A, contract the other three factors over their internal edges, leaving all three labels incident to A open. Call the resulting tensor H_A. The full scalar claim is the inner product of A and H_A. Binding one variable on any A-incident edge changes the factor A and exactly one factor in the complement. Since the complement contraction is linear in that factor, its restriction commutes with this binding:

    H_A(after binding x=r) = (1-r) H_A(x=0) + r H_A(x=1).

This holds for every edge incident to A, not just consecutive bits of one edge. A single environment therefore supports an entire consecutive segment of such rounds. Keep updating every original factor, including the complement factor whose restriction produced the new response; otherwise a later segment would use stale inputs. Discard the response when a nonincident variable is reached, or earlier if a different contraction plan is cheaper.

Let A0 and DeltaA=A1-A0 be the two slices for the active bit, and similarly H0 and DeltaH. The round polynomial p(X) has constant and leading coefficients

    p0 = dot(A0,H0), c2 = dot(DeltaA,DeltaH).
    p1 = previous_claim - p0
    p2 = 2*p1 - p0 + 2*c2.

The new claim at challenge r is evaluated by Horner using c2 and p1-p0-c2. Both direct controls also use these two independent contraction queries and the existing claim, rather than pay for three full contractions. All factor binding operations and delta construction are counted. The same formulas apply to the usual product-of-two-MLE sumcheck once the response is formed; the contribution here is the exact persistent contraction boundary on a graph. We do not claim priority for environment caching itself.

## 2. Transpose the crossing contraction, without materializing a Jacobian

Use the cyclic ordering A,B,C,D and opposite label i on AC and j on BD. Let A_i have shape e by a, B_j a by b, C_i b by c and D_j c by e. The response slice (in transposed matrix order) is

    H_i = sum_j B_j C_i D_j.

For equal opposite widths n, form V_ii=C_i D_i. For i<j form V_ij=C_i D_j+C_j D_i via the single packed product (C_i+C_j)(D_i+D_j)-V_ii-V_jj. Define

    Q_i = 2 V_ii - sum_{j!=i} V_min(i,j),max(i,j)
    W = sum_j B_j C_j
    H_i = B_i Q_i + sum_{j!=i} (B_i+B_j) V_min(i,j),max(i,j) - W D_i.

The pair product (B_i+B_j)V_ij is added to both H_i and H_j, so it is computed once. Expanding the formula cancels the unwanted terms B_i V_ij and the crossed correction, leaving exactly sum_j B_j C_i D_j. This is the transpose of the prior T=(T+R)-R closed crossing circuit with its diagonal corrections aggregated before the final multiplications. It works for arbitrary independent, rectangular factors. No differentiation of the input values is required. For unequal opposite widths, apply the crossing on their common square block of width min(n_i,n_j); evaluate all remaining label pairs with the cheaper of the two ordinary matrix-chain orders. This residual schedule is complete, not a zero-padding approximation.

The candidate retains V and Q (2 r b e field entries), H (n_i a e entries), W and temporary matrix-kernel buffers. Input permutations, temporary allocation, indexing, planner execution and physical memory movement are not field arithmetic; no peak-memory or runtime claim is made. Both direct and crossing response are materialized only on the actual open labels; neither materializes a four-factor derivative tensor or all independent mixed products.

## 3. Matched direct controls and full schedule

The round-only control enumerates all 15 labeled unordered binary contraction trees for each of its two reduced-shape queries, allowing different trees and sharing the common fixed-vertex pair if both use it. Each binary contraction flattens its shared indices into the matrix inner dimension. The matrix planner compares schoolbook with square-tiled recursive Strassen-Winograd (seven products, 15 additions per recursion node) over all dividing power-of-two tiles and leaf sizes; it includes addition of partial tile products. Thus the direct response control has a stronger matrix kernel set than the prior scalar crossing experiment.

The direct adaptive control also allows persistent star segments at either incident vertex, using the best of the three binary trees of the complement. A backward dynamic program chooses every segment boundary, initial claim calculation, or ordinary round with minimum total declared logical field cost for the fixed variable order. The crossing adaptive schedule has exactly the same options, plus the six cyclic relabelings of the transposed crossing response (and its rectangular residual). All decisions depend on public shapes and variable order, not actual input or timing samples. Every selected plan is executed and its analytic addition and multiplication counts must match the instrumented ledger exactly. The known-initial-claim alternative is an analytic budget only, not another executed measurement.

This is an exhaustive comparison within the specified binary-tree, shared-pair, star-segment, and tiled-kernel families, not a universal lower bound. In particular, persistent caching of arbitrary partial pairs across separate ordinary rounds, general tensor slicing and contraction-network restructuring are not separately enumerated. The important incremental comparison is against direct adaptive, which already receives the same star reuse, not the much weaker round-only control.

## 4. Exact base and mixed-extension results

The base implementation uses exact split binary64 integer arithmetic for BabyBear p=2013265921. The mixed-extension experiment starts with base-field tensors and binds challenges in Fp[X]/(X^4+11), using the same field polynomial as the [pinned BabyBear field](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/core/src/field/baby_bear.rs). It keeps base-field values as scalars until operations with extension values promote them. Mixed multiplication uses four base products; extension multiplication uses the schoolbook four-component formula, 16 component products and three wrap multiplications, with 12 additions. Mixed add/subtract charges only the required component operations. An independent BigInt polynomial coefficient oracle checks field multiplication and small complete messages. No actual production challenge field or security setting is changed. The planner still minimizes logical field operations, not weighted mixed-field primitive costs; the latter are measured by an independent counter in the executed path. These primitive counts are specific to this exact implementation, not an optimized SIMD or Montgomery latency model.

All rows include initial claim generation. The first three numeric cost columns are full logical operations, identical in the two experiments. The extension columns count actual underlying base-field arithmetic in the mixed representation. Lower is better.

| Edge dimensions AB,AC,AD,BC,BD,CD | Variable order | Rounds | Round-only | Direct adaptive | Crossing adaptive | Logical saving vs direct adaptive | Mixed direct base ops | Mixed crossing base ops | Mixed saving |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2x2x2x2x2x2 | star | 6 | 508 | 345 | 345 | 0.00% | 2400 | 2400 | 0.00% |
| 2x2x2x2x2x2 | interleaved | 6 | 505 | 395 | 395 | 0.00% | 2882 | 2882 | 0.00% |
| 4x4x4x4x4x4 | star | 12 | 12805 | 5455 | 5455 | 0.00% | 18871 | 18871 | 0.00% |
| 4x4x4x4x4x4 | interleaved | 12 | 12855 | 8041 | 8041 | 0.00% | 52666 | 52666 | 0.00% |
| 8x8x8x8x8x8 | star | 18 | 391650 | 138856 | 114472 | 17.56% | 232552 | 208168 | 10.49% |
| 8x8x8x8x8x8 | interleaved | 18 | 395565 | 226783 | 196063 | 13.55% | 1369270 | 1175926 | 14.12% |
| 16x16x16x16x16x16 | star | 24 | 12094175 | 4089601 | 2719233 | 33.51% | 4780561 | 3410193 | 28.67% |
| 8x16x8x8x16x8 | star | 20 | 798406 | 273306 | 255898 | 6.37% | 455844 | 438436 | 3.82% |
| 16x8x16x16x8x16 | star | 22 | 3053259 | 1045615 | 794479 | 24.02% | 1399645 | 1148509 | 17.94% |

For the 16^6 star order, the direct and crossing schedules both reuse the first response across 12 rounds; the crossing construction only changes how that response is obtained. Later choices use the direct method. The reduction is therefore not an artifact of giving reuse to only the candidate. With interleaving, segments are shorter and response reconstruction occurs more often. Small cases choose the same direct schedule, so they do not regress in the logical model.

Both field studies execute 27 complete schedules each. Each checks 4096 base arithmetic cases against BigInt, 125 rectangular matrix schedules and their ledgers, 120 response orientations/shapes, and 36 complete round polynomials at 0,1,2 and the challenge against independent full enumeration. The mixed study additionally checks 384 mixed/extension primitive results and tests response matrices with both base and extension entries. Every full run compares the initial claim, every message and final value across all three schedules. All actual ledger counts match their shape-derived budgets.

## 5. Relation to proof systems and the next gate

The general sumcheck time/space literature, including [Time-Space Trade-Offs for Sumcheck](https://opencryptology.org/2025/1473), addresses products of MLEs, and current [efficient-sumcheck](https://github.com/compsec-epfl/efficient-sumcheck) implementations include optimized inner-product and coefficient provers. A graph with only pairwise edge incidence has extra structure that makes this persistent response possible. This specific K4 workload has not been located in the pinned public STARK HAL, and generic zkVM zerochecks may have extra equality factors, lookups, different variable incidence, and extension challenges. Do not infer a generic sumcheck or zkVM speedup, or choose a new protocol just to fit the experiment. Next locate a compatible real workload, account for all its factors and existing optimizations, and measure native execution against the same best direct schedules. Separable equality-weight factors are a possible next generalization; no weighted result is asserted here. The previous Fourier repository is read-only in this experiment.

## Reproduce

    node experiments/persistent-star-sumcheck.mjs

The [complete result](../results/persistent-star-sumcheck.json) records both field modes, selected schedules and charged arithmetic. No native timing, private workload, full proof, or production integration is included.
