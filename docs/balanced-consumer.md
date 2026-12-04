# Balanced primal/dual projection and a fused fold consumer

## Scope and sources

This continuation uses the shared-left primal/dual orientation in Rafael Pass, [Matrix Multiplication from Polynomial Packings](https://arxiv.org/abs/2610.28627), Theorem 3.1 and the multivariate packing discussion; and the balanced tensor approach in Amir Shpilka, [Exposition of OpenAI's Matrix Multiplication in Exponent 9/4](https://eccc.weizmann.ac.il/report/2026/281/), Sections 3 and 6. The indexed Pass theorem and duality excerpts were accessible; the complete versioned text was not recovered in this run. Shpilka's text gives a construction with large base sizes and amortized auxiliaries, not an asserted competitive finite kernel. OpenAI's October [upper-bound manuscript](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026/build/paper.tex) and November [Euclidean geometry theorem](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex) are distinct results. The geometry prices shared labels by normalized mean width, not CPU memory accesses or field-operation time. The following finite projection and consumer constructions are independently derived and checked; neither implements the complete 9/4 algorithm.

## Exact balanced restriction

Use the unpermuted coefficient order of C(2,4): x has length 2, y length 4, z length 5. The retained three-sector target matches middle input digits {1,2} with middle output digit {2}; the other two sectors are the endpoint input digits and their adjacent output pairs. In a nonzero convolution coefficient the middle output indicator is at most the middle input indicator. In its dual (swap the second and third tensor legs), the inequality reverses.

Take d primal factors and d dual factors, with an arbitrary shared left tensor of dimension 2^(2d), not a product of smaller left vectors. Define signed grade as the number of primal middle digits minus the number of dual middle digits (using the appropriate input or output alphabet). For every source monomial, input grade minus output grade is a sum of nonnegative local differences. Restrict both input and output to grade zero. Equality forces each local difference to vanish, and retains exactly the balanced Full/Mid sector words of this specialization. This is an exact restriction of a mixed-orientation source, rather than a separate interpolation per grade. It does not contradict the matched-sector obstruction for the complete unpermuted target.

The number of retained blocks is N_d = sum_{m=0}^d binom(d,m)^2 4^(d-m). Each balanced block is a square a^d-by-a^d matrix-vector multiplication for a=2, with a^(2d) monomials; different blocks can share entries of the left tensor. Thus direct products are N_d*4^d, outputs N_d*2^d and the nominal source rank budget is 25^d. This is a comparison with a monomial oracle, not an optimal grouped matrix product.

Use five projective nodes 0,1,-1,2,infinity in BabyBear. For C(2,4), let E and F be the left and right evaluation matrices and D the inverse degree-four evaluation matrix. The dual has right encoder D^T and decoder F^T. Tensor these linear maps with their respective orientations, form live point products, and project the final decoder to grade zero. Structural zero support is propagated, independent of actual input values. All nontrivial constant multiplications, products and additions are charged; copy, index, table construction and movement costs are excluded.

| d | retained outputs | direct products | nominal source products | executed live products | direct logical ops | packing logical ops |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 10 | 20 | 25 | 25 | 30 | 349 |
| 2 | 132 | 528 | 625 | 625 | 924 | 16743 |
| 3 | 1960 | 15680 | 15625 | 15625 | 29400 | 615285 |
| 4 | 30736 | 491776 | 390625 | 390625 | 952816 | 20164901 |

The finite construction obtains a genuine source product-count reduction at d=4, but does not save total logical operations in this explicit implementation. No native port of the balanced spectral schedule is admitted. This projection is not the complete independent-left separation, catalytic recursion or full matrix multiplication algorithm.

## A real consumer with a different computation boundary

The public [synthetic STARK HAL](https://github.com/Aevumist/finite-fourier-lab/blob/352ab2904e7114c7fb2e7d4f932081e258c6a2c28202e3285a4806293f41fcac/integration/src/linear.rs) computes a FRI fold of 16 extension-field values, with a shared challenge-power table and unit first weight. Its [pinned upstream field](https://github.com/risc0/risc0/blob/22c5fb90522cb4d9427d4af6c05e747d20be2b7f/risc0/core/src/field/baby_bear.rs) uses F_p[X]/(X^4+11). We keep the mathematical map exactly, including bit-reversed fold order and four-component-plane layout; no change to transcript, commitment, statement or security parameters is proposed.

In contrast to materializing separate full products, the consumer only needs z = x_0 + sum_{j=1}^{15} w_j*x_j. Write a = a_even(t)+X*a_odd(t), t=X^2, t^2=-11. Use three quadratic products for the outer Karatsuba split and three scalar products per quadratic, giving a nine-channel factorization M(a,b)=D_9(E_9(a) elementwise E_9(b)). The nine linear forms are (a0,a2,a0+a2,a1,a3,a1+a3,a0+a1,a2+a3,a0+a1+a2+a3). Encode the shared weights once per call. Crucially, linearity gives

    z = x_0 + D_9(sum_j E_9(w_j) elementwise E_9(x_j)).

Decode only once per output, and do not materialize all encoded input or output vectors. The same factorization admits the adjoint E_9^T diag(E_9(w_j)) D_9^T; the executable checks its pairing against the independent extension product. This is a classical finite bilinear identity with a consumer-specific fusion, motivated by shared-leg/dual reuse in the papers. It is not an application of the new asymptotic exponent or a theorem that Euclidean spectral price predicts latency.

## Charged fold arithmetic

Weights are reused within a call, never across changed challenge powers. Power generation is identical and excluded on both sides. Strong direct control precomputes three wrap-scaled weights per slot and computes four direct coefficient dots. Separate nine-channel control decodes each product; fused nine-channel control defers the decoder. All output accumulation and preprocessing are charged, with separate per-call and per-output ledgers.

| Schedule | prepare logical ops | per-output products | per-output adds | per-output constant multiplications | per-output logical ops |
|---|---:|---:|---:|---:|---:|
| preweighted | 45 | 240 | 240 | 0 | 480 |
| separate_nine | 75 | 135 | 360 | 60 | 555 |
| fused_nine | 75 | 135 | 220 | 4 | 359 |

A separate exact wide-accumulator comparison charges raw products and raw additions and reduces after at most four products; 4(p-1)^2+(p-1) fits u64. The direct control uses 60 raw sum reductions per output and the fused path uses 36, plus the latter's ordinary field additions and final decoder operations. Canonical residues are used here; Montgomery representation, SIMD, memory, and hardware modulo costs require independent native qualification. Logical operations and raw reductions are not interchangeable time units. The stronger direct lazy control must be retained, and the candidate must be compared against the actual HAL and any already optimized kernels.

## Evidence and next gate

The executed standard JavaScript checker verifies 40 local coefficient entries, 40 balanced basis pairs, 7 complete dense/boundary balanced cases, 240 fold basis pairs, 36 dense/boundary fold cases, 17 layout positions, and 30 adjoint pairings. It uses only synthetic inputs. Reproduce with `node experiments/balanced-consumer.mjs`; [raw ledger](../results/balanced-consumer.json).

The public synthetic STARK [profile and source](https://github.com/Aevumist/finite-fourier-lab/blob/352ab2904e7114c7fb2e7d4f932081e258c6a2c28202e3285a4806293f41fcac/results/shared-powers.md) identify LDE and hashing as substantial work; the fold is not established as the dominant phase. The fused fold has a credible finite arithmetic advantage but no measured native or complete-proof gain. Next compare native implementations against fixed-weight and lazy controls, then profile its actual proof share before integrating. No private workload, runtime dependency, production code or proof format was changed.
