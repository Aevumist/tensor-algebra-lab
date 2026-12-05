# Persistent low-rank responses for ragged LogUp-GKR layers

## Scope and source contract

This is a standalone, independently written C experiment on the arithmetic of a full LogUp-GKR layer sumcheck, not a new cryptographic protocol, native Ziren integration, complete proof or implementation of the 9/4 matrix multiplication theorem or the full tensor-geometry compressor. It studies the structure of the publicly available Ziren 2.1 implementation pinned to [`f25704f8`](https://github.com/ProjectZKM/Ziren/tree/f25704f8d1ce3d0106f56e56030760626251a352):

- [`row_gkr/round.rs`](https://github.com/ProjectZKM/Ziren/blob/f25704f8d1ce3d0106f56e56030760626251a352/crates/pcs/src/shard_level/row_gkr/round.rs): degree-three messages, factored equality weights, real-prefix per-chip state, analytic identity padding, two-sample equality-root trick, four original component openings.
- [`row_gkr/transition.rs`](https://github.com/ProjectZKM/Ziren/blob/f25704f8d1ce3d0106f56e56030760626251a352/crates/pcs/src/shard_level/row_gkr/transition.rs): fraction-pair numerator/denominator transitions on adjacent rows, split by parity.
- [`row_gkr/top_level.rs`](https://github.com/ProjectZKM/Ziren/blob/f25704f8d1ce3d0106f56e56030760626251a352/crates/pcs/src/shard_level/row_gkr/top_level.rs): new batching challenge per layer, four openings, line challenge inserted at the low row bit, carry into the next layer.
- [`row_gkr/first_layer.rs`](https://github.com/ProjectZKM/Ziren/blob/f25704f8d1ce3d0106f56e56030760626251a352/crates/pcs/src/shard_level/row_gkr/first_layer.rs): base-field multiplicities and extension-field denominators.
- [Revised paper: fields and multilinear conventions](https://github.com/ProjectZKM/Ziren/blob/f25704f8d1ce3d0106f56e56030760626251a352/docs/paper/sections/02_preliminaries.tex) and [AIR / LogUp / zerocheck](https://github.com/ProjectZKM/Ziren/blob/f25704f8d1ce3d0106f56e56030760626251a352/docs/paper/sections/04_air.tex).

The experiment uses the prime p = 2^31 - 2^24 + 1 and extension E = Fp[X]/(X^5 + X^2 - 1). It does not use a curve, pairing, new hash, commitment or hardness assumption. The input is synthetic. The row and column geometry is deliberately varied to test the model, not obtained from a production trace or asserted to be representative. No protocol parameter is changed.

The pinned source's CPU layer prover already has two large sums in its generic equality-root case and avoids materializing many identity fractions. Those are not new savings. All our controls use compact prefixes, analytic fully virtual pairs, factored row/interaction weights and two moments. In particular, the standalone controls are not measured versions of the upstream Rust or GPU implementations.

## 1. Exact message reconstruction without dividing by the bound prefix

Let the four component MLEs in an unbound layer be n0, d0, n1, d1. Write

    Q = lambda * (n0*d1 + n1*d0) + d0*d1.

The message in the active variable t is

    p(t) = prefix * ((1-c) + (2*c-1)*t) * H(t),
    H(t) = sum over the remaining Boolean variables of eq_remaining * Q(t).

Here c is the original equality coordinate for the variable being bound (MSB first; row variables before interaction variables), and prefix is the product of previously bound equality factors. H is quadratic. Maintain the normalized claim S = (1-c)*H(0) + c*H(1), initially the actual claim. Compute H(0) if c != 0, otherwise compute H(1), and compute the quadratic coefficient H2 by taking the difference of both endpoint values of each component and contracting that difference in Q. The other endpoint follows from S; for c = 0 it is S, otherwise H(1) = (S - (1-c)*H(0))/c. Set H1 = H(1) - H(0) - H2 and multiply the coefficients by the linear equality factor and prefix. For the sampled restriction r, set S <- H(r), prefix <- prefix*eq(c,r), then fold the four components.

This computes the same cubic coefficients, including c=0,1,1/2 and a zero prefix. No division by prefix is needed, and the normalized claim remains maintained even if all subsequent actual messages vanish. It uses two large contractions, not a comparison against a three-sample or four-sample implementation. The direct controls use the same reconstruction.

## 2. Invertible rank-two coordinate shear

For lambda != 0, set a = n0 + d0/lambda. Then

    Q/lambda = a*d1 + n1*d0.

The new four coordinates (a,d0,n1,d1) are an invertible linear map of the original four. Restriction is linear, so the shear can persist through all folds. Recover n0 = a - d0/lambda at the closing point. The other three openings stay unchanged. When lambda = 0, use the direct split path. This fallback is driven only by a challenge, not private data. The mixed-input path does the first round with typed base numerator products and base-difference folds, then applies the shear in the first fold's output. This preserves the cheap first-round scalar products. No extra component table is stored. Applying the same shear afresh for each moment is a stronger control than the direct split contraction; the incremental benefit of persisting this shear alone is modest.

## 3. Cache the centered response across entirely padded-high rounds

For a chip's virtual identity fraction, the original four coordinates are P=(0,1,0,1); in the sheared representation P'=(1/lambda,1,0,1). For a row array with a real prefix of height h and logical power-of-two height R, if h <= R/2, every high endpoint of the MSB fold is P'. Write the stored values as P' + U and track one common scale s, initially 1. A fold at r gives P' + s*(1-r)*U. The original stored array can remain unchanged while this condition holds, including when s=0.

For each stored cell use A=a-1/lambda, D0=d0-1, N1=n1, D1=d1-1. The normalized bilinear form at scale s is

    Q(P'+s*U)/lambda = 1/lambda + s * (A + N1 + D1/lambda)
                                     + s^2 * (A*D1 + N1*D0).

Let k=ceil(log2(h)), with k=0 for h=1. Compute the weighted sums L and B of the two nonconstant coefficients using the original equality weights on the low k row bits, and that chip's interaction-column weights. During any all-high-pad round these low k coordinates have not been bound; they are therefore identical in every cached response. The extra unbound upper row bits are all zero for the active prefix. Their equality product is u = product(1-c_j), with j running from k through log2(R/2)-1 (exclude the currently active coordinate). Let C be the sum of the chip's interaction weights. This chip contributes

    H_chip(t)/lambda = C/lambda + u*s*(1-t)*L + u*s^2*(1-t)^2*B.

The constant term includes all virtual cells; remaining row equality weights sum to one. This identity covers arbitrary field-valued challenges and zero weights, without division by u or s. In particular, the high anchor is C/lambda, the low anchor is C/lambda + u*s*L + u*s^2*B, and the quadratic coefficient is u*s^2*B. Reuse L and B as long as the high half is entirely virtual, updating only s on each restriction. When real rows first occupy both halves, materialize P'+s*U exactly once and resume ordinary folding; also materialize before packing the interaction axis. The full layer's original four closing openings and next-layer line claims are retained.

The implemented public-shape gate starts a cache only if there are at least two consecutive entirely padded-high row rounds, namely log2(R)-ceil(log2(h)) >= 2. An existing cache remains live until the condition h<=R/2 ceases. Empty chips are handled analytically. No cache is used for interaction-binding rounds, lambda=0, or the typed first round of a mixed layer. This conservative gate was chosen during development, not estimated as a universally optimal threshold. It avoids a redundant materialization for a single padded-high round. In particular, the medium ragged mixed shape loses its two-round opportunity after the typed first round; the cache deliberately does nothing there.

The cache is a concrete instance of persistent contraction under restricted support, motivated by the finite tensor-network research. It does not execute the published crossing compressor or matrix multiplication exponent construction. It only needs two cached extension scalars, one scale and a flag per active chip, plus a temporary low-bit equality table. The implementation keeps allocated backing arrays until the layer ends and makes no claim of lower peak process memory.

## 4. Executed controls and shapes

All six modes share the same exact field arithmetic, synthetic input, layout (array of four-component cells), normalized message reconstruction, padding handling, challenge sequence, and closing checks:

| Mode | Meaning |
|---|---|
| 0 | Split direct: separately reduce weighted cross-numerator and denominator contractions; defer lambda to the final reduction. |
| 1 | Local shear: same rank-two factorization applied afresh per moment, not stored. |
| 2 | Persistent shear: store the transformed coordinate, restore at closure. |
| 3 | Persistent response: persistent shear, delay eligible padded-high folds and cache both scalar responses. |
| 4 | Scale-only control: same delayed folds and materialization, but rebuild both scalar responses every eligible round. |
| 5 | Same-source persistent shear A/A control: exactly the same arithmetic branch as mode 2. |

Mode 4 isolates the incremental benefit of caching the contractions rather than merely deferring cell updates. All modes return all four closing values and both line claims. Mixed means base-field numerators initially, with genuine extension denominators; all-EF means all four arbitrary extension inputs. The first-round mixed path uses scalar multiplications and folds, not an artificially expensive promoted reference.

| Shape | Global row count | (width, real rows) per chip | Real cells per component | Rounds |
|---|---:|---|---:|---:|
| 0 Dense | 4096 | (16,4096) | 65,536 | 16 |
| 1 Ragged | 8192 | (17,8192), (5,4097), (29,1025), (7,0) | 189,474 | 19 |
| 2 Skewed | 16384 | (2,16384), (17,257), (29,65), (11,1) | 39,033 | 20 |

The global interaction axis is padded to the next power of two. These shapes are independent stress fixtures; the skewed case deliberately gives repeated identity-only high halves and fewer real cells than the dense or medium cases. It is not a measured Ziren workload distribution.

## 5. Results

[Raw results](../results/logup-persistent-response-x86_64.json) contain all timing, counted and sanitized calls. Each of three serial processes uses a distinct synthetic seed, five repetitions per shape/mode/input-type, rotating the mode order; all six modes are interleaved. The count executable runs one repetition for each of the three seeds; the count vectors reproduce exactly. Sanitized timings and counted timings are not performance results. The preliminary three-mode experiment used an earlier source and is not pooled into the final series.

The ledger charges EF multiplication as 25 base products + 16 convolution additions + 8 reduction additions/subtractions = 49 logical base operations; scalar multiplication as 5; EF add/subtract as 5; standalone base add/subtract as 1. All inversions are charged via the executed exponentiation; internal algebra checks inside the timed function are charged too. Lazy word-level convolution uses bounded u64 groups (at most four products per group, with the fifth central coefficient product separately reduced). The ledger describes this executed polynomial arithmetic, not machine instructions or an optimal quintic multiplication count. Initial fixture, initial claim oracle and reference construction are outside the timer; all layer copies, shear/response preprocessing, weight builds, folds, decoding, internal checks and line claims are inside. External byte-for-byte result comparison follows the timer. There are no measured RSS, hardware counters, thread scalability, actual upstream timings, or confidence intervals. All measurements are single-threaded on one shared Linux x86-64 execution environment; process ratios are candidate/control median within each process, then the median of three ratios. The A/A control exposes noise.

| Shape/input | Mode 2 operations | Mode 3 operations | Saving | Mode 3 / 2 time ratio | Mode 3 / 4 time ratio |
|---|---:|---:|---:|---:|---:|
| Dense EF | 41,907,664 | 41,907,664 | 0% | 1.01626 | 1.00183 |
| Dense mixed | 37,934,662 | 37,934,662 | 0% | 0.99712 | 1.02157 |
| Ragged EF | 183,868,032 | 165,458,321 | 10.01% | 0.88800 | 1.01915 |
| Ragged mixed | 172,235,412 | 172,235,412 | 0% | 0.99402 | 0.99045 |
| Skewed EF | 51,363,428 | 34,450,121 | 32.93% | 0.65058 | 0.81263 |
| Skewed mixed | 49,722,566 | 36,414,933 | 26.77% | 0.70242 | 0.84883 |

Skewed EF: mode 3 builds 3 responses for 26 chip-rounds, skips 35,194 cell folds, materializes 6,265 cells; mode 4 rebuilds 26 responses with the same skipped folds/materialization. Mixed: 3 builds for 23 chip-rounds, 28,929 skipped cell folds, 6,265 materialized. The medium EF shape has only one cached chip, two cached rounds, 59,450 skipped cell folds and 29,725 materialized cells. It has strict arithmetic savings but mode 3 does not consistently beat scale-only in time. Do not generalize the skewed timing to arbitrary geometry or a complete proof. The identical mode 5 / 2 median ratios by shape are in the JSON.

## 6. Correctness and reproduction

Every process checks 96 small dense-oracle layer fixtures (row exponents 1..4, 12 seeds, both input types), 48 consecutive layer checks on 12 four-layer fraction trees, 500 random independent schoolbook multiplication comparisons plus one maximal coefficient test. The dense oracle enumerates 0,1,2,3 for every round and independently folds all four components. Field arithmetic is shared with the layer code except the independently accumulated reference multiplication. The 48 adjacent-layer checks build actual numerator/denominator pair transitions, insert the line challenge at the low row bit, and compare the carried claim against the larger layer's directly evaluated fraction formula. All six modes match the entire coefficient sequence, closing four openings, final claim and two line claims. Fixtures include zero lambda, equality coordinates 0,1,1/2, zero bound prefix, zero scaling challenge, empty and uneven prefixes. Fixed synthetic challenges test exactness; no real challenger, transcript hash, grinding, commitment, proof generation or verifier was implemented. This is not a cryptographic soundness test. No claim about constant-time behavior or production zero knowledge follows from this experiment.

From the repository root (no additional libraries):

```sh
cc -O3 -march=native -Wall -Wextra -Werror experiments/logup-persistent-response.c -o /tmp/logup-response
cc -O3 -march=native -Wall -Wextra -Werror -DCOUNT experiments/logup-persistent-response.c -o /tmp/logup-response-count
for seed in 1 2 3; do
  /tmp/logup-response 5 "$seed" > "logup-response-$seed.csv"
  /tmp/logup-response-count 1 "$seed" > "logup-response-count-$seed.csv"
done
cc -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -Wall -Wextra -Werror experiments/logup-persistent-response.c -o /tmp/logup-response-sanitize
/tmp/logup-response-sanitize 1 1 > logup-response-sanitized.csv
```

The final measured source was built as `logup-basis.c` using GCC 14.2.0; the same source bytes are published at the descriptive path above. Compiler-path-dependent assertions/build metadata may differ. The final source and measured executable hashes are recorded in the JSON; all 540 timed calls, 108 counted calls, 36 sanitized calls and the initial sanitizer tests passed. No third-party code or dependency was added to the Rust crate.

## 7. Next qualification boundary

The practical question is the distribution of eligible chip-rounds and their time share in the actual host and device paths. Do not extrapolate the synthetic reductions to the entire zkVM. Before integration, instrument a public Ziren workload at the pinned revision, compare the actual per-chip row geometry and layer profile, and check whether the active CPU implementation and GPU kernels use equivalent padding/weight rules and arithmetic. Then compare a Rust implementation against the unchanged existing layer/proof path with real challenges, exact serialized messages/openings, verifier acceptance and negative tests. Retain the unmodified fallback and all original claims. No integration candidate is yet qualified.

A next algebraic direction is the AIR zerocheck: if a padded-high fold acts on centered tables by a common scalar and the AIR constraint polynomial has degree d, the composition on those cells is a polynomial in that scalar of degree at most d. Its homogeneous responses can in principle persist across consecutive such rounds. This is a hypothesis, not an implemented optimization; the actual univariate skip, public inputs, zero padding adjustment, seeded lookup openings, weight geometry, all original column openings, and stronger existing baseline must be accounted for. Avoid expanding synthetic K4 or a new protocol merely to fit the mathematics. The transferable principle is exact contraction of a repeated structured response, not a claim of a new general tensor-rank bound.
