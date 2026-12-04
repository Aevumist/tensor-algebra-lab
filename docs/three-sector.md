# Exact three-sector powers: finite-size obstruction and grouped multiplication

## Scope

This experiment examines the shifted-tripling construction in OpenAI's October 2 manuscript, specifically the weight-zero target of its three-sector degeneration. It is an independent exact arithmetic reference, not an implementation of the complete 9/4 algorithm. All data are synthetic. The November 24 tensor-geometry lower-bound framework is not used as an algorithm.

References:
- [Original upper bound, three sectors](https://github.com/openai/math/blob/main/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026/build/paper.tex)
- [Shpilka, explicit algorithm](https://eccc.weizmann.ac.il/report/2026/281/)
- [Lü, polynomial shared-leg separation](https://arxiv.org/abs/2610.18914)

## Single-copy exact rank

Write C(a,h) for the ordinary length-a by length-h convolution tensor, with output length a+h-1. Assume a field with at least a+h-1 distinct evaluation points. Evaluation/interpolation and output flattening give exact rank a+h-1.

The three-sector weight-zero target has two ordinary copies and one copy with the second and third legs swapped (and the first-input order reversed, which can be absorbed into the middle input coordinates). The three blocks share X but have disjoint Y and Z spaces. The source convolution has rank 3h+2a-2 if enough evaluation points exist.

Claim: the target has exact rank 3(a+h-1), even though its first leg is shared.

Proof: let d=2(a+h-1), the dimension of the two outer output spaces combined. Any rank-r decomposition must have output vectors whose projections span those d dimensions, because the outer blocks have full output flattening. Select d summands with independent projections. There exists a linear map from the output space onto the middle output space that acts as identity on the middle output space and kills these d vectors (their span is complementary to that space). Restrict the second input to the middle sector and apply that map. The resulting tensor is precisely the middle block, since the two outer input sectors vanish. Its rank is a+h-1 by invariance under permuting tensor legs. Hence r-d >= a+h-1. The matching upper bound is the sum of the three separate decompositions. This is a single-copy obstruction, not an asymptotic lower bound for tensor powers.

## A constructive finite-power grouping

Specialize to a=2, h=1. In a normalized basis, the target maps x=(x0,x1) and y=(L,M0,M1,R) to (x0 L,x1 L,x0 M0+x1 M1,x0 R,x1 R). The original source rank is 5; the exact target rank is 6.

For k tensor factors, each input coordinate chooses L, M0, M1, or R at each position. Fix the subset S of positions occupied by the middle sector, m=|S|. Flatten x into a matrix of shape 2^(k-m) by 2^m, and gather the y coordinates for this subset into a matrix of shape 2^m by 2^(k-m). The ordinary matrix product gives all output coordinates for S; each column represents one left/right choice at the other positions. No cross-sector terms are retained. Across subsets this computes the entire target exactly. This is a finite implementation of shared computation across matched sectors; it does not reproduce the original paper's full separation, balancing, and catalytic recursion.

The independent scalar-product count is 6^k. Grouped multiplication uses rectangular tiling and recursive Strassen on cubes of side 2^min(m,k-m). The multiplication count is

    sum_{m=0}^k binomial(k,m) * 7^t * 2^(2k-m-3t), t=min(m,k-m).

This counts all input-dependent bilinear products, and the executable also counts field additions and subtractions in the matrix kernels. Coordinate gathering and scattering, allocation, memory traffic, and any full-source-to-target exactification are NOT included in that arithmetic count. There is no runtime speed claim.

## Executed evidence

BabyBear prime: 2013265921. Exhaustive basis-pair tests for k=1..3: 584, each comparing both grouped implementations against the direct tensor-power oracle. Deterministic random input pairs for k=1..6: 24, same comparisons.

| k | Source rank budget 5^k | Independent multiplications | Grouped Strassen multiplications | Independent additions | Grouped additions |
|---:|---:|---:|---:|---:|---:|
| 1 | 5 | 6 | 6 | 1 | 1 |
| 2 | 25 | 36 | 34 | 11 | 39 |
| 3 | 125 | 216 | 198 | 91 | 343 |
| 4 | 625 | 1296 | 1126 | 671 | 2691 |
| 5 | 3125 | 7776 | 6516 | 4651 | 18691 |
| 6 | 15625 | 46656 | 37144 | 31031 | 123399 |

The grouped path reduces multiplications for k>=2 but does not achieve the original source budget at any tested k. It can increase total scalar arithmetic because Strassen needs additional linear operations. Do not interpret the difference in multiplication count as a wall-clock or ZKP speedup.

Reproduce with `node experiments/three-sector-powers.mjs` (ES modules, BigInt, no dependencies). The reference was executed in a JavaScript runtime before publication; a Rust CPU performance implementation and native benchmark are not yet available.

## Next question

The useful target is not just fewer products than independent evaluation. Can mixed orientations, shared-leg separation, or reuse of intermediate tensors yield an exact finite algorithm that beats the strongest matched matrix multiplication baseline including linear operations and memory? Investigate constructive separation and amortized exactification before implementing very large asymptotic base cases.
