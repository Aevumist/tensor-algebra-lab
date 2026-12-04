# Exact finite-power cut obstruction and shared-input arithmetic

## Scope

Follow-up to [the single-copy analysis](three-sector.md). This concerns the exact weight-zero target of the October 2 three-sector degeneration, not the entire matrix multiplication upper-bound proof.

## Matched-sector cut lemma

Let T=sum_i T_i, where T_i belongs to X tensor Y_i tensor Z_i, the Y_i are disjoint, and the Z_i are disjoint. Suppose the Y and Z flattenings of each T_i have full rank in those coordinate spaces. Then

    R(T) >= sum_i max(dim Y_i, dim Z_i).

Proof: select the sectors S for which dim Z_i >= dim Y_i. The projection onto their output spaces has full output flattening rank d=sum_{i in S} dim Z_i. From a rank decomposition choose d terms with independent projected output vectors. Kill their span by a linear map onto the other output spaces that is identity there. Restrict the second input to the complementary sectors. The surviving tensor is exactly the complementary matched sum. Its Y flattening has rank sum_{i not in S} dim Y_i, because the output sectors are disjoint and every selected Y flattening is full. At least that many terms remain. This proves the inequality for every field. It is a tensor rank bound, not a count of general nonbilinear arithmetic gates.

## Consequence for every unpermuted power of shifted tripling

Let d=a+h-1 and k>=1. A sector word with m middle positions has Y dimension h^(k-m)d^m, Z dimension d^(k-m)h^m, and multiplicity binomial(k,m)2^(k-m). Conciseness of the original convolution on both Y and Z is preserved by permutations and tensor products. Thus the exact rank of the target power is at least

    L_k = sum_{m=0}^k binomial(k,m) 2^(k-m) max(h^(k-m)d^m, d^(k-m)h^m).

Its source convolution power has exact rank (2d+h)^k over a field with enough interpolation points for the source. The latter is the sum of target Z dimensions. The all-middle sector strictly increases the cut bound whenever a>1. Consequently L_k > (2d+h)^k for *every* k>=1 and a>1: a single exact bilinear restriction from the unpermuted source power to its target power is impossible, even with arbitrary linear encoding and decoding. This does not rule out extra copies, degeneration/interpolation, cross-leg balancing, catalysts, or asymptotic savings. For a=2,h=1, the difference is at most 4^k, so this particular lower bound alone has no asymptotic exponential gap relative to 5^k.

## Finite-size arithmetic improvement

The previous experiment groups sector words into rectangular products. For commutative scalar field arithmetic, the classical Winograd inner-product identity provides a useful additional baseline:

    a0*b0 + a1*b1 = (a0+b1)*(a1+b0) - a0*a1 - b0*b1.

For each selected group with R=N>=4 and even K>=2, precompute paired products for A rows and B columns, accumulate the mixed products, then subtract the row and column sums. For other groups use the original rectangular Strassen routine. These operations are exact, but the mixed factors and same-input products make this a general arithmetic algorithm rather than a bilinear rank decomposition.

The new shared-input optimization caches A pair products across different masks. Pairing uses the lowest middle coordinate; a product is uniquely identified by that coordinate and the base X index with its bit cleared. Every reuse is within a single invocation with the same X. No reuse is allowed across changed X inputs. The cache includes its original products in the count; index computation, allocation, memory traffic and lookup overhead are excluded. This is an operation-count experiment, not a runtime recommendation.

## Evidence

Executed on the BabyBear prime field. Exhaustive basis-pair checks: 584; random input-pair checks: 24; cut formula parameter checks: 4608. For each tested input, both cached and uncached variants match the direct tensor oracle exactly. Each cache hit saves one counted field product, and total field additions remain unchanged relative to uncached Winograd.

| k | Source rank budget | Exact bilinear rank cut | Classical products | Grouped Strassen products | Hybrid uncached products | Hybrid cached products | Shared products saved | Hybrid cached adds/subs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 5 | 6 | 6 | 6 | 6 | 6 | 0 | 1 |
| 2 | 25 | 28 | 36 | 34 | 34 | 34 | 0 | 39 |
| 3 | 125 | 144 | 216 | 198 | 186 | 186 | 0 | 319 |
| 4 | 625 | 688 | 1296 | 1126 | 992 | 944 | 48 | 2095 |
| 5 | 3125 | 3456 | 7776 | 6516 | 5336 | 5016 | 320 | 12971 |
| 6 | 15625 | 16768 | 46656 | 37144 | 29280 | 27680 | 1600 | 78527 |

The hybrid path is a finite-size improvement in multiplication count over independent evaluation at larger tested powers. It is not an implementation of the 9/4 construction and the arithmetic counts do not establish latency improvements. The extra additions are material. Do not compare a general arithmetic algorithm to the bilinear cut bound as if the two models were identical.

Reproduce: `node experiments/three-sector-powers.mjs --hybrid`. JavaScript BigInt exact arithmetic only; native Rust timing is still pending.

## Research implications

Unpermuted three-sector powers cannot yield a cost-saving exact bilinear restriction just by increasing k. We should investigate the cross-leg balancing and reusable auxiliaries in the constructive proofs, and evaluate rectangular algorithms rather than relying solely on square tiling. The finite-size rank cut also provides a falsification test for future exact bilinear candidates. Real ZKP workloads must be profiled for matching structure before integration.
