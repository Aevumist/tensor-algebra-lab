# Degree-aware Zerocheck and persistent split-algebra coordinates

## Scope and reproducibility

> **Source transcription correction (subsequent study):** ExtAlu's pinned multiplication assertion is `in1*in2-out`, not `out-in1*in2`. The historical C and symbolic variants reversed these five assertions per entry, including the source-form oracle. The feature ranks and degrees are sign-invariant, but the Horner-weighted message is not. See [the corrected skip study](joint-skip.md#scope-and-source-correction); historical measured source and samples remain unchanged.

This independent study uses synthetic valid rows for **five complete explicit algebraic assertion sets** from Ziren's recursion machine. It does not run the Rust AIR extractor, actual executor, lookup proof, Fiat–Shamir transcript, native Ziren prover, or complete cryptographic proof. Row order is a documented logical coordinate order, not the Rust `repr(C)` layout. No commitment, protocol, field, security parameter, query count, proof statement, or hardness assumption is changed. The finite constructions here are elementary exact algebra, not implementations of the full 9/4 theorem or asymptotic tensor-network compressor.

Source revision: [Ziren `6dfbec033e36ebf8231a785fb509fd0f5451f609`](https://github.com/ProjectZKM/Ziren/tree/6dfbec033e36ebf8231a785fb509fd0f5451f609). Relevant source:

- [`Select`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/chips/select.rs), [`BaseAlu`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/chips/alu_base.rs), [`ExtAlu`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/chips/alu_ext.rs), [`Ext2Felt`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/chips/ext2felt.rs), [`MemoryVar`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/chips/mem/variable.rs): source assertions and lookup-only columns.
- [`ShardConstraintFolder`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/shard_level/constraint_folder.rs), [`Chip::eval`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/chip.rs), [`eval_permutation_constraints`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/permutation.rs), [`EmptyMessageBuilder` and `assert_ext_eq`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/air/builder.rs): the shard folder evaluates explicit assertions with Horner batching, uses empty permutation tables, and ignores send/receive calls. LogUp handles lookup obligations separately. Zero constraint rank NEVER means that a chip need not be authenticated.
- [`univariate_skip`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/shard_level/univariate_skip.rs), [`zerocheck_poly`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/shard_level/zerocheck_poly.rs): 16-point domain, two cosets for general cubic constraints, 61 coefficients, then degree-four binary messages, all original column evaluations. This study uses the previously implemented common stronger FFT and normalized-claim binary arithmetic, not the upstream dense interpolation loop as its strongest reference.
- [`QuinticExtension<T>`](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/air/extension.rs): generic 25-product inner convolution reduced modulo Y^5+Y^2-1. [`KoalaBear parameters`](https://github.com/ProjectZKM/Plonky3/blob/5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091/koala-bear/src/koala_bear.rs), pinned by Ziren: p=2130706433, generator 3, order-16 root 0x8dbd69c, quintic challenge field. [`AirBuilder`](https://github.com/ProjectZKM/Plonky3/blob/5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091/air/src/builder.rs): assertion order and left-minus-right equations.

## 1. Exact effective dimension certificates

For polynomials C_j of degree strictly below characteristic p, form a matrix M with a row for each coefficient of each monomial in the vector of partial derivatives of each C_j. A vector v belongs to ker(M) iff D_v C_j is the zero polynomial for every j. In characteristic p greater than the degrees, C_j(x+t v) then has zero derivative in t and degree below p, so it is constant. Conversely, formal invariance under translation in direction v implies D_v C_j=0. Consequently any common linear factorization through L must have ker(L) contained in ker(M); the minimum possible rank is rank(M). Taking the row space of M as L, a pivot section S with LS=I yields C_j(x)=C_j(SLx). This theorem concerns exact polynomial identities, not only Boolean-cube evaluations or valid inputs. It is not valid without the characteristic restriction (e.g. x^p has zero derivative).

[`air-feature-rank.mjs`](../experiments/air-feature-rank.mjs) automatically computes the exact coefficient-derivative matrix, finite-field RREF, pivot section, and symbolic reconstruction from manually transcribed complete source assertions. Its [raw certificates](../results/air-feature-rank.json) were executed before this study; the two files are preserved unchanged from the preceding uncommitted candidate tree. The assertions are NOT obtained from a general Rust parser. In a real compiler the wrapper and exact assertion emission order must be checked directly. The script tests 64 source-form comparisons per chip, and 24 general cubic/affine rank fixtures; all reconstructions are checked symbolically.

| Chip | Main + prep columns | Assertions | Full rank | Nonlinear rank | Quadratic rank | Cubic rank |
|---|---:|---:|---:|---:|---:|---:|
| Select | 5+8 | 2 | 4 | 2 | 2 | 0 |
| BaseAlu | 12+40 | 20 | 32 | 32 | 32 | 20 |
| ExtAlu | 60+40 | 84 | 80 | 80 | 80 | 68 |
| Ext2Felt | 5+12 | 0 | 0 | 0 | 0 | 0 |
| MemoryVar | 10+4 | 0 | 0 | 0 | 0 | 0 |

For Select, use bit b, difference d=in2-in1, l1=out1-in1 and l2=out2-in2. The two ordered constraints are l1-b*d and l2+b*d. With Horner weights w0,w1 the RLC is w0*l1+w1*l2+(w1-w0)*b*d. For BaseAlu and ExtAlu, each of four entries has out,in1,in2 (one or five coordinates each), add/sub/mul/div flags and the sum of the two division gates. The remaining addresses and multiplicity columns are not nonlinear inputs; they are retained for original openings. All five selected assertion sets have C(0)=0, including the zero-constraint cases. Thus zero padding contributes zero to C; arbitrary nonzero C(0) must retain its correction (the earlier carry experiment tests that case, not this study).

## 2. Compute only the required quotient coefficients

For each valid 16-row block, interpolate the trace columns on D=<omega>. Let A(Z) be the weighted sum over blocks of a group of complete assertions. Every original assertion vanishes on valid rows and the zero padded rows, so A(Z)=(Z^16-1)Q(Z). Degree d gives deg Q <= 15d-16. Group by **complete assertion degree**, not by deleting homogeneous terms: quadratic groups require one coset (15 coefficients, q_15=0); cubic groups two cosets (30 coefficients). In ALU chips the Boolean/add/sub constraints form the first group; multiplication and division constraints (including their lower degree terms) form the second. The second coset needs only 3d+2 coordinates per entry (d is here the number of inner coefficients), versus 3d+5 in the first. Both quotient polynomials are added before emitting the original degree-60-bound 61-coefficient message; there is no transcript change. The additional inverse transform for the separate quadratic quotient is charged.

For Select, the linear part of A has degree <=15. Write U(Z)=sum_x eq_hi[x] b_x(Z)d_x(Z). Since the linear part cancels (w1-w0)U on D, A=(w1-w0)(U-I_D(U)). This yields two stronger models:

- SplitSelect: transform only b,d on the first coset; accumulate their products on the original domain and coset; subtract the interpolated domain products; divide by Z^16-1 and recover the quotient. The focused SplitQuad comparator additionally uses an inverse/twisted-forward FFT for the aggregate domain table and the same quadratic suffix as the new high-product path.
- HighProduct: do not compute the lower output coefficients or coset values at all. The quotient's 15 coefficients are exactly `(w1-w0) * U[k+16]`, k=0..14, because the product has degree <=30. Compute only these triangular high coefficients from two inverse DFTs, using bounded wide products per coefficient. The inverse DFTs are unnormalized, so inv16^2 is applied once after block aggregation. This charges all 120 triangular products, accumulation, scale, quotient assembly, and original openings. It is an exact output-specific multiplication, not a new FFT exponent.

The Select quadratic suffix stores the linear opening form B plus w0*l1+w1*l2. For a row pair, h(X) is quadratic before the active equality factor. Its leading coefficient comes from the product of the two feature slopes. The prior normalized claim provides the missing endpoint for nonzero anchor; compute both endpoints for small rounds and handle zero anchor without dividing by the equality prefix. Every original raw column is folded normally. Emit the same five coefficients with a zero highest-degree coefficient. DegreeQuad and HighQuad share this suffix, SplitQuad also uses it. No changes to challenge order or proof data.

## 3. Split-algebra diagonalization of ExtAlu

The base field is F and the challenge field E=F[X]/f(X), f=X^5+X^2-1. In the base-field skip the inner coefficient arithmetic is over F. In the binary suffix each of the five inner coordinates itself belongs to E. Hence the inner algebra becomes E[Y]/f(Y), not a degree-25 field. The polynomial splits into five distinct linear factors over E at rho_i=X^(p^i). The Chinese remainder isomorphism is V_{ij}=rho_i^j. V is invertible and V(a*b)=(Va)⊙(Vb). This does not rely on new hardness assumptions, nor claim the outer field multiplication itself becomes componentwise over F.

At the 16-to-1 fold, compute the ordinary raw folded rows and the full GKR opening linear form B, then encode the twelve five-coordinate operand/result vectors per ExtAlu row. Every subsequent restriction is E-linear, so it commutes with V. For each of the four ordered coefficient-assertion groups per entry, transform the Horner weights using w'=w^T V^{-1}; bool assertion weights and other trace columns are unchanged. All gates act as outer scalars and commute with V. Thus the RLC can be evaluated directly on componentwise products, with no inverse transform at intermediate samples. Retain the transformed rows through the binary suffix and decode all original coordinates at the end. V and V^{-1} are field-only plans; challenge-specific dual weights, every row conversion, restriction, allocation, and final inverse are timed. Check five roots, distinctness, V*V^{-1}=I, and 256 basis/random/boundary multiplication cases against the convolution, 15-product Karatsuba, and nine-point Toom interpolation controls.

The independent direct control KaraGrouped uses the same degree-aware skip and factors each selector out of the five-coordinate RLC. DiagGrouped uses that same factoring with persistent V. WideDiagGrouped flattens V and its inverse to fixed sparse 25-by-25 F-linear maps on the base coordinates. Its dot products group at most four raw products; 4(p-1)^2<2^64, and each group reduction and addition is charged. Its constant support depends only on the field plan. No secret-dependent planner or division by a witness value is introduced. Field-only matrix construction is excluded from the warm-plan timer, as are common roots and transform tables. This is not an implementation of the 9/4 matrix multiplication or geometry compressor.

## 4. Controls, timing and negative evidence

All modes emit every first and subsequent message, original openings and closing claim. Common fixture generation and fixed field plan setup are outside timing; the initial GKR beta weights are inputs. Actual Horner alpha powers, source projections, coefficient and domain reconstructions, weights, allocation/destruction, folds, original opening recovery, and common in-path checks are included. The fixtures use synthetic valid individual AIR rows, arbitrary beta linear-form weights, and fixed test challenges (including zero/one/domain anchors and alpha zero in small validation). They do not constitute a valid cross-chip lookup execution. The source-form oracle uses the same field arithmetic primitives but independently evaluates the unprojected source expressions and original Horner order, checking the skip at 64 distinct base points, domain sum, and every binary message over the full small cube at 0..4, all original openings and closing value. No actual transcript or verifier acceptance is implied.

Modes: Raw2 (all raw columns, two shared FFT cosets); Rank2 (common projection, both cosets, no cosets for lookup-only chips); Degree (degree-grouped quotient, same cubic suffix); Control (identical to Degree); SplitSelect, HighProduct (Select specialization); DegreeQuad and HighQuad (same stronger quadratic suffix); Karatsuba, Toom9, Diagonal (ExtAlu suffix controls); KaraGrouped, DiagGrouped, WideDiagGrouped (same gate-grouped suffix). The focused source patch adds SplitFast and SplitQuad to fairly compare high-product arithmetic against the stronger shared-FFT nonlinear-split control, and times Select only. The common verification still covers all five models.

Single-thread canonical C on x86-64, GCC 14.2.0, `-O3 -march=native`, 32, 4,093 and 16,384 real rows with logical dimensions 18,14,14 respectively. The final primary series uses three independent serial processes, five interleaved samples per path and shape (1,350 calls). Focused Select: three processes, seven samples (630 calls). Primary COUNT: 270 calls; focused COUNT: 90. All count fields match exactly across seeds. The two ASan/UBSan builds (40 small-shape timed calls plus the complete validation suites) pass. Every primary process checks 175 complete fixtures, 875 alternate paths, 5,600 base/extension source-form comparisons, and 256 nested-ring comparisons. Focused validation has 945 alternate paths. Tests include non-multiple-of-16 heights. Profile is a separate instrumented series (270 calls), not included in primary timing. A combined shell execution timed out partway through the second process; incomplete samples are retained separately and excluded, then that process was rerun in full. The prior exploratory binaries were not used as final evidence.

Logical count: `fm+fa+5*(sm+ea)+49*em+2*wide_products-wide_reductions`, counting quintic convolution 25 products +16 additions +8 reduction additions. Wide reduction applications also retained separately; this is not an instruction count, memory-traffic measure, or latency model. No peak RSS or hardware counters. Same-source primary Control/Degree ranges from 0.90166 to 1.10042 across all shapes; individual comparisons can be noisy. Medians below are medians of paired process ratios, not confidence intervals. Do not infer an end-to-end speedup.

| Chip / candidate vs reference | Rows | Logical reference -> candidate | Median time ratio |
|---|---:|---:|---:|
| Select HighQuad / DegreeQuad (primary) | 4093 | 2447397 -> 2111856 | 0.73752 |
| Select HighQuad / DegreeQuad (primary) | 16384 | 9369634 -> 8026477 | 0.80511 |
| Select HighQuad / **SplitQuad** (focused stronger control) | 32 | 119502 -> 117731 | 0.96363 |
| Select HighQuad / **SplitQuad** | 4093 | 2153218 -> 2111856 | 0.93024 |
| Select HighQuad / **SplitQuad** | 16384 | 8187680 -> 8026477 | 0.96344 |
| BaseAlu Degree / Rank2 | 4093 | 13516077 -> 12727288 | 0.90936 |
| BaseAlu Degree / Rank2 | 16384 | 53439053 -> 50281752 | 0.89950 |
| ExtAlu Degree / Rank2 | 4093 | 46851181 -> 44358456 | 0.93316 |
| ExtAlu Degree / Rank2 | 16384 | 185525581 -> 175552536 | 0.91388 |
| ExtAlu DiagGrouped / KaraGrouped | 32 | 1249784 -> 948984 | 0.78987 |
| ExtAlu WideDiagGrouped / KaraGrouped | 32 | 1249784 -> 943152 | 0.79460 |
| ExtAlu WideDiagGrouped / KaraGrouped | 4093 | 39870008 -> 37570512 | 0.98174 |
| ExtAlu WideDiagGrouped / KaraGrouped | 16384 | 157986072 -> 149121648 | 0.99481 |

The focused Select ratios versus SplitQuad at 4093 are 0.95029, 0.93024, 0.87924 (about 6.98% median time reduction); at 16384 they are 0.96344, 0.91150, 0.96831. The strongest-control logical savings are only 1.92% and 1.97%; do not label the primary 20%-scale gain as the incremental benefit versus the strongest split control. Small shapes are noisy. Lookup-only chips need no cosets, but Rank2 already does that; no new incremental gain over Rank2 is claimed. Relative to unnecessary Raw2 they cut 16,384-row arithmetic by 43–44%, not a new proof protocol.

For ExtAlu, ordinary 25-product convolution is a deliberately weaker comparator than grouped Karatsuba. The grouped diagonal model is convincingly favorable on 32-row / long virtual suffix shapes (three ratios about 0.73–0.81). At large sizes the wide map reduces total logical work by about 5.6%, but full native time is nearly equal to KaraGrouped; standard DiagGrouped is slightly slower. The 16,384-row locating profile (separate instrumented samples, medians of each phase) has roughly 80–90 ms in skip; KaraGrouped has 25.6 ms binary suffix, WideDiagGrouped 16.8 ms, but fold/basis setup rises from 14.7 to 19.7 ms. Do not interpret these phase medians as an exact additive end-to-end speedup. The strongest-control large-shape admission gate is not met, so do not retune the same coordinate conversion indefinitely or integrate globally. The fundamental next bottleneck is the skip's joint contraction of base-field AIR coefficients, equality weights and coset transforms, or measured real chip shapes and proof integration for the already positive scoped candidates. Current source's performance section does not supply a verified production chip-height distribution or CPU phase shares. Actual full chip verification, Rust/CUDA integration, ARM measurements, lookup/commitments and end-to-end proofs remain outstanding.

## Reproduction

From repo root, with a C compiler and Node for the rank certificates (no new Rust dependencies):

```sh
node experiments/air-feature-rank.mjs
cc -O3 -march=native -Wall -Wextra -Werror -Wno-unused-function -Wno-unused-variable experiments/air-degree.c -o /tmp/air-degree
cc -O3 -march=native -DCOUNT experiments/air-degree.c -o /tmp/air-count
# Run processes serially with seeds 123,456,789.
/tmp/air-degree 5 123
/tmp/air-count 1 123
# Separate locating profile.
cc -O3 -march=native -DPROFILE experiments/air-degree.c -o /tmp/air-profile
/tmp/air-profile 3 123
# Focused stronger control, reconstruct exact measured source without modifying repository files.
patch -s -o /tmp/air-degree-select-control.c experiments/air-degree.c < experiments/air-degree-select-control.patch
cc -O3 -march=native /tmp/air-degree-select-control.c -o /tmp/air-select
/tmp/air-select 7 123
```

Both measured source snapshots, binary hashes, count and timing records are identified in [`air-degree-x86_64.json`](../results/air-degree-x86_64.json). COUNT and PROFILE builds must not be used for ordinary performance claims. ASan/UBSan uses `-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -DCOUNT`, arguments `1 123 1`. No local owner measurements are included.
