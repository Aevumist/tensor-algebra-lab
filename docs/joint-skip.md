# Public selector degree and joint weighted ExtAlu skip contraction

## Scope and source correction

This is an independent single-thread CPU study of the complete **84 explicit algebraic assertions** of the ExtAlu chip in the public Ziren recursion machine, with synthetic valid rows. It emits all 61 skip coefficients and the subgroup claim, retains the complete 100-column GKR linear term, and (in the primary series) computes all raw post-skip folded rows. It is not a native Rust AIR extraction, actual lookup execution, Fiat–Shamir transcript, subsequent binary-round execution or a verified complete proof. The equality and batching challenges are fixed experiment inputs; the logical per-entry column order is not the Rust `repr(C)` layout. The original opening columns and weights are retained in this declared order. Neither a proof-system change nor a security-parameter change is proposed.

Pinned source: [ExtAlu](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/chips/alu_ext.rs), [BaseAlu](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/recursion/core/src/chips/alu_base.rs), [extension builder](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/air/builder.rs), [skip](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/shard_level/univariate_skip.rs), [constraint folder](https://github.com/ProjectZKM/Ziren/blob/6dfbec033e36ebf8231a785fb509fd0f5451f609/crates/pcs/src/shard_level/constraint_folder.rs), and [Plonky3 AirBuilder](https://github.com/ProjectZKM/Plonky3/blob/5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091/air/src/builder.rs), [FilteredAirBuilder](https://github.com/ProjectZKM/Plonky3/blob/5ccd557f5f1a21f5a4c4b0bad83da8729ba2f091/air/src/filtered.rs).

**Correction of the earlier `air-degree` study:** the pinned ExtAlu uses `when(is_mul).assert_ext_eq(in1 * in2, out)`, whereas BaseAlu uses `assert_eq(out, in1 * in2)`. The builder subtracts right from left and multiplies by the filter. The earlier C and symbolic ExtAlu transcriptions reversed the five multiplication assertions, including their source-form oracle. Reversing an assertion's sign leaves the derivative row space, minimum feature rank and degrees unchanged, but does not preserve its Horner-weighted message. The old ExtAlu timing remains evidence for that explicitly transcribed variant only, not byte-identical source evaluation. Historical source and samples are retained. The new source uses `in1*in2-out` for ExtAlu and checks independently against Horner accumulation with the correct signs. This correction does not by itself validate the earlier suffix implementation against upstream.

## 1. Change the computation model using public program selectors

Let each 16-row block have interpolants `o,a,b` in `F[Y]/(Y^5+Y^2-1)` with polynomial coefficients in Z; let the selector interpolants be `g_a,g_s,g_m,g_d` (where `g_d = is_div_active+is_div_soundness`) and `r = is_add+is_sub+is_mul+is_div`. The source preprocessed trace is generated from the fixed program's instructions in order, including multiplicity and both division flags. These are not witness-driven branches. Each entry has five groups:

- `r(r-1)`;
- `g_a(a+b-o)` and `g_s(a-b-o)`;
- `g_m(ab-o)` and `g_d(a-bo)`.

On the 16-point domain D each explicit assertion of a valid row vanishes. The zero row also vanishes; this chip needs no nonzero padded-row correction. For each complete group A of degree <=d, `A=(Z^16-1)Q`, with degree Q <=15d-16. A zero selector means that the entire group is identically zero, independent of private operand data. A constant nonzero selector on a linear group gives a degree<16 residual; all 16 domain values are checked and must be zero before omitting it. A constant real flag is zero or one, so its Boolean assertion vanishes. A constant nonzero multiplication/division selector changes a cubic group into a quadratic group. No constraint weights are renumbered or reused. Every original column remains available for the GKR term and the post-skip fold. A partially filled last block is classified **including** zero padding. A division gate of 2 is not silently interpreted as 1; variable gates and mixed blocks keep their required degree. This classification is confined to ExtAlu's documented contract; no automatic assertion dropping in arbitrary AIRs.

For each block and entry plan the required transforms of the operands and gate polynomials. Only the active degree-three groups need a second coset; quadratic groups share the first. The two aggregated quotient groups are added before the original degree-60 message is emitted. The direct degree comparator already projects `r` before the FFT, shares the inverse FFT between cosets, uses wide arithmetic for both inner-ring products and RLC dot products, and uses exactly the same residual computation, buffer layout, quotient reconstruction, GKR term, and fold. This comparison is not against the upstream dense interpolation loop. The selector-aware direct path is the stronger incremental comparison for any joint contraction.

## 2. Transpose the joint weighted contraction

For each degree group, point j and assertion k, let R[x,j,k] be the base-field residual of block x. Let e[x] be the high equality weight and w[k] the Horner power (both in the quintic challenge field E). The old loop contracts assertions before the block axis:

`A[j] = sum_x e[x] * (sum_k w[k] * R[x,j,k])`.

The joint path computes `U[j,k] = sum_x e[x] * R[x,j,k]`, then `A[j] = sum_k w[k] * U[j,k]`. This is exact by bilinearity in the field; no independent assertion outputs need to be released. It removes the per-block extension multiplication from the RLC contraction, replacing it with one per participating assertion and point after aggregation. It retains the same number of base-to-extension products before accounting for public sparsity. We use bounded uint64 accumulators with at most four canonical base products (`4(p-1)^2 < 2^64`), reduce each occupied tile, and charge the final field products, scratch allocation, clearing and memory traffic in native time. Scratch arrays are 2*32*84*5*8 bytes for wide accumulators, 2*32*84*20 for totals, and two 2*32*84 byte masks (333,312 bytes total). Per-block residual buffers are common to both paths. Small block counts pay the fixed cost and are expected to lose. The direct path skips empty groups on public activity, rather than wasting an extension multiplication. The GKR term and post-skip fold remain unchanged. At the actual protocol boundary the fold cannot start before the challenge has been sampled from the skip message; the fixed experiment challenge does not change that dependency.

For a mixed block the full weighted cubic coefficient map is `sum_x e[x] sum_s w_s^T (g_s(Z) * ring(a_s(Z),b_s(Z)))`. An exact coefficient route can retain only indices >=16; `Q[i]=A[i+16]+Q[i+16]` descending, with out-of-range Q zero. The restricted schoolbook high-coefficient model is unattractive for this inner dimension: there are 120 high quadratic index pairs, 3,280 high cubic index triples, or 360 pairs after first forming the length-31 gate/operand product. For one gated quintic multiplication, the latter factored model costs 10,280 raw base products (five 16x16 gate products plus 25x360 inner products), before input interpolation, lower-degree residual terms, ring reduction, equality weights and output assembly. A standalone shared two-coset transform of the 11 relevant columns and pointwise product uses 1,873 raw base products including nonunit twiddles and scale, before the same other costs. This is a screen of a specific direct route, not a proof that fast rectangular multiplication or arbitrary tensor circuits cannot win.

## 3. Why sharing the inner operand does not give a single ordinary ring product

For one entry define `L(v)=sum_{j=0}^4 alpha^(4-j) v_j` (the entry-wide Horner factor cancels). The two cubic terms have opposite sign, and multiplication's five weights precede division's by exactly five: their nonlinear sum is `g_m alpha^5 L(ab) - g_d L(bo)`. For non-base alpha, L is an invertible F-linear map: the extension has prime degree five. Also alpha^5 is non-base since gcd(5,p^5-1)=1.

Suppose a fixed F-linear encoder/decoder could evaluate the two terms at arbitrary inputs and both gates one using a single ordinary inner-ring product `D((U a + V o) * W b)`. Absorb the negative sign into V. Setting either operand zero and b=1 forces D,U,V and multiplication by W(1) to be invertible. For every b nonzero, write M_b for multiplication by b. The two identities imply `V^-1 U = M_b^-1 K M_b` with `K = L^-1 M_(alpha^5) L`, taking the sign convention with positive V after negating o. At b=1 this is K. Therefore K must commute with every M_b. In particular `L M_Y L^-1` commutes with multiplication by alpha^5. Since alpha^5 generates E, its centralizer in F-linear endomorphisms consists of field multiplications. Evaluating the conjugated map at L(1) gives multiplication by `alpha^-1`, which must satisfy `f=Y^5+Y^2-1`. Conversely those five exceptional inverse-root challenges make L a scalar multiple of a field embedding, so this commutation holds. Base-field challenges (including zero) are a separate degenerate case. Thus the generic fixed-linear single-product merge is not available. This is a restricted algebraic obstruction, **not** a general multiplication-rank lower bound, and does not exclude other joint contractions or new finite algorithms. The [standalone certificate](../experiments/joint-skip-common-factor.py) checks the five exceptional roots, 128 generic challenges and 64 base-scalar identities, including the coefficient-pair counts. No paper-derived 9/4 or crossing-compressor execution is claimed; this shared-operand incidence is not the previously studied K4 network.

## 4. Exact execution and native results

Synthetic operation patterns (not a measured production distribution):

0. Repeating interleaved add, sub, mul, div per entry.
1. Random mixed operations; count ledger may differ by seed.
2. Block-clustered operation types with different entries, including variable division gate values.
3. Alternating add/mul only.
4. All multiplication.

The pinned source's `four_ops` test constructs repeated add/sub/mul/div instruction groups. The preprocessor packs four entries in instruction order, so the test itself has a related constant-slot selector opportunity (with padded rows). This does not establish a production recursion-program histogram; we did not execute that Rust test or use its actual GKR inputs.

The five modes are DegreeWide, SelectorWide, JointDegree, JointSelector and DegreeControl (same code as DegreeWide, A/A). All use exact KoalaBear p=2130706433 and quintic extension arithmetic. In each process, 30 small valid fixtures cover partial blocks, zero/one alpha, zero equality weight, and domain/zero fold challenges. 120 alternate paths match every coefficient and all folded rows, 2,400 independent Lagrange/Horner point and subgroup-sum checks, 256 independent ring checks, every source assertion on the domain, and every raw folded column against an independent direct sum. Each timed call also checks every coefficient, claim, and (in the full series) every folded cell against DegreeWide. The suffix is not executed; identical folded inputs and message imply identical input to a deterministic unchanged suffix, not a tested verifier or transcript.

Three serial processes (seeds 123,456,789), five rotated samples per path/shape: 1,125 primary skip-plus-fold samples and 1,125 separate skip-only samples. 225 COUNT records and ASan/UBSan (25 timed small calls plus the same validation) pass. One combined execution timed out partway through the third process; that process was rerun fully, and its partial samples are excluded. Synthetic fixture generation, challenge input construction and fixed root plan are outside timing; Horner powers, classification, all FFTs, residuals, weighted aggregation, GKR term, coefficient reconstruction, allocation/free of temporary scratch, and in the primary case the fold and its allocation are timed. Output verification and output buffer free are outside timing in every mode. No RSS or hardware counters. Code uses GCC 14.2.0, x86-64, one thread, `-O3 -march=native`. Ratios below are medians of per-process median ratios, not statistical confidence intervals.

### Primary: skip plus first fold

| Shape / rows | Selector / degree | Joint degree / degree | Joint selector / selector | Joint selector / degree | Degree A/A |
|---|---:|---:|---:|---:|---:|
| 0 / 32 | 0.99208 | 1.56733 | 1.48695 | 1.47516 | 1.00049 |
| 0 / 4,093 | 0.97359 | 0.94832 | 0.96178 | 0.93638 | 0.98247 |
| 0 / 16,384 | 0.97455 | 0.97547 | 0.95607 | 0.94602 | 0.99004 |
| 1 / 32 | 0.98462 | 1.48724 | 1.54466 | 1.52846 | 1.05921 |
| 1 / 4,093 | 0.96190 | 0.92051 | 1.00667 | 0.94216 | 0.99236 |
| 1 / 16,384 | 0.99758 | 0.97504 | 0.96222 | 0.94852 | 0.99868 |
| 2 / 32 | 0.64465 | 1.48882 | 1.21439 | 0.77807 | 1.00060 |
| 2 / 4,093 | 0.47616 | 0.96347 | 0.95969 | 0.45853 | 1.01014 |
| 2 / 16,384 | 0.47960 | 0.93966 | 0.94959 | 0.44952 | 0.97313 |
| 3 / 32 | 0.84756 | 1.49364 | 1.28304 | 1.09380 | 1.00213 |
| 3 / 4,093 | 0.73617 | 0.92202 | 0.99310 | 0.74608 | 0.93594 |
| 3 / 16,384 | 0.76799 | 0.94718 | 0.96553 | 0.74092 | 1.00176 |
| 4 / 32 | 0.66214 | 1.57804 | 1.17102 | 0.77538 | 1.00076 |
| 4 / 4,093 | 0.49925 | 0.96369 | 1.02026 | 0.50936 | 1.00048 |
| 4 / 16,384 | 0.51369 | 0.96612 | 1.00850 | 0.52208 | 1.00933 |

At 16,384 rows the selector-aware path reduces time substantially on block-clustered shapes and all-mul, and more modestly for add/mul-only. Dense all-four-op patterns have much less selector savings. JointSelector gives a further approximately 5% median reduction on the largest clustered shape, but less than 5% for other largest shapes, regresses on all-mul, and is slower at 32 rows. A/A variability and per-seed spread prohibit a universal admission claim. On the separate skip-only series the clustered largest JointSelector/SelectorWide ratio is 0.91040, but the shared fold dilutes this to 0.94960. No whole-prover effect has been measured.

### Logical arithmetic (seed 123, full skip + fold)

The count convention `mul+add+2*wide-red` counts canonical scalar operations plus wide raw products and within-group additions; wide reduction applications are also recorded separately. It is not an instruction count or hardware memory-traffic measure. The random mixed selector case has seed-dependent counts; all other shapes and dense modes reproduce exact counts across the three seeds.

| Shape (16,384 rows) | DegreeWide | SelectorWide | JointSelector | FFT count degree → selector |
|---|---:|---:|---:|---:|
| 0 | 98,811,336 | 97,295,816 | 94,320,200 | 233,497 → 225,305 |
| 1 | 98,811,336 | 96,668,119 | 93,692,503 | 233,497 → 224,760 |
| 2 | 98,811,336 | 50,603,464 | 47,567,368 | 233,497 → 79,897 |
| 3 | 98,811,336 | 75,713,992 | 72,677,896 | 233,497 → 204,825 |
| 4 | 98,811,336 | 53,841,352 | 52,829,320 | 233,497 → 122,905 |

SelectorWide should remain the scoped positive candidate. JointSelector is a shape-dependent experimental alternative, not a global default. No private workload, native ARM result, actual Rust/CUDA integration, commitment, lookup verification, full proof, change to the proving statement, or paper-derived full algorithm is included. A real public program's selector/height distribution and a matched verified native proof are the next qualification target. The generic one-ring merge and the screened literal high-coefficient route should not be retuned as though their finite obstruction were merely a parameter choice.

## Reproduce

```sh
cc -O3 -march=native -Wall -Wextra -Werror experiments/joint-skip.c -o /tmp/joint-skip
cc -O3 -march=native -DCOUNT -Wall -Wextra -Werror experiments/joint-skip.c -o /tmp/joint-count
cc -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -DCOUNT experiments/joint-skip.c -o /tmp/joint-san
# Run serially for each seed 123,456,789.
/tmp/joint-skip 5 123 0 1  # primary: skip + fold
/tmp/joint-skip 5 123 0 0  # separate skip-only series
/tmp/joint-count 1 123 0 1
/tmp/joint-san 1 123 1 1
python3 experiments/joint-skip-common-factor.py
```

See the [raw series](../results/joint-skip-x86_64.json) and [exact common-factor certificate](../results/joint-skip-common-factor.json). The measured C source and executable fingerprints are in the raw series. COUNT and sanitizer timing are not native performance evidence.
